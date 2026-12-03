# =============================================================================
# STAT 531 project: FARS 2023-2024, driver-level cleaning + missingness summary
#
# Notation (as defined in the project summary):
#   Y = 1 if the driver tested positive for a hard drug, 0 if tested and not
#   L = 1 if the crash state had legal recreational marijuana on the crash date
#   R = 1 if a drug test was given AND a usable result was reported
#   Course notation: U = Y (incomplete variable), V = (L, covariates)
#   Estimand: psi = P(Y = 1 | L = 1) / P(Y = 1 | L = 0)
#
# Unit of analysis: drivers (PER_TYP == 1) of vehicles in fatal crashes.
# =============================================================================

library(dplyr)
library(stringr)
library(tidyr)
library(readr)

in_path <- '/Users/hansen/Documents/school/AU26/BIOST531/MissingnessProject/531 Project Data/crashes2023to2024.csv'
raw <- read_csv(in_path, guess_max = 200000, show_col_types = FALSE)

# -----------------------------------------------------------------------------
# 1. Exposure L: recreational possession legal on the crash date
#    Defined by possession, NOT retail sales (DE and MN had no legal sales in
#    2023-2024; Ohio sales began Aug 2024). Change this if your group means sales.
#    State codes are FARS/FIPS. Only the four 2023 switchers need exact dates.
#    VERIFY the 2023 dates before final use (sources disagree on DE: Apr 23 vs 26).
# -----------------------------------------------------------------------------
legal_before_2023 <- c(2, 4, 6, 8, 9, 11, 17, 23, 25, 26, 29, 30, 32, 34, 35,
                       36, 41, 44, 50, 51, 53)
# AK AZ CA CO CT DC IL ME MA MI MO MT NV NJ NM NY OR RI VT VA WA
legal_2023 <- tibble(
  STATE      = c(10, 24, 27, 39),                       # DE MD MN OH
  legal_from = as.Date(c("2023-04-23", "2023-07-01", "2023-08-01", "2023-12-07"))
)

# -----------------------------------------------------------------------------
# 2. Outcome Y: hard-drug classification (fix this BEFORE looking at psi-hat)
#    narrow = illicit drugs only; broad = narrow + prescription opioids and
#    amphetamine (Rx vs illicit not distinguishable from a test result).
#    Ketamine and midazolam are excluded: often given by EMS. Fentanyl can be
#    too; it stays in "narrow" but that is a known limitation.
#    Regexes run on the whole DRUGRESNAME_ALL string, because some drug names
#    themselves contain ";" (e.g. 4-ANPP, MDMA).
# -----------------------------------------------------------------------------
hard_narrow_rx <- regex(paste(
  "cocain", "benzoylecgonine", "cocaethylene",
  "methamphetamine", "fentanyl", "4-ANPP",
  "heroin", "monoacetylmorphine", "diacetylmorphine",
  "phencyclidine", "methylenedioxy", "MDMA", "MDAI",
  "nitazen", "lysergic", "psilocin", "psilocybin",
  "cathinone", "ethylone", "hydroxybutyric", sep = "|"), ignore_case = TRUE)

hard_broad_extra_rx <- regex(paste(
  "oxycodone", "hydrocodone", "(^|;)morphine", "methadone", "buprenorphine",
  "tramadol", "codeine", "hydromorphone", "oxymorphone", "tapentadol",
  "narcotic analgesics", "(^|;)(dextro)?amphetamine($|;)",
  "stimulant, type unknown", sep = "|"), ignore_case = TRUE)

# A positive whose drug identity is unknown: Y is coarsened, not observed
unknown_pos_rx <- regex("Type Unknown/Positive|Other Drug \\(Specify", ignore_case = TRUE)

# -----------------------------------------------------------------------------
# 3. Build the driver-level analysis frame
# -----------------------------------------------------------------------------
drivers <- raw %>%
  select(-any_of(c("...1", "X"))) %>%                   # duplicate row indices
  filter(PER_TYP == 1) %>%                               # drivers only
  mutate(
    crash_date = as.Date(sprintf("%d-%02d-%02d", YEAR, MONTH, DAY)),

    # ---- exposure L ----
    L = case_when(
      STATE %in% legal_before_2023 ~ 1L,
      STATE %in% legal_2023$STATE  ~
        as.integer(crash_date >= legal_2023$legal_from[match(STATE, legal_2023$STATE)]),
      TRUE ~ 0L),

    # ---- drug test: hard-drug flags among detected drugs ----
    any_hard_narrow = str_detect(DRUGRESNAME_ALL, hard_narrow_rx),
    any_hard_broad  = any_hard_narrow | str_detect(DRUGRESNAME_ALL, hard_broad_extra_rx),
    has_unknown_pos = str_detect(DRUGRESNAME_ALL, unknown_pos_rx),

    # ---- why Y is (not) observed; kept separate because the mechanisms differ ----
    r_reason = case_when(
      drug_status == "tested negative"                       ~ "tested: negative",
      drug_status == "rated drug" & any_hard_narrow          ~ "tested: drug identified",
      drug_status == "rated drug" & has_unknown_pos          ~ "tested: positive, type partly unknown",
      drug_status == "rated drug"                            ~ "tested: drug identified",
      drug_status == "positive, drug unrated"                ~ "tested: positive, type unknown",
      drug_status == "not tested"                            ~ "not tested",
      str_detect(DRUGRESNAME_ALL, "Tested for Drugs, Results Unknown") ~ "tested: results unknown",
      str_detect(DRUGRESNAME_ALL, "Reported as Unknown if Tested")     ~ "unknown if tested",
      str_detect(DRUGRESNAME_ALL, "Not Reported")                      ~ "not reported",
      TRUE ~ NA_character_),

    # ---- R and Y ----
    R = as.integer(r_reason %in% c("tested: negative", "tested: drug identified")),
    Y       = if_else(R == 1L, as.integer(any_hard_narrow), NA_integer_),
    Y_broad = case_when(
      R == 1L ~ as.integer(any_hard_broad),
      r_reason == "tested: positive, type partly unknown" & any_hard_broad ~ 1L,
      TRUE ~ NA_integer_),

    # ---- covariates / auxiliaries for V ----
    age  = AGE,
    male = if_else(SEX %in% 1:2, as.integer(SEX == 1), NA_integer_),
    died = case_when(INJ_SEV == 4 ~ 1L,
                     INJ_SEV %in% c(0, 1, 2, 3, 5) ~ 0L,   # 5 = injured, severity unknown
                     TRUE ~ NA_integer_),                   # 6 = died before crash; NA
    alc_tested = case_when(ALC_STATUS == 2 ~ 1L, ALC_STATUS == 0 ~ 0L, TRUE ~ NA_integer_),
    bac = if_else(ALC_RES < 940, ALC_RES / 1000, NA_real_), # 940+ are status codes
    alc_result = factor(case_when(
      ALC_RES == 996              ~ "not tested",
      ALC_RES == 0                ~ "negative",
      ALC_RES < 80                ~ "0.01-0.079",
      ALC_RES < 940 | ALC_RES == 998 ~ "0.08+ or positive",  # 998 = positive, no value
      TRUE ~ NA_character_),      # 995 not reported, 997 results unknown, 999 unknown
      levels = c("not tested", "negative", "0.01-0.079", "0.08+ or positive")),
    drinking_pr = if_else(DRINKING %in% 0:1, as.integer(DRINKING), NA_integer_), # police-reported alcohol
    drugs_pr    = if_else(DRUGS %in% 0:1,    as.integer(DRUGS),    NA_integer_), # police-reported drugs
    time_of_day = cut(HOUR, c(-1, 5, 11, 17, 23),
                      labels = c("night 0-5", "morning 6-11", "afternoon 12-17", "evening 18-23")),
    weekend = as.integer(DAY_WEEK %in% c(1, 7)),            # Sun = 1, Sat = 7
    urban   = case_when(RUR_URB == 2 ~ 1L, RUR_URB == 1 ~ 0L, TRUE ~ NA_integer_),
    route   = factor(ROUTE),
    weather = factor(WEATHER),
    n_veh   = VE_FORMS,
    single_veh = as.integer(VE_FORMS == 1),                 # crash-type proxy
    year = YEAR, month = MONTH, state = STATE,
    case_id = paste(YEAR, ST_CASE, VEH_NO, PER_NO, sep = "-")
  ) %>%
  mutate(r_reason = factor(r_reason)) %>%
  select(case_id, state, year, month, crash_date,
         Y, Y_broad, L, R, r_reason,
         age, male, died, alc_tested, bac, alc_result, drinking_pr, drugs_pr,
         time_of_day, weekend, urban, route, weather, n_veh, single_veh)

# Variables deliberately dropped:
#  - RACE_* / HISPANIC: recorded only for fatalities, so missing by design for
#    surviving drivers. Not usable as a predictor of R.
#  - max_tox_*: team toxicity rating mixes hard drugs with e.g. CO, lidocaine;
#    max_tox_gt1 codes UNTESTED drivers as 0, so never use it as an outcome.
#  - ATST_TYP, DRUGSPEC/METHOD: redundant with alc_tested / defined only if tested.

stopifnot(!anyDuplicated(drivers$case_id), !anyNA(drivers$r_reason), !anyNA(drivers$L))
saveRDS(drivers, "fars_drivers_clean.rds")

# =============================================================================
# 4. Missingness summary
# =============================================================================
pct <- function(x) sprintf("%.1f%%", 100 * x)
cat("\nDrivers:", nrow(drivers), " | legal-state drivers (L = 1):", sum(drivers$L),
    sprintf("(%.1f%%)\n", 100 * mean(drivers$L)))

# 4a. Per-variable missingness
analysis_vars <- c("Y", "L", "age", "male", "died", "alc_result", "drinking_pr",
                   "drugs_pr", "time_of_day", "weekend", "urban", "route",
                   "weather", "n_veh")
miss_tab <- drivers %>%
  summarise(across(all_of(analysis_vars), ~ sum(is.na(.x)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "n_missing") %>%
  mutate(pct_missing = pct(n_missing / nrow(drivers))) %>%
  arrange(desc(n_missing))
cat("\n--- 4a. Missingness by variable ---\n"); print(miss_tab, n = Inf)

# 4b. Why Y is missing, overall and by L
cat("\n--- 4b. Drug-test status (reason Y is or isn't observed), by L ---\n")
drivers %>%
  count(R, r_reason, L) %>%
  pivot_wider(names_from = L, values_from = n, names_prefix = "L=", values_fill = 0) %>%
  mutate(total = `L=0` + `L=1`,
         pct_total = pct(total / nrow(drivers)),
         pct_within_L0 = pct(`L=0` / sum(`L=0`)),
         pct_within_L1 = pct(`L=1` / sum(`L=1`))) %>%
  arrange(desc(R), desc(total)) %>%
  print(n = Inf, width = Inf)

# 4c. Who gets tested? P(R = 1) by candidate predictors (pattern differences)
cat("\n--- 4c. Observed-result rate P(R = 1) by covariate ---\n")
for (v in c("L", "died", "alc_result", "drugs_pr", "drinking_pr", "urban",
            "single_veh", "time_of_day", "year")) {
  cat("\n", v, "\n", sep = "")
  drivers %>% group_by(level = .data[[v]]) %>%
    summarise(n = n(), p_R1 = round(mean(R), 3), .groups = "drop") %>%
    print()
}

# 4d. Complete cases and the most common missingness patterns
cc <- complete.cases(drivers[analysis_vars])
cat(sprintf("\n--- 4d. Complete cases on all analysis variables: %d of %d (%s) ---\n",
            sum(cc), nrow(drivers), pct(mean(cc))))
cat("Complete cases on covariates only (Y aside):",
    sum(complete.cases(drivers[setdiff(analysis_vars, "Y")])), "\n")
cat("\nTop missingness patterns (1 = missing):\n")
drivers %>%
  transmute(across(all_of(analysis_vars), ~ as.integer(is.na(.x)))) %>%
  count(across(everything()), sort = TRUE, name = "n_drivers") %>%
  mutate(n_vars_missing = rowSums(across(all_of(analysis_vars)))) %>%
  select(n_drivers, n_vars_missing, everything()) %>%
  head(10) %>%
  print(width = Inf)

# 4e. Crude complete-case psi-hat, for orientation only (biased if not MCAR)
cat("\n--- 4e. Complete-case P(Y = 1) by L (NOT the final estimate) ---\n")
drivers %>% filter(R == 1) %>% group_by(L) %>%
  summarise(n_tested = n(), p_hard = mean(Y), p_hard_broad = mean(Y_broad)) %>%
  print()
