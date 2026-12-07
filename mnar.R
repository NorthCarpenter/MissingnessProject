library(tidyverse)
library(mice)

crashes <- read.csv("531 Project Data/crashes2023to2024.csv", row.names = NULL)
colnames(crashes) <- tolower(colnames(crashes))

imp_df <- crashes %>%
  select(-c(x, st_case, veh_no, per_no, ve_forms, race_all, multrace_all, rec_mj_legal, rec_mj_status, day, hour, minute, danger_max_drug, recreational_max, alc_status))

imp_df <- imp_df %>%
  mutate(
    across(
      c(sex, per_typ, drugs, drinking, atst_typ, hispanic, state,
        month, year, day_week, route, rur_urb, weather, lgt_cond,
        racename_all, six_hour_bin, danger_majority_max, rec_mj_access),
      as.factor
    ),
    inj_sev = ordered(inj_sev)
  )

ini  <- mice(imp_df, maxit = 0, printFlag = FALSE)
meth <- ini$method
pred <- ini$predictorMatrix

meth[c("age", "alc_res")] <- "pmm"
# binary variables
meth[c("drugs", "drinking", "sex", "danger_majority_max")] <- "logreg"
# nominal variables
meth[c("hispanic", "atst_typ", "route", "weather", "racename_all", "six_hour_bin", "day_week", "lgt_cond", "rur_urb")] <- "polyreg"
# ordinal variables
meth[c("inj_sev")] <- "polr"

imp_mar <- futuremice(
  imp_df,
  m = 5,
  maxit = 5,
  method = meth,
  n.core = 5,
  predictorMatrix = pred,
  parallelseed = 3,
  seed = 531,
  printFlag = FALSE
)

plot(imp_mar)

fit_mar <- with(imp_mar, glm(danger_majority_max ~ rec_mj_access + rur_urb + sex + age + day_week, family = binomial))
summary(pool(fit_mar), conf.int = TRUE)




