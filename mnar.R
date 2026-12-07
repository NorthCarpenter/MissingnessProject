library(tidyverse)
library(mice)

crashes <- read.csv("531 Project Data/crashes2023to2024.csv", row.names = NULL)
colnames(crashes) <- tolower(colnames(crashes))

imp_df <- crashes %>%
  # remove the following variables from imputation df
  select(-c(x, st_case, veh_no, per_no, ve_forms, race_all, multrace_all, rec_mj_access, rec_mj_status, day, hour, minute, danger_max_drug, recreational_max, alc_status))

imp_df <- imp_df %>%
  mutate(
    across(
      c(sex, per_typ, drugs, drinking, atst_typ, hispanic, state,
        month, year, day_week, route, rur_urb, weather, lgt_cond,
        racename_all, six_hour_bin, danger_majority_max, rec_mj_legal),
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
  parallelseed = 531,
  printFlag = FALSE,
  nnet.MaxNWts = 5000
)

plot(imp_mar)

fit_mar <- with(imp_mar, glm(danger_majority_max ~ rec_mj_legal + rur_urb + sex + age, family = binomial))
summary(pool(fit_mar), conf.int = TRUE)

mice.impute.logreg_mnar <- function(y, ry, x, wy = NULL, delta = 0, ...) {
  if (is.null(wy)) wy <- !ry
  x <- cbind(1, as.matrix(x))
  
  # Fit logistic regression on observed cases
  fit <- suppressWarnings(glm.fit(x[ry, , drop = FALSE], y[ry], family = binomial()))
  beta <- coef(fit)
  beta[is.na(beta)] <- 0
  
  # Draw beta* from approximate posterior
  cov_mat <- tryCatch(chol2inv(fit$qr$qr[1:fit$rank, 1:fit$rank, drop = FALSE]),
                      error = function(e) diag(0, length(beta)))
  beta_star <- beta
  idx_ok <- !is.na(coef(fit))
  if (sum(idx_ok) > 0 && nrow(cov_mat) == sum(idx_ok)) {
    beta_star[idx_ok] <- beta[idx_ok] + as.numeric(t(chol(cov_mat)) %*% rnorm(sum(idx_ok)))
  }
  
  # Apply MNAR log-odds shift (delta) to missing cases
  eta <- as.numeric(x[wy,,drop = FALSE] %*% beta_star) + delta
  p <- plogis(eta)
  
  # Draw binary outcome matching original factor levels
  lev <- levels(y)
  factor(ifelse(runif(sum(wy)) < p, lev[2], lev[1]), levels = lev)
}

deltas <- c(-1, -0.5, 0, 0.5, 1)  # Log-odds shifts (not multiplied by sd)
meth["danger_majority_max"] <- "logreg_mnar"

mnar_results <- map(seq_along(deltas), function(idx) {
  d <- deltas[idx]
  
  imp_d <- futuremice(
    imp_df,
    m = 5,
    maxit = 10,
    method = meth,
    predictorMatrix = pred,
    n.core = 5,
    delta = d,
    parallelseed = 100 + idx,
    printFlag = FALSE,
    nnet.MaxNWts = 5000
  )
  
  # fit glm on each of the m completed datasets
  fits <- complete(imp_d, action = "all") %>%
    map(\(dat) {
      with(dat, glm(danger_majority_max ~ rec_mj_legal + rur_urb + sex + age, family = binomial))
      })
  
  # pool estimates!
  summary(pool(fits), conf.int = TRUE) %>%
    mutate(delta = d) %>%
    select(delta, term, estimate, std.error, conf.low, conf.high, p.value)
}) %>%
  list_rbind()

mnar_results %>% filter(str_detect(term, "^rec_mj_legal"))

mnar_results %>%
  filter(str_detect(term, "^rec_mj_legal")) %>%
  ggplot(aes(x = delta, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  labs(
    title = "Sensitivity of Weed Legalisation Effect to Drug test missingness",
    x = expression(delta ~ "(log odds shift for missing drug tests)"),
    y = "Estimated Legal Weed Coefficient (95% CI)"
  ) +
  theme_minimal()



