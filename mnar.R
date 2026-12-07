library(tidyverse)
library(mice)
set.seed(531)

# set-up
#####################################

crashes <- read.csv("531 Project Data/crashes2023to2024.csv", row.names = NULL)
colnames(crashes) <- tolower(colnames(crashes)) # i don't like upper-case colnames...

imp_df <- crashes %>%
  # remove the following variables from imputation df
  select(-c(x, sex))

imp_df <- imp_df %>%
  mutate(
    across(
      c(male, per_typ, drugs, drinking, atst_typ, state,
        month, year, day_week, route, rur_urb, weather, lgt_cond,
        race_census, six_hour_bin, danger_majority_max, rec_mj_legal),
      as.factor
    ),
    inj_sev = ordered(inj_sev)
  )

ini  <- mice(imp_df, maxit = 0, printFlag = FALSE)
meth <- ini$method
pred <- quickpred(
  imp_df,
  mincor = 0.1,
  include = c("danger_majority_max", "rec_mj_legal", "rur_urb", "male", "age")
)

meth[c("age", "alc_res")] <- "pmm"
# binary variables
meth[c("drugs", "drinking", "male", "danger_majority_max", "rur_urb")] <- "logreg"
# nominal variables
meth[c("atst_typ", "route", "weather", "race_census", "six_hour_bin", "lgt_cond")] <- "polyreg"
# ordinal variables
meth[c("inj_sev")] <- "polr"
# small amount of missingness
meth[c("per_typ", "inj_sev", "route", "weather", "lgt_cond", "six_hour_bin")] <- "cart"
# switch all polyreg & polr to cart
meth[meth %in% c("polyreg", "polr")] <- "cart"

# MAR imputation
#####################################

imp_mar <- futuremice(
  imp_df,
  m = 10,
  maxit = 10,
  method = meth,
  n.core = 5,
  predictorMatrix = pred,
  parallelseed = 531
)

saveRDS(imp_mar, "results/imp_mar.rds")

png("figures/impute-mar-full.png", width = 6, height = 4, units = "in", res = 300)
print(plot(imp_mar))
dev.off()

fit_mar <- with(imp_mar, glm(danger_majority_max ~ rec_mj_legal + rur_urb + male + age, family = binomial))
summary(pool(fit_mar), conf.int = TRUE)

# MNAR Imputation
#####################################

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

deltas <- c(-1, -0.5, 0, 0.5, 1)  # log-odds shifts
ry <- !is.na(imp_df$danger_majority_max)

mnar_results <- map(deltas, function(d) {
  fits <- complete(imp_mar, action = "all") %>%
    map(\(dat) {
      # Use the same predictors mice used for danger_majority_max
      x <- model.matrix(~ rec_mj_legal + rur_urb + male + age + drugs + drinking + inj_sev, data = dat)[, -1]
      
      dat$danger_majority_max[!ry] <- mice.impute.logreg_mnar(
        y = imp_df$danger_majority_max,
        ry = ry,
        x = x,
        delta = d
      )
      
      glm(danger_majority_max ~ rec_mj_legal + rur_urb + male + age, data = dat, family = binomial)
    })
  
  summary(pool(fits), conf.int = TRUE) %>%
    mutate(delta = d) %>%
    select(delta, term, estimate, std.error, conf.low, conf.high, p.value)
}) %>%
  list_rbind()

mnar_results %>%
  filter(str_detect(term, "^rec_mj_legal")) %>%
  saveRDS("results/rec_mj_legal_imp_mnar.rds")

saveRDS(mnar_results, "results/imp_mnar.rds")

mnar_results %>%
  filter(str_detect(term, "^rec_mj_legal")) %>%
  ggplot(aes(x = delta, y = estimate)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  labs(
    title = "Sensitivity of Weed Legalisation Effect to Drug test missingness",
    x = expression(delta ~ "(log odds shift for relative drug toxicity)"),
    y = "Estimated Legal Weed Coefficient (95% CI)"
  ) +
  theme_minimal()

ggsave("figures/mnar-full.png", width = 6, height = 4, units = "in")

