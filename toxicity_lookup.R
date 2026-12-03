library(tidyverse)

crashes <- read_csv("531\ Project\ Data/crashes2023to2024.csv")

tox_lookup <- read_csv("531\ Project\ Data/gemini_drug_toxicity_score.csv") %>%
  select(drug_name, acute_toxicity_score) %>%
  deframe()

crashes <- crashes %>%
  mutate(
    max_toxicity_score = do.call(
      pmax,
      c(
        across(starts_with("DRUGRESNAME_"), ~ unname(tox_lookup[as.character(.x)])),
        list(na.rm = TRUE)
      )
    ),
    max_toxicity_tier = factor(
      max_toxicity_score,
      levels = 1:4,
      labels = c("Low", "Moderate", "High", "Very High"),
      ordered = TRUE
    )
  )

write.csv(crashes, paste0("531 Project Data/crashes_tox", start_year, "to", end_year,".csv"))

