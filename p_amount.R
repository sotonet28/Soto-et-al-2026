setwd("C:/Users/נטע סוטו/OneDrive - post.bgu.ac.il/files_for_r/paper_1")

library(readxl)
library(dplyr)
library(tidyr)
library(car)
library(emmeans)
library(DHARMa)

amount_file <- list.files()[grepl("p_amount.xlsx", list.files(), fixed = TRUE)]

analyze_amount <- function(sheet_name, organ_label) {
  raw_dat <- read_excel(amount_file, sheet = sheet_name)
  
  long_dat <- raw_dat |>
    pivot_longer(
      cols = everything(),
      names_to = "SamplingDate",
      values_to = "P_amount"
    ) |>
    filter(!is.na(P_amount)) |>
    mutate(
      SamplingDate = factor(
        SamplingDate,
        levels = c("July_2024", "October_2024", "January_2025",
                   "March_2025", "June_2025", "July_2025",
                   "August_2025", "September_2025")
      ),
      Organ = organ_label
    )
  
  mod_gam <- glm(
    P_amount ~ SamplingDate,
    data = long_dat,
    family = Gamma(link = "log")
  )
  
  anova_tab <- car::Anova(mod_gam, type = 2, test.statistic = "LR")
  sim_res <- simulateResiduals(mod_gam, n = 1000)
  emm_obj <- emmeans(mod_gam, ~ SamplingDate, type = "response")
  emm_tab <- summary(emm_obj, type = "response")
  pairs_tab <- pairs(emm_obj, adjust = "tukey")
  
  list(
    organ = organ_label,
    data_long = long_dat,
    model = mod_gam,
    anova = anova_tab,
    dharma = sim_res,
    emm = emm_tab,
    pairs = pairs_tab
  )
}

res_leaves_amt  <- analyze_amount("leaves_p_amount", "Leaves")
res_rhizome_amt <- analyze_amount("rhizome_p_amount", "Rhizomes")
res_roots_amt   <- analyze_amount("roots_p_amount", "Roots")