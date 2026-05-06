setwd("C:/Users/נטע סוטו/OneDrive - post.bgu.ac.il/files_for_r/paper_1")

library(readxl)
library(tidyverse)
library(lme4)
library(lmerTest)
library(emmeans)
library(car)

df_raw <- read_excel("‏‏leaf_surface_area_new.xlsx")

df_long <- df_raw %>%
  pivot_longer(
    cols = -sample_id,
    names_to  = "leaf_index",
    values_to = "leaf_area"
  ) %>%
  filter(!is.na(leaf_area)) %>%
  separate(
    sample_id,
    into   = c("month", "year", "plant_label"),
    sep    = "_",
    remove = FALSE
  ) %>%
  mutate(
    leaf_area     = as.numeric(leaf_area),
    sampling_date = factor(paste(month, year, sep = "_"),
                           levels = c(
                             "July_2024",
                             "October_2024",
                             "January_2025",
                             "March_2025",
                             "May_2025",
                             "June_2025",
                             "July_2025",
                             "August_2025",
                             "September_2025"
                           )),
    plant_unique  = factor(sample_id)
  )

m_log <- lmer(
  log(leaf_area) ~ sampling_date + (1 | plant_unique),
  data = df_long
)

summary(m_log)

# Omnibus test: Type II Wald chi-square
omni <- Anova(m_log, type = 2)
omni

# Residual diagnostics 
res_log <- resid(m_log)
fit_log <- fitted(m_log)

# Residuals vs fitted
plot(
  fit_log, res_log,
  xlab = "Fitted values (log model)",
  ylab = "Residuals",
  main = "Residuals vs fitted - log model"
)
abline(h = 0, col = "red", lwd = 2)

# Q-Q plot
qqnorm(res_log, main = "Normal Q-Q plot - log model")
qqline(res_log, col = "red", lwd = 2)

# Estimated marginal means (back-transformed)
emm_date_log <- emmeans(m_log, ~ sampling_date)

emm_date_log_resp <- summary(emm_date_log, type = "response")

tab_S3 <- emm_date_log_resp %>%
  as.data.frame() %>%
  rename(
    Sampling_date              = sampling_date,
    Geometric_mean_leaf_area   = response,
    SE                         = SE,
    Lower_CL                   = lower.CL,
    Upper_CL                   = upper.CL
  )

tab_S3

# Pairwise Tukey contrasts (log scale) 
pairs_date_log <- pairs(emm_date_log, adjust = "tukey")

# core columns
tab_S4_core <- as.data.frame(pairs_date_log) %>%
  rename(
    Contrast               = contrast,
    Log_difference         = estimate,
    SE                     = SE,
    DF                     = df,
    t_value                = t.ratio,
    Tukey_adjusted_p_value = p.value
  )

tab_S4_ci <- confint(pairs_date_log) %>%
  as.data.frame() %>%
  rename(
    Contrast   = contrast,
    Lower_CL   = lower.CL,
    Upper_CL   = upper.CL
  )

tab_S4 <- left_join(tab_S4_core, tab_S4_ci, by = "Contrast")

tab_S4

tab_S2 <- df_long %>%
  group_by(sampling_date, plant_unique) %>%
  summarise(n_leaves = n(), .groups = "drop") %>%
  group_by(sampling_date) %>%
  summarise(
    n_plants      = n(),
    total_leaves  = sum(n_leaves),
    mean_leaves   = mean(n_leaves),
    median_leaves = median(n_leaves),
    min_leaves    = min(n_leaves),
    max_leaves    = max(n_leaves),
    .groups       = "drop"
  )

tab_S2

# Export  supplement tables
write.csv(tab_S2,
          "Table_S2_sampling_design_leaf_area.csv",
          row.names = FALSE)

write.csv(tab_S3,
          "Table_S3_geometric_mean_leaf_area_by_sampling_date.csv",
          row.names = FALSE)

write.csv(tab_S4,
          "Table_S4_pairwise_Tukey_log_contrasts_sampling_date.csv",
          row.names = FALSE)