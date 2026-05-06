setwd("C:/Users/נטע סוטו/OneDrive - post.bgu.ac.il/files_for_r/paper_1")

library(readxl)
library(dplyr)
library(tidyr)
library(car)

# Read data
ag_bg      <- read_excel("morph.xlsx", sheet = "ag_bg")
leaves_num <- read_excel("morph.xlsx", sheet = "leaves_number")
shoot_num  <- read_excel("morph.xlsx", sheet = "shoot_number")
rhiz_len   <- read_excel("morph.xlsx", sheet = "rhizomes_length")
intern_len <- read_excel("morph.xlsx", sheet = "internodes_length")

# data preparation for log
ag_bg_long <- ag_bg |>
  mutate(plant_id = row_number()) |>
  pivot_longer(
    cols      = -plant_id,
    names_to  = "time",
    values_to = "ag_bg"
  ) |>
  mutate(time = factor(time, levels = unique(time))) |>
  filter(!is.na(ag_bg),
         ag_bg > 0) |>
  mutate(log_ag_bg = log(ag_bg))

# Diagnostics on log-transformed ratio
fit_log <- aov(log_ag_bg ~ time, data = ag_bg_long)

par(mfrow = c(1, 2))
hist(residuals(fit_log),
     main = "Residual histogram (log AG:BG)",
     xlab = "Residuals")
qqnorm(residuals(fit_log),
       main = "Normal Q-Q plot (log AG:BG)")
qqline(residuals(fit_log))

leveneTest(log_ag_bg ~ time, data = ag_bg_long)

welch_log <- oneway.test(log_ag_bg ~ time,
                         data      = ag_bg_long,
                         var.equal = FALSE)
welch_log

# install.packages("rstatix") 
library(rstatix)

games_log <- ag_bg_long |>
  games_howell_test(log_ag_bg ~ time)

games_log

games_log_sig <- games_log |>
  filter(p.adj < 0.05)

games_log_sig

ag_desc <- ag_bg_long |>
  group_by(time) |>
  summarise(
    n    = n(),
    mean = mean(ag_bg),
    sd   = sd(ag_bg),
    .groups = "drop"
  )

ag_desc

#----------

##leaf counts per plant

# Data preparation 
leaves_long <- leaves_num |>
  mutate(plant_id = row_number()) |>
  pivot_longer(
    cols      = -plant_id,
    names_to  = "time",
    values_to = "leaves"
  ) |>
  mutate(time = factor(time, levels = unique(time))) |>
  filter(!is.na(leaves))

# Descriptive stats 
leaves_stats <- leaves_long |>
  group_by(time) |>
  summarise(
    n    = n(),
    mean = mean(leaves),
    var  = var(leaves),
    .groups = "drop"
  )

## Poisson GLM
pois_leaf <- glm(leaves ~ time,
                 family = poisson(link = "log"),
                 data   = leaves_long)

# Overdispersion check
dispersion_ratio <- pois_leaf$deviance / pois_leaf$df.residual
dispersion_ratio


library(emmeans)

# Data preparation
leaves_long <- leaves_num |>
  mutate(plant_id = row_number()) |>
  pivot_longer(
    cols      = -plant_id,
    names_to  = "time",
    values_to = "leaves"
  ) |>
  mutate(time = factor(time, levels = unique(time))) |>
  filter(!is.na(leaves))

# Descriptive stats
leaves_stats <- leaves_long |>
  group_by(time) |>
  summarise(
    n    = n(),
    mean = mean(leaves),
    var  = var(leaves),
    .groups = "drop"
  )

# Poisson GLM (final model)
pois_leaf <- glm(leaves ~ time,
                 family = poisson(link = "log"),
                 data   = leaves_long)

summary(pois_leaf)

# Overdispersion check
dispersion_ratio <- pois_leaf$deviance / pois_leaf$df.residual
dispersion_ratio   # ~1.31

# Omnibus test for time effect
anova(pois_leaf, test = "Chisq")

# Estimated marginal means (response scale and log scale)
emm_leaf_resp <- summary(emmeans(pois_leaf, ~ time, type = "response"))
emm_leaf_resp

emm_leaf <- emmeans(pois_leaf, ~ time)  # on log scale

# Pairwise comparisons with Tukey adjustment
pairs_leaf <- contrast(emm_leaf, method = "pairwise", adjust = "tukey")
pairs_leaf

emm_leaf_resp <- summary(emmeans(pois_leaf, ~ time, type = "response"))
emm_leaf_resp



#----------

##shoots per plant

morph <- read_excel("morph.xlsx", sheet = "shoot_number")

shoot_long <- morph |>
  pivot_longer(
    cols = everything(),
    names_to = "time",
    values_to = "shoots"
  ) |>
  filter(!is.na(shoots)) |>
  mutate(
    time = factor(time,
                  levels = c("July_2024","October_2024","January_2025",
                             "March_2025","May_2025","June_2025",
                             "July_2025","August_2025","September_2025"))
  )

pois_shoot <- glm(shoots ~ time,
                  family = poisson(link = "log"),
                  data   = shoot_long)

disp_shoot <- pois_shoot$deviance / pois_shoot$df.residual
disp_shoot

anova_shoot <- anova(pois_shoot, test = "Chisq")
anova_shoot

emm_shoot <- emmeans(pois_shoot, ~ time, type = "response")
emm_shoot

#----------

##rhizome length

morph_rhiz <- read_excel("morph.xlsx", sheet = "rhizomes_length")

rhiz_long <- morph_rhiz |>
  pivot_longer(
    cols = everything(),
    names_to = "time",
    values_to = "rhiz_len"
  ) |>
  filter(!is.na(rhiz_len)) |>
  mutate(
    time = factor(time,
                  levels = c("July_2024","October_2024","January_2025",
                             "March_2025","May_2025","June_2025",
                             "July_2025","August_2025","September_2025"))
  )

lm_rhiz_log <- lm(log(rhiz_len) ~ time, data = rhiz_long)

summary(lm_rhiz_log)

anova_rhiz_log <- anova(lm_rhiz_log)
anova_rhiz_log

par(mfrow = c(2, 2))
plot(lm_rhiz_log)
par(mfrow = c(1, 1))

shapiro.test(residuals(lm_rhiz_log))

library(car)
leveneTest(log(rhiz_len) ~ time, data = rhiz_long)


emm_rhiz_log <- emmeans(lm_rhiz_log, ~ time, type = "response")
emm_rhiz_log

pairs_rhiz_log <- contrast(emm_rhiz_log, method = "pairwise", adjust = "tukey")
pairs_rhiz_log


#----------

##internode length

morph_int <- read_excel("morph.xlsx", sheet = "internodes_length")

intern_long <- morph_int |>
  pivot_longer(
    cols = everything(),
    names_to = "time",
    values_to = "intern_len"
  ) |>
  filter(!is.na(intern_len)) |>
  mutate(
    time = factor(time,
                  levels = c("July_2024","October_2024","January_2025",
                             "March_2025","May_2025","June_2025",
                             "July_2025","August_2025","September_2025"))
  )

lm_int <- lm(intern_len ~ time, data = intern_long)

summary(lm_int)

# ANOVA
anova_int <- anova(lm_int)
anova_int

par(mfrow = c(2, 2))
plot(lm_int)
par(mfrow = c(1, 1))

shapiro.test(residuals(lm_int))

leveneTest(intern_len ~ time, data = intern_long)

# log(internode length)
lm_int_log <- lm(log(intern_len) ~ time, data = intern_long)

summary(lm_int_log)

anova_int_log <- anova(lm_int_log)
anova_int_log

par(mfrow = c(2, 2))
plot(lm_int_log)
par(mfrow = c(1, 1))

shapiro.test(residuals(lm_int_log))

library(car)
leveneTest(log(intern_len) ~ time, data = intern_long)


emm_int_log <- emmeans(lm_int_log, ~ time, type = "response")
emm_int_log

pairs_int_log <- contrast(emm_int_log, method = "pairwise", adjust = "tukey")
pairs_int_log

# lm_int_log <- lm(log(intern_len) ~ time, data = intern_long)

anova_int_log <- anova(lm_int_log)
anova_int_log
