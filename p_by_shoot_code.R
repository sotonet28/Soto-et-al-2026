setwd("C:/Users/נטע סוטו/OneDrive - post.bgu.ac.il/files_for_r/paper_1")

library(readxl)
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)

dat <- read_excel("P_by_shoot_tidy.xlsx") %>%
  rename(
    shoot_number = `shoot number`
  ) %>%
  mutate(
    Month = as.integer(Month),
    Year  = as.integer(Year),
    Plant = factor(Plant)
  ) %>%
  filter(!is.na(P_conc)) %>%
  mutate(
    sampling_date = factor(
      paste0(sprintf("%02d", Month), "-", Year),
      levels = c("07-2024", "10-2024", "01-2025", "03-2025",
                 "06-2025", "07-2025", "08-2025", "09-2025")
    )
  )

m1 <- lmer(P_conc ~ sampling_date + shoot_number + (1 | Plant), data = dat)

summary(m1)
anova(m1)
emmeans(m1, pairwise ~ sampling_date, adjust = "tukey")   


#---------
## Decay 

dat <- read_excel("P_by_shoot_tidy.xlsx") %>%
  rename(shoot_number = `shoot number`) %>%
  filter(!is.na(P_conc)) %>%
  mutate(
    Month = as.integer(Month),
    Year  = as.integer(Year),
    Plant = factor(Plant),
    sampling_date = factor(
      paste0(sprintf("%02d", Month), "-", Year),
      levels = c("07-2024", "10-2024", "01-2025", "03-2025",
                 "06-2025", "07-2025", "08-2025", "09-2025")
    ),
    logP = log(P_conc)
  )

m_decay <- lmer(logP ~ sampling_date + shoot_number + (1 | Plant),
                data = dat)

summary(m_decay)
anova(m_decay)

beta_shoot <- fixef(m_decay)["shoot_number"]
k <- -beta_shoot
k

decay_ratio <- exp(beta_shoot) 
decay_ratio

m_decay_int <- lmer(logP ~ sampling_date * shoot_number + (1 | Plant),
                    data = dat)

anova(m_decay, m_decay_int)  

em_tr <- emtrends(m_decay_int, ~ sampling_date, var = "shoot_number")
em_tr           
summary(em_tr)

em_tr_df <- as.data.frame(em_tr) %>%
  mutate(
    k = -shoot_number.trend,
    decay_ratio = exp(shoot_number.trend)
  )
em_tr_df