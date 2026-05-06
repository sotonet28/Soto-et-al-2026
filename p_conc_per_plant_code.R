setwd("C:/Users/נטע סוטו/OneDrive - post.bgu.ac.il/files_for_r/paper_1")

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(car)
library(emmeans)
library(DHARMa)

analyze_organ <- function(sheet_name, organ_label) {
  raw_dat <- read_excel("p_conc_per_plant.xlsx", sheet = sheet_name)
  
  long_dat <- raw_dat |>
    pivot_longer(
      cols = everything(),
      names_to = "SamplingDate",
      values_to = "P_conc"
    ) |>
    filter(!is.na(P_conc)) |>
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
    P_conc ~ SamplingDate,
    data = long_dat,
    family = Gamma(link = "log")
  )
  
  anova_tab <- car::Anova(mod_gam, type = 2, test.statistic = "LR")
  
  sim_res <- simulateResiduals(mod_gam, n = 1000)
  
  emm_obj <- emmeans(mod_gam, ~ SamplingDate, type = "response")
  emm_tab <- summary(emm_obj, type = "response")
  pairs_tab <- pairs(emm_obj, adjust = "tukey")
  
  list(
    organ      = organ_label,
    data_long  = long_dat,
    model      = mod_gam,
    anova      = anova_tab,
    dharma     = sim_res,
    emm        = emm_tab,
    pairs      = pairs_tab
  )
}

res_leaves  <- analyze_organ("leaves",  "Leaves")
res_rhizome <- analyze_organ("rhizomes", "Rhizomes")
res_roots   <- analyze_organ("roots",   "Roots")
res_leaves$anova
res_rhizome$anova
res_roots$anova

par(mfrow = c(2, 2))
plot(res_leaves$dharma)
plot(res_rhizome$dharma)
plot(res_roots$dharma)
par(mfrow = c(1, 1))

emm_all <- bind_rows(
  res_leaves$emm  |> as.data.frame() |> mutate(Organ = res_leaves$organ),
  res_rhizome$emm |> as.data.frame() |> mutate(Organ = res_rhizome$organ),
  res_roots$emm   |> as.data.frame() |> mutate(Organ = res_roots$organ)
) |>
  select(Organ, SamplingDate, response, SE, df, lower.CL, upper.CL)

pairs_all <- bind_rows(
  res_leaves$pairs  |> as.data.frame() |> mutate(Organ = res_leaves$organ),
  res_rhizome$pairs |> as.data.frame() |> mutate(Organ = res_rhizome$organ),
  res_roots$pairs   |> as.data.frame() |> mutate(Organ = res_roots$organ)
) |>
  select(Organ, contrast, ratio, SE, df, t.ratio, p.value)

anova_all <- bind_rows(
  res_leaves$anova  |> as.data.frame() |> mutate(Organ = res_leaves$organ,
                                                 Effect = rownames(res_leaves$anova)),
  res_rhizome$anova |> as.data.frame() |> mutate(Organ = res_rhizome$organ,
                                                 Effect = rownames(res_rhizome$anova)),
  res_roots$anova   |> as.data.frame() |> mutate(Organ = res_roots$organ,
                                                 Effect = rownames(res_roots$anova))
)

rownames(anova_all) <- NULL
anova_all <- anova_all |>
  select(Organ, Effect, `LR Chisq`, Df, `Pr(>Chisq)`)

res_leaves$emm
res_leaves$pairs

res_rhizome$emm
res_rhizome$pairs

res_roots$emm
res_roots$pairs