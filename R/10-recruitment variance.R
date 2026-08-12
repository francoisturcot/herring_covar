library(stringr)
library(tidyverse)
library(wham)

#mods <- readRDS("R/mods_naa_civ.hyp.early_summer_largecal.early_summer_warm.annual.RDS")
labels = c("civ.hyp.early_summer","largecal.early_summer","warm.annual")
list2env(mods, envir = .GlobalEnv)

names(mods)

# ---- locate the parameter first: names differ across WHAM versions ----
grep("R|rec|NAA|sig", names(mods[["qm"]]$parList), value = TRUE, ignore.case = TRUE)
mods[["qm"]]$parList$log_NAA_sigma          # log-scale; may be a vector or array

# ---- extract sigma_R for all models ----
get_sigma_R <- function(m){
  s <- exp(as.numeric(m$parList$log_NAA_sigma))   # confirm field name above
  s[1]                                             # age-1 (recruitment) element
}

sigma_tbl <- data.frame(model = names(mods),
                        sigma_R = sapply(mods, get_sigma_R)) %>%
  mutate(process = case_when(model %in% c("qm","qmev") ~ "qm",
                             model %in% c("qm_naa","qm_naa_ev") ~ "qm_naa",
                             model %in% c("q_naa","q_naa_ev") ~ "q_naa",
                             model %in% c("m","mev") ~ "m",
                             model %in% c("stat_naa","stat_naa_ev") ~ "stat_naa",
                             TRUE ~ model),
         ecov = ifelse(grepl("ev$", model), "with_ecov", "no_ecov"))

# ---- paired comparison: proportional reduction in sigma_R ----
library(tidyr)
sigma_tbl %>%
  select(process, ecov, sigma_R) %>%
  pivot_wider(names_from = ecov, values_from = sigma_R) %>%
  mutate(pct_reduction = 100 * (no_ecov - with_ecov) / no_ecov,
         var_explained = 100 * (1 - (with_ecov / no_ecov)^2))

sd_rep <- summary(mods[["qmev"]]$sdrep)
sd_rep[grep("log_NAA_sigma", rownames(sd_rep)), ]   # estimate + SE on log scale

sapply(names(mods)[grepl("ev$", names(mods))], function(nm){
  sd <- summary(mods[[nm]]$sdrep)
  sd[grep("Ecov_beta", rownames(sd)), , drop = FALSE]
})

sapply(names(mods), function(nm){
  sd <- summary(mods[[nm]]$sdrep)
  r  <- sd[grep("log_NAA_sigma", rownames(sd)), , drop = FALSE][1, ]
  c(sigma_R = exp(r[1]), lo = exp(r[1] - 1.96*r[2]), hi = exp(r[1] + 1.96*r[2]))
})

library(ggplot2)
library(dplyr)
library(tidyr)

pal <- c(no_ecov = "grey45", with_ecov = "steelblue")

# ============================================================
# assemble sigma_R with CIs
# ============================================================
sigma_ci <- lapply(names(mods), function(nm){
  sd <- summary(mods[[nm]]$sdrep)
  r  <- sd[grep("log_NAA_sigma", rownames(sd)), , drop = FALSE][1, ]
  data.frame(model   = nm,
             sigma_R = exp(r[1]),
             lo      = exp(r[1] - 1.96 * r[2]),
             hi      = exp(r[1] + 1.96 * r[2]))
}) %>%
  bind_rows() %>%
  mutate(process = case_when(model %in% c("qm","qmev")             ~ "qm",
                             model %in% c("qm_naa","qm_naa_ev")     ~ "qm_naa",
                             model %in% c("q_naa","q_naa_ev")       ~ "q_naa",
                             model %in% c("m","mev")               ~ "m",
                             model %in% c("m_naa","m_naa_ev")       ~ "m_naa",
                             model %in% c("stat","statev")         ~ "stat",
                             model %in% c("stat_naa","stat_naa_ev") ~ "stat_naa"),
         ecov = ifelse(grepl("ev$", model), "with_ecov", "no_ecov"))

paired <- sigma_ci %>% count(process) %>% filter(n == 2) %>% pull(process)
process_order <- c("qm","qm_naa","q_naa","m","stat_naa")

sigma_plot <- sigma_ci %>%
  filter(process %in% paired) %>%
  mutate(process = factor(process, levels = process_order),
         ecov    = factor(ecov, levels = c("no_ecov","with_ecov")))

# ---- 1. sigma_R with 95% CI, paired ----
p_sigma <- ggplot(sigma_plot, aes(x = process, y = sigma_R,
                                  colour = ecov, group = ecov)) +
  geom_errorbar(aes(ymin = lo, ymax = hi),
                position = position_dodge(width = 0.5), width = 0.15) +
  geom_point(position = position_dodge(width = 0.5), size = 2.8) +
  scale_colour_manual(values = pal) +
  labs(x = "Process-error structure", y = "σR", colour = NULL)+
  theme_bw() +
  theme(legend.position = "top")
p_sigma
ggsave("figures/sigma-r.png", p_sigma, width=4, height = 3)

# ============================================================
# covariate coefficients: estimate +/- 95% CI
# NOTE confirm row order of Ecov_beta before trusting the cov labels
# ============================================================
ecov_obs <- mods[["qmev"]]$input$data$Ecov_obs
ecov_sd  <- apply(ecov_obs, 2, sd, na.rm = TRUE)
labs     <- mods[["qmev"]]$input$options$ecov$label

beta_df <- lapply(names(mods)[grepl("ev$", names(mods))], function(nm){
  sd_i <- summary(mods[[nm]]$sdrep)
  b    <- sd_i[grep("Ecov_beta", rownames(sd_i)), , drop = FALSE]
  data.frame(model     = nm,
             covariate = labs,
             est       = b[, 1],
             se        = b[, 2],
             cov_sd    = as.numeric(ecov_sd))
}) %>%
  bind_rows() %>%
  mutate(est_std = est * cov_sd,
         se_std  = se  * cov_sd,
         lo = est_std - 1.96 * se_std,
         hi = est_std + 1.96 * se_std,
         z  = est / se,
         determined = ifelse(lo > 0 | hi < 0, "CI excludes 0", "CI includes 0"),
         process = case_when(model == "qmev"       ~ "qm",
                             model == "qm_naa_ev"   ~ "qm_naa",
                             model == "q_naa_ev"    ~ "q_naa",
                             model == "mev"         ~ "m",
                             model == "stat_naa_ev" ~ "stat_naa",
                             model == "statev"      ~ "stat"))
beta_df <- beta_df %>%
  mutate(process = case_when(model == "qmev"       ~ "qm",
                             model == "qm_naa_ev"   ~ "qm_naa",
                             model == "q_naa_ev"    ~ "q_naa",
                             model == "mev"         ~ "m",
                             model == "stat_naa_ev" ~ "stat_naa",
                             model == "statev"      ~ "stat"))

process_order <- c("qm", "qm_naa", "q_naa", "m", "stat_naa")

p_beta <- beta_df %>%
  filter(process %in% process_order) %>%
  mutate(process = factor(process, levels = process_order)) %>%
  ggplot(aes(x = process, y = est_std, colour = determined)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
  geom_point(size = 2.6) +
  facet_wrap(~covariate) +
  scale_colour_manual(values = c("CI excludes 0" = "steelblue",
                                 "CI includes 0" = "grey60")) +
  labs(x = "Process-error structure",
       y = "Effect on log recruitment per 1 SD of covariate",
       colour = NULL,
       title = "",
       subtitle = "") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "", panel.grid.minor = element_blank())

p_beta

# ============================================================
# 3. the mechanistic link: variance reduction vs coefficient precision
# ============================================================
reduction <- sigma_plot %>%
  select(process, ecov, sigma_R) %>%
  pivot_wider(names_from = ecov, values_from = sigma_R) %>%
  mutate(pct_reduction = 100 * (no_ecov - with_ecov) / no_ecov,
         naa = ifelse(grepl("naa", process), "NAA process error", "no NAA process error"))

p_reduction <- ggplot(reduction, aes(x = reorder(process, -pct_reduction),
                                     y = pct_reduction, fill = naa)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = c("no NAA process error" = "steelblue",
                               "NAA process error"    = "grey60")) +
  labs(x = "Process-error structure", y = expression(paste("Reduction in ", sigma[R], " (%)")),
       fill = NULL,
       title = "Covariate explains less recruitment variance when NAA process error is present",
       subtitle = "Consistent with the covariate and NAA random effects absorbing overlapping variation") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

p_sigma
p_beta
p_reduction
