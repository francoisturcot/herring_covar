library(wham); library(tidyverse); library(patchwork)

source("R/functions.R")
#mods <- readRDS("R/mods_naa_civ.hyp.early_summer_largecal.early_summer_warm.annual.RDS")
#names(mods)
#list2env(mods, envir = .GlobalEnv)

for (i in 1:length(mods)){
  mods[[i]] = make_osa_residuals(mods[[i]])
}


converge = NULL
converge  = lapply(names(mods), function(n){
  
  mod = mods[[n]]
  c = mod$opt$convergence
  g = max(abs(mod$gr()))
  rep = mod$sdrep
  out <- check_hessian(mod, ret = TRUE)
  h = out$hessian_ok
  
  
  data.frame(
    model = n,
    convergence = c,
    gradient = g,
    hessian = h
  )
  
}) %>%
  bind_rows()


converge <- converge[order(converge$gradient), ]
converge

write.csv(converge, "figures/convergence.csv")
names(mods)
mods1 <- mods[!grepl("_ev$|ev$", names(mods))]
mods2 <- mods[grepl("_ev$|ev$", names(mods))]

c1 <- compare_wham_models(mods1, do.plot = FALSE)
c2 <- compare_wham_models(mods2, do.plot = FALSE)

tab = rbind(c1$tab, c2$tab)
aic = data.frame(model =rownames(tab), aic =  tab[,2])
aic <- aic[order(aic$aic), ]
aic
write.csv(aic, "figures/aic.csv")

dat = merge(converge, aic)
head(dat)
dat <- dat %>%
  arrange(aic) %>%
  mutate(delta_aic = aic - min(aic))

cat(paste(names(dat), collapse = "\t"), "\n")
cat(apply(dat, 1, paste, collapse = "\t"), sep = "\n")




# ---------- OSA summaries: mean and sd, both data types ----------
osa_summary <- function(mods_list, age_specific){
  lapply(names(mods_list), function(mod_name){
    mods_list[[mod_name]]$osa %>%
      filter(if(age_specific) !is.na(age) else is.na(age), !is.na(residual)) %>%
      group_by(fleet) %>%
      summarise(n = n(),
                mean    = mean(residual, na.rm = TRUE),
                mean_lo = mean - 1.96 * sd(residual, na.rm = TRUE) / sqrt(n()),
                mean_hi = mean + 1.96 * sd(residual, na.rm = TRUE) / sqrt(n()),
                sd      = sd(residual, na.rm = TRUE),
                sd_lo   = sqrt(qchisq(0.025, n() - 1) / (n() - 1)),
                sd_hi   = sqrt(qchisq(0.975, n() - 1) / (n() - 1)),
                .groups = "drop") %>%
      mutate(model = mod_name, type = if(age_specific) "age comp" else "aggregate")
  }) %>% bind_rows()
}

dat
dat <- dat %>%
  mutate(
    converged = convergence == 0 &
      hessian == TRUE &
      gradient < 0.1
  )





osa_all <- bind_rows(osa_summary(converged_mods, TRUE),
                     osa_summary(converged_mods, FALSE)) %>%
  filter(!fleet %in% c("Ecov_1","Ecov_2","Ecov_3")) %>%
  mutate(fleet = recode(fleet,
                        fleet_1 = "Fixed gear", fleet_2 = "Mobile gear",
                        index_1 = "BDCM survey", index_2 = "RV survey", index_3 = "CPUE"),
         mean_ok = mean_lo <= 0 & mean_hi >= 0,
         sd_ok   = sd >= sd_lo & sd <= sd_hi)

stopifnot(is.character(osa_all$model))

model_order <- dat %>% arrange(delta_aic) %>% pull(model)

make_osa_plot <- function(osa_data, title_text) {
  
  osa_long <- osa_data %>%
    pivot_longer(cols = c(mean, sd),
                 names_to = "metric",
                 values_to = "value") %>%
    mutate(
      lo = ifelse(metric == "mean", mean_lo, sd_lo),
      hi = ifelse(metric == "mean", mean_hi, sd_hi),
      ok = ifelse(metric == "mean", mean_ok, sd_ok),
      metric = factor(metric,
                      levels = c("mean", "sd"),
                      labels = c("OSA mean", "OSA sd")),
      model = factor(model, levels = model_order)
    )
  
  hlines <- data.frame(
    metric = factor(c("OSA mean", "OSA sd"),
                    levels = c("OSA mean", "OSA sd")),
    y = c(0, 1)
  )
  
  ggplot(osa_long, aes(model, value, colour = ok)) +
    geom_hline(data = hlines,
               aes(yintercept = y),
               linetype = "dashed",
               colour = "grey55") +
    geom_errorbar(aes(ymin = lo, ymax = hi),
                  width = 0.25,
                  na.rm = TRUE) +
    geom_point(size = 2.2) +
    facet_grid(metric ~ fleet,
               scales = "free_y",
               switch = "y") +
    scale_x_discrete(drop = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "black",
                                   `FALSE` = "firebrick"),
                        guide = "none") +
    labs(x = NULL,
         y = NULL)+
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.placement = "outside",
      strip.background = element_blank(),
      strip.text.y.left = element_text(angle = 90, size = 9),
      panel.grid.minor = element_blank()
    )
}

p_osa_age <- make_osa_plot(
  osa_all %>% filter(type == "age comp"),
  "OSA diagnostics: age composition data"
)

p_osa_agg <- make_osa_plot(
  osa_all %>% filter(type == "aggregate"),
  "OSA diagnostics: aggregate data"
)

p_osa_age
ggsave("figures/residuals - agecomp.png", p_osa_age, width = 7, height = 4)
p_osa_agg
ggsave("figures/residuals - agg.png", p_osa_agg, width = 7, height = 4)

# ---------- Normality tests of OSA residuals by type and fleet ----------
osa_normality <- lapply(names(mods), function(mod_name) {
  
  mods[[mod_name]]$osa %>%
    filter(!is.na(residual)) %>%
    mutate(
      type = ifelse(is.na(age), "aggregate", "age comp"),
      model = mod_name
    ) %>%
    group_by(model, type, fleet) %>%
    summarise(
      n = n(),
      shapiro_W = if(n >= 3 & n <= 5000) shapiro.test(residual)$statistic else NA,
      p_value = if(n >= 3 & n <= 5000) shapiro.test(residual)$p.value else NA,
      .groups = "drop"
    )
}) %>%
  bind_rows()

osa_normality

osa_normality <- osa_normality  %>% filter(!fleet %in% c("Ecov_1", "Ecov_2", "Ecov_3")) %>% 
  mutate(
    fleet = recode(fleet,
                   fleet_1 = "Fixed gear",
                   fleet_2 = "Mobile gear",
                   index_1 = "BDCM survey",
                   index_2 = "RV survey",
                   index_3 = "CPUE"),
    normal = p_value > 0.05
  )

osa_normality

p_normality <- ggplot(osa_normality,
                      aes(model, p_value)) +
  geom_hline(yintercept = 0.05,
             linetype = "dashed",
             colour = "grey55") +
  geom_point(aes(colour = normal),
             size = 2.2) +
  facet_grid(type ~ fleet,
             scales = "free_x",
             switch = "y") +
  scale_y_log10() +
  scale_colour_manual(values = c(`TRUE` = "black",
                                 `FALSE` = "firebrick"),
                      guide = "none") +
  labs(
    x = NULL,
    y = "Shapiro-Wilk p-value"
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 90, size = 9),
    panel.grid.minor = element_blank()
  )

p_normality
