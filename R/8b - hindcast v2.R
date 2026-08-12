library(wham)
library(tidyverse)

# ---- settings ----
max.horizon <- 3          # Kell/Li horizon; peels kept at 7 (see note below)
n.peels     <- 7
index.i     <- 1

# ---- base vs. ecov-on-recruitment pairs, from your naming convention ----
pairs <- list(
              m  = c("m","mev")
              
)

# ---- extract forecast vs. observed BDCM for one model, all peels/horizons ----
get_hindcast <- function(mod, model_name, n.peels, index.i){
  ref_df <- data.frame(year = mod$years_full,
                       bdcm_ref = mod$input$data$agg_indices[, index.i])
  
  map_dfr(1:n.peels, function(p){
    peel_rep <- mod$peels[[p]]$report()
    data.frame(
      year          = tail(mod$peels[[p]]$years_full, p),
      bdcm_forecast = tail(as.numeric(peel_rep$pred_indices[, index.i]), p),
      model         = model_name, peel = p, horizon = 1:p
    ) %>% left_join(ref_df, by = "year")
  })
}

names(mods)

hindcast_df <- imap_dfr(mods, ~get_hindcast(.x, .y, n.peels, index.i)) %>%
  mutate(process = case_when(  model %in% c("m","mev")       ~ "m"),
         ecov = ifelse(grepl("ev$", model), "with_ecov", "no_ecov"))

# ============================================================
# 1. Horizon-matched naive benchmark (Kell Eq. 5 / Li Eq. 8)
#    denominator = mean |y_t - y_{t-h}| over t = T-n-h ... T   (n+1+h terms)
# ============================================================
naive_mae_h <- function(obs, n, h){
  T_idx <- length(obs)
  idx   <- (T_idx - n - h):T_idx
  idx   <- idx[idx >= 1 & (idx - h) >= 1]        # guard start of series
  mean(abs(obs[idx] - obs[idx - h]), na.rm = TRUE)
}

obs_index <- mods[[1]]$input$data$agg_indices[, index.i]

naive_tbl <- data.frame(
  horizon   = 1:max.horizon,
  naive_mae = sapply(1:max.horizon, function(h) naive_mae_h(obs_index, n.peels, h))
)
naive_tbl        # inspect: should increase with h

# ---- survey index: performance by horizon ----
perf_by_horizon <- hindcast_df %>%
  filter(horizon <= max.horizon) %>%
  group_by(model, process, ecov, horizon) %>%
  summarise(n_peels = n(),
            RMSE = sqrt(mean((bdcm_ref - bdcm_forecast)^2, na.rm = TRUE)),
            MAE  = mean(abs(bdcm_ref - bdcm_forecast), na.rm = TRUE),
            .groups = "drop") %>%
  left_join(naive_tbl, by = "horizon") %>%
  mutate(MASE = MAE / naive_mae,
         skill = case_when(MASE < 0.5 ~ "optimal",
                           MASE < 1   ~ "skilful",
                           TRUE       ~ "no skill")) %>%
  select(-MAE, -naive_mae)

# ---- survey index: pooled over horizons 1-3 ----
# MASE pooled as the mean of horizon-specific MASE (denominators differ by h,
# so raw errors cannot be pooled before scaling); RMSE pooled from raw errors.
perf <- hindcast_df %>%
  filter(horizon <= max.horizon) %>%
  group_by(model, process, ecov) %>%
  summarise(RMSE = sqrt(mean((bdcm_ref - bdcm_forecast)^2, na.rm = TRUE)),
            .groups = "drop") %>%
  left_join(perf_by_horizon %>%
              group_by(model) %>%
              summarise(MASE = mean(MASE), .groups = "drop"),
            by = "model")

# ============================================================
# 2. Scaled Mohn's rho at horizon h for SSB (Kell Eq. 2)
#    rho = mean over peel windows of (peel estimate - full estimate) / full estimate
#    evaluated h years beyond each peel's terminal year
# ============================================================

# ---- extract SSB forecast vs. full-model SSB "reference", one model, all peels/horizons ----
get_hindcast_ssb <- function(mod, model_name, n.peels){
  ref_df <- data.frame(year = mod$years_full, ssb_ref = mod$rep$SSB)
  
  map_dfr(1:n.peels, function(p){
    peel_rep <- mod$peels[[p]]$report()
    data.frame(
      year         = tail(mod$peels[[p]]$years_full, p),
      ssb_forecast = tail(as.numeric(peel_rep$SSB), p),
      model = model_name, peel = p, horizon = 1:p
    ) %>% left_join(ref_df, by = "year")
  })
}


ssb_hindcast_df <- map_dfr(names(mods), ~get_hindcast_ssb(mods[[.x]], .x, n.peels)) %>%
  mutate(process = case_when(model %in% c("qm","qmev")     ~ "qm",
                             model %in% c("q","qev")       ~ "q",
                             model %in% c("m","mev")       ~ "m",
                             model %in% c("qm_naa","qm_naa_ev")       ~ "qm_naa",
                             model %in% c("q_naa","q_naa_ev")       ~ "q_naa",
                             model %in% c("m_naa","m_naa_ev")       ~ "m_naa",
                             model %in% c("stat","statev") ~ "stat",
                             model %in% c("stat_naa","stat_naa_ev") ~ "stat_naa"),
         ecov = ifelse(grepl("ev$", model), "with_ecov", "no_ecov"))


ssb_hindcast_df <- ssb_hindcast_df %>%
  group_by(process) %>%
  filter(n_distinct(ecov) == 2) %>%
  ungroup()


rho_ssb_by_horizon <- ssb_hindcast_df %>%
  filter(horizon <= max.horizon) %>%
  group_by(model, process, ecov, horizon) %>%
  summarise(n_peels = n(),
            rho = mean((ssb_forecast - ssb_ref) / ssb_ref, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(pass = rho > -0.15 & rho < 0.20)       # Hurtado-Ferro bounds

rho_ssb <- rho_ssb_by_horizon %>%
  group_by(model, process, ecov) %>%
  summarise(rho = mean(rho), .groups = "drop") %>%
  mutate(pass = rho > -0.15 & rho < 0.20)

print(perf_by_horizon, n =60)
perf
print(rho_ssb_by_horizon, n=60)
rho_ssb

################

process_order <- c("qm", "qm_naa", "q_naa", "m", "m_naa", "stat", "stat_naa")

prep <- function(d){
  d %>% mutate(process = factor(process, levels = process_order),
               ecov    = factor(ecov, levels = c("no_ecov","with_ecov")))
}
perf_by_horizon    <- prep(perf_by_horizon)
rho_ssb_by_horizon <- prep(rho_ssb_by_horizon)

# keep only complete base/ecov pairs for the paired panels
paired_processes <- perf_by_horizon %>%
  distinct(process, ecov) %>% count(process) %>% filter(n == 2) %>% pull(process)

pal <- c(no_ecov = "grey45", with_ecov = "steelblue")

# ---- 1. Survey index MASE by horizon (paired processes only) ----
p_mase <- ggplot(filter(perf_by_horizon, process %in% paired_processes),
                 aes(x = horizon, y = MASE, colour = ecov, group = model)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0.5,
           fill = "grey85", alpha = 0.4) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey30") +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey30") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.4) +
  geom_text(aes(label = n_peels), vjust = -1.1, size = 2.6,
            colour = "grey40", show.legend = FALSE) +
  facet_wrap(~process, nrow = 1) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = 1:3) +
  labs(x = "Forecast horizon (years)", y = "MASE", colour = NULL)+
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

# ---- 2. SSB scaled Mohn's rho by horizon ----
p_rho <- ggplot(filter(rho_ssb_by_horizon, process %in% paired_processes),
                aes(x = horizon, y = rho, colour = ecov, group = model)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.15, ymax = 0.20,
           fill = "grey85", alpha = 0.5) +
  geom_hline(yintercept = 0, colour = "grey30") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.4) +
  #geom_text(aes(label = n_peels), vjust = -1.1, size = 2.6,
  #          colour = "grey40", show.legend = FALSE) +
  facet_wrap(~process, nrow = 1) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = 1:3) +
  labs(x = "Forecast horizon (years)", y = "ρ SSB", colour = NULL)+
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

p_mase
ggsave("figures/bdcm mase.png", p_mase, width = 4, height = 3.5)

p_rho
ggsave("figures/rho ssb.png", p_rho, width = 4, height = 3.5)
  


# all indices

labels = c("BDCM","RV")

# ---- storage ----
all_perf_horizon <- list()


# ---- loop over indices ----
for(index.i in 1:2){
  
  cat("Processing:", labels[index.i], "\n")
  
  # extract hindcasts
  hindcast_df <- imap_dfr(
    mods,
    ~get_hindcast(.x, .y, n.peels, index.i)
  ) %>%
    mutate(
      process = case_when(
        model %in% c("qm","qmev") ~ "qm",
        model %in% c("q","qev") ~ "q",
        model %in% c("m","mev") ~ "m",
        model %in% c("qm_naa","qm_naa_ev") ~ "qm_naa",
        model %in% c("q_naa","q_naa_ev") ~ "q_naa",
        model %in% c("m_naa","m_naa_ev") ~ "m_naa",
        model %in% c("stat","statev") ~ "stat",
        model %in% c("stat_naa","stat_naa_ev") ~ "stat_naa"
      ),
      ecov = ifelse(grepl("ev$", model),
                    "with_ecov",
                    "no_ecov")
    )
  
  
  # observed index
  obs_index <- mods[[1]]$input$data$agg_indices[, index.i]
  
  
  # naive benchmark
  naive_tbl <- data.frame(
    horizon = 1:max.horizon,
    naive_mae = sapply(
      1:max.horizon,
      function(h) naive_mae_h(obs_index, n.peels, h)
    )
  )
  
  
  # MASE by horizon
  perf_by_horizon <- hindcast_df %>%
    filter(horizon <= max.horizon) %>%
    group_by(model, process, ecov, horizon) %>%
    summarise(
      n_peels = n(),
      RMSE = sqrt(mean((bdcm_ref - bdcm_forecast)^2, na.rm = TRUE)),
      MAE = mean(abs(bdcm_ref - bdcm_forecast), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(naive_tbl, by = "horizon") %>%
    mutate(
      MASE = MAE / naive_mae,
      index = labels[index.i]
    )
  
  
  all_perf_horizon[[index.i]] <- perf_by_horizon
}


# ---- combine all indices ----
perf_by_horizon <- bind_rows(all_perf_horizon)


# ---- factors ----
perf_by_horizon <- perf_by_horizon %>%
  mutate(
    process = factor(process, levels = process_order),
    ecov = factor(ecov,
                  levels = c("no_ecov","with_ecov"))
  )


# ---- keep complete base/ecov pairs ----
paired_processes <- perf_by_horizon %>%
  distinct(process, ecov) %>%
  count(process) %>%
  filter(n == 2) %>%
  pull(process)


pal <- c(
  no_ecov = "grey45",
  with_ecov = "steelblue"
)


# ---- MASE figure ----
p_mase <- ggplot(
  filter(perf_by_horizon,
         process %in% paired_processes),
  aes(
    x = horizon,
    y = MASE,
    colour = ecov,
    group = model
  )
) +
  annotate(
    "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = -Inf,
    ymax = 0.5,
    fill = "grey85",
    alpha = 0.4
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    colour = "grey30"
  ) +
  geom_hline(
    yintercept = 0.5,
    linetype = "dotted",
    colour = "grey30"
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.4) +
  geom_text(
    aes(label = n_peels),
    vjust = -1.1,
    size = 2.6,
    colour = "grey40",
    show.legend = FALSE
  ) +
  facet_grid(index ~ process) +
  scale_colour_manual(values = pal) +
  scale_x_continuous(breaks = 1:3) +
  labs(
    x = "Forecast horizon (years)",
    y = "MASE",
    colour = NULL
    ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank()
  )


p_mase
ggsave("figures/mase_all_idx.png", p_mase, width = 4, height = 5)
