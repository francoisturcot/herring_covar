## Lagged-covariate hindcast: m vs mev, with 3 covariate scenarios for mev
## WHAM 2.x. Projected BDCM computed by hand because rep$pred_indices covers model years only.
library(wham); library(tidyverse)

## ---- settings ----
index.i <- 1          # BDCM column (check: mods$m$input$index_names or data$agg_indices)
lag     <- 2          # covariate year y -> recruitment (age 2) year y + 2
n.peels <- 7
max.h   <- 5          # with BDCM ages 4+, scenarios can only differ at h = 5
out_dir <- "C:/github/herring_covar/R/"

## ---- models with peels that keep their inputs (needed by project_wham) ----
mods <- readRDS(paste0(out_dir, "mods_civ_large_warm.RDS"))[c("m", "mev")]
mods <- map(mods, function(m) {
  m$peels <- retro(m, n.peels = n.peels, save.input = TRUE,
                   MakeADFun.silent = TRUE, check.version = FALSE)
  m
})
saveRDS(mods, paste0(out_dir, "mods_m_mev_peels_input.RDS"))
# mods <- readRDS(paste0(out_dir, "mods_m_mev_peels_input.RDS"))

yrs_mod <- mods$m$years
catch_y <- rowSums(mods$m$input$data$agg_catch)
xf <- mods$mev$rep$Ecov_x; rownames(xf) <- mods$mev$input$years_Ecov   # full-model latent covariates

## ---- projected index: sum_a q*sel_a * N_a * exp(-Z_a * frac) * w_a ----
yr_age <- function(A, n_i, n_a, i) {            # QAA -> [year, age] for index i, whatever the dim order
  d <- dim(A); di <- which(d == n_i)[1]; da <- which(d == n_a)[1]; dy <- setdiff(1:3, c(di, da))
  apply(A, c(dy, da), function(x) x[i])
}
pred_index_full <- function(pm, i) {             # pm: projected model; returns index for all years_full
  rep <- pm$rep; dat <- pm$input$data
  n_a <- dat$n_ages; n_i <- dat$n_indices; ny <- length(pm$years_full); nm <- length(pm$years)
  N   <- rep$NAA[1, 1, , ]                                          # [year, age]
  Z   <- if (!is.null(rep$ZAA)) rep$ZAA[1, 1, , ] else
    rep$MAA[1, 1, , ] + apply(rep$FAA, c(2, 3), sum)
  Q   <- yr_age(rep$QAA, n_i, n_a, i);  Q <- Q[pmin(1:ny, nrow(Q)), ]      # q*sel; constant for BDCM after last row
  fr  <- dat$fracyr_indices[pmin(1:ny, nrow(dat$fracyr_indices)), i]
  ptr <- as.matrix(dat$waa_pointer_indices)[i, 1]
  W   <- dat$waa[ptr, , ]
  W   <- rbind(W[1:nm, ], matrix(colMeans(W[tail(1:nm, 5), ]), ny - nm, n_a, byrow = TRUE))  # avg.yrs = last 5
  if (dat$units_indices[i] == 2) W[] <- 1                           # index in numbers
  rowSums(Q * N[1:ny, ] * exp(-Z[1:ny, ] * fr) * W[1:ny, ])
}

## ---- projection of one peel, one scenario ----
proj_opts <- function(peel, n) {
  yrs <- tail(peel$years, 1) + 1:n
  list(n.yrs = n, proj.catch = unname(catch_y[match(yrs, yrs_mod)]),
       avg.yrs = tail(peel$years, 5), use.last.ecov = FALSE)
}
run_proj <- function(peel, opts) project_wham(peel, proj.opts = opts, MakeADFun.silent = TRUE,
                                              do.sdrep = FALSE, check.version = FALSE)
summ <- function(pm, p, scen, n) {
  tibble(peel = p, scen = scen, year = tail(pm$years_full, n), horizon = 1:n,
         bdcm_fc = tail(pred_index_full(pm, index.i), n),
         ssb_fc  = tail(as.numeric(pm$rep$SSB[, 1]), n),
         rec_fc  = tail(as.numeric(pm$rep$NAA[1, 1, , 1]), n))
}

hindcast_peel <- function(mod_name, p) {
  pk <- mods[[mod_name]]$peels[[p]]; n <- min(p, max.h); T0 <- tail(pk$years, 1)
  if (mod_name == "m") return(summ(run_proj(pk, proj_opts(pk, n)), p, "none", n))
  pa <- run_proj(pk, c(proj_opts(pk, n), list(cont.ecov = TRUE)))          # AR1-projected covariate
  xa <- pa$rep$Ecov_x; rownames(xa) <- pa$input$years_Ecov
  yrsE <- T0 + 1:n - lag; fut <- yrsE > T0                                   # covariate years driving R(T+1..T+n)
  mu <- pk$parList$Ecov_process_pars[1, ]
  X_known <- xa[as.character(yrsE), , drop = FALSE]
  X_known[fut, ] <- xf[as.character(yrsE[fut]), ]                             # observed future (full-model latent; fills NAs)
  X_mean  <- xa[as.character(yrsE), , drop = FALSE]
  X_mean[fut, ] <- matrix(mu, sum(fut), ncol(X_mean), byrow = TRUE)          # no information on future covariate
  bind_rows(
    summ(pa, p, "ar1", n),
    summ(run_proj(pk, c(proj_opts(pk, n), list(cont.ecov = FALSE, proj.ecov = unname(X_known)))), p, "known", n),
    summ(run_proj(pk, c(proj_opts(pk, n), list(cont.ecov = FALSE, proj.ecov = unname(X_mean)))),  p, "mean",  n))
}

## ---- 0. validate the index formula against WHAM in model years (should be ~0) ----
pm0 <- run_proj(mods$mev$peels[[3]], c(proj_opts(mods$mev$peels[[3]], 3), list(cont.ecov = TRUE)))
nm0 <- length(pm0$years)
range(head(pred_index_full(pm0, index.i), nm0) / pm0$rep$pred_indices[, index.i] - 1)

## ---- 1. run ----
hc <- map_dfr(c("m", "mev"), function(nm) map_dfr(1:n.peels, ~ hindcast_peel(nm, .x)) %>% mutate(model = nm))
hc %>% group_by(model, scen, horizon) %>% summarise(rec = mean(rec_fc), bdcm = mean(bdcm_fc), .groups = "drop")

## ---- 2. MASE (horizon-matched naive, Kell et al. 2021) and rho_SSB ----
dat0 <- mods$m$input$data
obs <- tibble(year = yrs_mod, obs = dat0$agg_indices[, index.i], use = dat0$use_indices[, index.i]) %>%
  filter(use == 1) %>% select(-use)
eval_yrs <- tail(yrs_mod, n.peels)
naive <- map_dfr(1:max.h, function(h)
  tibble(year = eval_yrs) %>% left_join(obs, by = "year") %>%
    left_join(obs %>% mutate(year = year + h) %>% rename(obs_lag = obs), by = "year") %>%
    summarise(horizon = h, naive_mae = mean(abs(obs - obs_lag), na.rm = TRUE)))

ssb_full <- map_dfr(names(mods), ~ tibble(model = .x, year = yrs_mod,
                                          ssb_ref = as.numeric(mods[[.x]]$rep$SSB[seq_along(yrs_mod), 1])))
perf <- hc %>% left_join(obs, by = "year") %>% left_join(ssb_full, by = c("model", "year")) %>%
  group_by(model, scen, horizon) %>%
  summarise(n_peels = sum(!is.na(obs)), MAE = mean(abs(bdcm_fc - obs), na.rm = TRUE),
            rho_ssb = mean((ssb_fc - ssb_ref) / ssb_ref), .groups = "drop") %>%
  left_join(naive, by = "horizon") %>% mutate(MASE = MAE / naive_mae)
print(perf, n = 50)
write.csv(perf, paste0(out_dir, "hindcast_lagged_ecov_perf.csv"), row.names = FALSE)

ggplot(perf, aes(horizon, MASE, colour = interaction(model, scen))) +
  geom_hline(yintercept = 1, linetype = 2) + geom_line() + geom_point() +
  labs(colour = "model.scenario") + theme_bw()




#######


fig_dat <- perf %>%
  mutate(line = recode(paste(model, scen),
                       "m none"    = "No covariate (m)",
                       "mev ar1"   = "Covariate, AR1-projected",
                       "mev known" = "Covariate, observed (upper bound)",
                       "mev mean"  = "Covariate set to mean"),
         line = factor(line, levels = c("No covariate (m)", "Covariate set to mean",
                                        "Covariate, AR1-projected", "Covariate, observed (upper bound)")))
p_rho <- ggplot(fig_dat, aes(horizon, rho_ssb, colour = line, linetype = line, shape = line)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.15, ymax = 0.20, fill = "grey85", alpha = 0.6) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_vline(xintercept = lag + 0.5, linetype = 3, colour = "grey30") +
  annotate("text", x = lag + 0.45, y = max(fig_dat$rho_ssb), hjust = 1, vjust = 1, size = 3,
           label = "recruitment driven by\nobserved covariate") +
  geom_line(linewidth = 0.7) + geom_point(size = 2.2) +
  geom_text(data = distinct(fig_dat, horizon, n_peels), inherit.aes = FALSE,
            aes(horizon, -0.2, label = paste0("n=", n_peels)), size = 2.8, colour = "grey30") +
  scale_colour_manual(values = c("grey45", "#D55E00", "#0072B2", "#56B4E9")) +
  scale_linetype_manual(values = c(1, 2, 1, 4)) +
  scale_shape_manual(values = c(16, 17, 15, 18)) +
  scale_x_continuous(breaks = 1:max.h) +
  labs(x = "Forecast horizon (years)", y = expression("Scaled forecast bias in SSB ("*rho[SSB]*")"),
       colour = NULL, linetype = NULL, shape = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.direction = "vertical", panel.grid.minor = element_blank())
p_rho
ggsave(paste0(out_dir, "../figures/fig_rho_ssb_lagged_ecov.png"), p_rho, width = 5.5, height = 5, dpi = 300)




##########



library(wham); library(tidyverse); library(patchwork)
lag   <- 2
cov_n <- c(civ = "C. hyperboreus CIV ratio", large = "Large calanoids", warm = "Warm-water zooplankton")
yrs   <- mods$m$years
obs_lag <- ev %>% mutate(year = year + lag) %>% pivot_longer(-year, names_to = "cov", values_to = "x_obs")

# (A) m: recruitment deviations from a model WITHOUT covariates
rep_m <- mods$m$rep
dev_m <- tibble(year = yrs, dev = log(rep_m$NAA[1, 1, , 1]) - log(rep_m$pred_NAA[1, 1, , 1]))
dA <- obs_lag %>% inner_join(dev_m, by = "year") %>% filter(!is.na(x_obs))
statsA <- dA %>% group_by(cov) %>%
  summarise(r = cor(x_obs, dev), p = cor.test(x_obs, dev)$p.value, n = n(), .groups = "drop") %>%
  mutate(lab = sprintf("r = %.2f, p = %.3f, n = %d", r, p, n))
pA <- ggplot(dA, aes(x_obs, dev)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_smooth(method = "lm", se = TRUE, colour = "grey30", fill = "grey85", linewidth = 0.6) +
  geom_point(colour = "grey20") +
  geom_text(data = statsA, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.5, size = 3) +
  facet_wrap(~ cov, scales = "free_x", labeller = as_labeller(cov_n)) +
  labs(x = "Observed covariate in year y - 2 (standardized)",
       y = "log recruitment deviation, model m", title = "A. Model without covariates") +
  theme_bw(base_size = 10)

# (B) mev: partial residuals vs latent covariate (line = estimated beta)
rep_e <- mods$mev$rep
beta  <- mods$mev$parList$Ecov_beta_R[1, , 1]; names(beta) <- names(cov_n)
xout  <- rep_e$Ecov_out_R[1, , ]; colnames(xout) <- names(cov_n)   # covariate term for R in year y (already lagged)
res_e <- log(rep_e$NAA[1, 1, , 1]) - log(rep_e$pred_NAA[1, 1, , 1])
dB <- as_tibble(xout[seq_along(yrs), ]) %>% mutate(year = yrs, res = res_e[seq_along(yrs)]) %>%
  pivot_longer(all_of(names(cov_n)), names_to = "cov", values_to = "x_lat") %>%
  mutate(partial = res + beta[cov] * x_lat) %>%
  left_join(obs_lag, by = c("year", "cov")) %>% filter(!is.na(x_obs))
se_b <- tryCatch({ s <- summary(mods$mev$sdrep, "fixed"); s[rownames(s) == "Ecov_beta_R", 2] },
                 error = function(e) rep(NA, 3))
statsB <- tibble(cov = names(cov_n), lab = sprintf("beta = %.2f (SE %.2f)", beta, se_b))
pB <- ggplot(dB, aes(x_lat, partial)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_abline(data = tibble(cov = names(cov_n), b = beta), aes(intercept = 0, slope = b),
              colour = "#0072B2", linewidth = 0.8) +
  geom_point(colour = "#0072B2", alpha = 0.8) +
  geom_text(data = statsB, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.5, size = 3) +
  facet_wrap(~ cov, scales = "free_x", labeller = as_labeller(cov_n)) +
  labs(x = "Latent covariate in year y - 2 (standardized)",
       y = "Partial residual of log recruitment", title = "B. Covariate model (mev): estimated effect") +
  theme_bw(base_size = 10)

# (C) time series
dC <- obs_lag %>% inner_join(dev_m, by = "year") %>% group_by(cov) %>%
  mutate(x_std = (x_obs - mean(x_obs, na.rm = TRUE)) / sd(x_obs, na.rm = TRUE),
         dev_std = (dev - mean(dev)) / sd(dev)) %>% ungroup()
pC <- ggplot(dC, aes(year)) +
  geom_line(aes(y = dev_std, colour = "Recruitment deviation (m)")) +
  geom_line(aes(y = x_std, colour = "Covariate, year y - 2"), na.rm = TRUE) +
  facet_wrap(~ cov, labeller = as_labeller(cov_n)) +
  scale_colour_manual(values = c("grey20", "#D55E00"), name = NULL) +
  labs(x = "Recruitment year", y = "Standardized value", title = "C. Time series") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")

p_all <- pA / pB / pC
p_all
ggsave("figures/fig_recruitment_vs_covariates.png", p_all, width = 9, height = 10, dpi = 300)
statsA



library(tidyverse)
# needs dA (from panel A code) and ev
pp_test <- function(x, y) {                     # Pyper & Peterman 1998 modified Chelton method
  N <- length(x); r <- cor(x, y); J <- floor(N / 5)
  ax <- acf(x, lag.max = J, plot = FALSE)$acf[-1]; ay <- acf(y, lag.max = J, plot = FALSE)$acf[-1]
  Neff <- min(N, 1 / (1 / N + (2 / N) * sum((N - 1:J) / N * ax * ay)))
  t <- r * sqrt((Neff - 2) / (1 - r^2))
  c(r = r, N = N, Neff = Neff, p_adj = 2 * pt(-abs(t), df = Neff - 2))
}
dA %>% arrange(cov, year) %>% group_by(cov) %>%
  summarise(as_tibble(as.list(pp_test(x_obs, dev))),
            r_diff = cor(diff(x_obs), diff(dev)),          # first differences: removes shared trend
            p_diff = cor.test(diff(x_obs), diff(dev))$p.value, .groups = "drop")
cor(ev[, c("civ", "large", "warm")], use = "pairwise.complete.obs")   # collinearity among covariates
