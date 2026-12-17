library(tidyverse); library(wham)

library(tidyverse)
ev1 <- read.csv("data/ev.csv")                       # large and warm already log-scale
raw <- ev1 %>% filter(var %in% c("large", "warm")) %>%
  pivot_wider(names_from = var, values_from = value) %>%
  right_join(tibble(year = 2001:2025), by = "year") %>% arrange(year) %>%
  mutate(lr   = large - warm,                        # log(large / warm)
         lr_z = (lr - mean(lr, na.rm = TRUE)) / sd(lr, na.rm = TRUE))
raw

# screen against m recruitment deviations (needs dev_m, pp_test, dA from earlier)
d_lr <- raw %>% transmute(year = year + 2, x = lr_z) %>% inner_join(dev_m, by = "year") %>%
  filter(!is.na(x)) %>% arrange(year)
d_w  <- dA %>% filter(cov == "warm") %>% arrange(year)
rbind(log_ratio = pp_test(d_lr$x, d_lr$dev),
      warm      = pp_test(d_w$x_obs, d_w$dev))
c(log_ratio = cor(diff(d_lr$x), diff(d_lr$dev)), warm = cor(diff(d_w$x_obs), diff(d_w$dev)))

# 1. screen against m recruitment deviations (dev_m, pp_test from previous code)
d_lr <- raw %>% transmute(year = year + 2, x = lr_z) %>% inner_join(dev_m, by = "year") %>%
  filter(!is.na(x)) %>% arrange(year)
pp_test(d_lr$x, d_lr$dev)                                   # autocorrelation-adjusted r, Neff, p
cor.test(diff(d_lr$x), diff(d_lr$dev))                      # first differences
# compare with warm alone: same tests on dA %>% filter(cov == "warm")

# 2. if it holds, fit WHAM with the single log-ratio covariate on top of model m
yrs_e <- raw$year
ecov_lr <- list(label = "log_large_warm",
                year = yrs_e,
                mean = matrix(raw$lr_z, ncol = 1),
                use_obs = matrix(as.integer(!is.na(raw$lr_z)), ncol = 1),
                logsigma = "est_1",
                process_model = "ar1",
                recruitment_how = matrix("controlling-lag-2-linear", 1, 1))
input_lr <- set_ecov(mods$m$input, ecov_lr)
mlr <- fit_wham(input_lr, do.retro = TRUE, n.peels = 7, do.osa = FALSE, MakeADFun.silent = TRUE)
c(m = mods$m$opt$objective, mev = mods$mev$opt$objective, mlr = mlr$opt$objective)
aic <- function(x) 2 * x$opt$objective + 2 * length(x$opt$par)
sapply(list(m = mods$m, mev = mods$mev, mlr = mlr), aic)
mlr$parList$Ecov_beta_R                                      # expect positive (more Calanus relative to warm taxa)
#######





library(wham); library(tidyverse)
null_of <- function(ecov) { ecov$recruitment_how[] <- "none"; ecov }
ecov_ev <- mods$mev$input$options$ecov
fit0 <- function(ecov) fit_wham(set_ecov(mods$m$input, ecov), do.retro = FALSE, do.osa = FALSE,
                                MakeADFun.silent = TRUE, do.sdrep = TRUE)
mev0 <- fit0(null_of(ecov_ev))     # 3 covariates, no effect
mlr0 <- fit0(null_of(ecov_lr))     # log-ratio, no effect
aic <- function(x) 2 * x$opt$objective + 2 * length(x$opt$par)
tibble(pair = c("3 covariates", "3 covariates", "log-ratio", "log-ratio"),
       model = c("mev0", "mev", "mlr0", "mlr"),
       nll = c(mev0$opt$objective, mods$mev$opt$objective, mlr0$opt$objective, mlr$opt$objective),
       k = c(length(mev0$opt$par), length(mods$mev$opt$opt$par %||% mods$mev$opt$par),
             length(mlr0$opt$par), length(mlr$opt$par))) %>%
  mutate(AIC = 2 * nll + 2 * k) %>% group_by(pair) %>% mutate(dAIC = AIC - min(AIC)) %>% ungroup()

# population-data likelihood only (comparable across m, mev, mlr): sum non-Ecov nll components at the mode
pop_nll <- function(x) { r <- x$rep; n <- grep("^nll_", names(r), value = TRUE)
n <- n[!grepl("Ecov", n) & n != "nll"]; sum(sapply(r[n], sum)) }
sapply(list(m = mods$m, mev = mods$mev, mlr = mlr), pop_nll)

