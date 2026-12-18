ecov_on$use_obs
base_input = input_ev

cov_names  <- c("civ", "large", "warm")
how_on     <- "controlling-lag-2-linear"
combos <- c(list(character(0)), map(1:3, ~ combn(cov_names, .x, simplify = FALSE)) %>% flatten())

fit_combo <- function(incl) {
  ec <- ecov_on
  ec$recruitment_how <- matrix(ifelse(cov_names %in% incl, how_on, "none"), ncol = 1)
  nm <- if (length(incl)) paste(incl, collapse = "+") else "null"
  fit <- tryCatch(fit_wham(set_ecov(base_input, ec), do.retro = FALSE, do.osa = FALSE,
                           do.sdrep = TRUE, MakeADFun.silent = TRUE),
                  error = function(e) { message(nm, ": ", conditionMessage(e)); NULL })
  list(name = nm, incl = incl, fit = fit)
}
fits <- map(combos, fit_combo); names(fits) <- map_chr(fits, "name")
saveRDS(fits, "R/ecov_allsubsets_fits.RDS")

summ_fit <- function(f) {
  x <- f$fit
  if (is.null(x)) return(tibble(model = f$name, converged = FALSE))
  k <- length(x$opt$par); grad <- max(abs(x$final_gradient))
  hess <- isTRUE(x$is_sdrep) && !isTRUE(x$na_sdrep)
  out <- tibble(model = f$name, n_cov = length(f$incl), k = k, nll = x$opt$objective,
                AIC = 2 * x$opt$objective + 2 * k, max_grad = grad, hessian = hess,
                converged = x$opt$convergence == 0 & grad < 0.1 & hess,
                sigma_R = exp(x$parList$log_NAA_sigma[1, 1, 1]))   # check indexing for your NAA_re
  if (length(f$incl) && hess) {
    s  <- summary(x$sdrep, "fixed"); b <- s[rownames(s) == "Ecov_beta_R", , drop = FALSE]
    bt <- tibble(cov = f$incl, beta = b[, 1], se = b[, 2]) %>%
      mutate(lo = beta - 1.96 * se, hi = beta + 1.96 * se, sig = lo > 0 | hi < 0)
    out$betas   <- paste(sprintf("%s %.2f [%.2f, %.2f]%s", bt$cov, bt$beta, bt$lo, bt$hi,
                                 ifelse(bt$sig, "*", "")), collapse = "; ")
    out$all_sig <- all(bt$sig)
  } else { out$betas <- NA_character_; out$all_sig <- length(f$incl) == 0 }
  out
}
tab <- map_dfr(fits, summ_fit) %>%
  mutate(dAIC = AIC - min(AIC[converged], na.rm = TRUE)) %>% arrange(AIC)
print(tab %>% select(model, k, dAIC, converged, all_sig, sigma_R, betas), n = 20, width = Inf)
write.csv(tab, "figures/ecov_allsubsets_table.csv", row.names = FALSE)

cand <- tab %>% filter(converged, all_sig, n_cov > 0)
best <- cand %>% filter(AIC - min(AIC) < 2) %>% arrange(n_cov, AIC) %>% slice(1)
best
best_fit <- fits[[best$model]]$fit
c(dAIC_vs_null = best$AIC - tab$AIC[tab$model == "null"])



################ re fit nested

library(wham); library(purrr)
# 1. nested start: refit any subset from the full-model estimates
refit_nested <- function(full_fit, incl, cov_names = c("civ", "large", "warm")) {
  inp <- full_fit$input; inp$par <- full_fit$parList
  mp  <- array(as.integer(inp$map$Ecov_beta_R), dim(inp$par$Ecov_beta_R))
  drop <- which(!cov_names %in% incl)
  inp$par$Ecov_beta_R[1, drop, 1] <- 0; mp[1, drop, 1] <- NA
  inp$map$Ecov_beta_R <- factor(mp)
  fit_wham(inp, do.retro = FALSE, do.osa = FALSE, do.sdrep = TRUE, MakeADFun.silent = TRUE)
}
# 2. jitter check: n refits from perturbed starts; keep best, report spread
jitter_fit <- function(fit, n = 10, sd = 0.2, seed = 1) {
  set.seed(seed)
  res <- map(1:n, function(i) {
    p0 <- fit$opt$par + rnorm(length(fit$opt$par), 0, sd * pmax(abs(fit$opt$par), 0.1))
    tryCatch(nlminb(p0, fit$fn, fit$gr, control = list(iter.max = 1000, eval.max = 1000)),
             error = function(e) NULL)
  }) %>% compact()
  nll <- map_dbl(res, "objective")
  list(nll = sort(nll), best = res[[which.min(nll)]], improved = min(nll) < fit$opt$objective - 0.01)
}
full <- fits[["civ+large+warm"]]$fit
fits_nested <- map(fits, function(f) if (is.null(f$fit)) NULL else refit_nested(full, f$incl))
sapply(names(fits), function(nm) c(orig = fits[[nm]]$fit$opt$objective,
                                   nested = fits_nested[[nm]]$opt$objective))
jit <- jitter_fit(fits_nested[["warm"]]); jit$nll; jit$improved   # repeat for null and m before final use






###############



###########


library(TMB); library(tidyverse)
fit <- fits[["civ+warm"]]$fit
obj <- fit                                     # WHAM fit is the TMB obj (has $fn, $gr, $env)
obj$env$tracemgc <- FALSE; obj$env$silent <- TRUE
par_names <- names(fit$opt$par)
i_beta    <- which(par_names == "Ecov_beta_R")[1]     # civ = first estimated beta (check order below)
summary(fit$sdrep, "fixed")[rownames(summary(fit$sdrep, "fixed")) == "Ecov_beta_R", ]
lc <- rep(0, length(par_names)); lc[i_beta] <- 1
prof <- tmbprofile(obj, lincomb = lc, h = 0.02, ytol = 3, trace = FALSE)
ci   <- confint(prof, level = 0.95)
ci
ggplot(as.data.frame(prof), aes(parameter, value - min(value))) +
  geom_line() + geom_hline(yintercept = qchisq(0.95, 1) / 2, linetype = 2) +
  geom_vline(xintercept = 0, colour = "grey60") +
  labs(x = expression(beta[civ]), y = "Change in negative log-likelihood") + theme_bw()





###############


library(wham)
fcw <- fits[["civ+warm"]]$fit
fw  <- fits[["warm"]]$fit
inp <- fcw$input
inp$par <- fcw$parList                                   # start from civ+warm estimates
dim(inp$par$Ecov_beta_R)                                 # expect 1 x 3 x 1 (civ = [1,1,1]); adjust if not
inp$par$Ecov_beta_R[1, 1, 1] <- 0                        # civ effect = 0
mp <- array(as.integer(inp$map$Ecov_beta_R), dim(inp$par$Ecov_beta_R))
mp[1, 1, 1] <- NA                                        # fix civ beta (not estimated)
inp$map$Ecov_beta_R <- factor(mp)
fw2 <- fit_wham(inp, do.retro = FALSE, do.osa = FALSE, do.sdrep = TRUE, MakeADFun.silent = TRUE)
aic <- function(x) 2 * x$opt$objective + 2 * length(x$opt$par)
data.frame(model = c("warm (original)", "warm (restart)", "civ+warm"),
           nll   = c(fw$opt$objective, fw2$opt$objective, fcw$opt$objective),
           k     = c(length(fw$opt$par), length(fw2$opt$par), length(fcw$opt$par)),
           AIC   = c(aic(fw), aic(fw2), aic(fcw)),
           grad  = c(max(abs(fw$final_gradient)), max(abs(fw2$final_gradient)), max(abs(fcw$final_gradient))),
           sigma_R = c(exp(fw$parList$log_NAA_sigma[1,1,1]), exp(fw2$parList$log_NAA_sigma[1,1,1]),
                       exp(fcw$parList$log_NAA_sigma[1,1,1])))
fw2$parList$Ecov_beta_R                                  # warm beta at the restart optimum

