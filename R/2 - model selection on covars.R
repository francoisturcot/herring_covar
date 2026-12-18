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


##################

# Retain converged models with acceptable diagnostics
cand <- tab %>%
  filter(
    converged,
    hessian,
    max_grad < 0.01
  ) %>%
  arrange(AIC) %>%
  mutate(
    dAIC = AIC - min(AIC),
    rel_likelihood = exp(-0.5 * dAIC),
    akaike_weight = rel_likelihood / sum(rel_likelihood)
  )

print(
  cand %>%
    select(model, n_cov, k, AIC, dAIC,
           akaike_weight, sigma_R, betas),
  n = Inf,
  width = Inf
)


importance <- cand %>%
  mutate(
    civ = grepl("civ", model),
    large = grepl("large", model),
    warm = grepl("warm", model)
  ) %>%
  summarise(
    CIV = sum(akaike_weight[civ]),
    large = sum(akaike_weight[large]),
    warm = sum(akaike_weight[warm])
  ) %>%
  pivot_longer(
    everything(),
    names_to = "covariate",
    values_to = "importance"
  )

print(importance)

