library(wham)
library(tidyverse)

source("R/functions.R")
#mods <- readRDS("R/mods_naa_civ.hyp.early_summer_largecal.early_summer_warm.annual.RDS")
names(mods)
list2env(mods, envir = .GlobalEnv)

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

# Extract values
nll <- sapply(mods, function(x) x$opt$objective)
k   <- sapply(mods, function(x) length(x$opt$par))
aic <- 2 * k + 2 * nll
delta_aic <- aic - min(aic)

# Likelihood ratio test
lrt <- 2 * (nll["m"] - nll["mev"])
df  <- k["mev"] - k["m"]
p   <- pchisq(lrt, df = df, lower.tail = FALSE)

# Build table
results_tbl <- data.frame(
  Model = c("m", "mev"),
  Parameters = k[c("m", "mev")],
  NegLogLik = round(nll[c("m", "mev")], 3),
  AIC = round(aic[c("m", "mev")], 3),
  DeltaAIC = round(delta_aic[c("m", "mev")], 3),
  LRT = c(NA, round(lrt, 3)),
  df = c(NA, df),
  p = c(NA, format.pval(p, digits = 3, eps = 0.001))
)

results_tbl
write.csv(results_tbl, "figures/aic.csv")
