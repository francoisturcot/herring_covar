
#select covariates
ecov_on$use_obs[,2] = 0
input_ev = set_ecov(input_base, ecov_on)
ecov$use_obs[,2] = 0
input_base = set_ecov(input_base, ecov)

#run models
m <- fit_wham(input_base, 
              do.retro = F,  
              n.peels=12,
              do.brps = F, 
              do.osa = F,
              do.fit = T,
              do.sdrep = T,
              MakeADFun.silent = T,
              retro.silent = T,
              do.proj = F,
              do.check = F
)


#mev
mev <- fit_wham(input_ev, 
                do.retro = F,  
                n.peels=12,
                do.brps = F, 
                do.osa = F,
                do.fit = T,
                do.sdrep = T,
                MakeADFun.silent = T,
                retro.silent = T,
                do.proj = F,
                do.check = F
)



mods = list(m=m, mev=mev)


fname <- paste0("R/mods_", paste(labels, collapse = "_"), ".RDS")
saveRDS(mods, fname)

aic_manual <- sapply(mods, function(x) 2 * length(x$opt$par) + 2 * x$opt$objective)
aic_manual
aic_manual - min(aic_manual)

# sanity check: the ecov models should have exactly 3 more fixed effects (the betas)
sapply(mods, function(x) length(x$opt$par))

nll <- sapply(mods, function(x) x$opt$objective)
k   <- sapply(mods, function(x) length(x$opt$par))

lrt <- 2 * (nll["m"] - nll["mev"])
c(LRT = lrt, df = k["mev"] - k["m"], p = pchisq(lrt, df = k["mev"] - k["m"], lower.tail = FALSE))
