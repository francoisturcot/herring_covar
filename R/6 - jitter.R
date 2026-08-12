library(wham)
library(tidyverse)
library(ggplot2)



#run jitter on all models

#mods <- readRDS("~/herring_integrated_model/cjfas r1/wham/clean/mods_civ.hyp.early_summer_largecal.early_summer_warm.annual.RDS")
#names(mods)
#saveRDS(qm, "qm.RDS")



#its taking forever. use models without retro and OSA to do jitter and self test
qm2 <- fit_wham(input_base, 
               do.fit = T,
               do.retro = F, 
               n.peels = 12,
               do.brps = F, 
               do.osa = F,
               do.sdrep = T,
               MakeADFun.silent = T,
               retro.silent = T,
               do.proj = F,
               do.check = F
)

saveRDS(qm2, "qm2.RDS")

qmev2 <- fit_wham(input_ev, 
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

saveRDS(qmev2, "qmev2.RDS")

# ------------------#
##### Run jitter ####
# ------------------#

detectCores()

#jitter
j = jitter_wham(fit_RDS = "qm2.RDS",
                do_parallel = T,
                n_cores = 16)

# ------------------------------#
##### Check if jitter failed ####
# ------------------------------#

#Convergence
res_list = j$jitter_results
for (i in 1:length(res_list)) {
  res <- res_list[[i]]
  if (is.null(res)) return("fail")
  print(paste0('Jitter #',i,' convergence =',res$opt$convergence))
  #print(res$opt$message)
  if (res$opt$convergence != 0) return("fail")
  if (!is.finite(res$opt$obj)) return("fail")
}

#parameter divergence plot
model = qm2
par_names <- names(model$par)
jitter_pars <- sapply(j$jitter_results, function(x) if (!is.null(x)) x$par else rep(NA, length(model$par)))
jitter_pars <- t(jitter_pars)

param_sd <- apply(jitter_pars, 2, sd, na.rm = TRUE)       # variability
param_na <- colSums(is.na(jitter_pars))                   # number of NAs

# Combine in a data frame
param_summary <- data.frame(
  parameter = names(model$par),
  sd = param_sd,
  n_na = param_na
)

# Parameters that were NA at least once
param_with_na <- names(param_na[param_na > 0])
if(length(param_with_na)==0){
  print('You are good. No NAs in parameter estimates')
}else{
  print('Check parameter:')
  param_with_na
}

# Show top 10 unstable SDs for jumps
# Should all be really small (< 0 at least)
param_summary[order(-param_summary$sd), ][1:15, ]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(jitter_pars, type = "b", pch = 16, lty = 1,
        ylab = "Parameter Value", xlab = "Jitter Index",
        col = 1:ncol(jitter_pars))

# Map top 10 offenders
top_pars <-param_summary[order(-param_summary$sd), ][1:10, ]#check the 10 first 'problematic'parameters
top_jitter_pars <- jitter_pars[,  as.numeric(row.names(top_pars))]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(top_jitter_pars, type="b", pch=16, lty=1,
        ylab="Parameter Value", xlab="Jitter Index",
        col=1:ncol(top_jitter_pars))
legend("topright", legend=colnames(top_jitter_pars),
       col=1:ncol(top_jitter_pars), lty=1, pch=16)

# ----------------------------#
##### Check jitter results ####
# ----------------------------#

df <- do.call(rbind, lapply(seq_along(res_list), function(i) {
  
  repi <- res_list[[i]]$rep
  
  ny <- nrow(repi$SSB)
  
  data.frame(
    run = i,
    year = seq_len(ny),
    SSB = as.numeric(repi$SSB),
    F = as.numeric(repi$Fbar[,4])
  )
}))

# SSB over time for each self-test
ggplot(df, aes(x = year, y = SSB, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "SSB trajectories by jitter run",
       x = "Year", y = "SSB", color = "Run")

# F over time for each self-test
ggplot(df, aes(x = year, y = F, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "Fishing mortality trajectories by jitter run",
       x = "Year", y = "F", color = "Run")


# ------------------#
##### Run jitter ####
# ------------------#

detectCores()

#jitter
j = jitter_wham(fit_RDS = "qmev2.RDS",
                do_parallel = T,
                n_cores = 16)

# ------------------------------#
##### Check if jitter failed ####
# ------------------------------#

#Convergence
res_list = j$jitter_results
for (i in 1:length(res_list)) {
  res <- res_list[[i]]
  if (is.null(res)) return("fail")
  print(paste0('Jitter #',i,' convergence =',res$opt$convergence))
  #print(res$opt$message)
  if (res$opt$convergence != 0) return("fail")
  if (!is.finite(res$opt$obj)) return("fail")
}

#parameter divergence plot
model = qmev2
par_names <- names(model$par)
jitter_pars <- sapply(j$jitter_results, function(x) if (!is.null(x)) x$par else rep(NA, length(model$par)))
jitter_pars <- t(jitter_pars)

param_sd <- apply(jitter_pars, 2, sd, na.rm = TRUE)       # variability
param_na <- colSums(is.na(jitter_pars))                   # number of NAs

# Combine in a data frame
param_summary <- data.frame(
  parameter = names(model$par),
  sd = param_sd,
  n_na = param_na
)

# Parameters that were NA at least once
param_with_na <- names(param_na[param_na > 0])
if(length(param_with_na)==0){
  print('You are good. No NAs in parameter estimates')
}else{
  print('Check parameter:')
  param_with_na
}

# Show top 10 unstable SDs for jumps
# Should all be really small (< 0 at least)
param_summary[order(-param_summary$sd), ][1:15, ]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(jitter_pars, type = "b", pch = 16, lty = 1,
        ylab = "Parameter Value", xlab = "Jitter Index",
        col = 1:ncol(jitter_pars))

# Map top 10 offenders
top_pars <-param_summary[order(-param_summary$sd), ][1:10, ]#check the 10 first 'problematic'parameters
top_jitter_pars <- jitter_pars[,  as.numeric(row.names(top_pars))]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(top_jitter_pars, type="b", pch=16, lty=1,
        ylab="Parameter Value", xlab="Jitter Index",
        col=1:ncol(top_jitter_pars))
legend("topright", legend=colnames(top_jitter_pars),
       col=1:ncol(top_jitter_pars), lty=1, pch=16)

# ----------------------------#
##### Check jitter results ####
# ----------------------------#

df <- do.call(rbind, lapply(seq_along(res_list), function(i) {
  
  repi <- res_list[[i]]$rep
  
  ny <- nrow(repi$SSB)
  
  data.frame(
    run = i,
    year = seq_len(ny),
    SSB = as.numeric(repi$SSB),
    F = as.numeric(repi$Fbar[,4])
  )
}))

# SSB over time for each self-test
ggplot(df, aes(x = year, y = SSB, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "SSB trajectories by jitter run",
       x = "Year", y = "SSB", color = "Run")

# F over time for each self-test
ggplot(df, aes(x = year, y = F, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "Fishing mortality trajectories by jitter run",
       x = "Year", y = "F", color = "Run")

#m 
catchability = list(re = c("none","none","none"),
                    initial_q = c(1.2,0.2,0.5))
input = set_q(input_base, catchability)

m2 <- fit_wham(input, 
                do.fit = T,
                do.retro = F, 
                n.peels = 12,
                do.brps = F, 
                do.osa = F,
                do.sdrep = T,
                MakeADFun.silent = T,
                retro.silent = T,
                do.proj = F,
                do.check = F
)

saveRDS(m2, "m2.RDS")

# ------------------#
##### Run jitter ####
# ------------------#

detectCores()

#jitter
j = jitter_wham(fit_RDS = "m2.RDS",
                do_parallel = T,
                n_cores = 16)

# ------------------------------#
##### Check if jitter failed ####
# ------------------------------#

#Convergence
res_list = j$jitter_results
for (i in 1:length(res_list)) {
  res <- res_list[[i]]
  if (is.null(res)) return("fail")
  print(paste0('Jitter #',i,' convergence =',res$opt$convergence))
  #print(res$opt$message)
  if (res$opt$convergence != 0) return("fail")
  if (!is.finite(res$opt$obj)) return("fail")
}

#parameter divergence plot
model = m2
par_names <- names(model$par)
jitter_pars <- sapply(j$jitter_results, function(x) if (!is.null(x)) x$par else rep(NA, length(model$par)))
jitter_pars <- t(jitter_pars)

param_sd <- apply(jitter_pars, 2, sd, na.rm = TRUE)       # variability
param_na <- colSums(is.na(jitter_pars))                   # number of NAs

# Combine in a data frame
param_summary <- data.frame(
  parameter = names(model$par),
  sd = param_sd,
  n_na = param_na
)

# Parameters that were NA at least once
param_with_na <- names(param_na[param_na > 0])
if(length(param_with_na)==0){
  print('You are good. No NAs in parameter estimates')
}else{
  print('Check parameter:')
  param_with_na
}

# Show top 10 unstable SDs for jumps
# Should all be really small (< 0 at least)
param_summary[order(-param_summary$sd), ][1:15, ]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(jitter_pars, type = "b", pch = 16, lty = 1,
        ylab = "Parameter Value", xlab = "Jitter Index",
        col = 1:ncol(jitter_pars))

# Map top 10 offenders
top_pars <-param_summary[order(-param_summary$sd), ][1:10, ]#check the 10 first 'problematic'parameters
top_jitter_pars <- jitter_pars[,  as.numeric(row.names(top_pars))]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(top_jitter_pars, type="b", pch=16, lty=1,
        ylab="Parameter Value", xlab="Jitter Index",
        col=1:ncol(top_jitter_pars))
legend("topright", legend=colnames(top_jitter_pars),
       col=1:ncol(top_jitter_pars), lty=1, pch=16)

# ----------------------------#
##### Check jitter results ####
# ----------------------------#

df <- do.call(rbind, lapply(seq_along(res_list), function(i) {
  
  repi <- res_list[[i]]$rep
  
  ny <- nrow(repi$SSB)
  
  data.frame(
    run = i,
    year = seq_len(ny),
    SSB = as.numeric(repi$SSB),
    F = as.numeric(repi$Fbar[,4])
  )
}))

# SSB over time for each self-test
ggplot(df, aes(x = year, y = SSB, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "SSB trajectories by jitter run",
       x = "Year", y = "SSB", color = "Run")

# F over time for each self-test
ggplot(df, aes(x = year, y = F, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "Fishing mortality trajectories by jitter run",
       x = "Year", y = "F", color = "Run")

#q
M_info = list(mean_model = "fixed-M", initial_means = array(c(0.3), dim = c(1,1,10)))
input = set_M(input_base, M_info)

q2 <- fit_wham(input, 
               do.fit = T,
               do.retro = F, 
               n.peels = 12,
               do.brps = F, 
               do.osa = F,
               do.sdrep = T,
               MakeADFun.silent = T,
               retro.silent = T,
               do.proj = F,
               do.check = F
)

saveRDS(q2, "q2.RDS")

# ------------------#
##### Run jitter ####
# ------------------#

detectCores()

#jitter
j = jitter_wham(fit_RDS = "q2.RDS",
                do_parallel = T,
                n_cores = 16)

# ------------------------------#
##### Check if jitter failed ####
# ------------------------------#

#Convergence
res_list = j$jitter_results
for (i in 1:length(res_list)) {
  res <- res_list[[i]]
  if (is.null(res)) return("fail")
  print(paste0('Jitter #',i,' convergence =',res$opt$convergence))
  #print(res$opt$message)
  if (res$opt$convergence != 0) return("fail")
  if (!is.finite(res$opt$obj)) return("fail")
}

#parameter divergence plot
model = q2
par_names <- names(model$par)
jitter_pars <- sapply(j$jitter_results, function(x) if (!is.null(x)) x$par else rep(NA, length(model$par)))
jitter_pars <- t(jitter_pars)

param_sd <- apply(jitter_pars, 2, sd, na.rm = TRUE)       # variability
param_na <- colSums(is.na(jitter_pars))                   # number of NAs

# Combine in a data frame
param_summary <- data.frame(
  parameter = names(model$par),
  sd = param_sd,
  n_na = param_na
)

# Parameters that were NA at least once
param_with_na <- names(param_na[param_na > 0])
if(length(param_with_na)==0){
  print('You are good. No NAs in parameter estimates')
}else{
  print('Check parameter:')
  param_with_na
}

# Show top 10 unstable SDs for jumps
# Should all be really small (< 0 at least)
param_summary[order(-param_summary$sd), ][1:15, ]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(jitter_pars, type = "b", pch = 16, lty = 1,
        ylab = "Parameter Value", xlab = "Jitter Index",
        col = 1:ncol(jitter_pars))

# Map top 10 offenders
top_pars <-param_summary[order(-param_summary$sd), ][1:10, ]#check the 10 first 'problematic'parameters
top_jitter_pars <- jitter_pars[,  as.numeric(row.names(top_pars))]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(top_jitter_pars, type="b", pch=16, lty=1,
        ylab="Parameter Value", xlab="Jitter Index",
        col=1:ncol(top_jitter_pars))
legend("topright", legend=colnames(top_jitter_pars),
       col=1:ncol(top_jitter_pars), lty=1, pch=16)

# ----------------------------#
##### Check jitter results ####
# ----------------------------#

df <- do.call(rbind, lapply(seq_along(res_list), function(i) {
  
  repi <- res_list[[i]]$rep
  
  ny <- nrow(repi$SSB)
  
  data.frame(
    run = i,
    year = seq_len(ny),
    SSB = as.numeric(repi$SSB),
    F = as.numeric(repi$Fbar[,4])
  )
}))

# SSB over time for each self-test
ggplot(df, aes(x = year, y = SSB, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "SSB trajectories by jitter run",
       x = "Year", y = "SSB", color = "Run")

# F over time for each self-test
ggplot(df, aes(x = year, y = F, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "Fishing mortality trajectories by jitter run",
       x = "Year", y = "F", color = "Run")

#qev
M_info = list(mean_model = "fixed-M", initial_means = array(c(0.3), dim = c(1,1,10)))
input = set_M(input_ev, M_info)
qev2 <- fit_wham(input, 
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

saveRDS(qev2, "qev2.RDS")
model = qev2

# ------------------#
##### Run jitter ####
# ------------------#

detectCores()

#jitter
j = jitter_wham(fit_RDS = "qev2.RDS",
                do_parallel = T,
                n_cores = 16)

# ------------------------------#
##### Check if jitter failed ####
# ------------------------------#

#Convergence
res_list = j$jitter_results
for (i in 1:length(res_list)) {
  res <- res_list[[i]]
  if (is.null(res)) return("fail")
  print(paste0('Jitter #',i,' convergence =',res$opt$convergence))
  #print(res$opt$message)
  if (res$opt$convergence != 0) return("fail")
  if (!is.finite(res$opt$obj)) return("fail")
}

#parameter divergence plot
par_names <- names(model$par)
jitter_pars <- sapply(j$jitter_results, function(x) if (!is.null(x)) x$par else rep(NA, length(model$par)))
jitter_pars <- t(jitter_pars)

param_sd <- apply(jitter_pars, 2, sd, na.rm = TRUE)       # variability
param_na <- colSums(is.na(jitter_pars))                   # number of NAs

# Combine in a data frame
param_summary <- data.frame(
  parameter = names(model$par),
  sd = param_sd,
  n_na = param_na
)

# Parameters that were NA at least once
param_with_na <- names(param_na[param_na > 0])
if(length(param_with_na)==0){
  print('You are good. No NAs in parameter estimates')
}else{
  print('Check parameter:')
  param_with_na
}

# Show top 10 unstable SDs for jumps
# Should all be really small (< 0 at least)
param_summary[order(-param_summary$sd), ][1:15, ]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(jitter_pars, type = "b", pch = 16, lty = 1,
        ylab = "Parameter Value", xlab = "Jitter Index",
        col = 1:ncol(jitter_pars))

# Map top 10 offenders
top_pars <-param_summary[order(-param_summary$sd), ][1:10, ]#check the 10 first 'problematic'parameters
top_jitter_pars <- jitter_pars[,  as.numeric(row.names(top_pars))]

# NOTE # If there are big jumps in this plot, then there is a problem
# One parameter is unstable
matplot(top_jitter_pars, type="b", pch=16, lty=1,
        ylab="Parameter Value", xlab="Jitter Index",
        col=1:ncol(top_jitter_pars))
legend("topright", legend=colnames(top_jitter_pars),
       col=1:ncol(top_jitter_pars), lty=1, pch=16)

# ----------------------------#
##### Check jitter results ####
# ----------------------------#

df <- do.call(rbind, lapply(seq_along(res_list), function(i) {
  
  repi <- res_list[[i]]$rep
  
  ny <- nrow(repi$SSB)
  
  data.frame(
    run = i,
    year = seq_len(ny),
    SSB = as.numeric(repi$SSB),
    F = as.numeric(repi$Fbar[,4])
  )
}))

# SSB over time for each self-test
ggplot(df, aes(x = year, y = SSB, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "SSB trajectories by jitter run",
       x = "Year", y = "SSB", color = "Run")

# F over time for each self-test
ggplot(df, aes(x = year, y = F, color = factor(run))) +
  geom_line(size = 1) +
  theme_bw() +
  labs(title = "Fishing mortality trajectories by jitter run",
       x = "Year", y = "F", color = "Run")
