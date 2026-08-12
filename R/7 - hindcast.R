library(wham)
library(dplyr)
library(purrr)



# ---- settings ----
n.peels <- 7     # x
n.proj  <- 7      # y; set = n.peels so each peel yields forecast horizons 1:p
index.i <- 1        # BDCM column in agg_indices

# ---- base vs. ecov-on-recruitment pairs, from your naming convention ----
pairs <- list(              m  = c("m","mev"))

run_peels <- function(mod, n.peels){
  if(is.null(mod$peels)){
    ran <- unique(names(mod$env$par[mod$env$random]))
    mod$peels <- retro(mod, ran = ran, n.peels = n.peels, save.input = TRUE)
  }
  for(p in seq_along(mod$peels)) mod$peels[[p]]$wham_commit <- mod$wham_commit
  
  obs_catch <- mod$input$data$agg_catch          # n_years x 2 fleets
  ny <- nrow(obs_catch)
  
  for(p in 1:n.peels){
    withheld <- rowSums(obs_catch[(ny - p + 1):ny, , drop = FALSE])  # aggregate, length p
    mod$peels[[p]] <- project_wham(
      mod$peels[[p]],
      proj.opts = list(n.yrs = p, proj.catch = withheld)
    )
  }
  mod
}

mods <- purrr::map(mods, run_peels, n.peels = n.peels)

saveRDS(mods, "mods_hindcast_proj.RDS")
