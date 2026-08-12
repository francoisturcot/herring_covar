run_self_test_until_success <- function(fit_RDS,
                                        res_dir = "st",
                                        n_success = 10,
                                        conditional = TRUE,
                                        do_parallel = FALSE,
                                        n_cores = 1,
                                        seed_generator = function() sample.int(1e6, 1)) {
  # Create results directory if it doesn't exist
  if(!dir.exists(res_dir)) dir.create(res_dir, showWarnings = FALSE)
  
  # Initialize storage
  results <- list()
  successful_seeds <- integer(0)
  
  # Loop until we have n_success successful runs
  while(length(results) < n_success) {
    
    # Generate a new candidate seed
    seed <- seed_generator()
    message("Trying seed: ", seed)
    
    # Run self_test2() with try to capture errors
    out <- try(
      self_test2(fit_RDS = fit_RDS,
                 res_dir = res_dir,
                 n = 1,
                 seeds = seed,
                 conditional = conditional,
                 do_parallel = do_parallel,
                 n_cores = n_cores),
      silent = TRUE
    )
    
    # Handle run errors
    if(inherits(out, "try-error")) {
      message("Seed ", seed, " failed (try-error). Retrying with a new seed.")
      next
    }
    
    # Handle internal failures (no valid obj returned)
    if(!is.null(out$self_test_results[[1]]$obj) && !is.na(out$self_test_results[[1]]$obj)) {
      results[[length(results) + 1]] <- out$self_test_results[[1]]
      successful_seeds <- c(successful_seeds, seed)
      message("Seed ", seed, " succeeded. Total successful: ", length(results))
    } else {
      message("Seed ", seed, " failed internally (no valid obj). Retrying.")
    }
  }
  
  # Return all successful results and seeds
  return(list(successful_results = results,
              successful_seeds = successful_seeds))
}


self_test2  <- function (fit_RDS = NULL, n = 10, seeds = NULL, which_seeds = NULL, 
                         conditional = TRUE, map_change = NULL, do_parallel = TRUE, 
                         n_cores = NULL, res_dir = NULL, wham_location = NULL, test_dir = NULL, 
                         save_inputs = FALSE) 
{
  if (is.null(fit_RDS)) 
    stop("Provide fit_RDS, an RDS file name for a fitted WHAM model.")
  if (!is.null(res_dir)) {
    message("res_dir is provided, so self test files will be saved to ", 
            res_dir, ". \n")
  }
  if (is.null(which_seeds)) 
    which_seeds <- 1:n
  is_snowfall <- require("snowfall")
  is_parallel <- require("parallel")
  mod <- readRDS(fit_RDS)
  sim_type <- "sim"
  if (conditional) 
    sim_type <- "cond_sim"
  if (is.null(seeds)) {
    set.seed(8675309)
    seeds <- sample(0:1e+09, n)
  }
  if (!all(which_seeds %in% 1:length(seeds))) 
    stop("some of which_seeds are outside 1 to n.")
  if (do_parallel) {
    if (is_snowfall & is_parallel) {
      if (is.null(n_cores)) 
        n_cores <- parallel::detectCores()/2
      if (!is.null(res_dir)) 
        snowfall::sfInit(parallel = TRUE, cpus = n_cores, 
                         slaveOutfile = file.path(res_dir, "self_test_log.txt"))
      snowfall::sfExportAll()
      sim_res <- snowfall::sfLapply(which_seeds, function(i) {
        if (is.null(test_dir)) 
          library(wham, lib.loc = wham_location)
        else pkgload::load_all(test_dir)
        fit <- readRDS(fit_RDS)
        sim_input <- fit$input
        sim_input$par <- fit$parList
        sim_input$data$do_SPR_BRPs[] <- 0
        sim_input$random <- NULL
        if (conditional) {
          temp <- grep(glob2rx("do_simulate_*_re"), 
                       names(sim_input$data), value = TRUE)
          sim_input$data[temp] <- rep(list(0), length(temp))
        }
        if (!is.null(map_change)) 
          sim_input$map[names(map_change)] <- map_change
        sim_mod <- fit_wham(sim_input, do.fit = FALSE, 
                            do.brps = FALSE, MakeADFun.silent = TRUE)
        set.seed(seeds[i])
        sim_input$data <- sim_mod$simulate(complete = TRUE)
        sim_input$random <- fit$input$random
        
        x <- tryCatch(fit_wham(sim_input, do.sdrep = FALSE, 
                               do.retro = FALSE, do.osa = FALSE, do.brps = FALSE, 
                               MakeADFun.silent = TRUE),error = function(e) e)
        out <- list(obj = NA, par = rep(NA, length(sim_mod$par)), 
                    grad = rep(NA, length(sim_mod$par)), SSB = matrix(NA, 
                                                                      NROW(sim_mod$rep$SSB), NCOL(sim_mod$rep$SSB)), 
                    F = rep(NA, length(sim_mod$rep$log_F_tot)), 
                    NAA = array(NA, dim = dim(sim_mod$rep$NAA)))
        
        if (is.list(x) && !is.null(x$opt)) {
          #if (!is.null(x$opt)) {
          out$obj <- x$opt$obj
          out$par <- x$opt$par
          out$grad <- x$final_gradient
          out$SSB <- x$rep$SSB
          out$F <- exp(x$rep$log_F_tot)
          out$NAA <- x$rep$NAA
        }
        out$seed <- seeds[i]
        if (!is.null(res_dir)) {
          if (save_inputs) 
            saveRDS(sim_input, file.path(res_dir, paste0(sim_type, 
                                                         "_input_", i, ".RDS")))
          saveRDS(out, file.path(res_dir, paste0(sim_type, 
                                                 "_", i, ".RDS")))
        }
        return(out)
      })
      snowfall::sfStop()
    }
    else stop("To do self test fits in parallel, install the snowfall and parallel packages. Otherwise, set do_parallel = FALSE.")
  }
  else {
    if (!(is_snowfall & is_parallel)) 
      message("If snowfall and parallel packages are installed, self test can be fit in parallel. \n")
    sim_res <- list()
    for (i in 1:length(which_seeds)) {
      fit <- readRDS(fit_RDS)
      sim_input <- fit$input
      sim_input$par <- fit$parList
      sim_input$data$do_SPR_BRPs[] <- 0
      sim_input$random <- NULL
      if (conditional) {
        temp <- grep(glob2rx("do_simulate_*_re"), names(sim_input$data), 
                     value = TRUE)
        sim_input$data[temp] <- rep(list(0), length(temp))
      }
      if (!is.null(map_change)) 
        sim_input$map[names(map_change)] <- map_change
      sim_mod <- fit_wham(sim_input, do.fit = FALSE, do.brps = FALSE, 
                          MakeADFun.silent = TRUE)
      set.seed(seeds[i])
      sim_input$data <- sim_mod$simulate(complete = TRUE)
      sim_input$random <- fit$input$random
      
      x <- tryCatch(fit_wham(sim_input, do.sdrep = FALSE, do.retro = FALSE, 
                             do.osa = FALSE, do.brps = FALSE, MakeADFun.silent = TRUE),error = function(e) e)
      
      out <- list(obj = NA, par = rep(NA, length(sim_mod$par)), 
                  grad = rep(NA, length(sim_mod$par)), SSB = matrix(NA, 
                                                                    NROW(sim_mod$rep$SSB), NCOL(sim_mod$rep$SSB)), 
                  F = rep(NA, length(sim_mod$rep$log_F_tot)), 
                  NAA = array(NA, dim = dim(sim_mod$rep$NAA)))
      
      if (is.list(x) && !is.null(x$opt)) {
        out$obj <- x$opt$obj
        out$par <- x$opt$par
        out$grad <- x$final_gradient
        out$SSB <- x$rep$SSB
        out$F <- exp(x$rep$log_F_tot)
        out$NAA <- x$rep$NAA
      }
      out$seed <- seeds[i]
      sim_res[[i]] <- out
      if (!is.null(res_dir)) {
        if (save_inputs) 
          saveRDS(sim_input, file.path(res_dir, paste0(sim_type, 
                                                       "_input_", i, ".RDS")))
        saveRDS(out, file.path(res_dir, paste0(sim_type, 
                                               "_", i, ".RDS")))
      }
    }
  }
  return(list(self_test_results = sim_res, seeds = seeds))
}

check_hessian <- function(mod, ret = FALSE) {
  
  res <- list()
  
  # --- optimizer diagnostics ---
  res$convergence <- mod$opt$convergence
  res$maxgr <- max(abs(mod$final_gradient))
  res$maxgr_par <- names(mod$par)[which.max(abs(mod$final_gradient))]
  
  # --- messages ---
  if (res$convergence == 0) {
    message("stats:nlminb thinks the model has converged: mod$opt$convergence == 0\n")
  } else {
    message("stats:nlminb thinks the model has NOT converged: mod$opt$convergence != 0\n")
  }
  
  message("Maximum gradient component: ",
          formatC(res$maxgr, format = "e", digits = 2), "\n")
  message("Max gradient parameter: ", res$maxgr_par, "\n")
  
  # --- sdreport / Hessian diagnostics ---
  res$sdrep_ok <- FALSE
  res$hessian_ok <- FALSE
  
  if ("sdrep" %in% names(mod)) {
    
    res$sdrep_ok <- isTRUE(mod$is_sdrep)
    res$na_sdrep <- mod$na_sdrep
    
    if (res$sdrep_ok && !res$na_sdrep) {
      
      # try to access pdHess safely
      hess_flag <- tryCatch({
        mod$sdrep$pdHess
      }, error = function(e) NA)
      
      res$hessian_ok <- isTRUE(hess_flag)
      
      if (res$hessian_ok) {
        message("TMB: Hessian appears invertible (pdHess == TRUE)\n")
      } else {
        message("TMB: Hessian not positive definite / not invertible\n")
      }
      
    } else {
      message("TMB: sdreport() failed or Hessian not invertible\n")
      res$hessian_ok <- FALSE
    }
    
  } else {
    message("TMB: sdreport() was not performed for this model\n")
  }
  
  # --- return if requested ---
  if (ret) return(res)
}