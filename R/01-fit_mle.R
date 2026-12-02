################################################################################
#                                                                              #
#   PROJECT: NSF IHBEM SikMix Transmission Modeling (Rotavirus).               #
#                                                                              #
#  CODED BY: Kayoko Shioda                                                     #
#    E-MAIL: kshioda@bu.edu                                                    #
#                                                                              #
################################################################################

#setwd("~/Documents/GitHub/SickMix_AGE/") # do not run at HPC env
#------------------------------------------------------------------------------#
# requisites, should be muted at HPC
#------------------------------------------------------------------------------#
# start_yr=0
# end_yr=30
# model_type="driven"
# run_date = "20260219"

#------------------------------------------------------------------------------#
# reading functions
#------------------------------------------------------------------------------#

source("./R/functions/load_functions.R")


#------------------------------------------------------------------------------#
# Parameters pass from the outside for HPC run
#------------------------------------------------------------------------------#
pull_env_vars(num.vars = c("start_yr", "end_yr"), # from "helper_function.R"
              chr.vars = c( "model_type",  "run_date")
)
message("Running for ts starts at ", start_yr, " ends at ", end_yr, " date = ", run_date)
# START_ID picks a row of the starting-value table in R/mle_starts.R (default 1).
# MLE_MAXIT caps the function evaluations of each Nelder-Mead call (default
# 3000; set it low only for quick tests).
start_id <- as.integer(Sys.getenv("START_ID", "1"))
mle_maxit <- as.integer(Sys.getenv("MLE_MAXIT", "3000"))
if (is.na(start_id) || is.na(mle_maxit) || mle_maxit < 1) stop("START_ID and MLE_MAXIT must be integers")



#------------------------------------------------------------------------------#
# Load required packages  
#------------------------------------------------------------------------------#
library(readr)
library(deSolve);   
library(dplyr);    library(readxl); library(fs); library(tibble);
library(tidyr); library(stringr); 


#------------------------------------------------------------------------------#
# loading parameters
#------------------------------------------------------------------------------#
source("./R/load_parameters.R")

#------------------------------------------------------------------------------#
# last iteration's result / starting values
#------------------------------------------------------------------------------#


# Existing historical estimates are OPTIONAL starting values, never final fitted estimates.
# Supply START_MLE_FILE to warm-start from a particular previous MLE if desired.
# Fits in data/archive/ are no longer read: they predate the contact matrix
# fix, and whether they were present changed the start without any record.
# Otherwise the start is row START_ID of the table in R/mle_starts.R.
source("./R/mle_starts.R")
start_file <- Sys.getenv("START_MLE_FILE", "")
if (nzchar(start_file)) {
  if (!file.exists(start_file)) stop("START_MLE_FILE does not exist: ", start_file)
  last <- readRDS(start_file)$par_original_scale
  start_id <- 0L # a start read from a file is saved as start 00
} else {
  if (!start_id %in% mle_starts$start_id) stop("START_ID must be one of ", paste(mle_starts$start_id, collapse = ", "))
  last <- unlist(mle_starts[mle_starts$start_id == start_id, c("beta_0", "phi", "amplitude", "disperse_par")])
}
message("Start ", start_id, ": ", paste(names(last), signif(last, 7), sep = " = ", collapse = ", "))
last <- unlist(last[c("beta_0", "phi", "amplitude", "disperse_par")], use.names=TRUE)
stopifnot(all(is.finite(last)), last[["beta_0"]] > 0,
          last[["phi"]] > 0, last[["phi"]] < 1,
          last[["amplitude"]] > 0, last[["amplitude"]] < 0.25,
          last[["disperse_par"]] > 0)

# transform to logit/log scale from original scale
start_vals <- 
  c(
    'beta_0' = log(last[["beta_0"]] ) ,
    
    'phi' =logit(last[["phi"]]), 
    
    'amplitude' =logit(last[["amplitude"]]/0.25 ), 
    
    'disperse_par' =log(last[["disperse_par"]])
  )



#----------------------------------------------------------------------------------------------#
# MLE estimator
#----------------------------------------------------------------------------------------------#
# defining underlying matrices
if (model_type == "naive"){
   CM_sym_acute <- # index
     CM_sym_late <- # 1-week follow-up
     CM_asym # 2-week follow-up
}


# running model
# Nelder-Mead from the start, then once more from the first solution with a
# fresh simplex (a standard fix for a simplex that collapses early). Both
# calls are recorded below.
mle_t0 <- Sys.time()
# tic()
optim_pars <-  
  # run MLE just w/ prop asym
  optim(par = start_vals, # starting parameter values at transformed scale
        fn  = likl_function,  
        xstart =  start_compart, # start_compart,
        observed_incidence = inc_dat, # pre-vax period in baker et al: July 2001-Jun2006
        times = time_from_0,
        hessian = F,
        method = "Nelder-Mead",
        control = list(trace = 2, REPORT = 1, maxit = mle_maxit)
        # control = list(trace = 2, REPORT = 1, maxit = 10)
  ) 
# toc()
optim_pars_call1 <- optim_pars
optim_pars <-
  optim(par = optim_pars_call1$par, # restart from the first solution
        fn  = likl_function,
        xstart =  start_compart,
        observed_incidence = inc_dat,
        times = time_from_0,
        hessian = F,
        method = "Nelder-Mead",
        control = list(trace = 2, REPORT = 1, maxit = mle_maxit)
  )
mle_run_time_hours <- as.numeric(difftime(Sys.time(), mle_t0, units = "hours"))
print("successful optim")
print(optim_pars$convergence)
print(optim_pars$par)

print(optim_pars$value)



optim_pars$par_original_scale <- c(
  'beta_0' = exp(optim_pars$par[["beta_0"]]) ,
 
  'phi' =expit(optim_pars$par[["phi"]]), 

  'amplitude' =0.25*expit(optim_pars$par[["amplitude"]]), 
 
  'disperse_par' =exp(optim_pars$par[["disperse_par"]])
)

print(optim_pars$par_original_scale)


# convergence of both calls (0 = converged, 1 = maxit reached). A nonzero code
# is a warning, not an error, so one imperfect fit cannot stop the chain;
# 01b-select_mle.R reports it for every start.
optim_pars$calls <- data.frame(
  call = 1:2,
  convergence = c(optim_pars_call1$convergence, optim_pars$convergence),
  fn_evals = c(optim_pars_call1$counts[["function"]], optim_pars$counts[["function"]]),
  value = c(optim_pars_call1$value, optim_pars$value)
)
optim_pars$converged <- all(optim_pars$calls$convergence == 0)
if (!optim_pars$converged) {
  warning("Nelder-Mead did not converge for start ", start_id, ": codes ",
          paste(optim_pars$calls$convergence, collapse = ", "))
}
print(optim_pars$calls)
optim_pars$maxit <- mle_maxit
optim_pars$run_time_hours <- mle_run_time_hours
optim_pars$start_id <- start_id
optim_pars$start_original_scale <- last

optim_pars$start_compart <- start_compart

optim_pars$start_yr <- start_yr # starting yr of the ts
optim_pars$end_yr <- end_yr # ending yr of the ts
optim_pars$model_type <- model_type
optim_pars$cm_expansion <- cm_expansion # contact matrix expansion, from load_parameters.R
optim_pars$cm_set <- cm_set # contact matrix set (weighted or bootstrap)
optim_pars$cm_tag <- cm_tag # set and expansion label used in file names
optim_pars$round_sim <- as.logical(Sys.getenv("ROUND_SIM", "FALSE")) # simulated rates rounded in the likelihood?
optim_pars$run_date <- run_date


#----------------------------------------------------------------------------------------------#
# simulate comparmtne using the estimated parameters
#------------------------------------------------------------------------------#

# #tic()
out <-data.frame(ode(y = start_compart,
                     times = time_from_0,
                     func = naive_model,
                     parms = optim_pars$par_original_scale,
                     method ="vode",
                     verbose = FALSE)
)
# #toc() 

# column location of derivatives
derivative_cols <- 
(which(names(out) == "foi.60_up")+1):ncol(out)

# saving derivatives
derivatives <- 
  out %>% 
  select(time, 
         all_of(derivative_cols)
  )
colnames(derivatives) <-  out %>% select(time, M_0_11:R_60_up) %>% names


optim_pars$out <- out %>% select(-all_of(derivative_cols))
optim_pars$derivatives <- derivatives






#----------------------------------------------------------------------------------------------#
# Output estimates
#------------------------------------------------------------------------------#
# one file per start; 01b-select_mle.R copies the best to data/run/<run_date>/mle/
out_dir <- paste0("./data/run/", run_date, "/mle/starts")
if (!dir_exists(out_dir)) dir_create(out_dir)
file.name_out <- paste0(
  "./data/run/", run_date, "/mle/starts/optim_output_",
  run_date, "__",
  end_yr, "yr_",
  model_type, "_",
  cm_tag,
  sprintf("_start%02d", start_id),
  ".Rds"
)


saveRDS(optim_pars, file = file.name_out)
message("Wrote ", file.name_out)




