#!/usr/bin/env Rscript
# Profile and merge stages, split from R/pipeline_stage.R (Kayoko Shioda, 11/19/26).
# Dispatch each stage with env vars set by submit_sickmix_pipeline.sh.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript R/02-profile_likelihood.R {profile|merge}")
stage <- args[[1]]
model_type <- Sys.getenv('model_type')
run_date <- Sys.getenv('run_date')
if (!nzchar(run_date)) stop('run_date must be set')
if (stage %in% c('profile','merge') && !model_type %in% c('naive','driven')) stop('model_type invalid')

if (stage == 'profile') {
  library(readr); library(deSolve); library(dplyr); library(readxl)
  library(fs); library(tibble); library(tidyr); library(stringr)
  source('./R/functions/load_functions.R')
  pull_env_vars(num.vars = c('start_yr', 'end_yr'))
  source('./R/load_parameters.R')
  if (model_type == 'naive') CM_sym_acute <- CM_sym_late <- CM_asym
  mle_file <- sprintf('./data/run/%s/mle/optim_output_%s__%syr_%s_%s.Rds',run_date,run_date,end_yr,model_type,cm_tag)
  mle <- readRDS(mle_file)
  # A nonzero MLE convergence code is recorded with each task, not fatal, so
  # one imperfect fit cannot halt the chain.
  mle_converged <- isTRUE(mle$convergence == 0)
  if (!mle_converged) warning('MLE has not converged (code ', mle$convergence, '): ', mle_file)
  paramests <- mle$par
  par_names <- names(paramests)  # required by ProfLike.R costfun
  beta_mle <- unname(mle$par_original_scale[['beta_0']])
  if (!is.finite(beta_mle) || beta_mle <= 0) stop('Invalid MLE beta_0')
  # Log-scale grid centered on MLE, spanning 0.35x to ~2.86x MLE.
  # Adjustable through BETA_LOG_HALF_WIDTH; reprofile if boundary reached.
  half_width <- as.numeric(Sys.getenv('BETA_LOG_HALF_WIDTH', '1.05'))
  n_grid <- as.integer(Sys.getenv('BETA_GRID_POINTS', '61'))
  if (!is.finite(half_width) || half_width <= 0 || n_grid < 7L) stop('Invalid grid settings')
  beta_grid <- exp(seq(log(beta_mle)-half_width, log(beta_mle)+half_width, length.out=n_grid))
  task <- as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID', '0'))
  if (is.na(task) || task < 1L || task > n_grid) stop('Invalid array task ',task)
  profiles <- ProfLike(params=paramests,
                       profindex=which(names(paramests)=='beta_0'),
                       costfun=costfun, times=time_from_0, data=inc_dat,
                       profparvals=log(beta_grid[task]))
  profiles$cm_expansion <- cm_expansion
  profiles$cm_set <- cm_set
  profiles$cm_tag <- cm_tag
  profiles$mle_converged <- mle_converged
  folder <- sprintf('./data/run/%s/profile_tasks/%s_%s',run_date,model_type,cm_tag)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  saveRDS(profiles,file.path(folder,sprintf('task_%03d.rds',task)))
  cat('Finished',model_type,cm_tag,'profile task',task,'beta=',beta_grid[task],'\n')

} else if (stage == 'merge') {
  source('./R/functions/load_functions.R')
  pull_env_vars(num.vars = 'end_yr')
  cm_expansion <- get_cm_expansion()
  cm_set <- get_cm_set()
  cm_tag <- get_cm_tag(cm_set, cm_expansion)
  mle_file <- sprintf('./data/run/%s/mle/optim_output_%s__%syr_%s_%s.Rds',run_date,run_date,end_yr,model_type,cm_tag)
  mle <- readRDS(mle_file)
  folder <- sprintf('./data/run/%s/profile_tasks/%s_%s',run_date,model_type,cm_tag)
  n_grid <- as.integer(Sys.getenv('BETA_GRID_POINTS', '61'))
  expected <- file.path(folder,sprintf('task_%03d.rds',seq_len(n_grid)))
  absent <- expected[!file.exists(expected)]
  if (length(absent)) stop('Missing profile tasks: ',paste(absent,collapse=', '))
  raw <- lapply(expected,readRDS)
  betas <- vapply(raw,function(z) as.numeric(z$profparvals)[1],numeric(1))
  fnvals <- vapply(raw,function(z) as.numeric(z$fnvals)[1],numeric(1))
  convergence <- vapply(raw,function(z) as.numeric(z$convergence)[1],numeric(1))
  transformed <- do.call(rbind,lapply(raw,function(z) as.numeric(z$paramestvals[1,])))
  colnames(transformed) <- names(mle$par)
  if (any(!is.finite(fnvals))) stop('Some profile tasks returned a non-finite NLL')
  # Nonzero convergence codes are recorded (profiles$convergence and
  # n_nonconverged in the output), not fatal.
  n_nonconverged <- sum(convergence != 0)
  if (n_nonconverged > 0) warning(n_nonconverged,' of ',length(convergence),' profile fits did not converge for ',
                                 model_type,' (',cm_tag,')')
  ord <- order(betas)
  betas <- betas[ord]; fnvals <- fnvals[ord]; convergence <- convergence[ord]
  transformed <- transformed[ord,,drop=FALSE]
  profiles <- as.data.frame(profile_orginal_scale(mat_trans=transformed))
  profiles$fnvals <- fnvals
  profiles$convergence <- convergence
  # 95% profile interval for beta_0 with the other three parameters refit at
  # each grid point: df = 1, a drop of 1.92 in the log-likelihood (Kayoko
  # agreed 11/19/26). PROFILE_CI_DF=4 restores the original cutoff.
  ci_df <- as.numeric(Sys.getenv('PROFILE_CI_DF', '1'))
  if (!ci_df %in% c(1,4)) stop('PROFILE_CI_DF must be 1 or 4')
  threshold <- mle$value + qchisq(0.95,df=ci_df)/2
  inside <- which(fnvals <= threshold)
  if (length(inside) < 2L || min(inside) == 1L || max(inside) == nrow(profiles)) {
    stop('95% profile CI reaches grid boundary or is unresolved for ',model_type,
         '. Increase BETA_LOG_HALF_WIDTH or BETA_GRID_POINTS and rerun profile stage.')
  }
  # A grid point clearly below the MLE means the MLE was not the optimum, and
  # a gap inside the interval means a jagged profile. Either needs a look
  # before the threshold and the interval ends are used.
  if (min(fnvals) < mle$value - 0.01) {
    stop('A profile point is ',round(mle$value-min(fnvals),3),' NLL units below the MLE for ',model_type,
         '; inspect the profile before NPI')
  }
  if (any(diff(inside) != 1L)) {
    stop('Profile points inside the 95% CI are not contiguous for ',model_type,'; inspect the profile before NPI')
  }
  # # Use MLE as point estimate, and profile end points for lower/upper.
  # point <- as.data.frame(as.list(mle$par_original_scale[c('beta_0','phi','amplitude','disperse_par')]))
  # Use the parameter combination with the minimum profile NLL, as in Billy's code.
  point <- profiles[which.min(profiles$fnvals),
                    c('beta_0','phi','amplitude','disperse_par'), drop=FALSE]
  boundaries <- profiles[c(min(inside),max(inside)),c('beta_0','phi','amplitude','disperse_par')]
  pt_est_ci95 <- rbind(point,boundaries)
  pt_est_ci95$type <- c('pt_est','lower','upper')
  if (pt_est_ci95$beta_0[2] >= pt_est_ci95$beta_0[1] ||
      pt_est_ci95$beta_0[3] <= pt_est_ci95$beta_0[1]) {
    stop('Profile CI does not bracket MLE; inspect fit and range before NPI')
  }
  out_dir <- sprintf('./data/run/%s/profiles',run_date)
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  output <- file.path(out_dir,sprintf('profiles_%s_%s_%s.rds',model_type,cm_tag,run_date))
  saveRDS(list(profiles=profiles,pt_est_ci95=pt_est_ci95,threshold=threshold,ci_df=ci_df,mle=mle$par_original_scale,cm_expansion=cm_expansion,cm_set=cm_set,cm_tag=cm_tag,
               n_nonconverged=n_nonconverged,mle_converged=isTRUE(mle$convergence == 0)),output)
  cat('Wrote', output, '\n'); print(pt_est_ci95)

} else stop('Unknown pipeline stage')
