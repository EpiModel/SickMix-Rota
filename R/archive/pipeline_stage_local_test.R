#!/usr/bin/env Rscript
# Dispatch each stage with env vars set by submit_sickmix_pipeline.sh.
stage <- "profile"
model_type <- "naive"
run_date <- "20261119_1yr_test"

if (stage == 'profile') {
  library(readr); library(deSolve); library(dplyr); library(readxl)
  library(fs); library(tibble); library(tidyr); library(stringr)
  source('./R/helper_functions.R'); source('./R/ProfLike.R')
  start_yr <- 0; end_yr <- 1
  source('./R/load_pars.R')
  if (model_type == 'naive') CM_sym_acute <- CM_sym_late <- CM_asym
  mle_file <- sprintf('./data/optim_outputs/optim_output_%s__1yr_%s.Rds',run_date,model_type)
  mle <- readRDS(mle_file)
  if (mle$convergence != 0) warning("MLE did not converge (expected for 1-year test)")
  paramests <- mle$par
  par_names <- names(paramests)  # required by ProfLike.R costfun
  beta_mle <- unname(mle$par_original_scale[['beta_0']])
  if (!is.finite(beta_mle) || beta_mle <= 0) stop('Invalid MLE beta_0')
  # Log-scale grid centered on MLE, spanning 0.35x to ~2.86x MLE.
  # Adjustable through BETA_LOG_HALF_WIDTH; reprofile if boundary reached.
  half_width <- as.numeric(Sys.getenv('BETA_LOG_HALF_WIDTH', '1.05'))
  n_grid <- 7L
  if (!is.finite(half_width) || half_width <= 0 || n_grid < 7L) stop('Invalid grid settings')
  beta_grid <- exp(seq(log(beta_mle)-half_width, log(beta_mle)+half_width, length.out=n_grid))
  task <- 4L
  if (is.na(task) || task < 1L || task > n_grid) stop('Invalid array task ',task)
  profiles <- ProfLike(params=paramests,
                       profindex=which(names(paramests)=='beta_0'),
                       costfun=costfun, times=time_from_0, data=inc_dat,
                       profparvals=log(beta_grid[task]))
  folder <- sprintf('./data/pipeline_runs/%s/profile_tasks/%s',run_date,model_type)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  saveRDS(profiles,file.path(folder,sprintf('task_%03d.rds',task)))
  cat('Finished',model_type,'profile task',task,'beta=',beta_grid[task],'\n')

} else if (stage == 'merge') {
  source('./R/helper_functions.R')
  mle_file <- sprintf('./data/optim_outputs/optim_output_%s__30yr_%s.Rds',run_date,model_type)
  mle <- readRDS(mle_file)
  folder <- sprintf('./data/pipeline_runs/%s/profile_tasks/%s',run_date,model_type)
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
  if (any(!is.finite(fnvals)) || any(convergence != 0)) stop('Some profile tasks failed optimization')
  ord <- order(betas)
  betas <- betas[ord]; fnvals <- fnvals[ord]; convergence <- convergence[ord]
  transformed <- transformed[ord,,drop=FALSE]
  profiles <- as.data.frame(profile_orginal_scale(mat_trans=transformed))
  profiles$fnvals <- fnvals
  profiles$convergence <- convergence
  threshold <- mle$value + qchisq(0.95,df=1)/2
  inside <- which(fnvals <= threshold)
  if (length(inside) < 2L || min(inside) == 1L || max(inside) == nrow(profiles)) {
    stop('95% profile CI reaches grid boundary or is unresolved for ',model_type,
         '. Increase BETA_LOG_HALF_WIDTH or BETA_GRID_POINTS and rerun profile stage.')
  }
  # Use MLE as point estimate, and profile end points for lower/upper.
  point <- as.data.frame(as.list(mle$par_original_scale[c('beta_0','phi','amplitude','disperse_par')]))
  boundaries <- profiles[c(min(inside),max(inside)),c('beta_0','phi','amplitude','disperse_par')]
  pt_est_ci95 <- rbind(point,boundaries)
  pt_est_ci95$type <- c('pt_est','lower','upper')
  if (pt_est_ci95$beta_0[2] >= pt_est_ci95$beta_0[1] ||
      pt_est_ci95$beta_0[3] <= pt_est_ci95$beta_0[1]) {
    stop('Profile CI does not bracket MLE; inspect fit and range before NPI')
  }
  out_dir <- './data/profiles_merge'
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  output <- file.path(out_dir,sprintf('profiles_%s_%s.rds',model_type,run_date))
  saveRDS(list(profiles=profiles,pt_est_ci95=pt_est_ci95,threshold=threshold,mle=mle$par_original_scale),output)
  cat('Wrote', output, '\n'); print(pt_est_ci95)

} else if (stage == 'report') {
  library(dplyr); library(tidyr); library(ggplot2); library(scales)
  source('./R/helper_functions.R')
  get_npi <- function(model,kind) readRDS(sprintf('./data/npi_simulate/npi_%s_%s_%s.rds',model,kind,run_date))
  build_cases <- function(kind) {
    d <- get_npi('driven',kind); n <- get_npi('naive',kind)
    stopifnot(identical(as.character(d$no_intervention$age_group), as.character(n$no_intervention$age_group)))
    data.frame(age_group=as.character(n$no_intervention$age_group),
      no_intervention_d=d$no_intervention$total_cases,
      q_all_d=d$quarantine_all$total_cases,
      q_sym_d=d$quarantine_sym$total_cases,
      infect_reduce_sym_0.5_d=d$infect_reduce_sym_0.5$total_cases,
      no_intervention_n=n$no_intervention$total_cases,
      q_all_n=n$quarantine_all$total_cases,
      q_sym_n=n$quarantine_sym$total_cases,
      infect_reduce_sym_0.5_n=n$infect_reduce_sym_0.5$total_cases)
  }
  base <- build_cases('point_est'); lo <- build_cases('left'); hi <- build_cases('right')
  report_dir <- sprintf('./data/pipeline_runs/%s/report',run_date)
  dir.create(report_dir,recursive=TRUE,showWarnings=FALSE)
  write.csv(base,file.path(report_dir,'npi_case_counts_point.csv'),row.names=FALSE)
  for (stratum in c('under5','age5plus')) {
    select_age <- function(data) {
      if (stratum == 'under5') make_case_count_margin(data) |> filter(age_group=='0-4')
      else data |> filter(age_group=='60_up')
    }
    table <- rbind(select_age(base),select_age(lo),select_age(hi))
    fig <- plot_npi_impact(table,paste0('Estimated reduction in RVGE hospitalizations (',stratum,')'))
    ggsave(file.path(report_dir,paste0('npi_',stratum,'.png')),fig$plot,width=11,height=5,dpi=200)
    write.csv(fig$plot_ests,file.path(report_dir,paste0('npi_',stratum,'.csv')),row.names=FALSE)
  }
  beta_data <- do.call(rbind,lapply(c('naive','driven'),function(m) {
    p <- readRDS(sprintf('./data/profiles_merge/profiles_%s_%s.rds',m,run_date))$pt_est_ci95
    data.frame(model=m,p)
  }))
  write.csv(beta_data,file.path(report_dir,'beta0_estimates.csv'),row.names=FALSE)
  cat('Reports saved under',report_dir,'\n')
} else stop('Unknown pipeline stage')
