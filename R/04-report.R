#!/usr/bin/env Rscript
# Report stage, split from R/pipeline_stage.R (Kayoko Shioda, 11/19/26).
# Dispatch each stage with env vars set by submit_sickmix_pipeline.sh.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript R/04-report.R report")
stage <- args[[1]]
model_type <- Sys.getenv('model_type')
run_date <- Sys.getenv('run_date')
if (!nzchar(run_date)) stop('run_date must be set')

if (stage == 'report') {
  library(dplyr); library(tidyr); library(ggplot2); library(scales)
  source('./R/functions/load_functions.R')
  cm_expansion <- get_cm_expansion()
  cm_set <- get_cm_set()
  cm_tag <- get_cm_tag(cm_set, cm_expansion)
  get_npi <- function(model,kind) readRDS(sprintf('./data/run/%s/npi/npi_%s_%s_%s_%s.rds',run_date,model,cm_tag,kind,run_date))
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
  report_dir <- sprintf('./data/run/%s/report',run_date)
  dir.create(report_dir,recursive=TRUE,showWarnings=FALSE)
  write.csv(base,file.path(report_dir,paste0('npi_case_counts_point_',cm_tag,'.csv')),row.names=FALSE)
  for (stratum in c('under5','age5plus')) {
    select_age <- function(data) {
      if (stratum == 'under5') make_case_count_margin(data) |> filter(age_group=='0-4')
      else data |> filter(age_group=='60_up')
    }
    table <- rbind(select_age(base),select_age(lo),select_age(hi))
    fig <- plot_npi_impact(table,paste0('Estimated reduction in RVGE hospitalizations (',stratum,')'))
    ggsave(file.path(report_dir,paste0('npi_',stratum,'_',cm_tag,'.png')),fig$plot,width=11,height=5,dpi=200)
    write.csv(data.frame(cm_set=cm_set,cm_expansion=cm_expansion,fig$plot_ests),file.path(report_dir,paste0('npi_',stratum,'_',cm_tag,'.csv')),row.names=FALSE)
  }
  beta_data <- do.call(rbind,lapply(c('naive','driven'),function(m) {
    p <- readRDS(sprintf('./data/run/%s/profiles/profiles_%s_%s_%s.rds',run_date,m,cm_tag,run_date))$pt_est_ci95
    data.frame(model=m,cm_set=cm_set,cm_expansion=cm_expansion,p)
  }))
  write.csv(beta_data,file.path(report_dir,paste0('beta0_estimates_',cm_tag,'.csv')),row.names=FALSE)
  # Figure S2: observed vs simulated monthly rates by age. The line is the run
  # at the point estimate and the band spans the runs at the lower and upper
  # ends of the beta_0 interval (the pre-NPI trajectories saved by
  # 03-npi_scenarios.R). sim_incidence() needs the fixed parameters and
  # inc_dat is the fit target, both from load_parameters.R.
  library(readr); library(deSolve); library(readxl); library(fs); library(tibble); library(stringr)
  pull_env_vars(num.vars = c('start_yr','end_yr'))
  source('./R/load_parameters.R')
  traj <- function(model,kind) get_npi(model,kind)$out_pre_npi
  fig_s2 <- incidence_plot_naive_driven_ci(
    sim_data_naive=traj('naive','point_est'), sim_data_naive_up=traj('naive','right'), sim_data_naive_down=traj('naive','left'),
    sim_data_driven=traj('driven','point_est'), sim_data_driven_up=traj('driven','right'), sim_data_driven_down=traj('driven','left'),
    observed_data=inc_dat |> rename(agegrp4.x = age))
  ggsave(file.path(report_dir,paste0('fit_ci_',cm_tag,'.png')),fig_s2,width=10,height=12,dpi=200)
  cat('Reports saved under',report_dir,'\n')
} else stop('Unknown pipeline stage')
