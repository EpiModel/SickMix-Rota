#!/usr/bin/env Rscript
# Point-estimate summary of an MLE and NPI run. Runs after 01b-select_mle.R
# and 03-npi_scenarios.R with EST_SOURCE=mle. For every model and contact
# matrix set and expansion it finds (cm_combos in R/functions/utils.R), it
# writes to data/run/<run_date>/summary/:
#   mle_estimates_<run_date>.csv   fitted parameters, NLL, and convergence
#   npi_reductions_<run_date>.csv  percent reduction in hospitalizations by
#                                  NPI scenario, under 5 and 5+ (point
#                                  estimates, same definitions as 04-report.R)
#   fit_<cm_tag>_<run_date>.png    observed vs simulated monthly rates by age,
#                                  naive and dynamic models (.pdf where ragg
#                                  is not installed, as on the HPC)
#   equilibrium_<run_date>.csv     simulated hospitalizations by age in the
#                                  last two simulated seasons and their ratio,
#                                  flagged when it differs from 1 by over 2%,
#                                  and the largest change of any season of
#                                  the fit window from the last
# The simulated series ends with the fit window, so the last season is the
# model's July 2005 to June 2006 and the one before is July 2004 to June 2005.
# A missing model, set, or expansion is reported, not fatal. Env vars: run_date,
# start_yr, end_yr.

suppressPackageStartupMessages({
  library(readr); library(deSolve); library(dplyr); library(readxl)
  library(fs); library(tibble); library(tidyr); library(stringr)
  library(ggplot2); library(scales)
})
options(dplyr.summarise.inform = FALSE)
source("./R/functions/load_functions.R")
pull_env_vars(num.vars = c("start_yr", "end_yr"), chr.vars = "run_date")
# sim_incidence() reads the fixed parameters, and inc_dat is the fit target
source("./R/load_parameters.R")

run_dir <- sprintf("./data/run/%s", run_date)
out_dir <- file.path(run_dir, "summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

combos <- merge(data.frame(model = c("naive", "driven")), cm_combos, sort = FALSE)
combos <- combos[order(match(combos$model, c("naive", "driven")), match(combos$cm_tag, cm_combos$cm_tag)), ]
mle_file <- function(m, e) sprintf("%s/mle/optim_output_%s__%syr_%s_%s.Rds", run_dir, run_date, end_yr, m, e)
npi_file <- function(m, e) sprintf("%s/npi/npi_%s_%s_mle_%s.rds", run_dir, m, e, run_date)
key <- function(m, e) paste(m, e, sep = "_")


#------------------------------------------------------------------------------#
# (a) fitted parameters and NLL
#------------------------------------------------------------------------------#
fits <- list()
est_rows <- list()
for (i in seq_len(nrow(combos))) {
  m <- combos$model[i]; e <- combos$cm_tag[i]
  if (!file.exists(mle_file(m, e))) {
    message("No selected MLE for ", m, " / ", e)
    est_rows[[i]] <- data.frame(model = m, cm_set = combos$cm_set[i], cm_expansion = combos$cm_expansion[i], status = "missing")
    next
  }
  fit <- readRDS(mle_file(m, e))
  fits[[key(m, e)]] <- fit
  est_rows[[i]] <- data.frame(
    model = m, cm_set = combos$cm_set[i], cm_expansion = combos$cm_expansion[i], status = "ok", end_yr = end_yr,
    beta_0 = fit$par_original_scale[["beta_0"]],
    phi = fit$par_original_scale[["phi"]],
    amplitude = fit$par_original_scale[["amplitude"]],
    disperse_par = fit$par_original_scale[["disperse_par"]],
    nll = fit$value,
    converged = fit$converged,
    convergence_call1 = fit$calls$convergence[1],
    convergence_call2 = fit$calls$convergence[2],
    fn_evals_call1 = fit$calls$fn_evals[1],
    fn_evals_call2 = fit$calls$fn_evals[2],
    selected_start = fit$selection$start_id,
    n_starts_found = fit$selection$n_starts_found,
    n_starts_expected = fit$selection$n_starts_expected,
    run_time_hours = fit$run_time_hours
  )
}
mle_estimates <- bind_rows(est_rows)
write.csv(mle_estimates, file.path(out_dir, sprintf("mle_estimates_%s.csv", run_date)), row.names = FALSE)
print(mle_estimates)


#------------------------------------------------------------------------------#
# (b) NPI percent reductions, point estimates
#------------------------------------------------------------------------------#
scenario_labels <- c(quarantine_all = "Quarantine and Isolation",
                     quarantine_sym = "Isolation",
                     infect_reduce_sym_0.5 = "50% infectiousness reduction")
npi_rows <- list()
for (i in seq_len(nrow(combos))) {
  m <- combos$model[i]; e <- combos$cm_tag[i]
  if (!file.exists(npi_file(m, e))) {
    message("No NPI output for ", m, " / ", e)
    next
  }
  npi <- readRDS(npi_file(m, e))
  cases <- data.frame(
    age_group = as.character(npi$no_intervention$age_group),
    no_intervention = npi$no_intervention$total_cases,
    quarantine_all = npi$quarantine_all$total_cases,
    quarantine_sym = npi$quarantine_sym$total_cases,
    infect_reduce_sym_0.5 = npi$infect_reduce_sym_0.5$total_cases
  )
  # strata as in 04-report.R: the 0-4 margin and the 60_up (5+) group
  strata <- bind_rows(
    make_case_count_margin(cases) |> filter(age_group == "0-4") |>
      mutate(age_group = as.character(age_group), stratum = "under5"),
    cases |> filter(age_group == "60_up") |> mutate(stratum = "age5plus")
  )
  npi_rows[[length(npi_rows) + 1]] <- strata |>
    pivot_longer(cols = all_of(names(scenario_labels)), names_to = "scenario", values_to = "cases_scenario") |>
    mutate(model = m, cm_set = combos$cm_set[i], cm_expansion = combos$cm_expansion[i],
           scenario_label = unname(scenario_labels[scenario]),
           cases_no_npi = no_intervention,
           pct_reduction = 100 * (no_intervention - cases_scenario) / no_intervention,
           # NPI timing (03-npi_scenarios.R); outputs that predate it used the July 1 start
           npi_timing = npi$npi_timing %||% "july",
           npi_start_season_day = npi$npi_start_season_day %||% 1,
           peak_season_day = npi$peak_season_day %||% NA_real_,
           npi_window_days = npi$npi_window_days %||% NA_real_) |>
    select(model, cm_set, cm_expansion, stratum, scenario, scenario_label, cases_no_npi, cases_scenario, pct_reduction,
           npi_timing, npi_start_season_day, peak_season_day, npi_window_days)
}
if (length(npi_rows)) {
  npi_reductions <- bind_rows(npi_rows)
  write.csv(npi_reductions, file.path(out_dir, sprintf("npi_reductions_%s.csv", run_date)), row.names = FALSE)
  print(as.data.frame(npi_reductions))
} else {
  warning("No NPI outputs found under ", file.path(run_dir, "npi"))
}


#------------------------------------------------------------------------------#
# (c) fit plots, observed vs simulated monthly rates by age
#------------------------------------------------------------------------------#
# incidence_plot_naive_driven_ci() draws a band between its up and down runs;
# with point estimates only, all three runs are the MLE and the band is empty.
obs <- inc_dat |> rename(agegrp4.x = age)
for (e in cm_combos$cm_tag) {
  fn <- fits[[key("naive", e)]]; fd <- fits[[key("driven", e)]]
  if (is.null(fn) || is.null(fd)) {
    message("Skipping the fit plot for ", e, ": needs both models")
    next
  }
  p <- incidence_plot_naive_driven_ci(
    sim_data_naive = fn$out, sim_data_naive_up = fn$out, sim_data_naive_down = fn$out,
    sim_data_driven = fd$out, sim_data_driven_up = fd$out, sim_data_driven_down = fd$out,
    observed_data = obs
  ) +
    labs(title = paste0("MLE fit, ", cm_combos$cm_set[cm_combos$cm_tag == e], " contact matrices, ",
                        cm_combos$cm_expansion[cm_combos$cm_tag == e], " expansion"),
         subtitle = paste0("Run ", run_date, "; point estimates, no interval"))
  # PNG through ragg where it is installed (locally); PDF on the HPC, whose
  # compute nodes lack the FreeType headers ragg needs to build.
  if (requireNamespace("ragg", quietly = TRUE)) {
    fig_file <- file.path(out_dir, sprintf("fit_%s_%s.png", e, run_date))
    ggsave(fig_file, p, width = 10, height = 12, dpi = 200, device = ragg::agg_png)
  } else {
    fig_file <- file.path(out_dir, sprintf("fit_%s_%s.pdf", e, run_date))
    ggsave(fig_file, p, width = 10, height = 12, device = "pdf")
  }
  message("Wrote ", fig_file)
}


#------------------------------------------------------------------------------#
# (d) equilibrium check, last two simulated seasons
#------------------------------------------------------------------------------#
eq_rows <- list()
for (k in names(fits)) {
  fit <- fits[[k]]
  # fits from before CM_SET existed are all from the weighted matrices
  eq_set <- if (is.null(fit$cm_set)) "weighted" else fit$cm_set
  monthly <- sim_incidence(out = fit$out)$monthly # the partial last month is already dropped
  last_month <- max(monthly$month)
  # seasons of the five-year fit window, numbered back from the last (1 = last)
  season <- monthly |>
    filter(month > last_month - 60) |>
    mutate(seasons_back = (last_month - month) %/% 12 + 1,
           age_group = as.character(age_group))
  by_season <- bind_rows(
    season |> group_by(seasons_back, age_group) |> summarize(hosp = sum(monthly_incidence)),
    season |> filter(age_group != "60_up") |> group_by(seasons_back) |>
      summarize(hosp = sum(monthly_incidence)) |> mutate(age_group = "0-4")
  )
  # also report the largest change of any fit-window season from the last,
  # which shows a slow transient that the last two seasons can miss
  by_age <- by_season |>
    group_by(age_group) |>
    summarize(hosp_previous_season = hosp[seasons_back == 2],
              hosp_last_season = hosp[seasons_back == 1],
              max_dev_fit_window = max(abs(hosp / hosp[seasons_back == 1] - 1))) |>
    mutate(model = fit$model_type, cm_set = eq_set, cm_expansion = fit$cm_expansion,
           ratio = hosp_last_season / hosp_previous_season,
           flag_over_2pct = abs(ratio - 1) > 0.02) |>
    select(model, cm_set, cm_expansion, age_group, hosp_previous_season, hosp_last_season, ratio,
           flag_over_2pct, max_dev_fit_window)
  by_age <- by_age[match(c("0_11", "12_23", "24_35", "36_47", "48_59", "60_up", "0-4"), by_age$age_group), ]
  eq_rows[[k]] <- by_age
}
if (length(eq_rows)) {
  equilibrium <- bind_rows(eq_rows)
  write.csv(equilibrium, file.path(out_dir, sprintf("equilibrium_%s.csv", run_date)), row.names = FALSE)
  print(as.data.frame(equilibrium))
  if (any(equilibrium$flag_over_2pct)) {
    warning("Simulated hospitalizations change by more than 2% between the last two seasons for: ",
            paste(unique(with(equilibrium[equilibrium$flag_over_2pct, ], paste(model, cm_set, cm_expansion, age_group))),
                  collapse = "; "))
  }
}

message("Summary written to ", out_dir)
