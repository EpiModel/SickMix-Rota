#setwd("~/Documents/GitHub/SickMix_AGE/")

# Parameters injected by the automated pipeline.
model_type <- Sys.getenv("model_type")
est_type <- Sys.getenv("est_type")
run_date <- Sys.getenv("run_date")
# EST_SOURCE=profile (default) takes the estimate from the profile merge (02).
# EST_SOURCE=mle takes the point estimate of the selected MLE (01b) and skips
# the profile likelihood, so only est_type=point_est applies.
est_source <- Sys.getenv("EST_SOURCE", "profile")
if (!est_source %in% c("profile", "mle")) stop("EST_SOURCE must be 'profile' or 'mle'")
if (est_source == "mle" && !nzchar(est_type)) est_type <- "point_est"
if (!model_type %in% c("naive", "driven")) stop("Invalid model_type")
if (!est_type %in% c("point_est", "left", "right")) stop("Invalid est_type")
if (est_source == "mle" && est_type != "point_est") stop("EST_SOURCE=mle has only a point estimate; use est_type=point_est")
if (!nzchar(run_date)) stop("run_date unset")
# NPI timing (agreed with Kayoko, 11/19/26). NPI_TIMING=peak (default) starts
# the NPIs NPI_DAYS_BEFORE_PEAK days (default 14) before the peak of daily
# under-5 hospitalizations in the model's own no-NPI season, and counts cases
# over the first NPI_WINDOW_DAYS days (default 29, the length of the original
# window). NPI_TIMING=july is the original analysis: start at model July 1,
# right after the fit window, near the seasonal low; it uses the original
# monthly count unless NPI_WINDOW_DAYS is set.
npi_timing <- Sys.getenv("NPI_TIMING", "peak")
if (!npi_timing %in% c("peak", "july")) stop("NPI_TIMING must be 'peak' or 'july'")
days_before_peak <- as.numeric(Sys.getenv("NPI_DAYS_BEFORE_PEAK", "14"))
npi_window_days <- Sys.getenv("NPI_WINDOW_DAYS", if (npi_timing == "peak") "29" else "")
npi_window_days <- if (nzchar(npi_window_days)) as.numeric(npi_window_days) else NULL
if (is.na(days_before_peak) || days_before_peak < 0) stop("NPI_DAYS_BEFORE_PEAK must be a number >= 0")
if (!is.null(npi_window_days) && (is.na(npi_window_days) || npi_window_days < 1)) stop("NPI_WINDOW_DAYS must be a number >= 1")

library(deSolve); library(data.table); library(dplyr); library(readxl)
library(fs); library(tibble); library(tidyr); library(stringr)
library(lubridate); library(scales)
source("./R/functions/load_functions.R")
cm_expansion <- get_cm_expansion()
cm_set <- get_cm_set()
cm_tag <- get_cm_tag(cm_set, cm_expansion)
# same env vars as 01-fit_mle.R, so one setting controls the horizon
pull_env_vars(num.vars = c("start_yr", "end_yr"))
if (est_source == "profile") {
  profile_file <- sprintf("./data/run/%s/profiles/profiles_%s_%s_%s.rds", run_date, model_type, cm_tag, run_date)
  summary <- readRDS(profile_file)$pt_est_ci95
  row_type <- switch(est_type, point_est="pt_est", left="lower", right="upper")
  est <- summary |> dplyr::filter(type == row_type) |>
    dplyr::select(beta_0, phi, amplitude, disperse_par)
  if (nrow(est) != 1L) stop("Expected exactly one profile estimate in ", profile_file)
  est <- unlist(est[1,], use.names=TRUE)
} else {
  mle_file <- sprintf("./data/run/%s/mle/optim_output_%s__%syr_%s_%s.Rds", run_date, run_date, end_yr, model_type, cm_tag)
  est <- readRDS(mle_file)$par_original_scale[c("beta_0", "phi", "amplitude", "disperse_par")]
}
print(est)
# output file tag: est_type for profile estimates, "mle" for the MLE point estimate
est_tag <- if (est_source == "mle") "mle" else est_type

#------------------------------------------------------------------------------#
# Pre-intervention period 
#------------------------------------------------------------------------------#
# start_yr and end_yr are read from env vars above, as in 01-fit_mle.R

#------------------------------------------------------------------------------#
# loading parameters
#------------------------------------------------------------------------------#
source("./R/load_parameters.R")


#------------------------------------------------------------------------------#
# simulate pre intervention transmission 
#------------------------------------------------------------------------------#
# defining underlying matrices
if (model_type == "naive"){
  CM_sym_acute <- # index
    CM_sym_late <- # 1-week follow-up
    CM_asym # 2-week follow-up
}


  # pars_k <- as.numeric(mat_orig[k, ])
  # names(pars_k) <- colnames(mat_orig)


out_pre_npi <- data.frame(ode(
   y = start_compart,
   times = time_from_0, 
   func = naive_model,
   parms = est[1:4],
   method = "vode",
   verbose = FALSE
   ))
  
# compartment at last time step
last_pre_intervention <- unlist(tail(out_pre_npi %>% select(M_0_11:R_60_up),
                                     1), use.names = TRUE)

# post intervention time vector
post_intervetnion_all_t <- npi_all_time(pre_vax_optim_last_t = max(time_from_0)) 


# NPI analysis 
if (model_type == "naive"){
    CM_sym_acute <- # index
      CM_sym_late <- # 1-week follow-up
      CM_asym # 2-week follow-up
}

## no NPI
no_intervention <-
    post_intervention_run_model(last_compart_pre_intervention = last_pre_intervention,
                                par_original_scale = est[1:4],
                                npi_t = post_intervetnion_all_t,
                                window_days = npi_window_days)

## NPI start. The season simulated above runs from model July 1 with no NPI.
## For NPI_TIMING=peak, find its peak day of under-5 hospitalizations, move the
## start to NPI_DAYS_BEFORE_PEAK days earlier, and rerun the no-NPI baseline
## from the state on that day, so every scenario starts from the same state.
season_start_t <- min(post_intervetnion_all_t)
npi_start_t <- season_start_t
peak_t <- NA_real_
if (npi_timing == "peak") {
  daily_u5_no_npi <- sim_incidence(no_intervention$out_post_intervention)$daily %>%
    filter(age_group != "60_up") %>%
    group_by(day) %>%
    summarize(incidence = sum(incidence), .groups = "drop")
  peak_t <- daily_u5_no_npi$day[which.max(daily_u5_no_npi$incidence)] - 1 # sim_incidence sets day = time + 1
  npi_start_t <- peak_t - days_before_peak
  if (npi_start_t <= season_start_t) stop("The NPI start falls before the simulated season: peak at model day ", peak_t)
  last_pre_intervention <- unlist(no_intervention$out_post_intervention %>%
                                    filter(time == npi_start_t - 1) %>%
                                    select(M_0_11:R_60_up), use.names = TRUE)
  post_intervetnion_all_t <- npi_all_time(pre_vax_optim_last_t = npi_start_t - 1)
  no_intervention <-
    post_intervention_run_model(last_compart_pre_intervention = last_pre_intervention,
                                par_original_scale = est[1:4],
                                npi_t = post_intervetnion_all_t,
                                window_days = npi_window_days)
}
# day of the season the NPI starts and peaks (1 = model July 1)
npi_start_season_day <- npi_start_t - season_start_t + 1
peak_season_day <- peak_t - season_start_t + 1
message("NPI timing: ", npi_timing, "; starts on season day ", npi_start_season_day,
        if (npi_timing == "peak") paste0(" (peak on day ", peak_season_day, ")") else "",
        "; window ", if (is.null(npi_window_days)) "original monthly count" else paste(npi_window_days, "days"))
## quarantine
### quarantine for symptomatically infected (acutely+late) populations
rm(CM_asym, CM_sym_late, CM_sym_acute)
if (model_type == "naive"){
    CM_sym_acute <- CM_sym_late <- CM_asym <- CM_asym_daycare
  } else{
    CM_sym_acute <- CM_sym_acute_daycare; CM_sym_late <- CM_sym_late_daycare; CM_asym <- CM_asym_daycare
  }
quarantine_all <- 
  post_intervention_run_model(last_compart_pre_intervention = last_pre_intervention,
                              par_original_scale = est[1:4], 
                              npi_t = post_intervetnion_all_t,
                              window_days = npi_window_days)



  
## quarantine for symptomatically infected (acutely+late) populations
source("./R/load_parameters.R")
if (model_type == "naive"){
    ## define baseline contact rate of naive model
    CM_sym_acute <- CM_sym_late <- CM_asym
    ## change the contact rates under 5 to contact with household members at home, for sym; leaving asym as-is
    CM_sym_acute <- CM_sym_late <- CM_asym_daycare
  }else{
    CM_sym_acute <- CM_sym_acute_daycare; CM_sym_late <- CM_sym_late_daycare
  }
  
quarantine_sym <- 
  post_intervention_run_model(last_compart_pre_intervention = last_pre_intervention,
                              par_original_scale = est[1:4], 
                              npi_t = post_intervetnion_all_t,
                              window_days = npi_window_days)
  
## reduce infectiousness for sym infected, 50% reduction
source("./R/load_parameters.R")
if (model_type == "naive"){
    CM_sym_acute <- # index
      CM_sym_late <- # 1-week follow-up
      CM_asym # 2-week follow-up
}


intervention_scaler_sym <- 0.5
infect_reduce_sym_0.5 <- 
  post_intervention_run_model(last_compart_pre_intervention = last_pre_intervention,
                              par_original_scale = est[1:4], 
                              npi_t = post_intervetnion_all_t,
                              window_days = npi_window_days)


#------------------------------------------------------------------------------#
# check daily incidence
#------------------------------------------------------------------------------#

calc_daily_0_59_incidence <- function(x) {
  x$sim_incidence_post_intervention$daily %>%
    filter(age_group %in% c("0_11", "12_23", "24_35", "36_47", "48_59")) %>%
    group_by(day) %>%
    summarize(
      incidence_0_59 = sum(incidence, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(day_post_intervention = day - min(day) + 1)
}

daily_0_59_incidence_no_npi <- 
  no_intervention %>%
  calc_daily_0_59_incidence()


daily_0_59_incidence_quarantine_all <- 
  quarantine_all %>%
  calc_daily_0_59_incidence()

daily_0_59_incidence_quarantine_sym <- 
  quarantine_sym %>%
  calc_daily_0_59_incidence()

daily_0_59_incidence_infect_reduce_sym_0.5 <- 
  infect_reduce_sym_0.5 %>%
  calc_daily_0_59_incidence()


scenario_list <- list(
  "No NPI" = daily_0_59_incidence_no_npi,
  "Quarantine all" = daily_0_59_incidence_quarantine_all,
  "Quarantine symptomatic" = daily_0_59_incidence_quarantine_sym,
  "Reduce symptomatic infectiousness by 50%" = daily_0_59_incidence_infect_reduce_sym_0.5
)

x <- scenario_list[[1]]$day_post_intervention

# write the diagnostic plot to a per-job PDF instead of ./Rplots.pdf, which
# every NPI job used to overwrite
plot_file <- sprintf("./data/run/%s/npi/npi_daily_%s_%s_%s_%s.pdf", run_date, model_type, cm_tag, est_tag, run_date)
if (!dir.exists(dirname(plot_file))) dir.create(dirname(plot_file), recursive = TRUE)
pdf(plot_file, width = 8, height = 6)

plot(
  x,
  scenario_list[[1]]$incidence_0_59,
  type = "l",
  lty = 1,
  lwd = 2,
  xlab = "Day post-intervention",
  ylab = "Daily incidence, 0–59 months",
  main = "Daily 0–59 Month Incidence by Scenario",
  ylim = c(0, 0.1)   # trim incidence above 0.1
)

for (i in 2:length(scenario_list)) {
  lines(
    x,
    scenario_list[[i]]$incidence_0_59,
    lty = i,
    lwd = 2
  )
}

legend(
  "topleft",   # move legend to left
  legend = names(scenario_list),
  lty = seq_along(scenario_list),
  lwd = 2,
  bty = "n",
  cex = 0.85
)
dev.off()




out <- 
  list(
    no_intervention = no_intervention$sim_incidence_post_intervention$cases_counts,
    quarantine_all = quarantine_all$sim_incidence_post_intervention$cases_counts,
    quarantine_sym = quarantine_sym$sim_incidence_post_intervention$cases_counts,
    infect_reduce_sym_0.5 = infect_reduce_sym_0.5$sim_incidence_post_intervention$cases_counts,
    out_pre_npi = out_pre_npi,
    cm_expansion = cm_expansion,
    cm_set = cm_set,
    cm_tag = cm_tag,
    est_source = est_source,
    est = est,
    npi_timing = npi_timing,
    npi_start_season_day = npi_start_season_day, # 1 = model July 1
    peak_season_day = peak_season_day, # NA for NPI_TIMING=july
    days_before_peak = if (npi_timing == "peak") days_before_peak else NA_real_,
    npi_window_days = if (is.null(npi_window_days)) NA_real_ else npi_window_days # NA = original monthly count
  )


#------------------------------------------------------------------------------#
# save outputs
#------------------------------------------------------------------------------#
out_dir <- sprintf("./data/run/%s/npi", run_date)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file_rds <- file.path(out_dir, paste0("npi_", model_type, "_", cm_tag, "_", est_tag, "_", run_date, ".rds"))
saveRDS(out , out_file_rds)
message("Wrote ", out_file_rds)







