# NPI time vector, post-intervention model run, and case-count margins.
# Split verbatim from R/helper_functions.R (Kayoko Shioda, 11/19/26).

#------------------------------------------------------------------------------#
# full time vector for NPI simultion
#------------------------------------------------------------------------------#
npi_all_time <- function(pre_vax_optim_last_t){ # previously defined as 5-year npi period, now 1-yr period exploring outbreak
  ## total number of months post-vax
  n_months_post_vax <- 12*1  # 1 years
  
  ## length of day in a month
  month_days <- days_in_yr/12
  
  
  ## vector of all post-vax model days
  times_post_vax <- 
    seq(pre_vax_optim_last_t +1, 
        pre_vax_optim_last_t+ n_months_post_vax * month_days , ## ending model day in the post-vax model
        by = 1)
  
  times_post_vax
}


#------------------------------------------------------------------------------#
# Wrapper function for script 3
#------------------------------------------------------------------------------#
# window_days: when given, the case counts are the sum of daily incidence over
# exactly the first window_days days after the NPI starts. When NULL (the
# original method), they are monthly sums over npi_t[1:30] with the partial
# last month dropped, which keeps 29 days only because a July 1 start falls on
# a model month boundary; any other start would keep a different number.
post_intervention_run_model <-
  function(last_compart_pre_intervention, par_original_scale, npi_t, window_days = NULL){
    
    out_post_intervention <-  
      data.frame(ode(y = last_compart_pre_intervention, 
                     times = npi_t  , 
                     func = naive_model, 
                     parms = par_original_scale,
                     method ="vode",
                     verbose = FALSE)
      )
    
    ## calculate incidence using the full 1-year post-intervention period
    sim_incidence_post_intervention <-
      sim_incidence( out = out_post_intervention  %>%
                       filter(time %in% npi_t[1:30])
                     )

    if (!is.null(window_days)) {
      stopifnot(window_days >= 1, window_days <= length(npi_t))
      sim_incidence_post_intervention <-
        sim_incidence(out = out_post_intervention %>% filter(time %in% npi_t[seq_len(window_days)]))
      sim_incidence_post_intervention$cases_counts <-
        sim_incidence_post_intervention$daily %>%
        mutate(age_group = factor(age_group, levels = c("0_11", "12_23", "24_35", "36_47", "48_59", "60_up"))) %>%
        group_by(age_group) %>%
        summarize(total_cases = sum(incidence)) %>%
        arrange(age_group)
    }

    output <- list(
      out_post_intervention=out_post_intervention,
      sim_incidence_post_intervention=sim_incidence_post_intervention 
    )
    
    return(output)
    
  }


#------------------------------------------------------------------------------#
# Calculate margin of case count
#------------------------------------------------------------------------------#
make_case_count_margin <- function(case_counts){
  case_counts |>  summarise(across(-age_group, sum)) %>%
    mutate(age_group = "all") |> 
    bind_rows(
      case_counts  |> 
        filter(age_group != "60_up") |> # exclude ≥5 
        bind_rows(
          # under-five-year
          case_counts |> 
            filter(age_group != "60_up") |>
            summarise(across(-age_group, sum)) %>%
            mutate(age_group = "0_59")
        ) 
    )|> 
    mutate(
      age_group = factor(c("all", "0", "1", "2", "3", "4",  "0-4"),
                         levels = c("all", "0-4","0","1","2","3","4"))
    ) %>%
    arrange(age_group)
}
