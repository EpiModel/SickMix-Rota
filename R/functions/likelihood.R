# Simulated incidence and the negative binomial likelihood.
# Split verbatim from R/helper_functions.R (Kayoko Shioda, 11/19/26).

#------------------------------------------------------------------------------#
# Simulated incidence function
#------------------------------------------------------------------------------#
sim_incidence <- # incidence per person
  function(out){
    # population at equilibrium
    N_age_grp <-
      out %>% select(time, M_0_11:R_60_up) %>%
      filter(time == max(time) # population at the last day of the time series
      ) %>%
      mutate(
        sum_0_11   = rowSums(select(., ends_with("0_11")), na.rm = TRUE),
        sum_12_23 = rowSums(select(., ends_with("12_23")), na.rm = TRUE),
        sum_24_35 = rowSums(select(., ends_with("24_35")), na.rm = TRUE),
        sum_36_47 = rowSums(select(., ends_with("36_47")), na.rm = TRUE),
        sum_48_59 = rowSums(select(., ends_with("48_59")), na.rm = TRUE),
        sum_60_up = rowSums(select(., ends_with("60_up")), na.rm = TRUE)
      ) %>%
      select(time,  sum_0_11,sum_12_23, sum_24_35, sum_36_47, sum_48_59 ,sum_60_up) %>%
      select( sum_0_11, sum_12_23, sum_24_35, sum_36_47, sum_48_59 ,sum_60_up) %>% 
      summarize(across(everything(), mean))
    
    # vectorization for calculation inside function
    t=out$time
    u1_pop_in_func=N_age_grp$sum_0_11; y1_pop_in_func=N_age_grp$sum_12_23; y2_pop_in_func=N_age_grp$sum_24_35;
    y3_pop_in_func=N_age_grp$sum_36_47; y4_pop_in_func=N_age_grp$sum_48_59; pop_size_in_func=pop_size;
    
    foi.0_11=out$foi.0_11; S1_0_11=out$S1_0_11;  S2_0_11=out$S2_0_11;  S3_0_11=out$S3_0_11;
    foi.12_23=out$foi.12_23; S1_12_23=out$S1_12_23;  S2_12_23=out$S2_12_23;  S3_12_23=out$S3_12_23;
    foi.24_35=out$foi.24_35; S1_24_35=out$S1_24_35;  S2_24_35=out$S2_24_35;  S3_24_35=out$S3_24_35;
    foi.36_47=out$foi.36_47; S1_36_47=out$S1_36_47;  S2_36_47=out$S2_36_47;  S3_36_47=out$S3_36_47;
    foi.48_59=out$foi.48_59; S1_48_59=out$S1_48_59;  S2_48_59=out$S2_48_59;  S3_48_59=out$S3_48_59;
    foi.60_up=out$foi.60_up; S1_60_up=out$S1_60_up;  S2_60_up=out$S2_60_up;  S3_60_up=out$S3_60_up
    
    
    # Rotavirus incidence of acute infection, daily
    ## Age-specific incidence is the sum of new infections entering I1a, I2a, I3a compartments at every time step
    ### 0 to 1 month old
    incidence_0_11 = 
      ( foi.0_11 * S1_0_11*prob.symp.1*prob.age.symp.1 + rel_inf_2 * foi.0_11 * S2_0_11*prob.symp.2*prob.age.symp.2 + rel_inf_3 * foi.0_11 * S3_0_11*prob.symp.3*prob.age.symp.3)*hosp_rate
    ### 12 to 23 month old
    incidence_12_23 = 
      (foi.12_23 * S1_12_23*prob.symp.1*prob.age.symp.1 + rel_inf_2 * foi.12_23 * S2_12_23*prob.symp.2*prob.age.symp.2 + rel_inf_3 * foi.12_23 * S3_12_23*prob.symp.3*prob.age.symp.3)*hosp_rate
    ### 24 to 35 month old
    incidence_24_35 = 
      (foi.24_35 * S1_24_35*prob.symp.1*prob.age.symp.1 + rel_inf_2 * foi.24_35 * S2_24_35*prob.symp.2*prob.age.symp.2 + rel_inf_3 * foi.24_35 * S3_24_35*prob.symp.3*prob.age.symp.3)*hosp_rate*(0.5) # scaling hosp rate down by 50%
    ### 36 to 47 month old
    incidence_36_47 = 
      (foi.36_47 * S1_36_47*prob.symp.1*prob.age.symp.1 + rel_inf_2 * foi.36_47 * S2_36_47*prob.symp.2*prob.age.symp.2 + rel_inf_3 * foi.36_47 * S3_36_47*prob.symp.3*prob.age.symp.3)*hosp_rate*(0.25) # scaling hosp rate down by 25%
    ### 48 to 59 month old
    incidence_48_59 = 
      (foi.48_59 * S1_48_59*prob.symp.1*prob.age.symp.1 + rel_inf_2 * foi.48_59 * S2_48_59*prob.symp.2*prob.age.symp.2 + rel_inf_3 * foi.48_59 * S3_48_59*prob.symp.3*prob.age.symp.3)*hosp_rate*(0.25) # scaling hosp rate down by 25%
    ### >= 60 month old
    incidence_60_up = 
      (foi.60_up * S1_60_up*prob.symp.1*prob.age.symp.1 + rel_inf_2 * foi.60_up * S2_60_up*prob.symp.2*prob.age.symp.2 + rel_inf_3 * foi.60_up * S3_60_up*prob.symp.3*prob.age.symp.3)*hosp_rate*(0.25) # scaling hosp rate down by 25%
    
    incidence_all_age <-  
      data.frame(t=t, incidence_0_11=incidence_0_11, 
                 incidence_12_23=incidence_12_23,
                 incidence_24_35= incidence_24_35,incidence_36_47=incidence_36_47,
                 incidence_48_59=incidence_48_59, incidence_60_up=incidence_60_up)
    
    
    
    ########### Calculate monthly incidence belonging to all population of a age group ############
    ## Adjust time by adding 1 to start from day 1 to align the model's time count with read-world
    incidence_all_age$day <- incidence_all_age$t + 1
    
    ## Calculate month numbers
    incidence_all_age$month <- ceiling(incidence_all_age$day / (days_in_yr/12)
    )
    
    ## Sum daily incidences for each month 
    daily_incidence_all_age <-
      ## adjust to long format
      incidence_all_age %>%
      select(-t) %>%
      pivot_longer(
        cols = starts_with("incidence"),  # Columns containing incidence data
        names_to = "age_group",
        values_to = "incidence"
      ) %>%
      mutate(age_group = sub("^incidence_", "", age_group)) 
    
    monthly_incidence_all_age <- 
      daily_incidence_all_age %>% 
      # Incidence per age group per month
      group_by(month, age_group) %>%
      summarize(monthly_incidence = sum(incidence)) %>% ungroup %>% data.frame %>% 
      mutate(age_group = factor(age_group, levels = c("0_11", "12_23", "24_35", "36_47", "48_59", "60_up"))
      ) %>%
      filter(month != max(month)) %>% # excluding the data in the last month which have the sudden drop in incidence, due to grouping
      arrange(month, age_group) 
    
  
    ########### Calculate monthly incidence per 1e4 person years (same unit as Backer et al) ############
    monthly_incidence_all_age <- monthly_incidence_all_age %>% 
      
      mutate(
        pop = case_when(
          age_group == "0_11"  ~ u1_pop_in_func,
          age_group == "12_23" ~ y1_pop_in_func,
          age_group == "24_35" ~ y2_pop_in_func,
          age_group == "36_47" ~ y3_pop_in_func,
          age_group == "48_59" ~ y4_pop_in_func,
          age_group == "60_up" ~ (pop_size_in_func - (u1_pop_in_func+y1_pop_in_func+y2_pop_in_func+y3_pop_in_func+y4_pop_in_func)
          )  
        ),
        monthly_incidence_per_1e4_py = 
          (monthly_incidence / pop)* # convert from the scale of the modeled population to per 1 person
          (1/
             (days_in_yr/12)
          )* # covert from per 1 month to per 1 day
          days_in_yr*1e4 # convert to per 1 year and per 1e4 population (per 1e4 person years)
      )
    
    ########### Calculate total cases for each age group ############
    cases_counts <- 
      monthly_incidence_all_age %>% 
      group_by(age_group) %>% 
      summarize(
        total_cases = sum(monthly_incidence)
      )
    
    
    
    
    output <- list()
    output$daily <- daily_incidence_all_age
    output$monthly <-monthly_incidence_all_age
    output$cases_counts <- cases_counts
    
    output
    
  }


#------------------------------------------------------------------------------#
# Likelihood function
#------------------------------------------------------------------------------#
likl_function <- function(params, # the parameters are read in transformed scale
                          observed_incidence,
                          times, # time of time series
                          xstart) {
  
  # Define parameter to be estimated, at logistic(expit) or exp scale within this function
  beta_0 <- exp(params[["beta_0"]]) %>% as.numeric()

 
  phi <- expit(params[["phi"]]) %>% as.numeric()
 
  # now constrict amplitude between (0, 0.25)
  amplitude <- 0.25*expit(params[["amplitude"]]) %>% as.numeric()


  disperse_par <- exp(params[["disperse_par"]]) %>% as.numeric() 

  # Solve ODEs and simulate the full time series
  ## parameters to be estimated
  pars <- 
    c(
      'beta_0'=beta_0,
     
      
      'phi'=phi,
      
      'amplitude'=amplitude,
    
      
      'disperse_par'=disperse_par
    )
  
  out <-data.frame(ode(y = xstart, 
                       times = times, 
                       func = naive_model,
                       parms = pars,
                       verbose = FALSE))
  
  #debug integration issue
  print(paste("Dimensions of out:", nrow(out), "rows,", ncol(out), "columns"))
  


  
  # Calculate simulated incidence at equibilirum
  ## Retrieve incidence of the final weeks at equilibrium
  ### number of week in the observed data 
  num_obs_mos <- observed_incidence %>% filter(age=="0") %>% nrow() # there are 66 months from 2001-01-01 to 2006-06-01 in the observed data
  
  # Only the observed data are rounded (agreed with Kayoko, 11/19/26). Rounding
  # the simulated mean made the likelihood a step function in the parameters.
  # ROUND_SIM=TRUE restores the original behavior.
  round_sim <- as.logical(Sys.getenv("ROUND_SIM", "FALSE"))
  if (is.na(round_sim)) stop("ROUND_SIM must be TRUE or FALSE")

  eq_incidence_age_last <- # the simulated data contain 6 age groups
    sim_incidence(out=out)$monthly %>%
    filter(month %in% c( # retrieving simulated data of the last 5 years (261 weeks), which is from 418 to 678 weeks
      (max(month)-num_obs_mos+1) :max(month)
                        )
           ) %>%
    mutate(monthly_incidence_per_1e4_py_round = if (round_sim) round(monthly_incidence_per_1e4_py) else monthly_incidence_per_1e4_py)# simulated monthly incidence w/ unit same as Baker et al (rounded only with ROUND_SIM=TRUE)
  
  ## saving monthly incidence as vectors
  sim_incidence_0yr <- eq_incidence_age_last %>% filter(age_group == "0_11") %>% pull(monthly_incidence_per_1e4_py_round) %>%  pmax(., 1e-8) # adding a small offset to prevent the count from being 0
  sim_incidence_1yr <- eq_incidence_age_last %>% filter(age_group == "12_23") %>% pull(monthly_incidence_per_1e4_py_round) %>%  pmax(., 1e-8)
  sim_incidence_2yr <- eq_incidence_age_last %>% filter(age_group == "24_35") %>% pull(monthly_incidence_per_1e4_py_round) %>%  pmax(., 1e-8)
  sim_incidence_3yr <- eq_incidence_age_last %>% filter(age_group == "36_47") %>% pull(monthly_incidence_per_1e4_py_round) %>%  pmax(., 1e-8)
  sim_incidence_4yr <- eq_incidence_age_last %>% filter(age_group == "48_59") %>% pull(monthly_incidence_per_1e4_py_round) %>%  pmax(., 1e-8)


  
  # observed incidence, age is in year
  observed_incidence$roll_unvax_round <- round(observed_incidence$roll_unvax) # round to integer for model fitting
  obs_incidence_0yr <- observed_incidence %>% filter(age == "0") %>% pull(roll_unvax_round)
  obs_incidence_1yr <- observed_incidence %>% filter(age == "1") %>% pull(roll_unvax_round)
  obs_incidence_2yr <- observed_incidence %>% filter(age == "2") %>% pull(roll_unvax_round)
  obs_incidence_3yr <- observed_incidence %>% filter(age == "3") %>% pull(roll_unvax_round)
  obs_incidence_4yr <- observed_incidence %>% filter(age == "4") %>% pull(roll_unvax_round)

  
  # log-likelihood, age specific, negative binomial
  ## 0 year
  loglikl_0yr <- dnbinom( obs_incidence_0yr,
                            size = disperse_par,
                            mu   = sim_incidence_0yr,
                            log  = TRUE )
  
  ## 1 year
  loglikl_1yr <- dnbinom( obs_incidence_1yr,
                            size = disperse_par,
                            mu   = sim_incidence_1yr,
                            log  = TRUE )
  
  ## 2 year
  loglikl_2yr <- dnbinom( obs_incidence_2yr,
                            size = disperse_par,
                            mu   = sim_incidence_2yr,
                            log  = TRUE )
  
  ## 3 year
  loglikl_3yr <- dnbinom( obs_incidence_3yr,
                            size = disperse_par,
                            mu   = sim_incidence_3yr,
                            log  = TRUE )
  
  ## 4 year
  loglikl_4yr <- dnbinom( obs_incidence_4yr,
                            size = disperse_par,
                            mu   = sim_incidence_4yr,
                            log  = TRUE )


  
  
  # joint negative log likelihodd
  nll_joint <- -sum(loglikl_0yr, loglikl_1yr, loglikl_2yr, loglikl_3yr, loglikl_4yr, 
                    na.rm = T # remove NAs of 2001-01-01
                    )

   print(c(pars,nll_joint))
  
   return(nll_joint)
  
  
}
