# Force of infection (FOIs) and the transmission model ODE (naive_model).
# Split verbatim from R/helper_functions.R (Kayoko Shioda, 11/19/26).

#------------------------------------------------------------------------------#
# FOI function
#------------------------------------------------------------------------------#
FOIs <-
  function(t, 
           CM_asym,
           CM_sym_acute,
           CM_sym_late,
           beta_0,
           phi, 
           amplitude,
           M_0_11 , S1_0_11 , S2_0_11 , S3_0_11 , I1a_sym_0_11 , I1a_asym_0_11, I1l_sym_0_11, I1l_asym_0_11, I2a_sym_0_11, I2a_asym_0_11, I2l_sym_0_11, I2l_asym_0_11 , I3a_sym_0_11, I3a_asym_0_11, I3l_sym_0_11, I3l_asym_0_11, R_0_11,
           S1_12_23 , S2_12_23 , S3_12_23 , I1a_sym_12_23 , I1a_asym_12_23, I1l_sym_12_23, I1l_asym_12_23, I2a_sym_12_23, I2a_asym_12_23, I2l_sym_12_23, I2l_asym_12_23 , I3a_sym_12_23, I3a_asym_12_23, I3l_sym_12_23, I3l_asym_12_23,  R_12_23,
           S1_24_35 , S2_24_35 , S3_24_35 , I1a_sym_24_35 , I1a_asym_24_35, I1l_sym_24_35, I1l_asym_24_35, I2a_sym_24_35, I2a_asym_24_35, I2l_sym_24_35, I2l_asym_24_35 , I3a_sym_24_35, I3a_asym_24_35, I3l_sym_24_35, I3l_asym_24_35,  R_24_35,
           S1_36_47 , S2_36_47 , S3_36_47 , I1a_sym_36_47 , I1a_asym_36_47, I1l_sym_36_47, I1l_asym_36_47, I2a_sym_36_47, I2a_asym_36_47, I2l_sym_36_47, I2l_asym_36_47 , I3a_sym_36_47, I3a_asym_36_47, I3l_sym_36_47, I3l_asym_36_47,  R_36_47,
           S1_48_59 , S2_48_59 , S3_48_59 , I1a_sym_48_59 , I1a_asym_48_59, I1l_sym_48_59, I1l_asym_48_59, I2a_sym_48_59, I2a_asym_48_59, I2l_sym_48_59, I2l_asym_48_59 , I3a_sym_48_59, I3a_asym_48_59, I3l_sym_48_59, I3l_asym_48_59,  R_48_59,
           S1_60_up , S2_60_up , S3_60_up , I1a_sym_60_up , I1a_asym_60_up, I1l_sym_60_up, I1l_asym_60_up, I2a_sym_60_up, I2a_asym_60_up, I2l_sym_60_up, I2l_asym_60_up , I3a_sym_60_up, I3a_asym_60_up, I3l_sym_60_up, I3l_asym_60_up,  R_60_up
  ){
    #-----*-----*-----*-----*-----*-----*-----*-----#
    # Seasonality in the transmission rate
    #-----*-----*-----*-----*-----*-----*-----*-----#
    t_0 <- t %% days_in_yr
    
    beta <-  beta_0 * (1 + amplitude * # 0.05: beta vary by +/- 5% of beta_0
                         cos(2*3.14*((t_0/days_in_yr) - phi))) # t_0/days_in_yr is ranged from 0 to 1. 2*3.14 is to ensure  t_0/days_in_yr is scaled between 0 to 2*3.14
    
    
    
    #-----*-----*-----*-----*-----*-----*-----*-----#
    # Force of infection (FOI)
    #-----*-----*-----*-----*-----*-----*-----*-----#
    
    # Calculate the total number of individuals (or the fraction) in each age group and at each time step
    N_0_11 = (M_0_11 + S1_0_11 + S2_0_11 + S3_0_11 + I1a_sym_0_11 +I1a_asym_0_11+ I1l_sym_0_11 +I1l_asym_0_11+ I2a_sym_0_11 +I2a_asym_0_11+ I2l_sym_0_11 +I2l_asym_0_11+ I3a_sym_0_11 +I3a_asym_0_11+ I3l_sym_0_11 +I3l_asym_0_11+ R_0_11) %>% unname
    N_12_23 = (S1_12_23 + S2_12_23 + S3_12_23 + I1a_sym_12_23 +I1a_asym_12_23+ I1l_sym_12_23 +I1l_asym_12_23+ I2a_sym_12_23 +I2a_asym_12_23+ I2l_sym_12_23 +I2l_asym_12_23+ I3a_sym_12_23 +I3a_asym_12_23+ I3l_sym_12_23 +I3l_asym_12_23 + R_12_23) %>% unname
    N_24_35 = (S1_24_35 + S2_24_35 + S3_24_35 + I1a_sym_24_35 +I1a_asym_24_35+ I1l_sym_24_35 +I1l_asym_24_35+ I2a_sym_24_35 +I2a_asym_24_35+ I2l_sym_24_35 +I2l_asym_24_35+ I3a_sym_24_35 +I3a_asym_24_35+ I3l_sym_24_35 +I3l_asym_24_35 + R_24_35) %>% unname
    N_36_47 = (S1_36_47 + S2_36_47 + S3_36_47 + I1a_sym_36_47 +I1a_asym_36_47+ I1l_sym_36_47 +I1l_asym_36_47+ I2a_sym_36_47 +I2a_asym_36_47+ I2l_sym_36_47 +I2l_asym_36_47+ I3a_sym_36_47 +I3a_asym_36_47+ I3l_sym_36_47 +I3l_asym_36_47 + R_36_47) %>% unname
    N_48_59 = (S1_48_59 + S2_48_59 + S3_48_59 + I1a_sym_48_59 +I1a_asym_48_59+ I1l_sym_48_59 +I1l_asym_48_59+ I2a_sym_48_59 +I2a_asym_48_59+ I2l_sym_48_59 +I2l_asym_48_59+ I3a_sym_48_59 +I3a_asym_48_59+ I3l_sym_48_59 +I3l_asym_48_59 + R_48_59) %>% unname
    N_60_up = (S1_60_up + S2_60_up + S3_60_up + I1a_sym_60_up +I1a_asym_60_up+ I1l_sym_60_up +I1l_asym_60_up+ I2a_sym_60_up +I2a_asym_60_up+ I2l_sym_60_up +I2l_asym_60_up+ I3a_sym_60_up +I3a_asym_60_up+ I3l_sym_60_up +I3l_asym_60_up + R_60_up) %>% unname
    
  
    
    # Number of infections for each age group by sym/asym
    ## 0_11
    ### acute, sym
    Ia_sum_sym_0_11 =    ( I1a_sym_0_11 +
                             rel_inf_2 *  I2a_sym_0_11  + 
                             rel_inf_3 *  I3a_sym_0_11 
    ) %>% unname
    ### late, sym
    Il_sum_sym_0_11 =    ( I1l_sym_0_11 + 
                             rel_inf_2 *   I2l_sym_0_11 + 
                             rel_inf_3 *   I3l_sym_0_11
    ) %>% unname
    ###  all sym
    Isum_sym_0_11 = Ia_sum_sym_0_11 +  Il_sum_sym_0_11 
    ###  all asym
    Isum_asym_0_11 =   rel_asymp_inf * 
      ( (I1a_asym_0_11 +   I1l_asym_0_11) + 
          rel_inf_2 *  (I2a_asym_0_11 +  I2l_asym_0_11) +  
          rel_inf_3 *   (I3a_asym_0_11 +  I3l_asym_0_11)
      ) %>% unname
    
    
    ## 12_23
    ### acute, sym
    Ia_sum_sym_12_23 =    ( I1a_sym_12_23 +
                              rel_inf_2 *  I2a_sym_12_23  + 
                              rel_inf_3 *  I3a_sym_12_23 
    ) %>% unname
    ### late, sym
    Il_sum_sym_12_23 =    ( I1l_sym_12_23 + 
                              rel_inf_2 *   I2l_sym_12_23 + 
                              rel_inf_3 *   I3l_sym_12_23
    ) %>% unname
    ###  all sym
    Isum_sym_12_23 = Ia_sum_sym_12_23 +  Il_sum_sym_12_23 
    ###  all asym
    Isum_asym_12_23 =   rel_asymp_inf * 
      ( (I1a_asym_12_23 +   I1l_asym_12_23) + 
          rel_inf_2 *  (I2a_asym_12_23 +  I2l_asym_12_23) +  
          rel_inf_3 *   (I3a_asym_12_23 +  I3l_asym_12_23)
      ) %>% unname
    
    
    ## 24_35
    ### acute, sym
    Ia_sum_sym_24_35 =    ( I1a_sym_24_35 +
                              rel_inf_2 *  I2a_sym_24_35  + 
                              rel_inf_3 *  I3a_sym_24_35 
    ) %>% unname
    ### late, sym
    Il_sum_sym_24_35 =    ( I1l_sym_24_35 + 
                              rel_inf_2 *   I2l_sym_24_35 + 
                              rel_inf_3 *   I3l_sym_24_35
    ) %>% unname
    ###  all sym
    Isum_sym_24_35 = Ia_sum_sym_24_35 +  Il_sum_sym_24_35 
    ###  all asym
    Isum_asym_24_35 =   rel_asymp_inf * 
      ( (I1a_asym_24_35 +   I1l_asym_24_35) + 
          rel_inf_2 *  (I2a_asym_24_35 +  I2l_asym_24_35) +  
          rel_inf_3 *   (I3a_asym_24_35 +  I3l_asym_24_35)
      ) %>% unname
    
    
    ## 36_47
    ### acute, sym
    Ia_sum_sym_36_47 =    ( I1a_sym_36_47 +
                              rel_inf_2 *  I2a_sym_36_47  + 
                              rel_inf_3 *  I3a_sym_36_47 
    ) %>% unname
    ### late, sym
    Il_sum_sym_36_47 =    ( I1l_sym_36_47 + 
                              rel_inf_2 *   I2l_sym_36_47 + 
                              rel_inf_3 *   I3l_sym_36_47
    ) %>% unname
    ###  all sym
    Isum_sym_36_47 = Ia_sum_sym_36_47 +  Il_sum_sym_36_47 
    ###  all asym
    Isum_asym_36_47 =   rel_asymp_inf * 
      ( (I1a_asym_36_47 +   I1l_asym_36_47) + 
          rel_inf_2 *  (I2a_asym_36_47 +  I2l_asym_36_47) +  
          rel_inf_3 *   (I3a_asym_36_47 +  I3l_asym_36_47)
      ) %>% unname
    
    
    ## 48_59
    ### acute, sym
    Ia_sum_sym_48_59 =    ( I1a_sym_48_59 +
                              rel_inf_2 *  I2a_sym_48_59  + 
                              rel_inf_3 *  I3a_sym_48_59 
    ) %>% unname
    ### late, sym
    Il_sum_sym_48_59 =    ( I1l_sym_48_59 + 
                              rel_inf_2 *   I2l_sym_48_59 + 
                              rel_inf_3 *   I3l_sym_48_59
    ) %>% unname
    ###  all sym
    Isum_sym_48_59 = Ia_sum_sym_48_59 +  Il_sum_sym_48_59 
    ###  all asym
    Isum_asym_48_59 =   rel_asymp_inf * 
      ( (I1a_asym_48_59 +   I1l_asym_48_59) + 
          rel_inf_2 *  (I2a_asym_48_59 +  I2l_asym_48_59) +  
          rel_inf_3 *   (I3a_asym_48_59 +  I3l_asym_48_59)
      ) %>% unname
    
    
    ## 60_up
    ### acute, sym
    Ia_sum_sym_60_up =    ( I1a_sym_60_up +
                              rel_inf_2 *  I2a_sym_60_up  + 
                              rel_inf_3 *  I3a_sym_60_up 
    ) %>% unname
    ### late, sym
    Il_sum_sym_60_up =    ( I1l_sym_60_up + 
                              rel_inf_2 *   I2l_sym_60_up + 
                              rel_inf_3 *   I3l_sym_60_up
    ) %>% unname
    ###  all sym
    Isum_sym_60_up = Ia_sum_sym_60_up +  Il_sum_sym_60_up 
    ###  all asym
    Isum_asym_60_up =   rel_asymp_inf * 
      ( (I1a_asym_60_up +   I1l_asym_60_up) + 
          rel_inf_2 *  (I2a_asym_60_up +  I2l_asym_60_up) +  
          rel_inf_3 *   (I3a_asym_60_up +  I3l_asym_60_up)
      ) %>% unname
    
    
    # Define the force of infection (FOI) for each age group
    ## Vectorize model population size
    N_pop <- c(N_0_11, N_12_23, N_24_35, N_36_47, N_48_59, N_60_up)
    
    ## total acute infection by age
    Ia_sum_vec <- 
    c(Ia_sum_sym_0_11, Ia_sum_sym_12_23, Ia_sum_sym_24_35,
      Ia_sum_sym_36_47, Ia_sum_sym_48_59, Ia_sum_sym_60_up)
    ## total late infection by age
    Il_sum_vec <- 
    c(Il_sum_sym_0_11, Il_sum_sym_12_23, Il_sum_sym_24_35,
      Il_sum_sym_36_47, Il_sum_sym_48_59, Il_sum_sym_60_up)
    ## total asymptomatic infection by age
    Iasym_sum_vec <- 
      c(Isum_asym_0_11, Isum_asym_12_23, Isum_asym_24_35,
        Isum_asym_36_47, Isum_asym_48_59, Isum_asym_60_up)
    
    ## Total infectious contacts RECEIVED by each recipient age group (j)
    ### (transpose because CM rows are infectors i, cols are contacts j)
    infectious_contacts_to_j <- 
        intervention_scaler_sym*t(CM_sym_acute) %*% Ia_sum_vec +
        intervention_scaler_sym*t(CM_sym_late)  %*% Il_sum_vec +
      intervention_scaler_asym*t(CM_asym)      %*% Iasym_sum_vec
      
    
    ## per-capita exposure rate for contacts (divide by N_j)
    foi_sum_terms <- as.numeric(infectious_contacts_to_j) / N_pop
    
    ## foi by age group
    foi_vec <- beta*foi_sum_terms 
  

    output <- data.frame(age = c("0_11",
                                 "12_23", "24_35", "36_47", "48_59", "60_up")
    )
    output$N <- N_pop
    output$foi <- foi_vec # daily FOI
    
    output
    
    
  }


#------------------------------------------------------------------------------#
# Transmission model function 
#------------------------------------------------------------------------------#
naive_model <- function (t, x, params
) {
  
  #-----*-----*-----*-----*-----*-----*-----*-----#
  # Define params not fixed
  #-----*-----*-----*-----*-----*-----*-----*-----#
  beta_0 <- params[["beta_0"]]
  phi <- params[["phi"]]
  amplitude <- params[["amplitude"]]
 

  
  #-----*-----*-----*-----*-----*-----*-----*-----#
  # Define the initial state for each age group
  #-----*-----*-----*-----*-----*-----*-----*-----#
  
  # Initial state is the number of individuals or fraction of the population
  # in each state at time 1
  
  ### 0-11 month (0 yr) of age ###
  M_0_11   = x[["M_0_11"]] 
  S1_0_11  = x[["S1_0_11"]] 
  S2_0_11  = x[["S2_0_11"]] 
  S3_0_11  = x[["S3_0_11"]]
  I1a_sym_0_11 = x[["I1a_sym_0_11"]] 
  I1a_asym_0_11 = x[["I1a_asym_0_11"]] 
  I1l_sym_0_11 = x[["I1l_sym_0_11"]] 
  I1l_asym_0_11 = x[["I1l_asym_0_11"]] 
  I2a_sym_0_11 = x[["I2a_sym_0_11"]] 
  I2a_asym_0_11 = x[["I2a_asym_0_11"]]
  I2l_sym_0_11 = x[["I2l_sym_0_11"]] 
  I2l_asym_0_11 = x[["I2l_asym_0_11"]]
  I3a_sym_0_11 = x[["I3a_sym_0_11"]] 
  I3a_asym_0_11 = x[["I3a_asym_0_11"]] 
  I3l_sym_0_11 = x[["I3l_sym_0_11"]] 
  I3l_asym_0_11 = x[["I3l_asym_0_11"]] 
  R_0_11   = x[["R_0_11"]] 
  
  
  ### 12-23 months  (1 yr) of age ###,  from here the maternal immunity compartment is gone
  S1_12_23  = x[["S1_12_23"]] 
  S2_12_23  = x[["S2_12_23"]] 
  S3_12_23  = x[["S3_12_23"]]
  I1a_sym_12_23 = x[["I1a_sym_12_23"]] 
  I1a_asym_12_23 = x[["I1a_asym_12_23"]] 
  I1l_sym_12_23 = x[["I1l_sym_12_23"]] 
  I1l_asym_12_23 = x[["I1l_asym_12_23"]] 
  I2a_sym_12_23 = x[["I2a_sym_12_23"]] 
  I2a_asym_12_23 = x[["I2a_asym_12_23"]]
  I2l_sym_12_23 = x[["I2l_sym_12_23"]] 
  I2l_asym_12_23 = x[["I2l_asym_12_23"]]
  I3a_sym_12_23 = x[["I3a_sym_12_23"]] 
  I3a_asym_12_23 = x[["I3a_asym_12_23"]] 
  I3l_sym_12_23 = x[["I3l_sym_12_23"]] 
  I3l_asym_12_23 = x[["I3l_asym_12_23"]] 
  R_12_23   = x[["R_12_23"]] 
  
  ### 24-35 months  (2 yr) of age ###
  S1_24_35  = x[["S1_24_35"]] 
  S2_24_35  = x[["S2_24_35"]] 
  S3_24_35  = x[["S3_24_35"]]
  I1a_sym_24_35 = x[["I1a_sym_24_35"]] 
  I1a_asym_24_35 = x[["I1a_asym_24_35"]] 
  I1l_sym_24_35 = x[["I1l_sym_24_35"]] 
  I1l_asym_24_35 = x[["I1l_asym_24_35"]] 
  I2a_sym_24_35 = x[["I2a_sym_24_35"]] 
  I2a_asym_24_35 = x[["I2a_asym_24_35"]]
  I2l_sym_24_35 = x[["I2l_sym_24_35"]] 
  I2l_asym_24_35 = x[["I2l_asym_24_35"]]
  I3a_sym_24_35 = x[["I3a_sym_24_35"]] 
  I3a_asym_24_35 = x[["I3a_asym_24_35"]] 
  I3l_sym_24_35 = x[["I3l_sym_24_35"]] 
  I3l_asym_24_35 = x[["I3l_asym_24_35"]] 
  R_24_35   = x[["R_24_35"]] 
  
  ### 36-47 months (3 yr) of age ###
  S1_36_47  = x[["S1_36_47"]] 
  S2_36_47  = x[["S2_36_47"]] 
  S3_36_47  = x[["S3_36_47"]]
  I1a_sym_36_47 = x[["I1a_sym_36_47"]] 
  I1a_asym_36_47 = x[["I1a_asym_36_47"]] 
  I1l_sym_36_47 = x[["I1l_sym_36_47"]] 
  I1l_asym_36_47 = x[["I1l_asym_36_47"]] 
  I2a_sym_36_47 = x[["I2a_sym_36_47"]] 
  I2a_asym_36_47 = x[["I2a_asym_36_47"]]
  I2l_sym_36_47 = x[["I2l_sym_36_47"]] 
  I2l_asym_36_47 = x[["I2l_asym_36_47"]]
  I3a_sym_36_47 = x[["I3a_sym_36_47"]] 
  I3a_asym_36_47 = x[["I3a_asym_36_47"]] 
  I3l_sym_36_47 = x[["I3l_sym_36_47"]] 
  I3l_asym_36_47 = x[["I3l_asym_36_47"]] 
  R_36_47   = x[["R_36_47"]] 
  
  ### 48-59 months (4 yr) of age ###
  S1_48_59  = x[["S1_48_59"]] 
  S2_48_59  = x[["S2_48_59"]] 
  S3_48_59  = x[["S3_48_59"]]
  I1a_sym_48_59 = x[["I1a_sym_48_59"]] 
  I1a_asym_48_59 = x[["I1a_asym_48_59"]] 
  I1l_sym_48_59 = x[["I1l_sym_48_59"]] 
  I1l_asym_48_59 = x[["I1l_asym_48_59"]] 
  I2a_sym_48_59 = x[["I2a_sym_48_59"]] 
  I2a_asym_48_59 = x[["I2a_asym_48_59"]]
  I2l_sym_48_59 = x[["I2l_sym_48_59"]] 
  I2l_asym_48_59 = x[["I2l_asym_48_59"]]
  I3a_sym_48_59 = x[["I3a_sym_48_59"]] 
  I3a_asym_48_59 = x[["I3a_asym_48_59"]] 
  I3l_sym_48_59 = x[["I3l_sym_48_59"]] 
  I3l_asym_48_59 = x[["I3l_asym_48_59"]] 
  R_48_59   = x[["R_48_59"]] 
  
  ### 60+ months (>=5 yr) of age ###
  S1_60_up  = x[["S1_60_up"]] 
  S2_60_up  = x[["S2_60_up"]] 
  S3_60_up  = x[["S3_60_up"]]
  I1a_sym_60_up = x[["I1a_sym_60_up"]] 
  I1a_asym_60_up = x[["I1a_asym_60_up"]] 
  I1l_sym_60_up = x[["I1l_sym_60_up"]] 
  I1l_asym_60_up = x[["I1l_asym_60_up"]] 
  I2a_sym_60_up = x[["I2a_sym_60_up"]] 
  I2a_asym_60_up = x[["I2a_asym_60_up"]]
  I2l_sym_60_up = x[["I2l_sym_60_up"]] 
  I2l_asym_60_up = x[["I2l_asym_60_up"]]
  I3a_sym_60_up = x[["I3a_sym_60_up"]] 
  I3a_asym_60_up = x[["I3a_asym_60_up"]] 
  I3l_sym_60_up = x[["I3l_sym_60_up"]] 
  I3l_asym_60_up = x[["I3l_asym_60_up"]] 
  R_60_up   = x[["R_60_up"]] 
  
  
  
  #-----*-----*-----*-----*-----*-----*-----*-----#
  # Force of infection (FOI)
  #-----*-----*-----*-----*-----*-----*-----*-----#
  
  fois=
    FOIs(t=t, 
         CM_asym=CM_asym,
         CM_sym_acute=CM_sym_acute,
         CM_sym_late = CM_sym_late,
         beta_0=beta_0, 
         phi=phi,  
         amplitude =amplitude,
         M_0_11=M_0_11 , S1_0_11=S1_0_11 , S2_0_11=S2_0_11, S3_0_11=S3_0_11, I1a_sym_0_11=I1a_sym_0_11, I1a_asym_0_11=I1a_asym_0_11, I1l_sym_0_11=I1l_sym_0_11, I1l_asym_0_11=I1l_asym_0_11,
           I2a_sym_0_11=I2a_sym_0_11, I2a_asym_0_11=I2a_asym_0_11, I2l_sym_0_11=I2l_sym_0_11, I2l_asym_0_11=I2l_asym_0_11, I3a_sym_0_11=I3a_sym_0_11, I3a_asym_0_11=I3a_asym_0_11, I3l_sym_0_11=I3l_sym_0_11, I3l_asym_0_11=I3l_asym_0_11, R_0_11=R_0_11,
         S1_12_23=S1_12_23, S2_12_23=S2_12_23, S3_12_23=S3_12_23, I1a_sym_12_23=I1a_sym_12_23, I1a_asym_12_23=I1a_asym_12_23, I1l_sym_12_23=I1l_sym_12_23, I1l_asym_12_23=I1l_asym_12_23,
           I2a_sym_12_23=I2a_sym_12_23, I2a_asym_12_23=I2a_asym_12_23, I2l_sym_12_23=I2l_sym_12_23, I2l_asym_12_23=I2l_asym_12_23, I3a_sym_12_23=I3a_sym_12_23, I3a_asym_12_23=I3a_asym_12_23, I3l_sym_12_23=I3l_sym_12_23, I3l_asym_12_23=I3l_asym_12_23,  R_12_23=R_12_23,
         S1_24_35=S1_24_35, S2_24_35=S2_24_35, S3_24_35= S3_24_35, I1a_sym_24_35=I1a_sym_24_35, I1a_asym_24_35=I1a_asym_24_35, I1l_sym_24_35=I1l_sym_24_35, I1l_asym_24_35=I1l_asym_24_35,
           I2a_sym_24_35=I2a_sym_24_35, I2a_asym_24_35=I2a_asym_24_35, I2l_sym_24_35=I2l_sym_24_35, I2l_asym_24_35=I2l_asym_24_35, I3a_sym_24_35=I3a_sym_24_35, I3a_asym_24_35=I3a_asym_24_35, I3l_sym_24_35=I3l_sym_24_35, I3l_asym_24_35=I3l_asym_24_35,  R_24_35=R_24_35,
         S1_36_47=S1_36_47, S2_36_47=S2_36_47, S3_36_47=S3_36_47, I1a_sym_36_47=I1a_sym_36_47, I1a_asym_36_47=I1a_asym_36_47, I1l_sym_36_47=I1l_sym_36_47, I1l_asym_36_47=I1l_asym_36_47,
           I2a_sym_36_47=I2a_sym_36_47, I2a_asym_36_47=I2a_asym_36_47, I2l_sym_36_47=I2l_sym_36_47, I2l_asym_36_47=I2l_asym_36_47, I3a_sym_36_47=I3a_sym_36_47, I3a_asym_36_47=I3a_asym_36_47, I3l_sym_36_47=I3l_sym_36_47, I3l_asym_36_47=I3l_asym_36_47, R_36_47=R_36_47,
         S1_48_59= S1_48_59, S2_48_59=S2_48_59, S3_48_59=S3_48_59, I1a_sym_48_59=I1a_sym_48_59, I1a_asym_48_59=I1a_asym_48_59, I1l_sym_48_59=I1l_sym_48_59, I1l_asym_48_59=I1l_asym_48_59,
           I2a_sym_48_59=I2a_sym_48_59, I2a_asym_48_59=I2a_asym_48_59, I2l_sym_48_59=I2l_sym_48_59, I2l_asym_48_59=I2l_asym_48_59, I3a_sym_48_59=I3a_sym_48_59, I3a_asym_48_59=I3a_asym_48_59, I3l_sym_48_59=I3l_sym_48_59, I3l_asym_48_59=I3l_asym_48_59,  R_48_59=R_48_59,
         S1_60_up=S1_60_up, S2_60_up=S2_60_up, S3_60_up=S3_60_up, I1a_sym_60_up=I1a_sym_60_up, I1a_asym_60_up=I1a_asym_60_up, I1l_sym_60_up=I1l_sym_60_up, I1l_asym_60_up=I1l_asym_60_up,
           I2a_sym_60_up=I2a_sym_60_up, I2a_asym_60_up=I2a_asym_60_up, I2l_sym_60_up=I2l_sym_60_up, I2l_asym_60_up=I2l_asym_60_up, I3a_sym_60_up=I3a_sym_60_up, I3a_asym_60_up=I3a_asym_60_up, I3l_sym_60_up=I3l_sym_60_up, I3l_asym_60_up=I3l_asym_60_up, R_60_up=R_60_up
    )
  
  
  # extract results
  # FOIs() returns the six age groups in a fixed order (0_11, 12_23, 24_35,
  # 36_47, 48_59, 60_up), so direct indexing gives the same values as
  # filter(age == ...) %>% pull(foi) and is much faster in the ODE.
  foi.0_11 <- fois$foi[1]
  foi.12_23 <- fois$foi[2]
  foi.24_35 <- fois$foi[3]
  foi.36_47 <- fois$foi[4]
  foi.48_59 <- fois$foi[5]
  foi.60_up <- fois$foi[6]
  
  # calculate the total number of individuals in the population (or the fraction of the population), N
  N = sum(x)
  #  N = sum(fois$N) # this yields the same output as the above
  
  
  
  
  #-----*-----*-----*-----*-----*-----*-----*-----#
  # Vaccination coverage condition
  #-----*-----*-----*-----*-----*-----*-----*-----#

    
  v_c=0
  v_e=0
  
  #-----*-----*-----*-----*-----*-----*-----*-----#
  # Differential equations
  #-----*-----*-----*-----*-----*-----*-----*-----#
  
  ### 0-11 months of age ### 
  dM_0_11   =  birth_rate*N - (mom_wane + v_c*v_e + mortality + age_rate )*M_0_11 
  dS1_0_11  = mom_wane*M_0_11 + recover_wane*S2_0_11  - (foi.0_11 + mortality + age_rate + v_c*v_e)*S1_0_11 
  dS2_0_11  = recovery*(I1l_sym_0_11+I1l_asym_0_11) +  v_c*v_e*M_0_11 + v_c*v_e*S1_0_11 + recover_wane*S3_0_11  - (rel_inf_2*foi.0_11 + mortality + age_rate + recover_wane + v_c*v_e)*S2_0_11 
  dS3_0_11  = recovery*(I2l_sym_0_11+I2l_asym_0_11) + v_c*v_e*S2_0_11 + recover_wane*R_0_11  - (rel_inf_3*foi.0_11 + mortality + age_rate + recover_wane + v_c*v_e)*S3_0_11 
  dI1a_sym_0_11 = prob.symp.1*foi.0_11*S1_0_11  - (progression + mortality + age_rate)*I1a_sym_0_11 
  dI1l_sym_0_11 = progression*I1a_sym_0_11  - (recovery + mortality + age_rate)*I1l_sym_0_11 
  dI1a_asym_0_11 = (1-prob.symp.1)*foi.0_11*S1_0_11  - (progression + mortality + age_rate + v_c*v_e)*I1a_asym_0_11 
  dI1l_asym_0_11 = progression*I1a_asym_0_11  - (recovery + mortality + age_rate + v_c*v_e)*I1l_asym_0_11 
  dI2a_sym_0_11 = prob.symp.2*foi.0_11*rel_inf_2*S2_0_11   - (progression + mortality + age_rate)*I2a_sym_0_11
  dI2l_sym_0_11 = progression*I2a_sym_0_11   - (recovery + mortality + age_rate)*I2l_sym_0_11
  dI2a_asym_0_11 = (1-prob.symp.2)*rel_inf_2*foi.0_11*S2_0_11 + v_c*v_e*I1a_asym_0_11  - (progression + mortality + age_rate + v_c*v_e)*I2a_asym_0_11 
  dI2l_asym_0_11 = progression*I2a_asym_0_11 + v_c*v_e*I1l_asym_0_11 - (recovery + mortality + age_rate + v_c*v_e)*I2l_asym_0_11 
  dI3a_sym_0_11 = prob.symp.3*foi.0_11*rel_inf_3*S3_0_11  - (progression + mortality + age_rate)*I3a_sym_0_11 
  dI3l_sym_0_11 = progression*I3a_sym_0_11   - (recovery + mortality + age_rate)*I3l_sym_0_11 
  dI3a_asym_0_11 = (1-prob.symp.3)*rel_inf_3*foi.0_11*S3_0_11 + v_c*v_e*I2a_asym_0_11- (progression + mortality + age_rate)*I3a_asym_0_11 
  dI3l_asym_0_11 = progression*I3a_asym_0_11  + v_c*v_e*I2l_asym_0_11 - (recovery + mortality + age_rate)*I3l_asym_0_11 
  dR_0_11   = recovery*(I3l_sym_0_11 + I3l_asym_0_11) + v_c*v_e*S3_0_11  - (mortality + age_rate + recover_wane)*R_0_11
  
  
  ### 12-23 months of age 
  dS1_12_23  = recover_wane*S2_12_23 +age_rate*(M_0_11+S1_0_11)  - (foi.12_23 + mortality + age_rate)*S1_12_23
  dS2_12_23  = recovery*(I1l_sym_12_23+I1l_asym_12_23) +  recover_wane*S3_12_23 + (age_rate)*S2_0_11 - (rel_inf_2*foi.12_23 + mortality + age_rate + recover_wane)*S2_12_23 
  dS3_12_23  = recovery*(I2l_sym_12_23+I2l_asym_12_23)  + recover_wane*R_12_23 + (age_rate)*S3_0_11  - (rel_inf_3*foi.12_23 + mortality + age_rate + recover_wane)*S3_12_23 
  dI1a_sym_12_23 = prob.symp.1*foi.12_23*S1_12_23 + age_rate*I1a_sym_0_11 - (progression + mortality + age_rate)*I1a_sym_12_23 
  dI1l_sym_12_23 = progression*I1a_sym_12_23 + age_rate*I1l_sym_0_11 - (recovery + mortality + age_rate)*I1l_sym_12_23 
  dI1a_asym_12_23 = (1-prob.symp.1)*foi.12_23*S1_12_23  + age_rate*I1a_asym_0_11 - (progression + mortality + age_rate)*I1a_asym_12_23 
  dI1l_asym_12_23 = progression*I1a_asym_12_23 + age_rate*I1l_asym_0_11 - (recovery + mortality + age_rate)*I1l_asym_12_23 
  dI2a_sym_12_23 = prob.symp.2*foi.12_23*rel_inf_2*S2_12_23  + age_rate*I2a_sym_0_11 - (progression + mortality + age_rate)*I2a_sym_12_23
  dI2l_sym_12_23 = progression*I2a_sym_12_23 + age_rate*I2l_sym_0_11  - (recovery + mortality + age_rate)*I2l_sym_12_23
  dI2a_asym_12_23 = (1-prob.symp.2)*rel_inf_2*foi.12_23*S2_12_23  + age_rate*I2a_asym_0_11 - (progression + mortality + age_rate)*I2a_asym_12_23 
  dI2l_asym_12_23 = progression*I2a_asym_12_23  + age_rate*I2l_asym_0_11 - (recovery + mortality + age_rate)*I2l_asym_12_23 
  dI3a_sym_12_23 = prob.symp.3*foi.12_23*rel_inf_3*S3_12_23  + age_rate*I3a_sym_0_11 - (progression + mortality + age_rate)*I3a_sym_12_23 
  dI3l_sym_12_23 = progression*I3a_sym_12_23 + age_rate*I3l_sym_0_11  - (recovery + mortality + age_rate)*I3l_sym_12_23 
  dI3a_asym_12_23 = (1-prob.symp.3)*rel_inf_3*foi.12_23*S3_12_23  + age_rate*I3a_asym_0_11 - (progression + mortality + age_rate)*I3a_asym_12_23 
  dI3l_asym_12_23 = progression*I3a_asym_12_23  + age_rate*I3l_asym_0_11 - (recovery + mortality + age_rate)*I3l_asym_12_23 
  dR_12_23   = recovery*(I3l_sym_12_23 + I3l_asym_12_23)  + (age_rate)*R_0_11 - (mortality + age_rate + recover_wane)*R_12_23
  
  
  ### 24-35 months of age 
  dS1_24_35  = recover_wane*S2_24_35 + (age_rate)*S1_12_23  - (foi.24_35 + mortality + age_rate )*S1_24_35 
  dS2_24_35  = recovery*(I1l_sym_24_35+I1l_asym_24_35) + recover_wane*S3_24_35 + (age_rate)*S2_12_23 - (rel_inf_2*foi.24_35 + mortality + age_rate + recover_wane)*S2_24_35 
  dS3_24_35  = recovery*(I2l_sym_24_35+I2l_asym_24_35) + recover_wane*R_24_35 + (age_rate)*S3_12_23  - (rel_inf_3*foi.24_35 + mortality + age_rate + recover_wane)*S3_24_35 
  dI1a_sym_24_35 = prob.symp.1*foi.24_35*S1_24_35 + age_rate*I1a_sym_12_23 - (progression + mortality + age_rate)*I1a_sym_24_35 
  dI1l_sym_24_35 = progression*I1a_sym_24_35 + age_rate*I1l_sym_12_23 - (recovery + mortality + age_rate)*I1l_sym_24_35 
  dI1a_asym_24_35 = (1-prob.symp.1)*foi.24_35*S1_24_35  + age_rate*I1a_asym_12_23 - (progression + mortality + age_rate)*I1a_asym_24_35 
  dI1l_asym_24_35 = progression*I1a_asym_24_35 + age_rate*I1l_asym_12_23 - (recovery + mortality + age_rate)*I1l_asym_24_35 
  dI2a_sym_24_35 = prob.symp.2*foi.24_35*rel_inf_2*S2_24_35  + age_rate*I2a_sym_12_23 - (progression + mortality + age_rate)*I2a_sym_24_35
  dI2l_sym_24_35 = progression*I2a_sym_24_35 + age_rate*I2l_sym_12_23  - (recovery + mortality + age_rate)*I2l_sym_24_35
  dI2a_asym_24_35 = (1-prob.symp.2)*rel_inf_2*foi.24_35*S2_24_35  + age_rate*I2a_asym_12_23 - (progression + mortality + age_rate)*I2a_asym_24_35 
  dI2l_asym_24_35 = progression*I2a_asym_24_35  + age_rate*I2l_asym_12_23 - (recovery + mortality + age_rate)*I2l_asym_24_35 
  dI3a_sym_24_35 = prob.symp.3*foi.24_35*rel_inf_3*S3_24_35  + age_rate*I3a_sym_12_23 - (progression + mortality + age_rate)*I3a_sym_24_35 
  dI3l_sym_24_35 = progression*I3a_sym_24_35 + age_rate*I3l_sym_12_23  - (recovery + mortality + age_rate)*I3l_sym_24_35 
  dI3a_asym_24_35 = (1-prob.symp.3)*rel_inf_3*foi.24_35*S3_24_35  + age_rate*I3a_asym_12_23 - (progression + mortality + age_rate)*I3a_asym_24_35 
  dI3l_asym_24_35 = progression*I3a_asym_24_35  + age_rate*I3l_asym_12_23 - (recovery + mortality + age_rate)*I3l_asym_24_35 
  dR_24_35   = recovery*(I3l_sym_24_35 + I3l_asym_24_35)  + (age_rate)*R_12_23 - (mortality + age_rate + recover_wane)*R_24_35
  
  
  ### 36-47 months of age ### 
  dS1_36_47  = recover_wane*S2_36_47 + (age_rate)*S1_24_35  - (foi.36_47 + mortality + age_rate )*S1_36_47 
  dS2_36_47  = recovery*(I1l_sym_36_47+I1l_asym_36_47) + recover_wane*S3_36_47  + (age_rate)*S2_24_35 - (rel_inf_2*foi.36_47 + mortality + age_rate + recover_wane)*S2_36_47 
  dS3_36_47  = recovery*(I2l_sym_36_47+I2l_asym_36_47)  + recover_wane*R_36_47 + (age_rate)*S3_24_35  - (rel_inf_3*foi.36_47 + mortality + age_rate + recover_wane)*S3_36_47 
  dI1a_sym_36_47 = prob.symp.1*foi.36_47*S1_36_47 + age_rate*I1a_sym_24_35 - (progression + mortality + age_rate)*I1a_sym_36_47 
  dI1l_sym_36_47 = progression*I1a_sym_36_47 + age_rate*I1l_sym_24_35 - (recovery + mortality + age_rate)*I1l_sym_36_47 
  dI1a_asym_36_47 = (1-prob.symp.1)*foi.36_47*S1_36_47  + age_rate*I1a_asym_24_35 - (progression + mortality + age_rate)*I1a_asym_36_47 
  dI1l_asym_36_47 = progression*I1a_asym_36_47 + age_rate*I1l_asym_24_35 - (recovery + mortality + age_rate)*I1l_asym_36_47 
  dI2a_sym_36_47 = prob.symp.2*foi.36_47*rel_inf_2*S2_36_47  + age_rate*I2a_sym_24_35 - (progression + mortality + age_rate)*I2a_sym_36_47
  dI2l_sym_36_47 = progression*I2a_sym_36_47 + age_rate*I2l_sym_24_35  - (recovery + mortality + age_rate)*I2l_sym_36_47
  dI2a_asym_36_47 = (1-prob.symp.2)*rel_inf_2*foi.36_47*S2_36_47  + age_rate*I2a_asym_24_35 - (progression + mortality + age_rate)*I2a_asym_36_47 
  dI2l_asym_36_47 = progression*I2a_asym_36_47  + age_rate*I2l_asym_24_35 - (recovery + mortality + age_rate)*I2l_asym_36_47 
  dI3a_sym_36_47 = prob.symp.3*foi.36_47*rel_inf_3*S3_36_47  + age_rate*I3a_sym_24_35 - (progression + mortality + age_rate)*I3a_sym_36_47 
  dI3l_sym_36_47 = progression*I3a_sym_36_47 + age_rate*I3l_sym_24_35  - (recovery + mortality + age_rate)*I3l_sym_36_47 
  dI3a_asym_36_47 = (1-prob.symp.3)*rel_inf_3*foi.36_47*S3_36_47  + age_rate*I3a_asym_24_35 - (progression + mortality + age_rate)*I3a_asym_36_47 
  dI3l_asym_36_47 = progression*I3a_asym_36_47  + age_rate*I3l_asym_24_35 - (recovery + mortality + age_rate)*I3l_asym_36_47 
  dR_36_47   = recovery*(I3l_sym_36_47 + I3l_asym_36_47)  + (age_rate)*R_24_35 - (mortality + age_rate + recover_wane)*R_36_47
  
  
  ### 48-59 months of age ### 
  dS1_48_59  = recover_wane*S2_48_59 + (age_rate)*S1_36_47  - (foi.48_59 + mortality + age_rate )*S1_48_59 
  dS2_48_59  = recovery*(I1l_sym_48_59+I1l_asym_48_59) + recover_wane*S3_48_59  + (age_rate)*S2_36_47 - (rel_inf_2*foi.48_59 + mortality + age_rate + recover_wane)*S2_48_59 
  dS3_48_59  = recovery*(I2l_sym_48_59+I2l_asym_48_59)  + recover_wane*R_48_59 + (age_rate)*S3_36_47  - (rel_inf_3*foi.48_59 + mortality + age_rate + recover_wane)*S3_48_59 
  dI1a_sym_48_59 = prob.symp.1*foi.48_59*S1_48_59 + age_rate*I1a_sym_36_47 - (progression + mortality + age_rate)*I1a_sym_48_59 
  dI1l_sym_48_59 = progression*I1a_sym_48_59 + age_rate*I1l_sym_36_47 - (recovery + mortality + age_rate)*I1l_sym_48_59 
  dI1a_asym_48_59 = (1-prob.symp.1)*foi.48_59*S1_48_59  + age_rate*I1a_asym_36_47 - (progression + mortality + age_rate)*I1a_asym_48_59 
  dI1l_asym_48_59 = progression*I1a_asym_48_59 + age_rate*I1l_asym_36_47 - (recovery + mortality + age_rate)*I1l_asym_48_59 
  dI2a_sym_48_59 = prob.symp.2*foi.48_59*rel_inf_2*S2_48_59  + age_rate*I2a_sym_36_47 - (progression + mortality + age_rate)*I2a_sym_48_59
  dI2l_sym_48_59 = progression*I2a_sym_48_59 + age_rate*I2l_sym_36_47  - (recovery + mortality + age_rate)*I2l_sym_48_59
  dI2a_asym_48_59 = (1-prob.symp.2)*rel_inf_2*foi.48_59*S2_48_59  + age_rate*I2a_asym_36_47 - (progression + mortality + age_rate)*I2a_asym_48_59 
  dI2l_asym_48_59 = progression*I2a_asym_48_59  + age_rate*I2l_asym_36_47 - (recovery + mortality + age_rate)*I2l_asym_48_59 
  dI3a_sym_48_59 = prob.symp.3*foi.48_59*rel_inf_3*S3_48_59  + age_rate*I3a_sym_36_47 - (progression + mortality + age_rate)*I3a_sym_48_59 
  dI3l_sym_48_59 = progression*I3a_sym_48_59 + age_rate*I3l_sym_36_47  - (recovery + mortality + age_rate)*I3l_sym_48_59 
  dI3a_asym_48_59 = (1-prob.symp.3)*rel_inf_3*foi.48_59*S3_48_59  + age_rate*I3a_asym_36_47 - (progression + mortality + age_rate)*I3a_asym_48_59 
  dI3l_asym_48_59 = progression*I3a_asym_48_59  + age_rate*I3l_asym_36_47 - (recovery + mortality + age_rate)*I3l_asym_48_59 
  dR_48_59   = recovery*(I3l_sym_48_59 + I3l_asym_48_59)  + (age_rate)*R_36_47 - (mortality + age_rate + recover_wane)*R_48_59
  
  
  ### 60 and up months of age ### 
  dS1_60_up  = recover_wane*S2_60_up + (age_rate)*S1_48_59  - (foi.60_up + mortality   )*S1_60_up 
  dS2_60_up  = recovery*(I1l_sym_60_up+I1l_asym_60_up)  + recover_wane*S3_60_up + (age_rate)*S2_48_59 - (rel_inf_2*foi.60_up + mortality   + recover_wane)*S2_60_up 
  dS3_60_up  = recovery*(I2l_sym_60_up+I2l_asym_60_up)  + recover_wane*R_60_up + (age_rate)*S3_48_59  - (rel_inf_3*foi.60_up + mortality  + recover_wane)*S3_60_up 
  dI1a_sym_60_up = prob.symp.1*foi.60_up*S1_60_up + age_rate*I1a_sym_48_59 - (progression + mortality )*I1a_sym_60_up 
  dI1l_sym_60_up = progression*I1a_sym_60_up + age_rate*I1l_sym_48_59 - (recovery + mortality )*I1l_sym_60_up 
  dI1a_asym_60_up = (1-prob.symp.1)*foi.60_up*S1_60_up  + age_rate*I1a_asym_48_59 - (progression + mortality )*I1a_asym_60_up 
  dI1l_asym_60_up = progression*I1a_asym_60_up + age_rate*I1l_asym_48_59 - (recovery + mortality )*I1l_asym_60_up 
  dI2a_sym_60_up = prob.symp.2*foi.60_up*rel_inf_2*S2_60_up  + age_rate*I2a_sym_48_59 - (progression + mortality )*I2a_sym_60_up
  dI2l_sym_60_up = progression*I2a_sym_60_up + age_rate*I2l_sym_48_59  - (recovery + mortality )*I2l_sym_60_up
  dI2a_asym_60_up = (1-prob.symp.2)*rel_inf_2*foi.60_up*S2_60_up  + age_rate*I2a_asym_48_59 - (progression + mortality )*I2a_asym_60_up 
  dI2l_asym_60_up = progression*I2a_asym_60_up  + age_rate*I2l_asym_48_59 - (recovery + mortality )*I2l_asym_60_up 
  dI3a_sym_60_up = prob.symp.3*foi.60_up*rel_inf_3*S3_60_up  + age_rate*I3a_sym_48_59 - (progression + mortality )*I3a_sym_60_up 
  dI3l_sym_60_up = progression*I3a_sym_60_up + age_rate*I3l_sym_48_59  - (recovery + mortality )*I3l_sym_60_up 
  dI3a_asym_60_up = (1-prob.symp.3)*rel_inf_3*foi.60_up*S3_60_up  + age_rate*I3a_asym_48_59 - (progression + mortality )*I3a_asym_60_up 
  dI3l_asym_60_up = progression*I3a_asym_60_up  + age_rate*I3l_asym_48_59 - (recovery + mortality )*I3l_asym_60_up 
  dR_60_up   = recovery*(I3l_sym_60_up + I3l_asym_60_up)  + (age_rate)*R_48_59 - (mortality + recover_wane)*R_60_up
  
  
  #-----*-----*-----*-----*-----*-----*-----*-----#
  # Output
  #-----*-----*-----*-----*-----*-----*-----*-----#
  
  # Derivatives of all ODEs
  res = c(dM_0_11,  dS1_0_11,   dS2_0_11,   dS3_0_11,   dI1a_sym_0_11,  dI1a_asym_0_11,  dI1l_sym_0_11, dI1l_asym_0_11,  
          dI2a_sym_0_11, dI2a_asym_0_11,  dI2l_sym_0_11, dI2l_asym_0_11,  dI3a_sym_0_11, dI3a_asym_0_11,  dI3l_sym_0_11,  dI3l_asym_0_11,  dR_0_11,
          dS1_12_23, dS2_12_23, dS3_12_23, dI1a_sym_12_23,  dI1a_asym_12_23,  dI1l_sym_12_23, dI1l_asym_12_23,  
          dI2a_sym_12_23, dI2a_asym_12_23,  dI2l_sym_12_23, dI2l_asym_12_23,  dI3a_sym_12_23, dI3a_asym_12_23,  dI3l_sym_12_23,  dI3l_asym_12_23,  dR_12_23,
          dS1_24_35, dS2_24_35, dS3_24_35, dI1a_sym_24_35,  dI1a_asym_24_35,  dI1l_sym_24_35, dI1l_asym_24_35,  
          dI2a_sym_24_35, dI2a_asym_24_35,  dI2l_sym_24_35, dI2l_asym_24_35,  dI3a_sym_24_35, dI3a_asym_24_35,  dI3l_sym_24_35,  dI3l_asym_24_35,  dR_24_35,
          dS1_36_47, dS2_36_47, dS3_36_47, dI1a_sym_36_47,  dI1a_asym_36_47,  dI1l_sym_36_47, dI1l_asym_36_47,  
          dI2a_sym_36_47, dI2a_asym_36_47,  dI2l_sym_36_47, dI2l_asym_36_47,  dI3a_sym_36_47, dI3a_asym_36_47,  dI3l_sym_36_47,  dI3l_asym_36_47,  dR_36_47,
          dS1_48_59, dS2_48_59, dS3_48_59, dI1a_sym_48_59,  dI1a_asym_48_59,  dI1l_sym_48_59, dI1l_asym_48_59,  
          dI2a_sym_48_59, dI2a_asym_48_59,  dI2l_sym_48_59, dI2l_asym_48_59,  dI3a_sym_48_59, dI3a_asym_48_59,  dI3l_sym_48_59,  dI3l_asym_48_59,  dR_48_59,
          dS1_60_up, dS2_60_up, dS3_60_up, dI1a_sym_60_up,  dI1a_asym_60_up,  dI1l_sym_60_up, dI1l_asym_60_up,  
          dI2a_sym_60_up, dI2a_asym_60_up,  dI2l_sym_60_up, dI2l_asym_60_up,  dI3a_sym_60_up, dI3a_asym_60_up,  dI3l_sym_60_up,  dI3l_asym_60_up,  dR_60_up)
  
  
  # Derivatives of overall population change
  ## consider all ODE's in- and out-flows
  dP_dt= as.numeric(sum(res))
  
  derivs <- as.list(res)
  
  list(res,
       # overall population change
       dP_dt=dP_dt,
       # fois
       foi.0_11=foi.0_11,
       foi.12_23=foi.12_23, foi.24_35=foi.24_35, foi.36_47=foi.36_47, foi.48_59=foi.48_59,foi.60_up=foi.60_up,
       # compartment derivatives
       derivs
       
  )
  
}
