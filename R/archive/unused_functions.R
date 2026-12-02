# Functions from R/helper_functions.R that the current pipeline does not call.
# Not sourced by R/functions/load_functions.R. Some need ggpubr or SobolSequence.
# Split verbatim from R/helper_functions.R (Kayoko Shioda, 11/19/26).

#------------------------------------------------------------------------------#
# Linearly impute vax coverage at birth between 2006 and 2010 using future years' data
#------------------------------------------------------------------------------#
impute_linear_vax <- function(df) {
  train_data <- subset(df, birth_yr %in% c(2011, 2020))
  model <- lm(coverage ~ birth_yr, data = train_data)
  df$imputed <- FALSE
  target_rows <- which(df$birth_yr >= 2006 & df$birth_yr <= 2010)
  df$coverage[target_rows] <- predict(model, newdata = data.frame(birth_yr = df$birth_yr[target_rows]))
  df$imputed[target_rows] <- TRUE
  return(df)
}


plot_last7years_compartment <- function(data, time_column = "time", years,
                                        age_groups = c("0_11", 
                                                       "12_23", "24_35", "36_47", "48_59", "60_up")
                                        ) {
  
  pattern <- paste0("_(", paste(age_groups, collapse = "|"), ")$")
  
  
  data_long <- data %>%
    pivot_longer(
      cols = matches(pattern),
      names_to = "variable",
      values_to = "value"
    ) %>%
    
    mutate(
      age_group = str_extract(variable, paste0("(", paste(age_groups, collapse = "|"), ")$")),
      metric = str_remove(variable, paste0("_(", paste(age_groups, collapse = "|"), ")$"))
    ) 
  
  p <- ggplot(data_long, aes(x = .data[[time_column]], y = value, color = metric)) +
    geom_line(linewidth = 1) +
    facet_wrap(~ age_group, scales = "free_y") +
    scale_y_log10() +
    labs(
         x = "Time", y = "Value") +
    theme_minimal() +
    theme(legend.position = "none")
  

  return(p)

}


incidence_plot <- function(sim_data,  
                           observed_data#,
                          # hosp_rate
                           ){
  
  # Incidence
  ## simulated incidence
  
  
  incidence_all_age <- 
    sim_incidence(out = sim_data
                  
    )
  
  
  
  merge_obs_sim_plot <- function(obs, sim ) {
    start_date = "2001-01-01"
    
    sim_last <- tail(sim, nrow(obs) # 330 rows = 5 observed age group * 66 time steps
                     )
    
    sim_last <- sim_last %>%
      mutate(age_num = case_when(
        age_group == "0_11"   ~ 0,
        age_group == "12_23"  ~ 1,
        age_group == "24_35"  ~ 2,
        age_group == "36_47"  ~ 3,
        age_group == "48_59"  ~ 4,
        TRUE ~ NA_real_
      ))
    
    obs <- obs %>% rename(age_num = agegrp4.x)
    
    obs <- obs %>%
      group_by(age_num) %>%
      mutate(time_index = row_number()) %>%
      ungroup()
    
    sim_last <- sim_last %>%
      group_by(age_num) %>%
      mutate(time_index = row_number()) %>%
      ungroup()
    
    start_date <- as.Date(start_date)
    
    time_dates <- sim_last %>%
      distinct(time_index) %>%
      arrange(time_index) %>%
      mutate(date = seq.Date(from = start_date, by = "month", length.out = n()))
    
    sim_last <- sim_last %>% left_join(time_dates, by = "time_index")
    
    merged_data <- merge(obs, sim_last %>% select(-date), by = c("age_num", "time_index")
    )
    
    p <- ggplot(merged_data, aes(x = date)) +
      geom_line(aes(y = monthly_incidence_per_1e4_py, linetype = "Simulated")) +
      #geom_line(aes(y = wgt_avg_rvge.x, linetype = "Observed")) +
      geom_line(aes(y = roll_unvax, linetype = "Observed")) +
      facet_wrap(~ age_num, scales = "free_y") +
      labs(x = "Date", y = "Value", linetype = "Series") +
      scale_linetype_manual(
        name = "",
        breaks = c("Simulated", "Observed"),
        values = c("Simulated" = 1, "Observed" = 2)
      )+
      theme_minimal() +
      ylab("Monthly incidence per 10,000 person years")+
      theme(legend.position = "bottom")
    return(p)
  }
  
  output <- list()
  
  output$all_incidence <- incidence_all_age
  
  output$sim_obs <- merge_obs_sim_plot(obs = observed_data, sim =  incidence_all_age$monthly %>% filter(age_group != "60_up")
                                       )
  
  output

 
}


#------------------------------------------------------------------------------#
# Wrapper function for script 2
#------------------------------------------------------------------------------#
pre_vax_plots <- function(optim_pars, title){
  #------------------------------------------------------------------------------#
  # Environmental variables 
  #------------------------------------------------------------------------------#
  
  start_yr=optim_pars$start_yr;end_yr=optim_pars$end_yr;
  
  
  #------------------------------------------------------------------------------#
  # Explore optim results, graphs
  #------------------------------------------------------------------------------#

  
  
  # inci w/o dispersion
  inci <-
    incidence_plot(sim_data= optim_pars$out,
                   observed_data =
                     rota_inci_0to4_yrs %>%
                     filter(date <= "2006-06-01")# %>%
                   #filter(date != "2001-01-01")
                   
    )
  
  
  
  
  
  #------------------------------------------------------------------------------#
  # compartment derivatives
  #------------------------------------------------------------------------------#
  
  derivative_plot_all_time <- 
    optim_pars$derivatives %>% 
    pivot_longer(
      cols      = -time,
      names_to  = "compartment",
      values_to = "d_dt"
    ) %>% 
    ggplot(., aes(x = time, y = d_dt, color = compartment)) +
    geom_line() +
    labs(
      x     = "Time",
      y     = "d(compartment)/dt",
      title = "All Compartmental Derivatives, whole ts"
    ) +
    theme_minimal() + 
    theme(legend.position = "none") 
  
  derivative_plot_model_fitting_time <- 
    optim_pars$derivatives %>%
    filter(time >= (max(time)- 66*(days_in_yr/12))
    ) %>% 
    pivot_longer(
      cols      = -time,
      names_to  = "compartment",
      values_to = "d_dt"
    ) %>% 
    ggplot(., aes(x = time, y = d_dt, color = compartment)) +
    geom_line() +
    labs(
      x     = "Time",
      y     = "d(compartment)/dt",
      title = "All Compartmental Derivatives, modell-fitting time"
    ) +
    theme_minimal() + 
    theme(legend.position = "none") 
  
  
  ggarrange(
    #single_compart,
    derivative_plot_all_time,
    derivative_plot_model_fitting_time,
    inci$sim_obs,
    nrow = 1, ncol = 3#,
    # top = textGrob(
    #   title,
    #   gp = gpar(fontface = "bold", fontsize = 16)
    # )
  )
  
  
}


post_vax_diagnosis_plots <- 
  function(outputs, title){

    out_w_vax <- outputs$out_w_vax
    out_wo_vax <- outputs$out_wo_vax
    sim_incidence_post_vax <- outputs$sim_incidence_post_vax
    sim_incidence_post_vax_wo_vax <- outputs$sim_incidence_post_vax_wo_vax
    
    
w_vax_compart <- 
  plot_last7years_compartment(data = out_w_vax, years = "all")

wo_vax_compart <-
  plot_last7years_compartment(data = out_wo_vax, years = "all") 

post_vax_plot <- 
  ggarrange(
    sim_incidence_post_vax$monthly %>% 
      ggplot(., aes(x = month)) +
      geom_line(aes(y = monthly_incidence_per_1e4_py)) +
      facet_wrap(~ age_group, scales = "free_y"), 
    
    
    sim_incidence_post_vax_wo_vax$monthly %>% 
      ggplot(., aes(x = month)) +
      geom_line(aes(y = monthly_incidence_per_1e4_py)) +
      facet_wrap(~ age_group, scales = "free_y"),
    
    w_vax_compart, wo_vax_compart,
    
    nrow = 2, ncol=2
  )

post_vax_plot <- annotate_figure(
  post_vax_plot,
  top = text_grob(title, face = "bold", size = 14)
)

post_vax_plot

  }


#------------------------------------------------------------------------------#
# Plot beta in naive and dynamic models
#------------------------------------------------------------------------------#

plot_beta0 <- function(optim_pars_naive, optim_pars_driven) {
  
  # Extract beta_0
  beta0_vals <- c(
    Naive  = as.numeric(optim_pars_naive$par_original_scale["beta_0"]),
    Dynamic = as.numeric(optim_pars_driven$par_original_scale["beta_0"])
  )
  
  df <- data.frame(
    model = factor(names(beta0_vals), levels = c("Naive", "Dynamic")),
    beta_0 = as.numeric(beta0_vals)
  )
  
  ggplot2::ggplot(df, ggplot2::aes(x = model, y = beta_0)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::labs(x = NULL, y = expression(beta[0])) +
    ggplot2::theme_classic()
}


# incidence_plot_naive_driven (commented out in the original)
# incidence_plot_naive_driven  <- 
#   function(sim_data_naive,
#            sim_data_driven,
#            observed_data) {
#     
#     # Compute simulated incidence for each model
#     incidence_naive  <- sim_incidence(out = sim_data_naive)
#     incidence_driven <- sim_incidence(out = sim_data_driven)
#     
#     map_age_time <- function(df) {
#       df %>%
#         dplyr::mutate(
#           age_num = dplyr::case_when(
#             age_group == "0_11"  ~ 0L,
#             age_group == "12_23" ~ 1L,
#             age_group == "24_35" ~ 2L,
#             age_group == "36_47" ~ 3L,
#             age_group == "48_59" ~ 4L,
#             TRUE ~ NA_integer_
#           )
#         ) %>%
#         dplyr::group_by(age_num) %>%
#         dplyr::mutate(time_index = dplyr::row_number()) %>%
#         dplyr::ungroup() %>%
#         dplyr::mutate(
#           age_num    = as.integer(age_num),
#           time_index = as.integer(time_index)
#         )
#     }
#     
#     sim_n_last <- incidence_naive$monthly  %>%
#       dplyr::filter(age_group != "60_up") %>%
#       utils::tail(n = nrow(observed_data)) %>%
#       map_age_time()
#     
#     sim_d_last <- incidence_driven$monthly %>%
#       dplyr::filter(age_group != "60_up") %>%
#       utils::tail(n = nrow(observed_data)) %>%
#       map_age_time()
#     
#     obs2 <- observed_data %>%
#       dplyr::rename(age_num_raw = agegrp4.x) %>%
#       dplyr::mutate(
#         age_num = as.integer(as.character(age_num_raw))
#       ) %>%
#       dplyr::select(-age_num_raw) %>%
#       dplyr::group_by(age_num) %>%
#       dplyr::mutate(time_index = dplyr::row_number()) %>%
#       dplyr::ungroup() %>%
#       dplyr::mutate(
#         age_num    = as.integer(age_num),
#         time_index = as.integer(time_index)
#       )
#     
#     merged <- obs2 %>%
#       dplyr::left_join(
#         sim_n_last %>%
#           dplyr::select(age_num, time_index,
#                         Naive = monthly_incidence_per_1e4_py),
#         by = c("age_num", "time_index")
#       ) %>%
#       dplyr::left_join(
#         sim_d_last %>%
#           dplyr::select(age_num, time_index,
#                         Driven = monthly_incidence_per_1e4_py),
#         by = c("age_num", "time_index")
#       )
#     
#     plot_df <- merged %>%
#       dplyr::select(age_num, date, Observed = roll_unvax, Naive, Driven) %>%
#       tidyr::pivot_longer(
#         cols = c("Observed", "Naive", "Driven"),
#         names_to = "Series", values_to = "value"
#       )
#     
#     p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = date, y = value, linetype = Series)) +
#       ggplot2::geom_line() +
#       ggplot2::facet_wrap(~ age_num, scales = "free_y", ncol = 1) +
#       ggplot2::labs(
#         x = "Date",
#         y = "Monthly incidence per 10,000 person years",
#         linetype = ""
#       ) +
#       ggplot2::scale_linetype_manual(values = c("Naive" = 1, "Driven" = 3, "Observed" = 2)) +
#       ggplot2::theme_minimal() +
#       ggplot2::theme(legend.position = "bottom")
#     
#     list(
#       incidence_naive  = incidence_naive,
#       incidence_driven = incidence_driven,
#       sim_obs          = p
#     )
#   }


#------------------------------------------------------------------------------#
# function of sample-importance resampling for beta_0
#------------------------------------------------------------------------------#
sp_imp_resp_beta_0 <- function(obs_rota_incidence,      # observed data
                               mle_pars ,   # data frame/list with phi, amplitude, disperse_par at original scale
                               beta0_low,    # lower bound for beta_0
                               beta0_high,   # upper bound for beta_0
                               nsample,
                               times,      # number of years in time series
                               start_compart
) {
  
  
  # 2. Sample beta_0 from a uniform prior using Sobol sequence
  sobol_sample <- sobolSequence.points(2, count = nsample)
  
  
  ## map [0,1] Sobol samples to [beta0_low, beta0_high]
  beta0_vals <- beta0_low + (beta0_high - beta0_low) * sobol_sample[, 1]
  
  
  
  samples <- tibble::tibble(
    beta0_original = beta0_vals,
    beta0_log = log(beta0_vals),
    NLL   = NA_real_
  )
  
  
  
  # 3. For each beta_0, compute negative log-likelihood
  ## transform fixed parameters to logit/log scale from original scale
  fix_vals_trans <- 
    c(
      'phi' =logit(mle_pars[["phi"]]), 
      
      'amplitude' =logit(mle_pars[["amplitude"]]/0.25 ), 
      
      'disperse_par' =log(mle_pars[["disperse_par"]])
    )
  
  
  
  for (i in seq_len(nsample)
  ) {
    
    params_transformed = c(
      c(
        'beta_0' =   samples$beta0_log[i],
        
        'phi' = fix_vals_trans[["phi"]], 
        
        'amplitude' =  fix_vals_trans[["amplitude"]], 
        
        'disperse_par' = fix_vals_trans[["disperse_par"]]
      )
    )
    
    samples$NLL[i] <- 
      likl_function(params =params_transformed, # the parameters are read in transformed scale
                    observed_incidence = obs_rota_incidence,
                    times = times, # time of time series
                    xstart = start_compart
      )
    
    print(i)
  }
  
  
  ## 4. Convert NLL to weights
  samples <- samples %>%
    dplyr::mutate(
      prob = exp(-(NLL - min(NLL, na.rm = TRUE)))  # relative likelihood
    )
  
  ## 5. Resample beta_0 according to their likelihood weights
  index    <- sample(seq_len(nsample), nsample, replace = TRUE, prob = samples$prob)
  resample <- samples[index, ]
  
  return(resample)
}


#------------------------------------------------------------------------------#
# function visualizing result for sample-importance resampling
#------------------------------------------------------------------------------#
sp_resp_diagnosisbeta_0 <- 
  function(resample, mle_beta_0){
    ntiles <- c(0.025, 0.5, 0.975)
    hist(resample$beta0_original, main="beta0_original") 
    abline(v = quantile(resample[,"beta0_original"], probs = ntiles), col = "red", lwd = 2, lty = 2)
    abline(v = mle_beta_0, col = "blue", lwd = 2, lty = 2)
    
    
  }



#------------------------------------------------------------------------------#
# generating sampled parameter values
#------------------------------------------------------------------------------#
make_beta0_chunks <- function(beta0_low, beta0_high,
                              phi_low, phi_high,
                              amplitude_low, amplitude_high,
                              disperse_low, disperse_high,
                              nsample_total,
                              n_chunks,
                              out_dir ) {
  
  if (!dir_exists(out_dir)) dir_create(out_dir)
  
  # sobol samples
  sob <- sobolSequence.points(4, count = nsample_total)  
  
  # convert sobol samples to original parameter range, except amplitude 
  beta0_vals <- beta0_low + (beta0_high - beta0_low) * sob[, 1] 
  phi_vals   <- phi_low   + (phi_high   - phi_low)   * sob[, 2]
  
  # amplitude: sample unit amp_u in (0,1) so logit(amp_u) matches
  # likelihood mapping amplitude = 0.25 * expit(amplitude_logit)
  u_low  <- amplitude_low  / 0.25
  u_high <- amplitude_high / 0.25
  amp_u  <- u_low + (u_high - u_low) * sob[, 3]
  
  amp_vals <- 0.25 * amp_u
  
  disp_vals  <- disperse_low  + (disperse_high  - disperse_low)  * sob[, 4]
  
  design <- tibble(
    sample_id      = seq_len(nsample_total),
    
    beta0_original = beta0_vals,
    phi_original      = phi_vals,
    amplitude_original= amp_vals,
    disperse_original = disp_vals,
    beta0_log      = log(beta0_vals),
    phi_logit         = logit(phi_vals),
    amplitude_logit   = logit(amp_u),
    disperse_log      = log(disp_vals)
  )
  
  chunk_id <- ceiling(design$sample_id / ceiling(nsample_total / n_chunks))
  design <- mutate(design, chunk_id = chunk_id)
  
  # write each chunk to a file
  for (k in seq_len(max(chunk_id))) {
    chunk <- filter(design, chunk_id == k)
    saveRDS(chunk, file.path(out_dir,sprintf("beta0_chunk_%s_%03d.rds", date, k)
    )
    )
  }
  
}
