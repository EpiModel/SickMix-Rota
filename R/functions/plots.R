# Figures. plot_npi_impact is called by the report stage (Figures 3 and S3).
# incidence_plot_naive_driven_ci is not called by the pipeline; it makes Figure S2.
# Split verbatim from R/helper_functions.R (Kayoko Shioda, 11/19/26).

#------------------------------------------------------------------------------#
# observe vs. simulated incidence from naive and driven models
#------------------------------------------------------------------------------#


incidence_plot_naive_driven_ci <- function(sim_data_naive,
                                           sim_data_naive_up,
                                           sim_data_naive_down,
                                           sim_data_driven,
                                           sim_data_driven_up,
                                           sim_data_driven_down,
                                           observed_data) {
  
  incidence_naive       <- sim_incidence(out = sim_data_naive)
  incidence_naive_up    <- sim_incidence(out = sim_data_naive_up)
  incidence_naive_down  <- sim_incidence(out = sim_data_naive_down)
  
  incidence_driven      <- sim_incidence(out = sim_data_driven)
  incidence_driven_up   <- sim_incidence(out = sim_data_driven_up)
  incidence_driven_down <- sim_incidence(out = sim_data_driven_down)
  
  map_age_time <- function(df) {
    df %>%
      dplyr::mutate(
        age_num = dplyr::case_when(
          age_group %in% c("0_11", "0-11")   ~ 0L,
          age_group %in% c("12_23", "12-23") ~ 1L,
          age_group %in% c("24_35", "24-35") ~ 2L,
          age_group %in% c("36_47", "36-47") ~ 3L,
          age_group %in% c("48_59", "48-59") ~ 4L,
          TRUE ~ NA_integer_
        )
      ) %>%
      dplyr::filter(!is.na(age_num)) %>%
      dplyr::arrange(age_num, month) %>%
      dplyr::group_by(age_num) %>%
      dplyr::mutate(time_index = dplyr::row_number()) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        age_num    = as.integer(age_num),
        time_index = as.integer(time_index)
      )
  }
  
  n_obs_months <- observed_data %>%
    dplyr::filter(agegrp4.x == 0) %>%
    nrow()
  
  prep_sim <- function(incidence_obj) {
    incidence_obj$monthly %>%
      dplyr::filter(age_group != "60_up") %>%
      dplyr::filter(month %in% ((max(month) - n_obs_months + 1):max(month))) %>%
      map_age_time()
  }
  
  sim_n      <- prep_sim(incidence_naive)
  sim_n_up   <- prep_sim(incidence_naive_up)
  sim_n_down <- prep_sim(incidence_naive_down)
  
  sim_d      <- prep_sim(incidence_driven)
  sim_d_up   <- prep_sim(incidence_driven_up)
  sim_d_down <- prep_sim(incidence_driven_down)
  
  obs2 <- observed_data %>%
    dplyr::rename(age_num_raw = agegrp4.x) %>%
    dplyr::mutate(age_num = as.integer(as.character(age_num_raw))) %>%
    dplyr::select(-age_num_raw) %>%
    dplyr::arrange(age_num, date) %>%
    dplyr::group_by(age_num) %>%
    dplyr::mutate(time_index = dplyr::row_number()) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      age_num    = as.integer(age_num),
      time_index = as.integer(time_index)
    )
  
  plot_naive <- obs2 %>%
    dplyr::left_join(
      sim_n %>%
        dplyr::select(age_num, time_index, sim = monthly_incidence_per_1e4_py),
      by = c("age_num", "time_index")
    ) %>%
    dplyr::left_join(
      sim_n_up %>%
        dplyr::select(age_num, time_index, upper = monthly_incidence_per_1e4_py),
      by = c("age_num", "time_index")
    ) %>%
    dplyr::left_join(
      sim_n_down %>%
        dplyr::select(age_num, time_index, lower = monthly_incidence_per_1e4_py),
      by = c("age_num", "time_index")
    ) %>%
    dplyr::mutate(model = "Naive")
  
  plot_driven <- obs2 %>%
    dplyr::left_join(
      sim_d %>%
        dplyr::select(age_num, time_index, sim = monthly_incidence_per_1e4_py),
      by = c("age_num", "time_index")
    ) %>%
    dplyr::left_join(
      sim_d_up %>%
        dplyr::select(age_num, time_index, upper = monthly_incidence_per_1e4_py),
      by = c("age_num", "time_index")
    ) %>%
    dplyr::left_join(
      sim_d_down %>%
        dplyr::select(age_num, time_index, lower = monthly_incidence_per_1e4_py),
      by = c("age_num", "time_index")
    ) %>%
    dplyr::mutate(model = "Dynamic")
  
  plot_df <- dplyr::bind_rows(plot_naive, plot_driven) %>%
    dplyr::mutate(
      model = factor(model, levels = c("Naive", "Dynamic"))
    )
  
  label_df <- data.frame(
    age_num = c(0L, 0L),
    model   = factor(c("Naive", "Dynamic"), levels = c("Naive", "Dynamic")),
    date    = as.Date(c("2001-07-01", "2001-07-01")),
    y       = c(Inf, Inf),
    lab     = c("a", "b")
  )
  
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = date)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper),
      fill = "gray70",
      alpha = 0.5,
      show.legend = FALSE
    ) +
    ggplot2::geom_line(
      ggplot2::aes(y = sim, linetype = "Simulated"),
      linewidth = 0.2
    ) +
    ggplot2::geom_line(
      ggplot2::aes(y = roll_unvax, linetype = "Observed"),
      linewidth = 0.2
    ) +
    ggplot2::geom_text(
      data = label_df,
      ggplot2::aes(x = date, y = y, label = lab),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 7,
      hjust = 2,
      vjust = -0.8
    ) +
    ggplot2::facet_grid(age_num ~ model, scales = "free_y") +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      x = "Year",
      y = "Monthly inpatient RVGE rates per 10,000 person-years",
      linetype = ""
    ) +
    ggplot2::scale_linetype_manual(
      values = c("Simulated" = 1, "Observed" = 2)
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(t = 18, r = 10, b = 5, l = 5),
      axis.title.x = ggplot2::element_text(size = 16),
      axis.title.y = ggplot2::element_text(size = 16),
      axis.text.x  = ggplot2::element_text(size = 13),
      axis.text.y  = ggplot2::element_text(size = 13),
      strip.text   = ggplot2::element_text(size = 14),
      legend.title = ggplot2::element_text(size = 14),
      legend.text  = ggplot2::element_text(size = 13)
    )
  
  p
}


#------------------------------------------------------------------------------#
# Result visualization
#------------------------------------------------------------------------------#
plot_npi_impact <- function(case_count_pt_lower_upper, y_name){
  case_count_intervention_impact <- 
    case_count_pt_lower_upper|> 
    mutate(type = c("pt_est", "lower", "upper")) |> 
    mutate(    q_all_reduction_d = (no_intervention_d - q_all_d)/no_intervention_d,
               q_sym_reduction_d = (no_intervention_d - q_sym_d)/no_intervention_d,
               infect_sym_0.5_reduction_d = (no_intervention_d - infect_reduce_sym_0.5_d)/no_intervention_d,
               
               q_all_reduction_n = (no_intervention_n - q_all_n)/no_intervention_n,
               q_sym_reduction_n = (no_intervention_n - q_sym_n)/no_intervention_n,
               infect_sym_0.5_reduction_n = (no_intervention_n - infect_reduce_sym_0.5_n)/no_intervention_n
    )
  
  intervention_impact <- 
    case_count_intervention_impact |> 
    select(type, q_all_reduction_d, q_sym_reduction_d, 
           infect_sym_0.5_reduction_d, 
           q_all_reduction_n, q_sym_reduction_n,
           infect_sym_0.5_reduction_n
    )
  
  intervention_levels <- c(
    "Quarantine and Isolation",
    "Isolation",
    "50% infectiousness reduction"
  )
  
  plot_df <- intervention_impact |>
    pivot_longer(
      cols = -type,
      names_to = "measure",
      values_to = "value"
    ) |>
    mutate(
      model = if_else(grepl("_d$", measure), "d", "n"),
      intervention = case_when(
        grepl("^q_all_reduction_", measure) ~ "Quarantine and Isolation",
        grepl("^q_sym_reduction_", measure) ~ "Isolation",
        grepl("^infect_sym_0\\.5_reduction_", measure) ~ "50% infectiousness reduction"
      )
    ) |>
    select(-measure) |>
    pivot_wider(
      names_from = type,
      values_from = value
    ) |>
    mutate(
      # lower and upper are the runs at the lower and upper beta_0 limits.
      # Some reductions rise with beta_0 and others fall, so order the ends.
      ymin = pmin(pt_est, lower, upper),
      ymax = pmax(pt_est, lower, upper),
      intervention = factor(intervention, levels = intervention_levels),
      model = factor(model, levels = c("n", "d")),
      label = 
        paste0(
        paste0(round(pt_est * 100, 1), "%"), " (95%CI:",
        paste0(round(ymin * 100, 1), "%"), ",",
        paste0(round(ymax * 100, 1), "%"), ")"
        )
    ) |>
    droplevels()
  
  
  panel_labels <- data.frame(
    intervention = factor(
      c(
        "Quarantine and Isolation",
        "Isolation",
        "50% infectiousness reduction"
      ),
      levels = levels(plot_df$intervention)
    ),
    panel_label = c("a", "b", "c")
  )
  
  
  
  # visualization
  out <- list()
  out$plot <- 
    ggplot(plot_df, aes(x = model, y = pt_est)) +
    geom_bar(stat = "identity", width = 0.7) +
    geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 0.15) +
    geom_text(
      data = panel_labels,
      aes(x = -Inf, y = Inf, label = panel_label),
      inherit.aes = FALSE,
      hjust = -0.6,
      vjust = 0.03,
      fontface = "bold",
      size = 6
    ) +
    facet_wrap(~ intervention, ncol = 3, scales = "free_y") +
    scale_x_discrete(labels = c("n" = "Naive", "d" = "Dynamic")) +
    coord_cartesian(clip = "off") +
    scale_y_continuous(
      labels = label_percent(accuracy = 0.1),
      expand = expansion(mult = c(0, 0.16))
    ) +
    labs(
      x = "",
      y = y_name,
      fill = ""
    ) +
    theme_minimal()+ 
    theme( plot.margin = margin(t = 18, r = 10, b = 10, l = 10), 
           legend.text = element_text(size = 12), 
           strip.text = element_text(size = 13, face = "bold"), 
           legend.position = "bottom", axis.title.x = element_text(face = "bold", size = 13), 
           axis.text.x = element_text(size = 11), axis.text.y = element_text(size = 11)
           )
  
  out$plot_ests <-   plot_df
  out
}
