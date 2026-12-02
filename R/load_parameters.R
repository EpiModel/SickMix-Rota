#------------------------------------------------------------------------------#
# number of days in a year
#------------------------------------------------------------------------------#
days_in_yr = 365.25
#------------------------------------------------------------------------------#
# population distribution in Portland, OR
#------------------------------------------------------------------------------#


# sex specific
pop_data <- 
  read.csv("./data/input/population/age_sex_pop_2018_portland.csv")  %>%
  select(-1) |> 
  slice(107:199) |> rename( age =1, male =2, female =3, total =4) |> 
  mutate(
    age = as.integer(str_extract(age, "^\\d+")),
    total = as.numeric(total)
  )


## Defining population size used for calculating starting compartment size in the model
u1_pop = pop_data %>% filter(age ==0) %>% pull(total) # population < 1 year of age (i.e., [0,1))
y1_pop = pop_data %>% filter(age ==1) %>% pull(total) # population of [1,2) year of age
y2_pop = pop_data %>% filter(age ==2) %>% pull(total) # population of [2,3) year of age
y3_pop = pop_data %>% filter(age ==3) %>% pull(total) # population of [3,4) year of age
y4_pop = pop_data %>% filter(age ==4) %>% pull(total) # population of [4,5) year of age
pop_5up = pop_data %>% filter(!(age %in% c(0:4))) %>% pull(total) %>% sum  # population >=5 years of age

pop_size= u1_pop+y1_pop+y2_pop+y3_pop+y4_pop+pop_5up


#----------------------------------------------------------------------------------------------#
# ODE initial states / set up
#----------------------------------------------------------------------------------------------#

if (start_yr == 0){ # the ts starts at year 0,  Model initial conditions are based on the US population distribution
  
  # starting value is the population distribution in Portland, Or in 2023
  start_compart = c(
    M_0_11 = 100*4,  S1_0_11 = u1_pop - (100*4 +5*4 +5*4), S2_0_11 = 0, S3_0_11 = 0, I1a_sym_0_11 = 5*4, I1a_asym_0_11 = 5*4, I1l_sym_0_11 = 0, I1l_asym_0_11 = 0,
    I2a_sym_0_11 = 0, I2a_asym_0_11 = 0, I2l_sym_0_11 = 0, I2l_asym_0_11 = 0, I3a_sym_0_11 = 0, I3a_asym_0_11 = 0, I3l_sym_0_11 = 0, I3l_asym_0_11 = 0, R_0_11 = 0,
    
    S1_12_23=y1_pop-10,         S2_12_23=0, S3_12_23=0,  I1a_sym_12_23=5, I1a_asym_12_23=5,  I1l_sym_12_23=0, I1l_asym_12_23=0,
    I2a_sym_12_23=0, I2a_asym_12_23=0,  I2l_sym_12_23=0, I2l_asym_12_23=0, I3a_sym_12_23=0,  I3a_asym_12_23=0, I3l_sym_12_23=0, I3l_asym_12_23=0, R_12_23=0,
    
    S1_24_35=y2_pop-10,         S2_24_35=0, S3_24_35=0,  I1a_sym_24_35=5, I1a_asym_24_35=5,  I1l_sym_24_35=0, I1l_asym_24_35=0,
    I2a_sym_24_35=0, I2a_asym_24_35=0,  I2l_sym_24_35=0, I2l_asym_24_35=0, I3a_sym_24_35=0,  I3a_asym_24_35=0, I3l_sym_24_35=0, I3l_asym_24_35=0, R_24_35=0,
    
    S1_36_47=y3_pop-10,         S2_36_47=0, S3_36_47=0,  I1a_sym_36_47=5, I1a_asym_36_47=5,  I1l_sym_36_47=0, I1l_asym_36_47=0,
    I2a_sym_36_47=0, I2a_asym_36_47=0,  I2l_sym_36_47=0, I2l_asym_36_47=0, I3a_sym_36_47=0,  I3a_asym_36_47=0, I3l_sym_36_47=0, I3l_asym_36_47=0, R_36_47=0,
    
    S1_48_59=y4_pop-10,         S2_48_59=0, S3_48_59=0,  I1a_sym_48_59=5, I1a_asym_48_59=5,  I1l_sym_48_59=0, I1l_asym_48_59=0,
    I2a_sym_48_59=0, I2a_asym_48_59=0,  I2l_sym_48_59=0, I2l_asym_48_59=0, I3a_sym_48_59=0,  I3a_asym_48_59=0, I3l_sym_48_59=0, I3l_asym_48_59=0, R_48_59=0,
    
    S1_60_up=pop_5up-10,        S2_60_up=0, S3_60_up=0,  I1a_sym_60_up=5, I1a_asym_60_up=5,  I1l_sym_60_up=0, I1l_asym_60_up=0,
    I2a_sym_60_up=0, I2a_asym_60_up=0,  I2l_sym_60_up=0, I2l_asym_60_up=0, I3a_sym_60_up=0,  I3a_asym_60_up=0, I3l_sym_60_up=0, I3l_asym_60_up=0, R_60_up=0)
  
  
} else { # the ts starts in the middle,  Model initial conditions are based on ending compartment values from the last run
  
  start_compart = optim_pars_prev$out %>% slice(n()) %>% select(M_0_1:R_60_up) %>% unlist(use.names = TRUE)
  
}

# model's time vector
time_from_0 <- seq(from =start_yr*days_in_yr, to = end_yr*days_in_yr, 
             by = 1) # time unit is days 






#------------------------------------------------------------------------------#
# Incidence values, observed
#------------------------------------------------------------------------------#
# Read MarketSan datasets 
rota_inci_0_yr <- readRDS("./data/input/incidence/in_rvge_0_ts_separate.Rds")
rota_inci_1_yr <- readRDS("./data/input/incidence/in_rvge_1_ts_separate.Rds")
rota_inci_2_yr <- readRDS("./data/input/incidence/in_rvge_2_ts_separate.Rds")
rota_inci_3_yr <- readRDS("./data/input/incidence/in_rvge_3_ts_separate.Rds")
rota_inci_4_yr <- readRDS("./data/input/incidence/in_rvge_4_ts_separate.Rds")

df_list <- 
  list(
    rota_inci_0_yr = rota_inci_0_yr %>% mutate(age = 0),
    rota_inci_1_yr = rota_inci_1_yr %>% mutate(age = 1),
    rota_inci_2_yr = rota_inci_2_yr %>% mutate(age = 2),
    rota_inci_3_yr = rota_inci_3_yr %>% mutate(age = 3),
    rota_inci_4_yr = rota_inci_4_yr %>% mutate(age = 4)
  )

rota_inci_0to4_yrs <- bind_rows(df_list)

inc_dat <- rota_inci_0to4_yrs %>% 
  select(date, age, roll_unvax) %>% 
  filter(date <= "2006-06-01" & date >= "2001-07-01")

rm(rota_inci_0_yr, rota_inci_1_yr, rota_inci_2_yr, rota_inci_3_yr, rota_inci_4_yr, df_list)


#------------------------------------------------------------------------------#
# Fixed parameter values
#------------------------------------------------------------------------------#
# Load a csv file that contains the list of fixed parameters and their values
parameters_data <- read_excel("./data/input/parameters/parameters_SickMix_dc.xlsx", sheet = "parameters")




# fixed parameters
birth_rate <- mortality <- parameters_data %>% filter(parameter == "birth_rate") %>% pull(value)
mom_wane <- parameters_data %>% filter(parameter == "mom_wane") %>% pull(value)
recovery <- parameters_data %>% filter(parameter == "recovery") %>% pull(value)
rel_asymp_inf <- parameters_data %>% filter(parameter == "rel_asymp_inf") %>% pull(value)
rel_inf_2 <- parameters_data %>% filter(parameter == "rel_inf_2") %>% pull(value)
rel_inf_3 <- parameters_data %>% filter(parameter == "rel_inf_3") %>% pull(value)
prob.symp.1 <- parameters_data %>% filter(parameter == "prob.symp.1") %>% pull(value)
prob.symp.2 <- parameters_data %>% filter(parameter == "prob.symp.2") %>% pull(value)
prob.symp.3 <- parameters_data %>% filter(parameter == "prob.symp.3") %>% pull(value)
prob.age.symp.1 <- parameters_data %>% filter(parameter == "prob.age.symp.1") %>% pull(value)
prob.age.symp.2 <- parameters_data %>% filter(parameter == "prob.age.symp.2") %>% pull(value)
prob.age.symp.3 <- parameters_data %>% filter(parameter == "prob.age.symp.3") %>% pull(value)
progression <- parameters_data %>% filter(parameter == "progression") %>% pull(value)
prob.inf <- parameters_data %>% filter(parameter == "prob.inf") %>% pull(value)
hosp_rate_all_pop <- parameters_data %>% filter(parameter == "hosp_rate_all_pop") %>% pull(value)
recover_wane <- parameters_data %>% filter(parameter == "recover_wane") %>% pull(value)

age_rate = 1/(days_in_yr) 

## hospitlization rate among severe GE
hosp_rate=hosp_rate_all_pop/(prob.inf* prob.symp.1* prob.age.symp.1)
rm(hosp_rate_all_pop)










#------------------------------------------------------------------------------#
# Convert SMix's 7-by-6 matrix to the model's age scheme
#------------------------------------------------------------------------------#
# "corrected" (default) or "old" (pre-fix expansion, control run only), from
# the CM_EXPANSION env var. Applies to every matrix below.
cm_expansion <- get_cm_expansion()
# "weighted" (default) or "bootstrap" matrices, from the CM_SET env var.
# cm_tag labels every output file with the set and expansion.
cm_set <- get_cm_set()
cm_tag <- get_cm_tag(cm_set, cm_expansion)
cm_dir <- c(weighted = "./data/input/contact_matrices/marketscan_weighted_2x2",
            bootstrap = "./data/input/contact_matrices/marketscan_bootstrap_2x2")[[cm_set]]

# matrices for model fitting
## acute infection
CM_smix_2X2_idx <- CM_smix_2X2_idx_unchange <- 
read_cm_2x2(file.path(cm_dir, "cases_index_marketscan.Rds"))

CM_sym_acute <-
CM_smix_2X2to6X6(CM2X2 = CM_smix_2X2_idx, expansion = cm_expansion)

## late infection
CM_smix_2X2_1wk <- CM_smix_2X2_1wk_unchange <- 
read_cm_2x2(file.path(cm_dir, "cases_1wk_follow_up_marketscan.Rds"))

CM_sym_late <-
CM_smix_2X2to6X6(CM2X2 = CM_smix_2X2_1wk, expansion = cm_expansion)

## asymptomatic infection
CM_smix_2X2_2wk <- CM_smix_2X2_2wk_unchange <-
  read_cm_2x2(file.path(cm_dir, "cases_2wk_follow_up_marketscan.Rds"))

CM_asym <- 
CM_smix_2X2to6X6(CM2X2 = CM_smix_2X2_2wk, expansion = cm_expansion)


# deriving matrices for day case closure intervention
## contact between cases and household members only, on index day
CM_smix_2X2_hhm_home_index <- # overall 7-by-6 contact matrix from SMix.
  read_cm_2x2(file.path(cm_dir, "cases_index_hh_marketscan.Rds"))

## replace the <5 contact 
CM_smix_2X2_idx[1, ] <- CM_smix_2X2_hhm_home_index[1, ]
CM_smix_2X2_1wk[1, ] <- CM_smix_2X2_hhm_home_index[1, ]
CM_smix_2X2_2wk[1, ] <- CM_smix_2X2_hhm_home_index[1, ]

## model's matrices for intervention
CM_sym_acute_daycare <-
  CM_smix_2X2to6X6(CM2X2 = CM_smix_2X2_idx, expansion = cm_expansion)

CM_sym_late_daycare <-
  CM_smix_2X2to6X6(CM2X2 = CM_smix_2X2_1wk, expansion = cm_expansion)

CM_asym_daycare <-
  CM_smix_2X2to6X6(CM2X2 = CM_smix_2X2_2wk, expansion = cm_expansion)

# Prevent recurrence of the matrix-expansion error: row totals must be preserved.
# The old expansion breaks this by design, so the check is skipped for it.
if (cm_expansion == "corrected") {
  for (pair in list(
      list(expanded=CM_sym_acute, original=CM_smix_2X2_idx_unchange),
      list(expanded=CM_sym_late, original=CM_smix_2X2_1wk_unchange),
      list(expanded=CM_asym, original=CM_smix_2X2_2wk_unchange))) {
    observed <- rowSums(pair$expanded)
    expected <- c(rep(sum(pair$original[1, ]), 5), sum(pair$original[2, ]))
    if (!isTRUE(all.equal(unname(observed), unname(expected), tolerance=1e-8))) {
      stop("Expanded contact matrix does not preserve original per-person row sums")
    }
  }
} else {
  message("CM_EXPANSION=old: using the pre-fix contact matrix expansion (control run). ",
          "Skipping the row-sum check; each <5 row sums to one fifth of the 2x2 <5 row.")
}

rm(CM_smix_2X2_idx, CM_smix_2X2_1wk, CM_smix_2X2_2wk, CM_smix_2X2_hhm_home_index)

# default intervention scaler, to be overwritten when intervention is in place
intervention_scaler_sym=intervention_scaler_asym=1 # default: intervention reducting infectiousness in sym is not in effect 






















