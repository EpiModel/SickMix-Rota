# Utility functions: environment variables, logit/expit, scale conversion.
# Split verbatim from R/helper_functions.R (Kayoko Shioda, 11/19/26).

#------------------------------------------------------------------------------#
# load variables from .sh to R environment
#------------------------------------------------------------------------------#
pull_env_vars <- function(num.vars = character(),
                          chr.vars = character()) {
  
  for (nm in num.vars) {
    val <- Sys.getenv(nm, unset = NA)
    if (is.na(val) || val == "") stop(nm, " not set")
    assign(nm, as.numeric(val), envir = .GlobalEnv)
  }
  
  for (nm in chr.vars) {
    val <- Sys.getenv(nm, unset = NA)
    if (is.na(val) || val == "") stop(nm, " not set")
    assign(nm, val, envir = .GlobalEnv)
  }
}


#------------------------------------------------------------------------------#
# contact matrix expansion from the CM_EXPANSION env var
#------------------------------------------------------------------------------#
# "corrected" (default) is the current 2x2 to 6x6 expansion. "old" is the
# pre-fix expansion, kept only for a control run. Every output file name
# carries the expansion so the two can never be confused.
get_cm_expansion <- function() {
  cm_expansion <- Sys.getenv("CM_EXPANSION", unset = "corrected")
  if (!cm_expansion %in% c("corrected", "old")) {
    stop("CM_EXPANSION must be 'corrected' or 'old', not '", cm_expansion, "'")
  }
  cm_expansion
}


#------------------------------------------------------------------------------#
# contact matrix set from the CM_SET env var, and the label for output names
#------------------------------------------------------------------------------#
# "weighted" (default) is the MarketScan-weighted 2x2 matrices in
# data/input/contact_matrices/marketscan_weighted_2x2/. "bootstrap" is Jessica
# Ibiebele's matrices from the Aim 1 bootstrap samples, in
# marketscan_bootstrap_2x2/.
get_cm_set <- function() {
  cm_set <- Sys.getenv("CM_SET", unset = "weighted")
  if (!cm_set %in% c("weighted", "bootstrap")) {
    stop("CM_SET must be 'weighted' or 'bootstrap', not '", cm_set, "'")
  }
  cm_set
}

# Label in output file names and saved metadata. The weighted set keeps the
# expansion alone ("corrected", "old"), so its file names are unchanged; the
# bootstrap set adds its name ("bootstrap_corrected").
get_cm_tag <- function(cm_set = get_cm_set(), cm_expansion = get_cm_expansion()) {
  if (cm_set == "bootstrap" && cm_expansion == "old") {
    stop("CM_SET=bootstrap with CM_EXPANSION=old is not a meaningful combination: ",
         "the old expansion is a control for the weighted matrices only")
  }
  if (cm_set == "weighted") cm_expansion else paste0(cm_set, "_", cm_expansion)
}

# every matrix set and expansion a run can contain, in the order of the summaries
cm_combos <- data.frame(
  cm_set = c("weighted", "weighted", "bootstrap"),
  cm_expansion = c("corrected", "old", "corrected"),
  cm_tag = c("corrected", "old", "bootstrap_corrected")
)


#------------------------------------------------------------------------------#
# logit and expit functions
#------------------------------------------------------------------------------#
logit <- function(x){log(x/(1-x))} # logit function
expit <- function(x){1/(1+exp(-x))} # logistic function


#------------------------------------------------------------------------------#
# Convert profile parameter to original scale
#------------------------------------------------------------------------------#
to_orig <- function(x, nm) {
  if (nm == "beta_0")        return(exp(x))
  if (nm == "phi")           return(expit(x))
  if (nm == "amplitude")     return(0.25 * expit(x))
  if (nm == "disperse_par")  return(exp(x))
  x
}
