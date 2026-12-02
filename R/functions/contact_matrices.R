# Expansion of the 2x2 SickMix contact matrices to the model's six age groups.
# Split verbatim from R/helper_functions.R (Kayoko Shioda, 11/19/26).

#------------------------------------------------------------------------------#
# Convert SMix matrix to model matrix
#------------------------------------------------------------------------------#
CM_smix_2X2to6X6 <- 
  function(CM2X2, expansion = "corrected"){
    if (!expansion %in% c("corrected", "old")) stop("expansion must be 'corrected' or 'old'")
    # empty 6x6 output matrix
    labels6 <- c("0", "1", "2", "3", "4", "≥5")
    CM6X6 <- matrix(NA_real_, nrow = 6, ncol = 6,
                     dimnames = list(labels6, labels6))
    
    # <5 mixing, equal partition
    CM6X6[1:5, 1:5] <- CM2X2[1,1]/5
    # ≥5 mixing
    CM6X6[6, 6] <- CM2X2[2,2]
    # <5 ego(participants) mixing with ≥5 contacts
    CM6X6[1:5, 6] <- CM2X2[1,2]
    # ≥5 ego(participants) mixing with <5 contacts
    CM6X6[6, 1:5] <- CM2X2[2,1]/5
    
    # Pre-fix expansion, for the control run only (CM_EXPANSION=old). It
    # divides the <5 rows by 5 once too often, so each <5 row sums to one
    # fifth of the 2x2 <5 row. The >=5 row is the same in both.
    if (expansion == "old") {
      CM6X6[1:5, 1:5] <- CM2X2[1,1]/25
      CM6X6[1:5, 6] <- CM2X2[1,2]/5
    }
    
    CM6X6
  }


#------------------------------------------------------------------------------#
# Read a 2x2 SickMix matrix by its labels
#------------------------------------------------------------------------------#
# Files from different sources label and order the age groups differently
# (resp_age2 with "<5", ">=5" columns; case_age_group with "5+ years",
# "Less than 5 years" columns). CM_smix_2X2to6X6 indexes by position, so read
# by label and return rows (participants) and columns (contacts) in the order
# c("<5", ">=5"). Any label not listed here is an error, never a guess.
read_cm_2x2 <- function(file){
  labels_u5 <- c("<5", "Less than 5 years")
  labels_5up <- c(">=5", "≥5", "5+", "5+ years")
  to_std <- function(x, what){
    x <- trimws(as.character(x))
    std <- ifelse(x %in% labels_u5, "<5", ifelse(x %in% labels_5up, ">=5", NA_character_))
    if (anyNA(std)) {
      stop("Unrecognized ", what, " label(s) in ", file, ": ",
           paste0("'", x[is.na(std)], "'", collapse = ", "))
    }
    if (!setequal(std, c("<5", ">=5")) || anyDuplicated(std)) {
      stop("Expected one <5 and one >=5 ", what, " in ", file, ", found: ",
           paste0("'", x, "'", collapse = ", "))
    }
    std
  }
  cm <- as.data.frame(readRDS(file))
  if (!identical(dim(cm), c(2L, 3L))) stop("Expected a 2x2 matrix with a label column in ", file)
  out <- as.matrix(cm[, -1])
  dimnames(out) <- list(to_std(cm[[1]], "row"), to_std(names(cm)[-1], "column"))
  out[c("<5", ">=5"), c("<5", ">=5")]
}
