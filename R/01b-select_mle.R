#!/usr/bin/env Rscript
# Select the MLE across starting values. Runs after every 01-fit_mle.R task
# and before 02-profile_likelihood.R and 03-npi_scenarios.R.
#
# For each model and contact matrix set and expansion (cm_combos in
# R/functions/utils.R), reads every start that
# 01-fit_mle.R wrote under data/run/<run_date>/mle/starts/, and
# - writes one table of all starts (start values, estimates, NLL, convergence
#   codes and function evaluations of both optim calls, run time) to
#   data/run/<run_date>/mle/mle_starts_<run_date>.csv
# - copies the lowest-NLL fit to the file name that 02 and 03 read,
#   data/run/<run_date>/mle/optim_output_<run_date>__<end_yr>yr_<model>_<cm_tag>.Rds
# where cm_tag is the expansion for the weighted matrices ("corrected",
# "old") and "bootstrap_corrected" for the bootstrap matrices.
#
# A start with no output file is listed as missing. A combination
# with no start at all is skipped with a message. Env vars: run_date, end_yr.

source("./R/functions/load_functions.R")
source("./R/mle_starts.R")
pull_env_vars(num.vars = "end_yr", chr.vars = "run_date")

mle_dir <- sprintf("./data/run/%s/mle", run_date)
start_dir <- file.path(mle_dir, "starts")

all_rows <- list()
for (model_type in c("naive", "driven")) {
  for (k in seq_len(nrow(cm_combos))) {
    cm_set <- cm_combos$cm_set[k]; cm_expansion <- cm_combos$cm_expansion[k]; cm_tag <- cm_combos$cm_tag[k]
    tag <- sprintf("optim_output_%s__%syr_%s_%s", run_date, end_yr, model_type, cm_tag)
    files <- list.files(start_dir, pattern = paste0("^", tag, "_start[0-9]+\\.Rds$"), full.names = TRUE)
    if (length(files) == 0) {
      message("No starts found for ", model_type, " / ", cm_tag, "; skipping")
      next
    }
    found_ids <- as.integer(sub(".*_start([0-9]+)\\.Rds$", "\\1", files))

    rows <- lapply(seq_along(files), function(i) {
      fit <- readRDS(files[i])
      data.frame(
        model = model_type, cm_set = cm_set, cm_expansion = cm_expansion, end_yr = end_yr,
        start_id = found_ids[i], status = "ok",
        start_beta_0 = fit$start_original_scale[["beta_0"]],
        start_phi = fit$start_original_scale[["phi"]],
        start_amplitude = fit$start_original_scale[["amplitude"]],
        start_disperse_par = fit$start_original_scale[["disperse_par"]],
        beta_0 = fit$par_original_scale[["beta_0"]],
        phi = fit$par_original_scale[["phi"]],
        amplitude = fit$par_original_scale[["amplitude"]],
        disperse_par = fit$par_original_scale[["disperse_par"]],
        nll = fit$value,
        nll_call1 = fit$calls$value[1],
        convergence_call1 = fit$calls$convergence[1],
        convergence_call2 = fit$calls$convergence[2],
        fn_evals_call1 = fit$calls$fn_evals[1],
        fn_evals_call2 = fit$calls$fn_evals[2],
        maxit = fit$maxit,
        converged = fit$converged,
        run_time_hours = fit$run_time_hours,
        file = basename(files[i])
      )
    })
    rows <- do.call(rbind, rows)

    # expected starts that wrote nothing (a failed or unfinished task)
    missing_ids <- setdiff(mle_starts$start_id, found_ids)
    if (length(missing_ids)) {
      warning(model_type, " / ", cm_tag, ": no output for start(s) ",
              paste(missing_ids, collapse = ", "))
      missing_rows <- rows[rep(1, length(missing_ids)), ]
      missing_rows[] <- NA
      missing_rows$model <- model_type
      missing_rows$cm_set <- cm_set
      missing_rows$cm_expansion <- cm_expansion
      missing_rows$end_yr <- end_yr
      missing_rows$start_id <- missing_ids
      missing_rows$status <- "missing"
      start_tab <- mle_starts[match(missing_ids, mle_starts$start_id), ]
      missing_rows$start_beta_0 <- start_tab$beta_0
      missing_rows$start_phi <- start_tab$phi
      missing_rows$start_amplitude <- start_tab$amplitude
      missing_rows$start_disperse_par <- start_tab$disperse_par
      rows <- rbind(rows, missing_rows)
    }
    rows <- rows[order(rows$start_id), ]

    # lowest NLL among the starts that finished (ties go to the lower start_id)
    ok <- which(rows$status == "ok" & is.finite(rows$nll))
    best <- ok[which.min(rows$nll[ok])]
    rows$delta_nll <- rows$nll - rows$nll[best]
    rows$selected <- seq_len(nrow(rows)) == best

    fit <- readRDS(file.path(start_dir, rows$file[best]))
    fit$selection <- list(start_id = rows$start_id[best],
                          n_starts_found = length(ok),
                          n_starts_expected = nrow(mle_starts),
                          starts = rows)
    if (!isTRUE(fit$converged)) {
      warning(model_type, " / ", cm_tag, ": selected start ", rows$start_id[best],
              " did not converge (codes ", paste(fit$calls$convergence, collapse = ", "), ")")
    }
    canonical <- file.path(mle_dir, paste0(tag, ".Rds"))
    saveRDS(fit, canonical)
    message("Selected start ", rows$start_id[best], " for ", model_type, " / ", cm_tag,
            " (NLL ", format(rows$nll[best], digits = 10), "): ", canonical)

    all_rows[[length(all_rows) + 1]] <- rows
  }
}

if (length(all_rows) == 0) stop("No MLE starts found under ", start_dir)
starts_table <- do.call(rbind, all_rows)
rownames(starts_table) <- NULL
out_file <- file.path(mle_dir, sprintf("mle_starts_%s.csv", run_date))
write.csv(starts_table, out_file, row.names = FALSE)
message("Wrote ", out_file)
print(starts_table[, c("model", "cm_set", "cm_expansion", "start_id", "status", "beta_0", "nll",
                       "delta_nll", "convergence_call1", "convergence_call2",
                       "fn_evals_call1", "fn_evals_call2", "selected")])
