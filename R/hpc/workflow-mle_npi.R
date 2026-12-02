## workflow-mle_npi.R  -  builds the mle_npi slurmworkflow tree under workflows/mle_npi/.
##
## Run locally from the repo root (deploy-mle_npi.sh does this):
##   Rscript -e 'source("R/hpc/workflow-mle_npi.R")'
##
## Steps, each a plain Rscript call driven by env vars, as when run locally:
##   1. renv restore and git pull (make_em_workflow)
##   2. MLE array, {naive, driven} x {weighted corrected, weighted old, and
##      bootstrap corrected if include_bootstrap} x the starts in
##      R/mle_starts.R (01-fit_mle.R)
##   3. keep the lowest-NLL start per model and expansion (01b-select_mle.R)
##   4. NPI array at the MLE point estimates, {naive, driven} x the same
##      matrix combinations (03-npi_scenarios.R with EST_SOURCE=mle)
##   5. point-estimate summary (05-summarize_mle_npi.R), mails on END
## The profile likelihood (02) and report (04) are not in this workflow; they
## come later, once the fits look right.
##
## slurmworkflow starts the next step when the LAST-INDEX task of an array
## ends, not when all of its tasks have. MLE tasks differ in run time, so steps
## 3 and 5 first wait until no task of the array before them is in the queue.
## A failed MLE or NPI task is logged and the chain goes on; 01b and 05 list
## what is missing.

library(slurmworkflow)
source("R/hpc/hpc_configs.R", local = TRUE)
source("R/mle_starts.R", local = TRUE)

wf_name <- "mle_npi"

# TOGGLE: TRUE adds Jessica's bootstrap matrices (CM_SET=bootstrap, corrected
# expansion) as a third set of fits: 36 MLE tasks and 6 NPI tasks instead of
# 24 and 4. FALSE builds exactly the weighted-only workflow.
include_bootstrap <- TRUE

# Set once here: every step reads and writes data/run/<run_id>/. The deploy
# script reads it back from workflows/mle_npi/RUN_ID.
run_id <- paste0("mle_npi_", format(Sys.Date(), "%Y%m%d"))
start_yr <- 0
end_yr <- 30
mle_maxit <- 3000
models <- c("naive", "driven")
# contact matrix set and expansion for each set of fits
cm_runs <- data.frame(cm_set = c("weighted", "weighted"), cm_expansion = c("corrected", "old"))
if (include_bootstrap) {
  cm_runs <- rbind(cm_runs, data.frame(cm_set = "bootstrap", cm_expansion = "corrected"))
}
# CM_SET is exported only when the bootstrap set is in the run; unset, the
# stage scripts use the weighted matrices
set_export <- if (include_bootstrap) " CM_SET=${TASK_SET[$i]}" else ""

# Wall time of one MLE task: two Nelder-Mead calls of at most mle_maxit
# evaluations each. A 30-year evaluation takes about 15 s on an M1 core; at
# 25 s on a cluster core, 6,000 evaluations would take about 42 hours. Fits
# of the old code used 141 to 501 evaluations per call, so most tasks should
# finish in a few hours. The limit keeps the tasks off short-cpu and
# day-long-cpu; epimodel, CIDMATH, week-long-cpu and month-long-cpu remain.
mle_time <- "48:00:00"

run_env <- paste0("export run_date=", run_id, " start_yr=", start_yr, " end_yr=", end_yr)
bash_array <- function(name, x) paste0(name, "=(", paste(x, collapse = " "), ")")

# Wait until no task of workflow step `step` is pending or running. squeue
# can fail briefly, so only an empty answer from a successful call ends the wait.
wait_for_step <- function(step) {
  paste0("until Q=$(squeue -h -u \"$(id -un)\" -n \"${SWF_NAME}_step", step,
         "\" -o %i) && [ -z \"$Q\" ]; do sleep 300; done")
}

wf <- make_em_workflow(wf_name, override = TRUE)
writeLines(run_id, file.path("workflows", wf_name, "RUN_ID"))

# --- Step 2: MLE, one task per model x matrix set and expansion x start ---
mle_tasks <- expand.grid(start_id = mle_starts$start_id, run = seq_len(nrow(cm_runs)),
                         model_type = models, stringsAsFactors = FALSE)
mle_tasks$cm_set <- cm_runs$cm_set[mle_tasks$run]
mle_tasks$cm_expansion <- cm_runs$cm_expansion[mle_tasks$run]
wf <- add_workflow_step(
  wf_summary = wf,
  step_tmpl = step_tmpl_bash_lines(c(
    hpc_node_setup,
    run_env,
    paste0("export MLE_MAXIT=", mle_maxit),
    bash_array("TASK_MODEL", mle_tasks$model_type),
    bash_array("TASK_EXPANSION", mle_tasks$cm_expansion),
    if (include_bootstrap) bash_array("TASK_SET", mle_tasks$cm_set),
    bash_array("TASK_START", mle_tasks$start_id),
    "i=$((SLURM_ARRAY_TASK_ID - 1))",
    paste0("export model_type=${TASK_MODEL[$i]} CM_EXPANSION=${TASK_EXPANSION[$i]}", set_export, " START_ID=${TASK_START[$i]}"),
    paste0("echo \"task $SLURM_ARRAY_TASK_ID: model_type=$model_type CM_EXPANSION=$CM_EXPANSION",
           if (include_bootstrap) " CM_SET=$CM_SET", " START_ID=$START_ID run_date=$run_date\""),
    paste0("Rscript R/01-fit_mle.R || echo \"ERROR: 01-fit_mle.R failed for model_type=$model_type CM_EXPANSION=$CM_EXPANSION",
           if (include_bootstrap) " CM_SET=$CM_SET", " START_ID=$START_ID\" >&2")
  )),
  sbatch_opts = list(
    "array"         = paste0("1-", nrow(mle_tasks)),
    "cpus-per-task" = 1,
    "mem"           = "2G",
    "time"          = mle_time,
    "mail-type"     = "FAIL,TIME_LIMIT"
  )
)

# --- Step 3: select the best start per model and expansion ---
# Its time limit matches step 2 because it may wait for step 2's last tasks.
wf <- add_workflow_step(
  wf_summary = wf,
  step_tmpl = step_tmpl_bash_lines(c(
    hpc_node_setup,
    run_env,
    wait_for_step(2),
    "Rscript R/01b-select_mle.R"
  )),
  sbatch_opts = list(
    "cpus-per-task" = 1,
    "mem"           = "2G",
    "time"          = mle_time,
    "mail-type"     = "FAIL,TIME_LIMIT"
  )
)

# --- Step 4: NPI scenarios at the MLE point estimates ---
npi_tasks <- expand.grid(run = seq_len(nrow(cm_runs)), model_type = models, stringsAsFactors = FALSE)
npi_tasks$cm_set <- cm_runs$cm_set[npi_tasks$run]
npi_tasks$cm_expansion <- cm_runs$cm_expansion[npi_tasks$run]
wf <- add_workflow_step(
  wf_summary = wf,
  step_tmpl = step_tmpl_bash_lines(c(
    hpc_node_setup,
    run_env,
    "export EST_SOURCE=mle est_type=point_est",
    bash_array("TASK_MODEL", npi_tasks$model_type),
    bash_array("TASK_EXPANSION", npi_tasks$cm_expansion),
    if (include_bootstrap) bash_array("TASK_SET", npi_tasks$cm_set),
    "i=$((SLURM_ARRAY_TASK_ID - 1))",
    paste0("export model_type=${TASK_MODEL[$i]} CM_EXPANSION=${TASK_EXPANSION[$i]}", set_export),
    paste0("echo \"task $SLURM_ARRAY_TASK_ID: model_type=$model_type CM_EXPANSION=$CM_EXPANSION",
           if (include_bootstrap) " CM_SET=$CM_SET", " run_date=$run_date\""),
    paste0("Rscript R/03-npi_scenarios.R || echo \"ERROR: 03-npi_scenarios.R failed for model_type=$model_type CM_EXPANSION=$CM_EXPANSION",
           if (include_bootstrap) " CM_SET=$CM_SET", "\" >&2")
  )),
  sbatch_opts = list(
    "array"         = paste0("1-", nrow(npi_tasks)),
    "cpus-per-task" = 1,
    "mem"           = "2G",
    "time"          = "02:00:00",
    "mail-type"     = "FAIL,TIME_LIMIT"
  )
)

# --- Step 5: point-estimate summary (terminal step, mails on END) ---
wf <- add_workflow_step(
  wf_summary = wf,
  step_tmpl = step_tmpl_bash_lines(c(
    hpc_node_setup,
    run_env,
    wait_for_step(4),
    "Rscript R/05-summarize_mle_npi.R"
  )),
  sbatch_opts = list(
    "cpus-per-task" = 1,
    "mem"           = "4G",
    "time"          = "03:00:00",
    "mail-type"     = "END,FAIL,TIME_LIMIT"
  )
)

message("Built workflows/", wf_name, " for run ", run_id, " (", nrow(mle_tasks), " MLE tasks, ",
        nrow(npi_tasks), " NPI tasks; bootstrap set ", if (include_bootstrap) "included" else "not included", ")")
