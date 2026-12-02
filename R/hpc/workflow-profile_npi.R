## workflow-profile_npi.R  -  builds the profile_npi slurmworkflow tree under workflows/profile_npi/.
##
## Run locally from the repo root (deploy-profile_npi.sh does this):
##   Rscript -e 'source("R/hpc/workflow-profile_npi.R")'
##
## The final runs for the paper, with Jessica's bootstrap matrices and the
## corrected expansion only (Kayoko, 11/19/26). They read the selected MLEs of
## run mle_npi_20261119 and write into the same run folder.
##   1. renv restore and git pull (make_em_workflow)
##   2. profile array, {naive, driven} x the beta_0 grid
##      (02-profile_likelihood.R profile)
##   3. merge each model's profile and find the df = 1 interval
##      (02-profile_likelihood.R merge)
##   4. NPI array, {naive, driven} x {point_est, left, right}
##      (03-npi_scenarios.R, peak timing)
##   5. list the outputs, mails on END
## The report (04-report.R) runs locally after the profiles and NPIs are
## downloaded; ragg does not build on the compute nodes.
##
## slurmworkflow starts the next step when the LAST-INDEX task of an array
## ends, not when all of its tasks have, so steps 3 and 5 first wait until no
## task of the array before them is in the queue.

library(slurmworkflow)
source("R/hpc/hpc_configs.R", local = TRUE)

wf_name <- "profile_npi"

# Every step reads and writes data/run/<run_id>/, where the selected MLEs are.
run_id <- "mle_npi_20261119"
start_yr <- 0
end_yr <- 30
models <- c("naive", "driven")
cm_set <- "bootstrap"
cm_expansion <- "corrected"

# beta_0 grid on the log scale, centered on each model's MLE (see
# R/02-profile_likelihood.R). The merge stops if the df = 1 interval reaches
# either end of the grid. A numerical Hessian at the bootstrap MLEs (11/20/26)
# puts the df = 1 interval at about 0.10 log units on each side for both
# models, so 0.35 log units (0.70x to 1.42x the MLE) leaves room for an
# asymmetric profile, and 71 points put about 20 inside the interval.
beta_log_half_width <- 0.35
beta_grid_points <- 71

# Wall time of one profile task: two Nelder-Mead calls on three parameters
# (the second a restart), each at the default limit of 500 evaluations. The
# MLE run took about 37 s per 30-year evaluation on cluster cores, and its
# restarts used 85 to 185 evaluations, so most tasks should take 2 to 5
# hours; the worst case, 1,000 evaluations, is about 10 hours.
profile_time <- "16:00:00"

run_env <- paste0("export run_date=", run_id, " start_yr=", start_yr, " end_yr=", end_yr,
                  " CM_SET=", cm_set, " CM_EXPANSION=", cm_expansion,
                  " BETA_LOG_HALF_WIDTH=", beta_log_half_width, " BETA_GRID_POINTS=", beta_grid_points)
bash_array <- function(name, x) paste0(name, "=(", paste(x, collapse = " "), ")")

# Wait until no task of workflow step `step` is pending or running. squeue
# can fail briefly, so only an empty answer from a successful call ends the wait.
wait_for_step <- function(step) {
  paste0("until Q=$(squeue -h -u \"$(id -un)\" -n \"${SWF_NAME}_step", step,
         "\" -o %i) && [ -z \"$Q\" ]; do sleep 300; done")
}

wf <- make_em_workflow(wf_name, override = TRUE)
writeLines(run_id, file.path("workflows", wf_name, "RUN_ID"))

# --- Step 2: profile, one task per model x grid point ---
# 02-profile_likelihood.R takes the grid index from SLURM_ARRAY_TASK_ID, so
# each task sets it to its index within its model's grid.
profile_tasks <- expand.grid(grid = seq_len(beta_grid_points), model_type = models,
                             stringsAsFactors = FALSE)
wf <- add_workflow_step(
  wf_summary = wf,
  step_tmpl = step_tmpl_bash_lines(c(
    hpc_node_setup,
    run_env,
    bash_array("TASK_MODEL", profile_tasks$model_type),
    bash_array("TASK_GRID", profile_tasks$grid),
    "i=$((SLURM_ARRAY_TASK_ID - 1))",
    "export model_type=${TASK_MODEL[$i]} GRID_INDEX=${TASK_GRID[$i]}",
    "echo \"task $SLURM_ARRAY_TASK_ID: model_type=$model_type grid index $GRID_INDEX of $BETA_GRID_POINTS, CM_SET=$CM_SET run_date=$run_date\"",
    "SLURM_ARRAY_TASK_ID=$GRID_INDEX Rscript R/02-profile_likelihood.R profile || echo \"ERROR: profile failed for model_type=$model_type grid index $GRID_INDEX\" >&2"
  )),
  sbatch_opts = list(
    "array"         = paste0("1-", nrow(profile_tasks)),
    "cpus-per-task" = 1,
    "mem"           = "2G",
    "time"          = profile_time,
    "mail-type"     = "FAIL,TIME_LIMIT"
  )
)

# --- Step 3: merge each model's profile ---
# Its time limit matches step 2 because it may wait for step 2's last tasks.
wf <- add_workflow_step(
  wf_summary = wf,
  step_tmpl = step_tmpl_bash_lines(c(
    hpc_node_setup,
    run_env,
    wait_for_step(2),
    paste0("for m in ", paste(models, collapse = " "), "; do model_type=$m Rscript R/02-profile_likelihood.R merge || echo \"ERROR: merge failed for model_type=$m\" >&2; done")
  )),
  sbatch_opts = list(
    "cpus-per-task" = 1,
    "mem"           = "4G",
    "time"          = profile_time,
    "mail-type"     = "FAIL,TIME_LIMIT"
  )
)

# --- Step 4: NPI scenarios at the profile point estimate and interval ends ---
npi_tasks <- expand.grid(est_type = c("point_est", "left", "right"), model_type = models,
                         stringsAsFactors = FALSE)
wf <- add_workflow_step(
  wf_summary = wf,
  step_tmpl = step_tmpl_bash_lines(c(
    hpc_node_setup,
    run_env,
    "export EST_SOURCE=profile NPI_TIMING=peak",
    bash_array("TASK_MODEL", npi_tasks$model_type),
    bash_array("TASK_EST", npi_tasks$est_type),
    "i=$((SLURM_ARRAY_TASK_ID - 1))",
    "export model_type=${TASK_MODEL[$i]} est_type=${TASK_EST[$i]}",
    "echo \"task $SLURM_ARRAY_TASK_ID: model_type=$model_type est_type=$est_type CM_SET=$CM_SET run_date=$run_date\"",
    "Rscript R/03-npi_scenarios.R || echo \"ERROR: 03-npi_scenarios.R failed for model_type=$model_type est_type=$est_type\" >&2"
  )),
  sbatch_opts = list(
    "array"         = paste0("1-", nrow(npi_tasks)),
    "cpus-per-task" = 1,
    "mem"           = "2G",
    "time"          = "02:00:00",
    "mail-type"     = "FAIL,TIME_LIMIT"
  )
)

# --- Step 5: list the outputs (terminal step, mails on END) ---
wf <- add_workflow_step(
  wf_summary = wf,
  step_tmpl = step_tmpl_bash_lines(c(
    run_env,
    wait_for_step(4),
    "ls -l data/run/${run_date}/profiles data/run/${run_date}/npi"
  )),
  sbatch_opts = list(
    "cpus-per-task" = 1,
    "mem"           = "1G",
    "time"          = "03:00:00",
    "mail-type"     = "END,FAIL,TIME_LIMIT"
  )
)

message("Built workflows/", wf_name, " for run ", run_id, " (", nrow(profile_tasks), " profile tasks, ",
        nrow(npi_tasks), " NPI tasks; grid of ", beta_grid_points, " points, half-width ",
        beta_log_half_width, " log units)")
