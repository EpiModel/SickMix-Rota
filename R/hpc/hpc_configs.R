## HPC configuration for the SickMix-Rota workflows on the Emory RSPH cluster.
##
## Do not run directly. Sourced by the R/hpc/workflow-*.R scripts, which build
## slurmworkflow trees under workflows/. Adapted from the emory-hpc-deploy
## template. This is a deSolve model, not EpiModel, so there is no engine
## package: renv.lock.hpc pins the packages the stage scripts load, plus
## slurmworkflow and EpiModelHPC.
##
## HPC_MAIL_USER can be set in a project .Renviron (local only, never on the
## HPC, where it would hide ~/.Renviron); it defaults to sjennes@emory.edu.

hpc_node_setup <- c(
  ". /projects/epimodel/spack/share/spack/setup-env.sh",
  "spack unload -a",
  "spack load r@4.6.1"
)

# Packages for renv.lock.hpc: what the stage scripts load (01, 01b, 02, 03,
# 04, 05) and the workflow packages. renv adds their dependencies. ragg is
# left out: it does not build on the compute nodes (no FreeType headers), so
# 05 writes its figures as PDF there.
hpc_packages <- c(
  "deSolve", "dplyr", "tidyr", "tibble", "stringr", "readxl", "fs", "readr",
  "data.table", "lubridate", "ggplot2", "scales",
  "slurmworkflow", "EpiModelHPC"
)

# `update_renv = TRUE` regenerates the lean renv.lock.hpc from the packages
# installed in the local project library. Commit and push renv.lock.hpc
# before running the HPC workflows (deploy-*.sh does this).
make_em_workflow <- function(wf_name, override = FALSE, update_renv = TRUE) {

  hpc_mail_user <- Sys.getenv("HPC_MAIL_USER", unset = "sjennes@emory.edu")
  message("HPC notifications will be mailed to: \"", hpc_mail_user, "\"")

  # The HPC clone must be on the same branch as this local copy: the renv
  # restore step below stops if it is not.
  current_git_branch <- suppressWarnings(system2(
    "git", c("rev-parse", "--abbrev-ref", "HEAD"),
    stdout = TRUE, stderr = FALSE
  ))
  if (length(current_git_branch) != 1 ||
        current_git_branch %in% c("", "HEAD")) {
    stop("Build workflows from the root of a git clone that is on a branch ",
         "(not a detached HEAD). The HPC clone must be on the same branch.")
  }
  message("The HPC clone must be on the git branch: \"", current_git_branch, "\"")

  if (update_renv) {
    renv::snapshot(
      packages = hpc_packages,
      lockfile = "renv.lock.hpc",
      prompt = FALSE
    )
  }

  wf_path <- paste0("workflows/", wf_name)
  if (override && fs::dir_exists(wf_path)) fs::dir_delete(wf_path)

  wf <- slurmworkflow::create_workflow(
    wf_name = wf_name,
    default_sbatch_opts = list(
      # CIDMATH last in the string: list order only breaks ties within a
      # PriorityTier, and CIDMATH shares tier 60000 with epimodel, so a job
      # lands on one of those two before any shared partition.
      "partition" =
        "epimodel,short-cpu,day-long-cpu,week-long-cpu,month-long-cpu,CIDMATH",
      "mail-type" = "FAIL",
      "mail-user" = hpc_mail_user
    )
  )

  # Step 1 (always): git pull and renv restore on a compute node. The cluster's
  # spack R has no renv; the tracked renv/activate.R bootstraps it.
  wf <- slurmworkflow::add_workflow_step(
    wf_summary = wf,
    step_tmpl = EpiModelHPC::step_tmpl_renv_restore(
      git_branch  = current_git_branch,
      setup_lines = hpc_node_setup,
      lockfile    = if (update_renv) "renv.lock.hpc" else NULL
    ),
    sbatch_opts = list("mem" = "16G", "cpus-per-task" = 4, "time" = 180)
  )

  wf
}
