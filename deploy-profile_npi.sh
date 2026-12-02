#!/usr/bin/env bash
# deploy-profile_npi.sh  -  interactive HPC deploy for the profile_npi slurmworkflow
# (the final runs: profile likelihood for beta_0 under the bootstrap matrices
# with the corrected expansion, both models; the df = 1 merge; and the NPI
# scenarios at the profile point estimate and interval ends). It reads the
# selected MLEs of run mle_npi_20261119 on the cluster and writes into the
# same run folder.
#
# Run line-by-line in the RStudio terminal (Option+Cmd+Enter), NOT as
# ./deploy-profile_npi.sh. Authoring rules: no set -euo pipefail, no echo
# banners, no if...exit 1, no heredocs, no multi-line quoted ssh. See the
# emory-hpc-deploy skill (reference/deploy-conventions.md).
#
# Needs: the branch to run checked out locally, and the mle_npi_20261119 run
# and its inputs already on the cluster (deploy-mle_npi.sh uploaded them).
#
# The ssh commands expand ${HPC_DIR} and the like locally, on purpose.
# shellcheck disable=SC2029

# --- Config ---
HPC_USER_DIR=$(Rscript --no-init-file -e 'cat(Sys.getenv("HPC_USER_DIR", unset = "/projects/epimodel/sjenness"))')
HPC=$(Rscript --no-init-file -e 'cat(Sys.getenv("HPC_SSH_ALIAS", unset = "sph"))')
: "${HPC_USER_DIR:?HPC_USER_DIR is empty}"

HPC_DIR="${HPC_USER_DIR}/$(basename "$(pwd)")"
BRANCH=$(git branch --show-current)
WF_NAME="profile_npi"

# --- 1. Build the workflow tree and refresh renv.lock.hpc (local) ---
Rscript -e 'source("R/hpc/workflow-profile_npi.R")'

# The run ID is set in the workflow generator (the MLE run it builds on)
RUN_ID=$(cat "workflows/${WF_NAME}/RUN_ID")

# Check the generated job scripts: partitions, time, mail, array sizes
grep -h "^#SBATCH" workflows/${WF_NAME}/SWF/steps/*/job.sh | sort | uniq -c

# --- 2. Commit and push code and lockfiles (EXPLICIT file list) ---
git add renv.lock renv.lock.hpc deploy-profile_npi.sh R/hpc/hpc_configs.R R/hpc/workflow-profile_npi.R R/load_parameters.R R/02-profile_likelihood.R R/03-npi_scenarios.R R/04-report.R R/functions/load_functions.R R/functions/utils.R R/functions/contact_matrices.R R/functions/model.R R/functions/likelihood.R R/functions/npi.R R/functions/profile_likelihood.R R/functions/plots.R
git diff --cached --quiet || git commit -m "Add the profile_npi workflow for the final runs"
git push origin "$BRANCH"

# --- 3. Sync the HPC checkout and check out the branch ---
ssh "$HPC" "cd ${HPC_DIR} && git fetch origin && git checkout ${BRANCH} && git pull --ff-only origin ${BRANCH} && git log --oneline -1"

# Preflight: renv bootstrap present, no project .Renviron, the two bootstrap
# MLEs are there, and no earlier profile tasks would be mixed in
ssh "$HPC" "test -f ${HPC_DIR}/renv/activate.R && echo 'ok: renv bootstrap present' || echo 'ERROR: renv/activate.R missing on the HPC' >&2"
ssh "$HPC" "test -f ${HPC_DIR}/.Renviron && echo 'WARNING: project .Renviron shadows ~/.Renviron' >&2 || echo 'ok: no project .Renviron'"
ssh "$HPC" "ls -l ${HPC_DIR}/data/run/${RUN_ID}/mle/optim_output_${RUN_ID}__30yr_naive_bootstrap_corrected.Rds ${HPC_DIR}/data/run/${RUN_ID}/mle/optim_output_${RUN_ID}__30yr_driven_bootstrap_corrected.Rds"
ssh "$HPC" "test -d ${HPC_DIR}/data/run/${RUN_ID}/profile_tasks && echo 'WARNING: profile_tasks exists; move it aside before launching' >&2 || echo 'ok: no earlier profile tasks'"

# --- 4. Inputs: already on the cluster from deploy-mle_npi.sh; check them ---
ssh "$HPC" "ls -l ${HPC_DIR}/data/input/contact_matrices/marketscan_bootstrap_2x2 ${HPC_DIR}/data/input/incidence ${HPC_DIR}/data/input/population ${HPC_DIR}/data/input/parameters"

# --- 5. Ship the workflow tree and launch ---
ssh "$HPC" "rm -rf ${HPC_DIR}/workflows/${WF_NAME} && mkdir -p ${HPC_DIR}/workflows"
scp -r "workflows/${WF_NAME}" "${HPC}:${HPC_DIR}/workflows/"
ssh "$HPC" "cd ${HPC_DIR} && ./workflows/${WF_NAME}/start_workflow.sh"

# --- Monitor (an empty squeue means nothing unless the ssh succeeded) ---
# ssh "$HPC" 'squeue -u $USER -h -o "%j %T %M %R"' && echo "link ok" || echo "LINK DOWN: queue state unknown, reconnect the VPN"
# Log of one profile task (step 2, array index 1) and of the merge step:
# ssh "$HPC" "tail -n 40 ${HPC_DIR}/workflows/${WF_NAME}/log/${WF_NAME}_step2_*_1.out"
# ssh "$HPC" "tail -n 60 ${HPC_DIR}/workflows/${WF_NAME}/log/${WF_NAME}_step3_*.out"
# Cancel THIS workflow only, by name (never scancel -u sjennes):
# ssh "$HPC" "scancel -u \$USER --name=${WF_NAME}_controller"
# ssh "$HPC" "scancel -u \$USER --name=${WF_NAME}_step2"
# ssh "$HPC" "scancel -u \$USER --name=${WF_NAME}_step3"
# ssh "$HPC" "scancel -u \$USER --name=${WF_NAME}_step4"
# ssh "$HPC" "scancel -u \$USER --name=${WF_NAME}_step5"

# --- Download results after the SLURM END email (uncomment and run) ---
# In a new terminal, set the config lines above again, and RUN_ID with:
# RUN_ID=$(cat "workflows/${WF_NAME}/RUN_ID")
# mkdir -p "data/run/${RUN_ID}/profile_tasks" "data/run/${RUN_ID}/profiles" "data/run/${RUN_ID}/npi"
# scp -r "${HPC}:${HPC_DIR}/data/run/${RUN_ID}/profile_tasks/naive_bootstrap_corrected" "${HPC}:${HPC_DIR}/data/run/${RUN_ID}/profile_tasks/driven_bootstrap_corrected" "data/run/${RUN_ID}/profile_tasks/"
# scp "${HPC}:${HPC_DIR}/data/run/${RUN_ID}/profiles/profiles_*_bootstrap_corrected_${RUN_ID}.rds" "data/run/${RUN_ID}/profiles/"
# Only the profile-based NPIs: the cluster's *_mle_* NPI files are the July
# runs, and the local ones (peak timing) must not be overwritten.
# scp "${HPC}:${HPC_DIR}/data/run/${RUN_ID}/npi/npi_*_bootstrap_corrected_point_est_${RUN_ID}.*" "${HPC}:${HPC_DIR}/data/run/${RUN_ID}/npi/npi_*_bootstrap_corrected_left_${RUN_ID}.*" "${HPC}:${HPC_DIR}/data/run/${RUN_ID}/npi/npi_*_bootstrap_corrected_right_${RUN_ID}.*" "data/run/${RUN_ID}/npi/"
# Then the report, locally:
# run_date=${RUN_ID} CM_SET=bootstrap start_yr=0 end_yr=30 Rscript R/04-report.R report
