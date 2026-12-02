#!/usr/bin/env bash
# deploy-mle_npi.sh  -  interactive HPC deploy for the mle_npi slurmworkflow
# (multi-start MLE for both models under the weighted contact matrices with
# both expansions and, with include_bootstrap in the workflow generator, the
# bootstrap matrices; MLE selection, NPI scenarios at the MLE point
# estimates, and a summary).
#
# Run line-by-line in the RStudio terminal (Option+Cmd+Enter), NOT as
# ./deploy-mle_npi.sh. Authoring rules: no set -euo pipefail, no echo banners,
# no if...exit 1, no heredocs, no multi-line quoted ssh. See the
# emory-hpc-deploy skill (reference/deploy-conventions.md).
#
# Needs locally: the gitignored inputs under data/input/ (see README), and the
# branch to run checked out. No .Renviron is needed: the values below default
# to the cluster constants, and a project .Renviron can override them. Never
# create a .Renviron in the HPC checkout (it would hide ~/.Renviron there).
#
# The ssh commands expand ${HPC_DIR} and the like locally, on purpose.
# shellcheck disable=SC2029

# --- Config ---
HPC_USER_DIR=$(Rscript --no-init-file -e 'cat(Sys.getenv("HPC_USER_DIR", unset = "/projects/epimodel/sjenness"))')
HPC=$(Rscript --no-init-file -e 'cat(Sys.getenv("HPC_SSH_ALIAS", unset = "sph"))')
: "${HPC_USER_DIR:?HPC_USER_DIR is empty}"

HPC_DIR="${HPC_USER_DIR}/$(basename "$(pwd)")"
REPO="git@github.com:EpiModel/$(basename "$(pwd)").git"
BRANCH=$(git branch --show-current)
WF_NAME="mle_npi"

# --- 1. Build the workflow tree and refresh renv.lock.hpc (local) ---
Rscript -e 'source("R/hpc/workflow-mle_npi.R")'

# The run ID is set in the workflow generator (mle_npi_<YYYYMMDD>)
RUN_ID=$(cat "workflows/${WF_NAME}/RUN_ID")

# Check the generated job scripts: partitions, time, mail, array sizes
grep -h "^#SBATCH" workflows/${WF_NAME}/SWF/steps/*/job.sh | sort | uniq -c

# --- 2. Commit and push code and lockfiles (EXPLICIT file list) ---
# The parameter table (data/input/parameters/) is tracked but not listed:
# commit a change to it on purpose, not as part of a deploy.
git add renv.lock renv.lock.hpc deploy-mle_npi.sh R/hpc/hpc_configs.R R/hpc/workflow-mle_npi.R R/mle_starts.R R/load_parameters.R R/01-fit_mle.R R/01b-select_mle.R R/03-npi_scenarios.R R/05-summarize_mle_npi.R R/functions/load_functions.R R/functions/utils.R R/functions/contact_matrices.R R/functions/model.R R/functions/likelihood.R R/functions/npi.R R/functions/profile_likelihood.R R/functions/plots.R
git diff --cached --quiet || git commit -m "Update HPC mle_npi workflow"
git push origin "$BRANCH"

# --- 3. Clone on the first deploy, else sync, and check out the branch ---
ssh "$HPC" "[ -d '${HPC_DIR}/.git' ] || git clone -b ${BRANCH} ${REPO} ${HPC_DIR}"
ssh "$HPC" "cd ${HPC_DIR} && git fetch origin && git checkout ${BRANCH} && git pull --ff-only origin ${BRANCH}"

# Preflight: the renv bootstrap is in the clone, and there is no project .Renviron
ssh "$HPC" "test -f ${HPC_DIR}/renv/activate.R && echo 'ok: renv bootstrap present' || echo 'ERROR: renv/activate.R missing on the HPC' >&2"
ssh "$HPC" "test -f ${HPC_DIR}/.Renviron && echo 'WARNING: project .Renviron shadows ~/.Renviron' >&2 || echo 'ok: no project .Renviron'"
# A rerun on the same day reuses the run ID and overwrites its outputs
ssh "$HPC" "test -d ${HPC_DIR}/data/run/${RUN_ID} && echo 'WARNING: data/run/${RUN_ID} exists and will be overwritten' >&2 || echo 'ok: new run ${RUN_ID}'"

# --- 4. Upload the gitignored inputs (restricted data; never committed) ---
# The five weighted 2x2 matrices (four in use plus the unused 2-week
# household one), Jessica's four bootstrap 2x2 matrices (used when
# include_bootstrap is TRUE; they are read by label, since their age groups
# are labeled and ordered differently), the five MarketScan incidence series,
# and the Portland population table.
ssh "$HPC" "mkdir -p ${HPC_DIR}/data/input/contact_matrices/marketscan_weighted_2x2 ${HPC_DIR}/data/input/contact_matrices/marketscan_bootstrap_2x2 ${HPC_DIR}/data/input/incidence ${HPC_DIR}/data/input/population"
scp data/input/contact_matrices/marketscan_weighted_2x2/cases_index_marketscan.Rds data/input/contact_matrices/marketscan_weighted_2x2/cases_1wk_follow_up_marketscan.Rds data/input/contact_matrices/marketscan_weighted_2x2/cases_2wk_follow_up_marketscan.Rds data/input/contact_matrices/marketscan_weighted_2x2/cases_index_hh_marketscan.Rds data/input/contact_matrices/marketscan_weighted_2x2/cases_2wk_follow_up_hh_marketscan.Rds "${HPC}:${HPC_DIR}/data/input/contact_matrices/marketscan_weighted_2x2/"
scp data/input/contact_matrices/marketscan_bootstrap_2x2/cases_index_marketscan.Rds data/input/contact_matrices/marketscan_bootstrap_2x2/cases_1wk_follow_up_marketscan.Rds data/input/contact_matrices/marketscan_bootstrap_2x2/cases_2wk_follow_up_marketscan.Rds data/input/contact_matrices/marketscan_bootstrap_2x2/cases_index_hh_marketscan.Rds "${HPC}:${HPC_DIR}/data/input/contact_matrices/marketscan_bootstrap_2x2/"
scp data/input/incidence/in_rvge_0_ts_separate.Rds data/input/incidence/in_rvge_1_ts_separate.Rds data/input/incidence/in_rvge_2_ts_separate.Rds data/input/incidence/in_rvge_3_ts_separate.Rds data/input/incidence/in_rvge_4_ts_separate.Rds "${HPC}:${HPC_DIR}/data/input/incidence/"
scp data/input/population/age_sex_pop_2018_portland.csv "${HPC}:${HPC_DIR}/data/input/population/"
ssh "$HPC" "ls -l ${HPC_DIR}/data/input/contact_matrices/marketscan_weighted_2x2 ${HPC_DIR}/data/input/contact_matrices/marketscan_bootstrap_2x2 ${HPC_DIR}/data/input/incidence ${HPC_DIR}/data/input/population ${HPC_DIR}/data/input/parameters"

# --- 5. Ship the workflow tree and launch ---
ssh "$HPC" "rm -rf ${HPC_DIR}/workflows/${WF_NAME} && mkdir -p ${HPC_DIR}/workflows"
scp -r "workflows/${WF_NAME}" "${HPC}:${HPC_DIR}/workflows/"
ssh "$HPC" "cd ${HPC_DIR} && ./workflows/${WF_NAME}/start_workflow.sh"

# --- Monitor (an empty squeue means nothing unless the ssh succeeded) ---
# ssh "$HPC" 'squeue -u $USER -h -o "%j %T %M %R"' && echo "link ok" || echo "LINK DOWN: queue state unknown, reconnect the VPN"
# Log of one MLE task (step 2, array index 1) and of the selection step:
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
# mkdir -p "data/run/${RUN_ID}/mle"
# scp -r "${HPC}:${HPC_DIR}/data/run/${RUN_ID}/summary" "data/run/${RUN_ID}/"
# scp "${HPC}:${HPC_DIR}/data/run/${RUN_ID}/mle/mle_starts_${RUN_ID}.csv" "data/run/${RUN_ID}/mle/"
# scp "${HPC}:${HPC_DIR}/data/run/${RUN_ID}/mle/optim_output_${RUN_ID}__*.Rds" "data/run/${RUN_ID}/mle/"
