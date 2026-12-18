#!/bin/bash
#SBATCH --job-name=shellfold
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --gpus-per-node=a40:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --requeue
#SBATCH --array=0-31
#SBATCH --output=logs/shellfold_%A_%a.out
#SBATCH --open-mode=append
# =============================================================================
# OsHV-1 x C. gigas co-folding, on klone's checkpoint queue.
#
# ckpt requeues GPU jobs every 8-9 h whether or not anyone preempts them, and
# bumps them whenever an owner reclaims the node. --requeue restarts a task from
# the top; run_block.py's skip-if-done logic is what makes that safe, so a
# requeued task loses at most the batch it had in flight. Nothing to do by hand.
#
# If a40 is backed up, resubmit this same file overriding the card:
#     sbatch --gpus-per-node=l40s:1 scripts/array.slurm
# On ckpt the account only sets preemption order, so if srlab is at its CPU limit
# (AssocGrpCpuLimit in squeue) another association works:  sbatch -A <other> ...
# =============================================================================
set -euo pipefail
NTASKS=32

# CRITICAL: SLURM copies this script to a node-local spool directory, so
# BASH_SOURCE resolves to /var/spool/slurmd/job<ID>/slurm_script. Deriving the
# bundle path from it sends every task to the wrong cwd, and they all die in
# under a second with "mkdir: cannot create directory 'logs': Permission denied".
# SLURM_SUBMIT_DIR is the directory sbatch was called from, which is the bundle.
BUNDLE="${SLURM_SUBMIT_DIR:-/gscratch/srlab/$USER/project-shell-fold/campaign_v1}"
cd "$BUNDLE"
mkdir -p logs results

# Activate by ABSOLUTE PATH recorded at setup time, so the env can live on
# /gscratch without the job needing CONDA_ENVS_DIRS set.
if [ -f "$BUNDLE/env/ENV_PATH" ]; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$(cat "$BUNDLE/env/ENV_PATH")"
    export FOLD_CMD=boltz
elif [ -f "$BUNDLE/env/fold.sif" ]; then
    export FOLD_CMD="apptainer exec --nv -B $BUNDLE $BUNDLE/env/fold.sif boltz"
else
    echo "No environment found. Run scripts/00_setup.sh on a LOGIN node first." >&2
    exit 1
fi

export BOLTZ_CACHE="${BOLTZ_CACHE:-$BUNDLE/env/boltz_cache}"
export TMPDIR="${SLURM_TMPDIR:-${TMPDIR:-$BUNDLE/tmp}}"
mkdir -p "$TMPDIR"

# This banner proves the task really started. A log that ends before it means the
# script died in its prologue -- almost always the SLURM_SUBMIT_DIR bug above.
echo "host=$(hostname) task=${SLURM_ARRAY_TASK_ID} gpu=$(nvidia-smi \
  --query-gpu=name,memory.total --format=csv,noheader | head -1)"

python3 scripts/run_block.py --bundle "$BUNDLE" \
    --task-id "${SLURM_ARRAY_TASK_ID}" --ntasks "${NTASKS}" \
    --batch 6 --boltz "${FOLD_CMD}" --cache "${BOLTZ_CACHE}"
