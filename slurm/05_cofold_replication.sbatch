#!/usr/bin/env bash
#SBATCH --job-name=shellfold_p5_repl
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x-%j.out
# =============================================================================
# Phase 5 replication: every hit, plus an ARM-MATCHED set of non-hits, at seeds 2 and 3.
#
# The non-hits matter as much as the hits. Without them, seed stability is measured
# only where it was already high and says nothing about the false-positive side. In
# the sea louse round 2, 212 of 214 non-hits passed at no seed, and max-over-seeds
# promoted 0.93% of them -- which is why the primary call stays at seed 1 and these
# extra seeds act only as a stability filter.
# =============================================================================
set -euo pipefail
source config/tillicum.env
mkdir -p logs "${TMP_WORK_DIR}/p5"
export BOLTZ_CACHE

SET="${PROJECT_DIR}/results/phase5_calls/replication_set.tsv"
OUT="${PROJECT_DIR}/results/phase4_cofold/metrics_seeds23.tsv"
[[ -s "${SET}" ]] || { echo "run scripts/03_score_cofolds.py to emit the replication set"; exit 1; }

for SEED in ${BOLTZ_SEEDS_REPLICATE//,/ }; do
  tail -n +2 "${SET}" | while IFS=$'\t' read -r ARM V H _; do
    TAG="${V}__${H}__s${SEED}"
    YAML="${TMP_WORK_DIR}/p5/${TAG}.yaml"
    python3 "${PROJECT_DIR}/scripts/make_boltz_input.py" --viral "${V}" --host "${H}" --out "${YAML}"
    apptainer exec --nv \
      --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
      "${CONTAINER_DIR}/boltz.sif" \
      boltz predict "${YAML}" --out_dir "${TMP_WORK_DIR}/p5/out/${TAG}" \
        --cache "${BOLTZ_CACHE}" --seed "${SEED}" --output_format pdb
    python3 "${PROJECT_DIR}/scripts/extract_metrics.py" \
      --run-dir "${TMP_WORK_DIR}/p5/out/${TAG}" --arm "${ARM}" --seed "${SEED}" \
      --viral "${V}" --host "${H}" --append "${OUT}"
  done
done
