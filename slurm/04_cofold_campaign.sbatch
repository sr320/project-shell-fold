#!/usr/bin/env bash
#SBATCH --job-name=shellfold_p4_campaign
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=24:00:00
#SBATCH --array=0-9%1
#SBATCH --output=logs/%x-%A_%a.out
# =============================================================================
# Phase 4: the campaign. Boltz-2 at seed 1 across all five arms.
#
# Submitted as an array of 10 chunks with %1 so only one runs at a time: the srlab
# allocation is 100 GPU-hours total, and a 10-wide array would spend it in an hour
# with no chance to look at the first results. Each chunk re-reads the pair list and
# skips pairs whose metrics already exist, so a time-limit kill resumes cleanly.
#
# The shuffled-control arm (C) scrambles the viral chain inside make_boltz_input.py
# using a fixed seed, so the control is reproducible.
# =============================================================================
set -euo pipefail
source config/tillicum.env
mkdir -p logs "${PROJECT_DIR}/results/phase4_cofold" "${TMP_WORK_DIR}/p4"
export BOLTZ_CACHE

PAIRS="${PROJECT_DIR}/results/phase3_sizing/pairs_seed1.tsv"
MODEL="${PROJECT_DIR}/results/phase3_sizing/cost_model.json"
[[ -s "${PAIRS}" ]] || { echo "run scripts/02_pair_design.py first"; exit 1; }
grep -q '"measured": true' "${MODEL}" || {
  echo "cost model is still provisional. Run slurm/03_cofold_benchmark.sbatch first."; exit 1; }

CHUNKS=10
IDX=${SLURM_ARRAY_TASK_ID:-0}
METRICS="${PROJECT_DIR}/results/phase4_cofold/metrics_seed1.tsv"

tail -n +2 "${PAIRS}" | awk -v c="${CHUNKS}" -v i="${IDX}" 'NR % c == i' | \
while IFS=$'\t' read -r ARM V H TOK SHUF; do
  TAG="${V}__${H}"
  if [[ -s "${METRICS}" ]] && grep -q "^${V}	${H}	" "${METRICS}"; then continue; fi
  YAML="${TMP_WORK_DIR}/p4/${TAG}.yaml"
  python3 "${PROJECT_DIR}/scripts/make_boltz_input.py" \
    --viral "${V}" --host "${H}" --out "${YAML}" ${SHUF:+--shuffle-viral}
  apptainer exec --nv \
    --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
    "${CONTAINER_DIR}/boltz.sif" \
    boltz predict "${YAML}" --out_dir "${TMP_WORK_DIR}/p4/out/${TAG}" \
      --cache "${BOLTZ_CACHE}" --seed "${BOLTZ_SEED_PRIMARY}" --output_format pdb
  # Extracts ipSAE, pDockQ2, interface pLDDT, cross-group ipTM and buried SASA.
  # BSA is written for the record and never used in a call rule.
  python3 "${PROJECT_DIR}/scripts/extract_metrics.py" \
    --run-dir "${TMP_WORK_DIR}/p4/out/${TAG}" --arm "${ARM}" \
    --viral "${V}" --host "${H}" --append "${METRICS}"
done
