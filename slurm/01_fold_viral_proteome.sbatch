#!/usr/bin/env bash
#SBATCH --job-name=shellfold_p1_fold
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x-%j.out
# =============================================================================
# Phase 1: a structure for every unique OsHV-1 protein.
#
# 116 proteins is small. ESMFold handles everything up to ESMFOLD_MAX_LEN in one
# pass; anything that comes back under the pLDDT cutoff is re-folded with
# LocalColabFold AF2, because a low-confidence monomer makes a meaningless co-fold.
# This phase is cheap enough to run on a MIG slice (gpu-h200-mig, billed at 0.143)
# if the full GPU is busy -- change --partition and drop --mem to 48G.
# =============================================================================
set -euo pipefail
source config/tillicum.env
mkdir -p logs "${PROJECT_DIR}/results/phase1_fold/pdbs" "${TMP_WORK_DIR}/p1"

VIRAL_FAA="${PROJECT_DIR}/results/phase0_triage/oshv1_proteins.faa"
[[ -s "${VIRAL_FAA}" ]] || { echo "run scripts/00_fetch_and_triage.py first"; exit 1; }

export HF_HOME="${SCRATCH_DIR}/hf_cache"; mkdir -p "${HF_HOME}"

echo "[1A] ESMFold over the unique viral proteome"
apptainer exec --nv \
  --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
  "${CONTAINER_DIR}/esmfold.sif" \
  python3 "${PROJECT_DIR}/scripts/run_esmfold_batch.py" \
    --fasta "${VIRAL_FAA}" \
    --out-dir "${PROJECT_DIR}/results/phase1_fold/pdbs" \
    --summary-tsv "${PROJECT_DIR}/results/phase1_fold/viral_plddt.tsv" \
    --low-plddt-fasta "${PROJECT_DIR}/results/phase1_fold/low_plddt.faa" \
    --plddt-cutoff "${ESMFOLD_PLDDT_CUTOFF}" \
    --max-len "${ESMFOLD_MAX_LEN}"

LOW="${PROJECT_DIR}/results/phase1_fold/low_plddt.faa"
if [[ -s "${LOW}" ]]; then
  echo "[1B] AF2 rescue on $(grep -c '^>' "${LOW}") low-confidence models"
  apptainer exec --nv \
    --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
    "${CONTAINER_DIR}/colabfold.sif" \
    colabfold_batch --num-models 3 --num-recycle 3 \
      "${LOW}" "${PROJECT_DIR}/results/phase1_fold/af2"
else
  echo "[1B] nothing under the pLDDT ${ESMFOLD_PLDDT_CUTOFF} cutoff"
fi
