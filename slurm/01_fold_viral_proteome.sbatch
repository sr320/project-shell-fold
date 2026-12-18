#!/usr/bin/env bash
#SBATCH --job-name=shellfold_p1_fold
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --gpus-per-node=a40:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=logs/%x-%j.out
#SBATCH --open-mode=append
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
# ckpt requeues GPU jobs every 8-9 h regardless of preemption, so every step below
# must be safe to re-enter. Each guards on its own output existing.
source config/klone.env
mkdir -p logs "${GS_PROJECT}/results/phase1_fold/pdbs" "${TMPDIR}/p1"

VIRAL_FAA="${GS_PROJECT}/results/phase0_triage/oshv1_proteins.faa"
[[ -s "${VIRAL_FAA}" ]] || { echo "run scripts/00_fetch_and_triage.py first"; exit 1; }

export HF_HOME="${GS_SCRUBBED}/hf_cache"; mkdir -p "${HF_HOME}"

echo "[1A] ESMFold over the unique viral proteome"
apptainer exec --nv \
  --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
  "${GS_PROJECT}/containers/esmfold.sif" \
  python3 "${GS_PROJECT}/scripts/run_esmfold_batch.py" \
    --fasta "${VIRAL_FAA}" \
    --out-dir "${GS_PROJECT}/results/phase1_fold/pdbs" \
    --summary-tsv "${GS_PROJECT}/results/phase1_fold/viral_plddt.tsv" \
    --low-plddt-fasta "${GS_PROJECT}/results/phase1_fold/low_plddt.faa" \
    --plddt-cutoff "${ESMFOLD_PLDDT_CUTOFF}" \
    --max-len "${ESMFOLD_MAX_LEN}"

LOW="${GS_PROJECT}/results/phase1_fold/low_plddt.faa"
if [[ -s "${LOW}" ]]; then
  echo "[1B] AF2 rescue on $(grep -c '^>' "${LOW}") low-confidence models"
  apptainer exec --nv \
    --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
    "${GS_PROJECT}/containers/colabfold.sif" \
    colabfold_batch --num-models 3 --num-recycle 3 \
      "${LOW}" "${GS_PROJECT}/results/phase1_fold/af2"
else
  echo "[1B] nothing under the pLDDT ${ESMFOLD_PLDDT_CUTOFF} cutoff"
fi
