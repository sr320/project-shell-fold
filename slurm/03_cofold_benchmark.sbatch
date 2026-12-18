#!/usr/bin/env bash
#SBATCH --job-name=shellfold_p3_bench
#SBATCH --partition=gpu-h200
#SBATCH --qos=debug
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out
# =============================================================================
# Phase 3: measure what a co-fold costs before committing the allocation.
#
# ~60 real pairs spanning the length range, timed individually. scripts/02_pair_design.py
# fits seconds against combined residue count and sizes the campaign from the fit.
# Without this the campaign size rests on an assumption scaled off another species'
# campaign, and a wrong assumption here is paid at $0.90 per GPU-hour.
# =============================================================================
set -euo pipefail
source config/tillicum.env
mkdir -p logs "${PROJECT_DIR}/results/phase3_sizing" "${TMP_WORK_DIR}/p3"
export BOLTZ_CACHE

BENCH="${PROJECT_DIR}/results/phase3_sizing/benchmark_pairs.tsv"
OUT="${PROJECT_DIR}/results/phase3_sizing/benchmark_times.tsv"
[[ -s "${BENCH}" ]] || { echo "write benchmark_pairs.tsv first (see scripts/02_pair_design.py)"; exit 1; }

echo -e "viral_protein_id\thost_protein_id\tcombined_tokens\tseconds" > "${OUT}"
tail -n +2 "${BENCH}" | while IFS=$'\t' read -r V H TOK _; do
  YAML="${TMP_WORK_DIR}/p3/${V}__${H}.yaml"
  python3 "${PROJECT_DIR}/scripts/make_boltz_input.py" --viral "${V}" --host "${H}" --out "${YAML}"
  START=$(date +%s.%N)
  apptainer exec --nv \
    --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
    "${CONTAINER_DIR}/boltz.sif" \
    boltz predict "${YAML}" --out_dir "${TMP_WORK_DIR}/p3/out" \
      --cache "${BOLTZ_CACHE}" --seed "${BOLTZ_SEED_PRIMARY}" --output_format pdb
  END=$(date +%s.%N)
  echo -e "${V}\t${H}\t${TOK}\t$(echo "${END} - ${START}" | bc)" >> "${OUT}"
done

echo "benchmark done. Now run: python3 scripts/02_pair_design.py"
