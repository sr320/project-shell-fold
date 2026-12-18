#!/usr/bin/env bash
#SBATCH --job-name=shellfold_p2_foldseek
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=06:00:00
#SBATCH --output=logs/%x-%j.out
# =============================================================================
# Phase 2: the hinge of the whole project.
#
# Merizo splits the 20 viral proteins over 700 aa and the 346 held oyster proteins
# into domains, so a 1,878 aa ORF can enter a co-fold at all. GPU Foldseek then
# searches every viral structure and domain against four databases.
#
# BFVD is the one that matters. It is the viral fold database, and a malacoherpes-
# virus protein with no sequence relative anywhere may still land on a herpesvirus
# fold. Those calls are what make the fold-matched co-folding arm possible; without
# them phase 4 has only the axis-matched arm and the screen is weaker.
# =============================================================================
set -euo pipefail
source config/tillicum.env
mkdir -p logs "${PROJECT_DIR}/results/phase2_foldseek" "${TMP_WORK_DIR}/p2"

PDBS="${PROJECT_DIR}/results/phase1_fold/pdbs"
DOM="${PROJECT_DIR}/results/phase2_foldseek/domains"
mkdir -p "${DOM}"

echo "[2A] Merizo domain segmentation"
apptainer exec --nv \
  --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
  "${CONTAINER_DIR}/merizo.sif" \
  python3 /opt/Merizo/predict.py -d cuda -i "${PDBS}"/*.pdb \
    --save_domains --save_pdf_dir "${DOM}" \
    > "${PROJECT_DIR}/results/phase2_foldseek/merizo_domains.tsv"

echo "[2B] GPU Foldseek, full-length and domains, against four databases"
for UNIT in fulllength domains; do
  SRC="${PDBS}"; [[ "${UNIT}" == "domains" ]] && SRC="${DOM}"
  apptainer exec --nv \
    --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
    "${CONTAINER_DIR}/foldseek_gpu.sif" \
    "${FOLDSEEK_BIN}" createdb "${SRC}" "${TMP_WORK_DIR}/p2/${UNIT}_db"
  for DB in pdb afdb50 bfvd cath50; do
    apptainer exec --nv \
      --bind "${PROJECT_DIR}:${PROJECT_DIR},${SCRATCH_DIR}:${SCRATCH_DIR}" \
      "${CONTAINER_DIR}/foldseek_gpu.sif" \
      "${FOLDSEEK_BIN}" easy-search "${TMP_WORK_DIR}/p2/${UNIT}_db" \
        "${FOLDSEEK_DB_DIR}/${DB}_pad" \
        "${PROJECT_DIR}/results/phase2_foldseek/${UNIT}_vs_${DB}.tsv" \
        "${TMP_WORK_DIR}/p2/tmp_${UNIT}_${DB}" --gpu 1 \
        --format-output "query,target,fident,alnlen,evalue,bits,qcov,tcov,alntmscore,prob,theader"
  done
done

echo "[2C] collapse hits into one fold-family call per viral protein"
python3 "${PROJECT_DIR}/scripts/01_call_fold_families.py"
