#!/usr/bin/env bash
#SBATCH --job-name=shellfold_p2_foldseek
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --gpus-per-node=a40:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=logs/%x-%j.out
#SBATCH --open-mode=append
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
# ckpt requeues GPU jobs every 8-9 h regardless of preemption, so every step below
# must be safe to re-enter. Each guards on its own output existing.
source config/klone.env
mkdir -p logs "${GS_PROJECT}/results/phase2_foldseek" "${TMPDIR}/p2"

PDBS="${GS_PROJECT}/results/phase1_fold/pdbs"
DOM="${GS_PROJECT}/results/phase2_foldseek/domains"
mkdir -p "${DOM}"

echo "[2A] Merizo domain segmentation"
apptainer exec --nv \
  --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
  "${GS_PROJECT}/containers/merizo.sif" \
  python3 /opt/Merizo/predict.py -d cuda -i "${PDBS}"/*.pdb \
    --save_domains --save_pdf_dir "${DOM}" \
    > "${GS_PROJECT}/results/phase2_foldseek/merizo_domains.tsv"

echo "[2B] GPU Foldseek, full-length and domains, against four databases"
for UNIT in fulllength domains; do
  SRC="${PDBS}"; [[ "${UNIT}" == "domains" ]] && SRC="${DOM}"
  apptainer exec --nv \
    --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
    "${GS_PROJECT}/containers/foldseek_gpu.sif" \
    "${FOLDSEEK_BIN}" createdb "${SRC}" "${TMPDIR}/p2/${UNIT}_db"
  for DB in pdb afdb50 bfvd cath50; do
    apptainer exec --nv \
      --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
      "${GS_PROJECT}/containers/foldseek_gpu.sif" \
      "${FOLDSEEK_BIN}" easy-search "${TMPDIR}/p2/${UNIT}_db" \
        "${GS_SCRUBBED}/foldseek_dbs/${DB}_pad" \
        "${GS_PROJECT}/results/phase2_foldseek/${UNIT}_vs_${DB}.tsv" \
        "${TMPDIR}/p2/tmp_${UNIT}_${DB}" --gpu 1 \
        --format-output "query,target,fident,alnlen,evalue,bits,qcov,tcov,alntmscore,prob,theader"
  done
done

echo "[2C] collapse hits into one fold-family call per viral protein"
python3 "${GS_PROJECT}/scripts/01_call_fold_families.py"
