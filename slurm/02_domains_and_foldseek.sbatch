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
cd "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source config/klone.env
mkdir -p logs "${GS_PROJECT}/results/phase2_foldseek" "${TMPDIR}/p2"
OUT="${GS_PROJECT}/results/phase2_foldseek"

[[ -d "${FOLDSEEK_DB_DIR}" ]] || {
  echo "No Foldseek databases at ${FOLDSEEK_DB_DIR}."
  echo "Run scripts/fetch_foldseek_dbs.sh on a LOGIN node first: ckpt nodes have no network."
  exit 1; }

PDBS="${GS_PROJECT}/results/phase1_fold/pdbs"
DOM="${GS_PROJECT}/results/phase2_foldseek/domains"
mkdir -p "${DOM}"

if [[ -s "${OUT}/merizo_domains.tsv" ]]; then
  echo "[2A] skip: Merizo output already present"
else
echo "[2A] Merizo domain segmentation"
apptainer exec --nv \
  --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
  "${GS_PROJECT}/containers/merizo.sif" \
  python3 /opt/Merizo/predict.py -d cuda -i "${PDBS}"/*.pdb \
    --save_domains --save_pdf_dir "${DOM}" \
    > "${OUT}/merizo_domains.tsv.part"
  mv -f "${OUT}/merizo_domains.tsv.part" "${OUT}/merizo_domains.tsv"
fi

echo "[2B] GPU Foldseek, full-length and domains, against four databases"
for UNIT in fulllength domains; do
  SRC="${PDBS}"; [[ "${UNIT}" == "domains" ]] && SRC="${DOM}"
  compgen -G "${SRC}/*.pdb" > /dev/null || { echo "  no structures in ${SRC}, skipping ${UNIT}"; continue; }

  # TMPDIR may be node-local and is certainly not guaranteed across a requeue, so the
  # query database is rebuilt when absent. It is seconds of work on ~130 structures.
  if [[ ! -s "${TMPDIR}/p2/${UNIT}_db" ]]; then
    apptainer exec --nv \
      --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
      "${GS_PROJECT}/containers/foldseek_gpu.sif" \
      "${FOLDSEEK_BIN}" createdb "${SRC}" "${TMPDIR}/p2/${UNIT}_db"
  fi

  for DB in ${FOLDSEEK_DBS}; do
    HIT="${OUT}/${UNIT}_vs_${DB}.tsv"
    if [[ -s "${HIT}" ]]; then
      echo "  skip ${UNIT} vs ${DB}: $(wc -l < "${HIT}") hits already"
      continue
    fi
    if [[ ! -e "${FOLDSEEK_DB_DIR}/${DB}_pad" ]]; then
      echo "  MISSING database ${DB}_pad; skipping (re-run after fetching it)"
      continue
    fi
    echo "  ${UNIT} vs ${DB}"
    # Write to .part and rename, so a kill mid-search cannot leave a truncated file
    # that the skip check above would read as a finished search.
    apptainer exec --nv \
      --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
      "${GS_PROJECT}/containers/foldseek_gpu.sif" \
      "${FOLDSEEK_BIN}" easy-search "${TMPDIR}/p2/${UNIT}_db" \
        "${FOLDSEEK_DB_DIR}/${DB}_pad" \
        "${HIT}.part" \
        "${TMPDIR}/p2/tmp_${UNIT}_${DB}" --gpu 1 \
        --format-output "query,target,fident,alnlen,evalue,bits,qcov,tcov,alntmscore,prob,theader"
    mv -f "${HIT}.part" "${HIT}"
  done
done

echo "[2C] collapse hits into one fold-family call per viral protein"
python3 "${GS_PROJECT}/scripts/01_call_fold_families.py"
echo "[2] done. Copy ${OUT}/viral_fold_calls.tsv back to the repo and re-run"
echo "    scripts/02_pair_design.py to fill the F1 arm."
