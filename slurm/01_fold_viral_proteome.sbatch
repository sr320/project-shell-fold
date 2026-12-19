#!/usr/bin/env bash
#SBATCH --job-name=shellfold_p1_fold
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --gpus-per-node=a40:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --output=logs/%x-%j.out
#SBATCH --open-mode=append
# =============================================================================
# Phase 1: a structure for every unique OsHV-1 protein.
#
# 116 proteins is small. ESMFold handles everything up to ESMFOLD_MAX_LEN in one
# pass; anything that comes back under the pLDDT cutoff is re-folded with
# LocalColabFold AF2, because a low-confidence monomer makes a meaningless co-fold.
# Cheap enough that preemption barely matters, but it still has to be re-enterable:
# ckpt requeues from the TOP, so each step below checks for its own finished output
# and skips. Re-running this script by hand is safe and costs nothing.
# =============================================================================
set -euo pipefail
# ckpt requeues GPU jobs every 8-9 h regardless of preemption, so every step below
# must be safe to re-enter. Each guards on its own output existing.
# cd first: sbatch starts in SLURM_SUBMIT_DIR but a hand-run shell may be anywhere,
# and `source config/klone.env` is relative.
cd "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
source config/klone.env
mkdir -p logs "${GS_PROJECT}/results/phase1_fold/pdbs" "${TMPDIR}/p1"

# Fail here, not thirty minutes into a queued job, if the environment is absent.
for _p in "${STRUCT_ENV}/bin/python" "${GS_PROJECT}/scripts/run_esmfold_batch.py"; do
  if [[ ! -e "${_p}" ]]; then
    echo "missing: ${_p}"
    echo "Run 'bash scripts/build_conda_envs.sh' on a LOGIN node first."
    exit 1
  fi
done

VIRAL_FAA="${GS_PROJECT}/results/phase0_triage/oshv1_proteins.faa"
[[ -s "${VIRAL_FAA}" ]] || { echo "run scripts/00_fetch_and_triage.py first"; exit 1; }

export HF_HOME="${HF_HOME:-${GS_PROJECT}/hf_cache}"
export HF_HUB_OFFLINE=1
export COLABFOLD_CACHE="${COLABFOLD_CACHE:-${GS_PROJECT}/colabfold_cache}"
mkdir -p "${HF_HOME}" "${COLABFOLD_CACHE}"

PLDDT_TSV="${GS_PROJECT}/results/phase1_fold/viral_plddt.tsv"
# Count only sequences <= ESMFOLD_MAX_LEN; longer ones go to low_plddt.faa for AF2 rescue.
N_WANT=$(python3 -c '
import sys
max_len = int(sys.argv[2])
n = cur = 0
for line in open(sys.argv[1]):
    if line.startswith(">"):
        if cur and cur <= max_len: n += 1
        cur = 0
    else:
        cur += len(line.strip())
if cur and cur <= max_len: n += 1
print(n)
' "${VIRAL_FAA}" "${ESMFOLD_MAX_LEN}")
N_HAVE=$(find "${GS_PROJECT}/results/phase1_fold/pdbs" -name '*.pdb' -size +0 2>/dev/null | wc -l)

if [[ -s "${PLDDT_TSV}" && "${N_HAVE}" -ge "${N_WANT}" ]]; then
  echo "[1A] skip: ${N_HAVE}/${N_WANT} ESMFold structures already on disk"
else
  echo "[1A] ESMFold over the unique viral proteome (${N_HAVE}/${N_WANT} <= ${ESMFOLD_MAX_LEN} aa done)"
  # Conda env, not a container: no pullable esmfold image exists. Built on a login
  # node by scripts/build_conda_envs.sh, which also caches the weights -- this node
  # has no network and HF_HUB_OFFLINE=1 is set below.
  "${STRUCT_ENV}/bin/python" "${GS_PROJECT}/scripts/run_esmfold_batch.py" \
      --fasta "${VIRAL_FAA}" \
      --out-dir "${GS_PROJECT}/results/phase1_fold/pdbs" \
      --summary-tsv "${GS_PROJECT}/results/phase1_fold/viral_plddt.tsv" \
      --low-plddt-fasta "${GS_PROJECT}/results/phase1_fold/low_plddt.faa" \
      --plddt-cutoff "${ESMFOLD_PLDDT_CUTOFF}" \
      --max-len "${ESMFOLD_MAX_LEN}"
fi

# -----------------------------------------------------------------------------
# [1B] AF2 re-fold -- MSA-backed only.
#
# This step was designed to rescue every monomer under the pLDDT cutoff. The
# alignments killed that premise. Of 111 OsHV-1 proteins, 99 have fewer than ten
# homologs covering 70% of their length and 14 have nothing but themselves:
# ColabFoldDB holds no malacoherpesvirus diversity, and the only relatives on
# offer are other OsHV-1 isolates at ~99% identity, which carry no covariation.
# Re-folding the rest is single-sequence AF2, measured on 61 of these proteins as
# a coin flip that loses on the median (39.0 vs 42.7) and wrecks the best models
# (YP_024600.1 73.5 -> 40.2).
#
# So 1B runs only where a real alignment exists. scripts/select_af2_msas.py
# curates af2_msas/ from the campaign MSAs; an empty directory means there is
# nothing worth re-folding and this step is a deliberate no-op. Output goes to
# af2_msa/, kept apart from the superseded single-sequence run in af2/ so that
# promote_af2.py can never reach back into it.
#
# AF2_SINGLE_SEQ_RESCUE=1 restores the old behaviour. The measurement above is
# the reason it is off.
# -----------------------------------------------------------------------------
AF2_MSA_DIR="${GS_PROJECT}/results/phase1_fold/af2_msas"
AF2_OUT="${GS_PROJECT}/results/phase1_fold/af2_msa"
AF2_DONE="${AF2_OUT}/.done"
: "${AF2_SINGLE_SEQ_RESCUE:=0}"

if [[ -f "${AF2_DONE}" ]]; then
  echo "[1B] skip: MSA-backed AF2 already completed and promoted"
elif compgen -G "${AF2_MSA_DIR}/*.a3m" > /dev/null; then
  _n=$(ls -1 "${AF2_MSA_DIR}"/*.a3m | wc -l)
  echo "[1B] MSA-backed AF2 on ${_n} protein(s) with a real alignment"
  mkdir -p "${AF2_OUT}"
  apptainer exec --nv \
    --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
    "${GS_PROJECT}/containers/colabfold.sif" \
    colabfold_batch --data "${COLABFOLD_CACHE}" --num-models 5 --num-recycle 12 \
      "${AF2_MSA_DIR}" "${AF2_OUT}"

  # Promote ONLY where AF2 actually beats ESMFold. A co-fold is no better than
  # its monomers, so each swap has to earn itself; the superseded model is moved
  # aside rather than deleted, and every decision lands in the promotion log.
  mkdir -p "${GS_PROJECT}/results/phase1_fold/pdbs_esmfold_low"
  "${STRUCT_ENV}/bin/python" -I "${GS_PROJECT}/scripts/promote_af2.py" \
      --af2-dir "${AF2_OUT}" \
      --pdb-dir "${GS_PROJECT}/results/phase1_fold/pdbs" \
      --superseded-dir "${GS_PROJECT}/results/phase1_fold/pdbs_esmfold_low" \
      --summary-tsv "${GS_PROJECT}/results/phase1_fold/viral_plddt.tsv" \
      --promotion-log "${GS_PROJECT}/results/phase1_fold/af2_promotion.tsv"
  touch "${AF2_DONE}"
elif [[ "${AF2_SINGLE_SEQ_RESCUE}" == "1" ]]; then
  LOW="${GS_PROJECT}/results/phase1_fold/low_plddt.faa"
  echo "[1B] single-sequence AF2 on $(grep -c '^>' "${LOW}") models (measured net-negative; enabled by hand)"
  mkdir -p "${AF2_OUT}"
  apptainer exec --nv \
    --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
    "${GS_PROJECT}/containers/colabfold.sif" \
    colabfold_batch --data "${COLABFOLD_CACHE}" --num-models 3 --num-recycle 3 \
      --msa-mode single_sequence "${LOW}" "${AF2_OUT}"
  mkdir -p "${GS_PROJECT}/results/phase1_fold/pdbs_esmfold_low"
  "${STRUCT_ENV}/bin/python" -I "${GS_PROJECT}/scripts/promote_af2.py" \
      --af2-dir "${AF2_OUT}" \
      --pdb-dir "${GS_PROJECT}/results/phase1_fold/pdbs" \
      --superseded-dir "${GS_PROJECT}/results/phase1_fold/pdbs_esmfold_low" \
      --summary-tsv "${GS_PROJECT}/results/phase1_fold/viral_plddt.tsv" \
      --promotion-log "${GS_PROJECT}/results/phase1_fold/af2_promotion.tsv"
  touch "${AF2_DONE}"
else
  echo "[1B] nothing to re-fold: no curated alignments in ${AF2_MSA_DIR}"
  echo "[1B] run scripts/select_af2_msas.py to populate it"
fi

echo "[1] done: $(find "${GS_PROJECT}/results/phase1_fold/pdbs" -name '*.pdb' | wc -l) structures"
