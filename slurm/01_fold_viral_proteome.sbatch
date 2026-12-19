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

LOW="${GS_PROJECT}/results/phase1_fold/low_plddt.faa"
AF2_DIR="${GS_PROJECT}/results/phase1_fold/af2"
AF2_DONE="${AF2_DIR}/.done"
if [[ -s "${LOW}" && ! -f "${AF2_DONE}" ]]; then
  echo "[1B] AF2 rescue on $(grep -c '^>' "${LOW}") low-confidence / >${ESMFOLD_MAX_LEN} aa models"
  mkdir -p "${AF2_DIR}"
  # ckpt compute nodes have no outbound network. Use pre-computed MSAs if present in
  # results/phase1_fold/af2_msas/, otherwise fall back to single_sequence mode.
  AF2_INPUT="${LOW}"
  MSA_FLAG="--msa-mode single_sequence"
  if [[ -d "${GS_PROJECT}/results/phase1_fold/af2_msas" ]] && compgen -G "${GS_PROJECT}/results/phase1_fold/af2_msas/*.a3m" > /dev/null; then
    AF2_INPUT="${GS_PROJECT}/results/phase1_fold/af2_msas"
    MSA_FLAG=""
  fi
  apptainer exec --nv \
    --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED}" \
    "${GS_PROJECT}/containers/colabfold.sif" \
    colabfold_batch --data "${COLABFOLD_CACHE}" --num-models 3 --num-recycle 3 \
      ${MSA_FLAG} "${AF2_INPUT}" "${AF2_DIR}"

  # Promote rank_001 AF2 rescued PDBs into pdbs/ so Phase 2 Foldseek/Merizo uses them.
  # Promote ONLY where AF2 actually beats ESMFold. Measured on 61 OsHV-1 proteins,
  # single-sequence AF2 was a coin flip (better in 26/61) and net negative on the
  # median (39.0 vs 42.7), and it degraded the best models badly -- YP_024600.1
  # 73.5 -> 40.2. Unconditional promotion silently destroys the structures the
  # campaign most depends on, so each swap must earn itself.
  mkdir -p "${GS_PROJECT}/results/phase1_fold/pdbs_esmfold_low"
  "${STRUCT_ENV}/bin/python" -I "${GS_PROJECT}/scripts/promote_af2.py" \
      --af2-dir "${AF2_DIR}" \
      --pdb-dir "${GS_PROJECT}/results/phase1_fold/pdbs" \
      --superseded-dir "${GS_PROJECT}/results/phase1_fold/pdbs_esmfold_low" \
      --summary-tsv "${GS_PROJECT}/results/phase1_fold/viral_plddt.tsv" \
      --promotion-log "${GS_PROJECT}/results/phase1_fold/af2_promotion.tsv"
  touch "${AF2_DONE}"
elif [[ -f "${AF2_DONE}" ]]; then
  echo "[1B] skip: AF2 rescue already completed and promoted into pdbs/"
else
  echo "[1B] nothing under the pLDDT ${ESMFOLD_PLDDT_CUTOFF} cutoff"
fi

echo "[1] done: $(find "${GS_PROJECT}/results/phase1_fold/pdbs" -name '*.pdb' | wc -l) structures"
