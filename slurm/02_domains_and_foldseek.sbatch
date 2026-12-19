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
# into domains, so a 1,878 aa ORF can enter a co-fold at all. Foldseek then
# searches every viral structure and domain against the fetched databases.
#
# Foldseek runs on CPU: the only binaries in the image are foldseek_avx2 and
# foldseek_sse41, both compiled without CUDA. "--gpu 1" parses (the flag is in
# the help text) and then dies with "MMseqs2 was compiled without CUDA support".
# With ~110 queries CPU is ample; GPU search is for large query sets, not ours.
# Searching the raw databases, not the _pad copies, which exist only for --gpu.
# --db-load-mode 1 reads the database into RAM instead of mmapping it. Under
# the default mmap, structurealign over BFVD sat at 1.4% CPU taking ~4,100
# major page faults a minute -- it was waiting on the filesystem, not working.
# These nodes have ~850 GB free, against 26 GB of databases.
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
# Fail here rather than after the job has queued and the databases have loaded.
for _p in "${STRUCT_ENV}/bin/python" "${MERIZO_DIR}/predict.py"; do
  if [[ ! -e "${_p}" ]]; then
    echo "missing: ${_p}"
    echo "Run 'bash scripts/build_conda_envs.sh' on a LOGIN node first."
    exit 1
  fi
done

DOM="${GS_PROJECT}/results/phase2_foldseek/domains"
mkdir -p "${DOM}"

if [[ -s "${OUT}/merizo_domains.tsv" && -s "${OUT}/domains.faa" ]]; then
  echo "[2A] skip: Merizo output and domains.faa already present"
else
  echo "[2A] Merizo domain segmentation"
  # Merizo writes its outputs NEXT TO EACH INPUT FILE, not into the working
  # directory, and names domain structures "<id>_merizo_v2_NN.dom_pdb". Running
  # from ${DOM} therefore produced nothing here and quietly littered ${PDBS}.
  # Run from anywhere, then collect the artifacts out of ${PDBS} ourselves.
  # Conda env, not a container: no pullable merizo image exists.
  "${STRUCT_ENV}/bin/python" "${MERIZO_DIR}/predict.py" -d cuda -i "${PDBS}"/*.pdb \
      --save_domains \
      > "${OUT}/merizo_domains.tsv.part"
  mv -f "${OUT}/merizo_domains.tsv.part" "${OUT}/merizo_domains.tsv"

  # Move domain structures into ${DOM} under a .pdb name Foldseek will accept.
  # .dom_pdb / .pdb2 / .domains do not match the *.pdb glob that builds the
  # full-length query set, so the 110 monomers were never contaminated -- but
  # leaving the clutter in ${PDBS} invites exactly that, so clear it out.
  _moved=0
  for _d in "${PDBS}"/*_merizo_v2_*.dom_pdb; do
    [[ -s "${_d}" ]] || continue
    _b="$(basename "${_d}")"
    mv -f "${_d}" "${DOM}/${_b%.dom_pdb}.pdb"
    _moved=$((_moved + 1))
  done
  rm -f "${PDBS}"/*_merizo_v2.domains "${PDBS}"/*_merizo_v2.pdb2 \
        "${PDBS}"/*_merizo_v2.pdb 2>/dev/null || true
  echo "[2A] collected ${_moved} domain structures into ${DOM}"
  if [[ "${_moved}" -eq 0 ]]; then
    echo "[2A] FAILED: Merizo produced no domain structures; refusing to continue"
    echo "     with an empty domain set (check ${OUT}/merizo_domains.tsv)."
    exit 1
  fi

  # Extract sequences of Merizo domain PDBs (>= 50 aa) into domains.faa so Phase 3/4 can
  # co-fold domains of oversize viral proteins.
  python3 - "${DOM}" "${OUT}/domains.faa.part" <<'PY'
import sys
from pathlib import Path
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
       "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
       "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
dom_dir, out_p = Path(sys.argv[1]), Path(sys.argv[2])
n = 0
with open(out_p, "w") as fh:
    for pdb in sorted(dom_dir.glob("*.pdb")):
        seen, seq = set(), []
        for line in pdb.read_text().splitlines():
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                key = (line[21], line[22:27])
                if key in seen:
                    continue
                seen.add(key)
                seq.append(AA3.get(line[17:20].strip(), "X"))
        s = "".join(seq)
        if len(s) >= 50 and "X" not in s:
            fh.write(f">{pdb.stem}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i+60] + "\n")
            n += 1
print(f"[2A] extracted {n} domain sequences into domains.faa")
PY
  mv -f "${OUT}/domains.faa.part" "${OUT}/domains.faa"
fi

# ---------------------------------------------------------------------------
# Stage the databases onto node-local disk first.
#
# Foldseek's structurealign reads target structures in random order. On the
# parallel filesystem that is latency-bound, not bandwidth-bound: measured at
# ~2,700 major page faults a minute, about 45 random reads a second, which left
# the process at under 1% CPU whether the databases sat on scrubbed (11.3 MB/s)
# or srlab (61.8 MB/s), and whether mmapped or read with --db-load-mode 1.
# Moving bytes faster could not help something waiting on seeks.
#
# /scr is node-local disk, where a seek costs ~0.1 ms instead of ~20 ms. One
# sequential bulk copy up front buys that for the whole search. Not /dev/shm:
# tmpfs pages count against the job's cgroup memory limit.
# ---------------------------------------------------------------------------
STAGE="/scr/${USER}/shellfold_${SLURM_JOB_ID:-manual}"
mkdir -p "${STAGE}"
# Clean up node-local scratch however the job exits, including on preemption.
trap 'rm -rf "${STAGE}"' EXIT

stage_db () {
  local db="$1" f n
  for f in "${FOLDSEEK_DB_DIR}/${db}"*; do
    [[ -e "${f}" ]] || continue
    n="$(basename "${f}")"
    # The _pad copies exist only for --gpu, which this image cannot do. Skip
    # them rather than spend minutes copying gigabytes nothing will read.
    [[ "${n}" == *_pad* ]] && continue
    [[ -s "${STAGE}/${n}" ]] || cp -a "${f}" "${STAGE}/${n}"
  done
}

echo "[2B] Foldseek (CPU), full-length and domains, against the fetched databases"
for UNIT in fulllength domains; do
  SRC="${PDBS}"; [[ "${UNIT}" == "domains" ]] && SRC="${DOM}"
  compgen -G "${SRC}/*.pdb" > /dev/null || { echo "  no structures in ${SRC}, skipping ${UNIT}"; continue; }

  # Rebuild the query database when it is ABSENT **or STALE**. Absence alone is
  # not enough: TMPDIR here is ${GS_PROJECT}/tmp, which persists, so a database
  # built from an earlier set of structures survives and gets silently searched
  # again. That is not hypothetical -- after phase 1B promoted better models for
  # YP_024594.1 and YP_024626.1, a full phase 2 re-run returned TM-scores
  # identical to four significant figures, because Merizo had re-segmented the
  # new structures while Foldseek went on querying a database built from the old
  # ones. A re-run that cannot see new inputs is worse than no re-run: it looks
  # like evidence that nothing changed.
  QDB="${TMPDIR}/p2/${UNIT}_db"
  STALE=""
  [[ -s "${QDB}" ]] && STALE="$(find "${SRC}" -name '*.pdb' -newer "${QDB}" -print -quit 2>/dev/null)"
  if [[ ! -s "${QDB}" || -n "${STALE}" ]]; then
    [[ -n "${STALE}" ]] && echo "  ${UNIT}: structures are newer than the query db; rebuilding"
    # Remove the sidecars too (.index, .dbtype, _h, _h.index, _ss...), or createdb
    # writes a new database beside the remains of the old one.
    rm -f "${QDB}" "${QDB}".* "${QDB}"_h "${QDB}"_h.* "${QDB}"_ss "${QDB}"_ss.* \
          "${QDB}"_ca "${QDB}"_ca.* 2>/dev/null || true
    # The hit tables below were produced from the previous query db, so they are
    # stale by the same argument. Drop them rather than let the skip check serve
    # yesterday's answer.
    rm -f "${OUT}/${UNIT}_vs_"*.tsv
    apptainer exec --nv \
      --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED},/scr:/scr" \
      "${GS_PROJECT}/containers/foldseek_gpu.sif" \
      "${FOLDSEEK_BIN}" createdb "${SRC}" "${QDB}"
  fi

  for DB in ${FOLDSEEK_DBS}; do
    HIT="${OUT}/${UNIT}_vs_${DB}.tsv"
    if [[ -s "${HIT}" ]]; then
      echo "  skip ${UNIT} vs ${DB}: $(wc -l < "${HIT}") hits already"
      continue
    fi
    if [[ ! -e "${FOLDSEEK_DB_DIR}/${DB}" ]]; then
      echo "  MISSING database ${DB}; skipping (re-run after fetching it)"
      continue
    fi
    if [[ ! -s "${STAGE}/${DB}" ]]; then
      echo "  staging ${DB} onto node-local disk"
      stage_db "${DB}"
    fi
    echo "  ${UNIT} vs ${DB}"
    # Write to .part and rename, so a kill mid-search cannot leave a truncated file
    # that the skip check above would read as a finished search.
    apptainer exec --nv \
      --bind "${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED},/scr:/scr" \
      "${GS_PROJECT}/containers/foldseek_gpu.sif" \
      "${FOLDSEEK_BIN}" easy-search "${TMPDIR}/p2/${UNIT}_db" \
        "${STAGE}/${DB}" \
        "${HIT}.part" \
        "${TMPDIR}/p2/tmp_${UNIT}_${DB}" \
        --threads "${SLURM_CPUS_PER_TASK:-8}" \
        --db-load-mode 1 \
        --format-output "query,target,fident,alnlen,evalue,bits,qcov,tcov,alntmscore,prob,theader"
    mv -f "${HIT}.part" "${HIT}"
  done
done

echo "[2C] collapse hits into one fold-family call per viral protein"
python3 "${GS_PROJECT}/scripts/01_call_fold_families.py"
echo "[2] done. Copy ${OUT}/viral_fold_calls.tsv back to the repo and re-run"
echo "    scripts/02_pair_design.py to fill the F1 arm."
