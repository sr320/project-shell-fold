#!/usr/bin/env bash
# Fetch and GPU-pad the Foldseek databases phase 2 searches against.
#
# RUN THIS ON A klone LOGIN NODE. It downloads tens to hundreds of GB, and ckpt
# compute nodes generally cannot reach the internet. It is slow, it is resumable, and
# every database is independent -- rerun it freely.
#
# Order matters here, and it is not alphabetical. BFVD is the viral fold database and
# the whole reason phase 2 exists: a malacoherpesvirus protein with no sequence
# relative anywhere may still land on a known viral fold. It is also by far the
# smallest. AFDB50 is last because it is the giant, and the screen still works
# without it -- so a disk-constrained run should take the first three and stop.
#
#   bash scripts/fetch_foldseek_dbs.sh            # all four, in that order
#   bash scripts/fetch_foldseek_dbs.sh bfvd pdb   # just these
set -euo pipefail

cd "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source config/klone.env

DBS="${*:-${FOLDSEEK_DBS}}"
mkdir -p "${FOLDSEEK_DB_DIR}" "${TMPDIR}/foldseek_dl"

# foldseek's own catalogue names, which are not our short names.
catalogue_name () {
  case "$1" in
    bfvd)   echo "BFVD" ;;
    pdb)    echo "PDB" ;;
    cath50) echo "CATH50" ;;
    afdb50) echo "Alphafold/UniProt50" ;;
    *)      echo "" ;;
  esac
}

# Rough download sizes, so nobody starts AFDB50 by accident on a full filesystem.
approx_size () {
  case "$1" in
    bfvd)   echo "~15 GB" ;;
    pdb)    echo "~40 GB" ;;
    cath50) echo "~10 GB" ;;
    afdb50) echo "~1 TB  <-- the giant; skip if disk is tight" ;;
    *)      echo "unknown" ;;
  esac
}

# --nv is deliberately absent: this downloads and pads databases, which is CPU and
# I/O work, and login nodes have no GPU to offer anyway.
FS="apptainer exec ${APPTAINER_LOGIN_FLAGS:-} -B ${GS_PROJECT}:${GS_PROJECT},${GS_SCRUBBED}:${GS_SCRUBBED} \
    ${CONTAINER_DIR}/foldseek_gpu.sif ${FOLDSEEK_BIN}"

# Refuse to run twice at once. Two copies share every path: the same per-database
# tmp dir, which each deletes on entry, and the same <db>.partial names, which each
# renames out from under the other. The result is a database that downloads and
# extracts correctly and is then gone before padding, leaving only a stray .version
# file and a padding step reporting its input does not exist -- which looks like a
# bad mirror and is really two runs stepping on each other.
LOCK="${FOLDSEEK_DB_DIR}/.fetch.lock"
mkdir -p "${FOLDSEEK_DB_DIR}"
exec 9>"${LOCK}"
if ! flock -n 9; then
  echo "another fetch_foldseek_dbs.sh is already running (lock: ${LOCK}); exiting."
  exit 1
fi

echo "destination: ${FOLDSEEK_DB_DIR}"
df -h "${FOLDSEEK_DB_DIR}" | tail -1 | awk '{print "available:   " $4}'
echo

for DB in ${DBS}; do
  NAME="$(catalogue_name "${DB}")"
  if [[ -z "${NAME}" ]]; then
    echo "[${DB}] unknown database name; skipping"
    continue
  fi

  RAW="${FOLDSEEK_DB_DIR}/${DB}"
  PAD="${FOLDSEEK_DB_DIR}/${DB}_pad"

  if [[ -e "${PAD}" ]]; then
    echo "[${DB}] already padded and ready"
    continue
  fi

  if [[ ! -e "${RAW}" ]]; then
    echo "[${DB}] downloading ${NAME} ($(approx_size "${DB}"))"
    # Give every attempt its OWN tmp dir and delete it first. foldseek's `databases`
    # resumes into whatever it finds there, so a zero-byte tarball left by a failed
    # run (a DNS failure leaves exactly that) is treated as a complete download and
    # piped straight into tar, which then reports "gzip: stdin: unexpected end of
    # file". That looks like a corrupt mirror and is really just stale local state,
    # and it persists across retries until the tmp dir is cleared -- so clear it.
    DL_TMP="${TMPDIR}/foldseek_dl/${DB}"
    rm -rf "${DL_TMP}"
    mkdir -p "${DL_TMP}"
    # Download into .partial and rename, so an interrupted transfer is never mistaken
    # for a finished database on the next run.
    ${FS} databases "${NAME}" "${RAW}.partial" "${DL_TMP}" || true

    # Do NOT trust that exit status. `foldseek databases` returns 0 even when it has
    # moved nothing at all. The BFVD tarball unpacks into a nested bfvd_foldseekdb/
    # directory while this build's catalogue script expects the files flat at
    # <tmp>/bfvd, so every internal mvdb matches nothing, finishes in 0ms, and the
    # command reports success having produced only a .version marker. Check for the
    # actual database file instead, and recover it from wherever tar really put it.
    if [[ ! -s "${RAW}.partial" ]]; then
      echo "[${DB}] foldseek reported success but produced no database; recovering"
      # The real database is the file named <something> that has a .dbtype sibling.
      SRC="$(find "${DL_TMP}" -maxdepth 3 -type f -name '*.dbtype' \
             ! -name '*_ss.dbtype' ! -name '*_ca.dbtype' ! -name '*_h.dbtype' \
             -printf '%p\n' 2>/dev/null | head -1)"
      if [[ -z "${SRC}" ]]; then
        echo "[${DB}] download FAILED: no database found under ${DL_TMP}"
        continue
      fi
      PREFIX="${SRC%.dbtype}"
      for f in "${PREFIX}"*; do
        mv -f "${f}" "${FOLDSEEK_DB_DIR}/$(basename "${f/${PREFIX##*/}/${DB}}")"
      done
    else
      for f in "${RAW}.partial"*; do mv -f "${f}" "${f/.partial/}"; done
    fi
    rm -rf "${DL_TMP}"

    if [[ ! -s "${RAW}" ]]; then
      echo "[${DB}] FAILED: ${RAW} still missing after recovery; skipping"
      continue
    fi
  else
    echo "[${DB}] raw database already present"
  fi

  # GPU Foldseek requires a padded database; --gpu 1 against an unpadded one fails.
  echo "[${DB}] padding for GPU search"
  ${FS} makepaddedseqdb "${RAW}" "${PAD}.partial"
  for f in "${PAD}.partial"*; do mv -f "${f}" "${f/.partial/}"; done
  echo "[${DB}] ready"
done

echo
echo "present in ${FOLDSEEK_DB_DIR}:"
for DB in ${FOLDSEEK_DBS}; do
  [[ -e "${FOLDSEEK_DB_DIR}/${DB}_pad" ]] && echo "  ${DB}  ready" || echo "  ${DB}  MISSING"
done
echo
echo "Phase 2 skips any database that is missing and says so, so it is fine to run"
echo "with BFVD alone and add the rest later."
