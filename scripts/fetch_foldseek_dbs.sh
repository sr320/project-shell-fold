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
    # Clear any half-built state from a previous attempt. foldseek can die partway
    # ("Error: mv died") having ALREADY moved some files into the destination as
    # <db>.partial*, leaving the set split between here and tmp; a later attempt that
    # sees only one half assembles a database missing pieces.
    rm -f "${RAW}".partial* "${RAW}" "${RAW}"_* 2>/dev/null || true

    ${FS} databases "${NAME}" "${RAW}.partial" "${DL_TMP}" || true

    # Do NOT trust that exit status. `foldseek databases` returns 0 having moved
    # nothing at all: the BFVD tarball unpacks into a nested bfvd_foldseekdb/ dir
    # while this build expects the files flat at <tmp>/bfvd, so each internal mvdb
    # matches nothing, finishes in 0ms, and the command still reports success.
    #
    # Assemble from BOTH places, because a partial failure leaves files in each:
    # whatever reached the destination as <db>.partial*, plus whatever is still in
    # tmp under whatever directory tar actually created.
    for f in "${RAW}".partial*; do
      [[ -e "${f}" ]] || continue
      mv -f "${f}" "${f/.partial/}"
    done
    # Pull in whatever is still in tmp. Move the WHOLE extracted directory rather
    # than globbing one prefix: an archive holds more than the main database (_ss,
    # _ca, _h, _clu, _taxonomy, _seq ...), and picking the "main" .dbtype with
    # `find | head -1` takes directory order, which can land on cath50_clu.dbtype
    # and leave every real component behind. That is what produced a database that
    # passed a bare existence check and was missing its header and 3Di parts.
    SRCDIR="$(dirname "$(find "${DL_TMP}" -maxdepth 3 -type f -name '*.dbtype' \
              -printf '%p\n' 2>/dev/null | head -1)")"
    if [[ -d "${SRCDIR}" ]]; then
      # The archive's own prefix is the shortest basename ending in .dbtype.
      ARCH="$(cd "${SRCDIR}" && ls -1 *.dbtype 2>/dev/null \
              | awk '{print length, $0}' | sort -n | head -1 | cut -d" " -f2-)"
      ARCH="${ARCH%.dbtype}"
      if [[ -n "${ARCH}" ]]; then
        for f in "${SRCDIR}"/*; do
          [[ -e "${f}" ]] || continue
          B="$(basename "${f}")"
          mv -f "${f}" "${FOLDSEEK_DB_DIR}/${DB}${B#${ARCH}}"
        done
      fi
    fi
    rm -rf "${DL_TMP}"

    # Verify the pieces padding and search actually need. Checking only ${RAW} is
    # not enough: a set missing its header DB gets all the way to makepaddedseqdb
    # before failing with "needs header information", which reads as a padding bug.
    MISSING=""
    for part in "" ".dbtype" ".index" "_h" "_h.dbtype" "_h.index" "_ss" "_ca"; do
      [[ -e "${RAW}${part}" ]] || MISSING="${MISSING} ${DB}${part}"
    done
    if [[ -n "${MISSING}" ]]; then
      echo "[${DB}] FAILED: incomplete database, missing:${MISSING}"
      echo "       Leaving what arrived in place for inspection; re-run to retry."
      continue
    fi
    echo "[${DB}] database complete"
  else
    echo "[${DB}] raw database already present"
  fi

  # GPU Foldseek requires a padded database; --gpu 1 against an unpadded one fails.
  echo "[${DB}] padding for GPU search"
  ${FS} makepaddedseqdb "${RAW}" "${PAD}.partial" || true
  for f in "${PAD}.partial"*; do
    [[ -e "${f}" ]] || continue
    mv -f "${f}" "${f/.partial/}"
  done
  if [[ -e "${PAD}" ]]; then
    echo "[${DB}] ready"
  else
    echo "[${DB}] FAILED: padding produced no ${DB}_pad"
  fi
done

echo
echo "present in ${FOLDSEEK_DB_DIR}:"
for DB in ${FOLDSEEK_DBS}; do
  [[ -e "${FOLDSEEK_DB_DIR}/${DB}_pad" ]] && echo "  ${DB}  ready" || echo "  ${DB}  MISSING"
done
echo
echo "Phase 2 skips any database that is missing and says so, so it is fine to run"
echo "with BFVD alone and add the rest later."
