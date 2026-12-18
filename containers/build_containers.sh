#!/usr/bin/env bash
# Build the Apptainer images in node-local /tmp, then move them into place.
#
# RUN ON A klone LOGIN NODE: building pulls from container registries and ckpt
# compute nodes generally cannot reach the network. Build in /tmp because the home
# quota is small enough that multi-GB layer caches fail partway through.
#
# Every image reference here was checked against its registry before being written
# down. That is not pedantry: the previous version of this file carried five URIs
# that had been pattern-matched from a sibling project and never verified, and all
# five returned 403 or 404 -- so the build died on the first pull and produced
# nothing. Re-check with the registry manifest API before changing any of them.
#
# A failed pull no longer aborts the run. One unavailable image should not cost you
# the other four; failures are collected and reported at the end.
set -uo pipefail
cd "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source config/klone.env
mkdir -p "${CONTAINER_DIR}" "${APPTAINER_CACHEDIR}"
BUILD=$(mktemp -d /tmp/shellfold-build.XXXXXX)
trap 'rm -rf "${BUILD}"' EXIT
export APPTAINER_CACHEDIR APPTAINER_TMPDIR="${BUILD}"

# Login nodes report nproc=384 but cap the user at ulimit -u 1024 processes.
# mksquashfs spawns one thread per visible CPU, so an unconstrained build dies with
# "FATAL ERROR: Failed to create thread" after the image has already downloaded --
# which looks like a registry problem and is not one. Pinning CPU affinity makes
# mksquashfs see a handful of cores and behave.
NPROC_LIMIT="${BUILD_CPUS:-8}"
RUN=(taskset -c "0-$((NPROC_LIMIT - 1))")
command -v taskset >/dev/null || RUN=()

FAILED=()
build () {  # name, uri
  if [[ -s "${CONTAINER_DIR}/$1" ]]; then echo "have $1"; return 0; fi
  echo "building $1 from $2"
  if "${RUN[@]}" apptainer build "${BUILD}/$1" "$2"; then
    mv "${BUILD}/$1" "${CONTAINER_DIR}/$1"
    echo "  ok $1"
  else
    echo "  FAILED $1 from $2"
    FAILED+=("$1 <- $2")
  fi
}

# Verified reachable (anonymous pull token + manifest HTTP 200).
build foldseek_gpu.sif docker://ghcr.io/steineggerlab/foldseek:latest
build colabfold.sif    docker://ghcr.io/sokrypton/colabfold:1.5.5-cuda12.2.2

# esmfold and merizo have no publicly pullable image that resolves; they are built
# as a conda environment instead by scripts/build_conda_envs.sh. boltz is likewise a
# conda env, created by the campaign bundle's own scripts/00_setup.sh.

echo
echo "containers in ${CONTAINER_DIR}:"; ls -lh "${CONTAINER_DIR}" 2>/dev/null || true
if ((${#FAILED[@]})); then
  echo
  echo "${#FAILED[@]} image(s) failed:"; printf '  %s\n' "${FAILED[@]}"
  echo "Re-run this script to retry; images already built are skipped."
  exit 1
fi
echo
echo "All images built. Re-run this script any time; it skips what already exists."
