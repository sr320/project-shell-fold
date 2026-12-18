#!/usr/bin/env bash
# Build the Apptainer images in node-local /tmp, then move them to scrubbed scratch.
# Home is 10 GB on Tillicum and GPFS does not like build locks, so neither is used here.
set -euo pipefail
source config/tillicum.env
mkdir -p "${CONTAINER_DIR}" "${APPTAINER_CACHEDIR}"
BUILD=$(mktemp -d /tmp/shellfold-build.XXXXXX)
trap 'rm -rf "${BUILD}"' EXIT
export APPTAINER_CACHEDIR APPTAINER_TMPDIR="${BUILD}"

build () {  # name, uri
  if [[ -s "${CONTAINER_DIR}/$1" ]]; then echo "have $1"; return; fi
  echo "building $1 from $2"
  apptainer build "${BUILD}/$1" "$2"
  mv "${BUILD}/$1" "${CONTAINER_DIR}/$1"
}

build boltz.sif        docker://ghcr.io/jwohlwend/boltz:latest
build esmfold.sif      docker://ghcr.io/sokrypton/esmfold:latest
build colabfold.sif    docker://ghcr.io/sokrypton/colabfold:latest
build foldseek_gpu.sif docker://ghcr.io/steineggerlab/foldseek:gpu
build merizo.sif       docker://ghcr.io/psipred/merizo:latest

echo "containers in ${CONTAINER_DIR}:"; ls -lh "${CONTAINER_DIR}"
echo "NOTE: these are on /gpfs/scrubbed and are purged after 60 days. Re-run this to rebuild."
