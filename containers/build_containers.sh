#!/usr/bin/env bash
# Build the Apptainer images in node-local /tmp, then move them into place.
#
# RUN ON A klone LOGIN NODE: building pulls from container registries and ckpt
# compute nodes generally cannot reach the network. Build in /tmp because the home
# quota is small enough that multi-GB layer caches fail partway through.
set -euo pipefail
cd "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source config/klone.env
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
echo
echo "These live under /gscratch. Re-run this script to rebuild any that go missing;"
echo "it skips images already present, so it is cheap to repeat."
