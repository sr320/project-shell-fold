#!/usr/bin/env bash
# One-time environment build. RUN THIS ON A klone LOGIN NODE: it needs the network,
# and checkpoint compute nodes generally cannot reach the internet.
#
# It does NOT run a smoke test. Login nodes are cgroup-throttled -- a measured case
# burned 144 minutes at 41.7% of one core without finishing something a GPU does in
# seconds -- and a CPU test validates nothing about the CUDA path anyway. Validate by
# folding one real pair on a GPU node instead; see the README.
set -euo pipefail

BUNDLE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # fine here: run interactively
cd "$BUNDLE"

# Everything off /mmfs1/home. The quota there is small enough that transfers fail at
# exactly 32 KB while smaller files succeed, and pip dies with "[Errno 122] Disk quota
# exceeded" building wheels. CONDA_ENVS_DIRS is load-bearing: without it, `-n` puts a
# ~3 GB CUDA PyTorch env in home.
GS="$(dirname "$BUNDLE")"
export CONDA_ENVS_DIRS="$GS/conda/envs"
export CONDA_PKGS_DIRS="$GS/conda/pkgs"
export PIP_CACHE_DIR="$GS/pipcache"
export TMPDIR="$GS/tmp"
mkdir -p "$CONDA_ENVS_DIRS" "$CONDA_PKGS_DIRS" "$PIP_CACHE_DIR" "$TMPDIR" \
         logs results env msa yaml

ENV_PATH="$CONDA_ENVS_DIRS/shellfold"

# A half-built env is worse than none: a "does it exist" check passes, activate
# succeeds, and then the import fails. Delete by absolute path and verify.
if [ "${REBUILD:-0}" = "1" ] && [ -d "$ENV_PATH" ]; then
  conda env remove -p "$ENV_PATH" -y || true
fi

if [ ! -x "$ENV_PATH/bin/boltz" ]; then
  echo "[setup] building $ENV_PATH"
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda create -y -p "$ENV_PATH" -c conda-forge python=3.11 pip
  conda activate "$ENV_PATH"
  pip install --no-cache-dir "boltz==2.2.1" numpy scipy
else
  echo "[setup] reusing $ENV_PATH"
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate "$ENV_PATH"
fi

python -c "import boltz, sys; print('boltz import ok on', sys.version.split()[0])" \
  || { echo "env is broken; re-run with REBUILD=1"; exit 1; }

echo "$ENV_PATH" > env/ENV_PATH
echo "[setup] recorded env/ENV_PATH -> $ENV_PATH"

# Weights are ~12 GB with both checkpoints and the CCD dictionary, not the 1-2 GB the
# docs imply. Pull them here on the login node; compute nodes cannot.
export BOLTZ_CACHE="$BUNDLE/env/boltz_cache"
mkdir -p "$BOLTZ_CACHE"
python - <<'PY'
import os
from boltz.main import download_boltz2
from pathlib import Path
c = Path(os.environ["BOLTZ_CACHE"]); c.mkdir(parents=True, exist_ok=True)
download_boltz2(c); print("weights cached in", c)
PY

echo
echo "[setup] done. Next:"
echo "  python3 scripts/build_inputs.py --bundle ."
echo "  mkdir -p logs && sbatch scripts/array.slurm"
