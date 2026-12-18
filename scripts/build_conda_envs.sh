#!/usr/bin/env bash
# Build the conda environment for the two tools that have no pullable container.
#
# RUN ON A klone LOGIN NODE. Everything here needs the network, and ckpt compute
# nodes have none -- that is also why the model weights are fetched here rather
# than on first use, and why the jobs run with HF_HUB_OFFLINE=1.
#
# Merizo and ESMFold are here because no public image for either resolves: every
# candidate on ghcr.io, quay.io and Docker Hub returns 401/403. Boltz already takes
# the conda route in the campaign bundle, so this is the established pattern.
#
# ESMFold comes via HuggingFace transformers (EsmForProteinFolding), NOT fair-esm.
# scripts/run_esmfold_batch.py imports the transformers class, and that path avoids
# openfold entirely -- openfold needs a CUDA toolchain and a from-source build that
# routinely fails on a login node.
#
# Re-runnable: an existing env, clone or weight cache is left alone.
set -uo pipefail
cd "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source config/klone.env

ENV_DIR="${CONDA_ENVS_DIRS%%:*}/structtools"
MERIZO_DIR="${GS_PROJECT}/tools/Merizo"
mkdir -p "${CONDA_ENVS_DIRS%%:*}" "${CONDA_PKGS_DIRS%%:*}" "${HF_HOME}" "${GS_PROJECT}/tools"

# ---------------------------------------------------------------- conda env
if [[ -x "${ENV_DIR}/bin/python" ]]; then
  echo "have env ${ENV_DIR}"
else
  echo "creating ${ENV_DIR}"
  mamba create -y -p "${ENV_DIR}" python=3.10 pip || { echo "FAILED: env create"; exit 1; }
fi
PY="${ENV_DIR}/bin/python"
PIP="${ENV_DIR}/bin/pip"

# ---------------------------------------------------------------- torch + transformers
# cu121 matches the driver on the a40/a100 ckpt nodes. Installing the CUDA build on
# a login node is fine: nothing here needs a GPU present, only the right wheel.
if "${PY}" -c "import torch" 2>/dev/null; then
  echo "have torch $(${PY} -c 'import torch; print(torch.__version__)')"
else
  echo "installing torch (cu121) -- several GB"
  "${PIP}" install --no-cache-dir torch --index-url https://download.pytorch.org/whl/cu121 \
    || { echo "FAILED: torch"; exit 1; }
fi

for mod in transformers accelerate; do
  if "${PY}" -c "import ${mod}" 2>/dev/null; then echo "have ${mod}"; else
    echo "installing ${mod}"
    "${PIP}" install --no-cache-dir "${mod}" || { echo "FAILED: ${mod}"; exit 1; }
  fi
done

# ESMFold's transformers path needs these two at import time.
for mod in einops scipy; do
  "${PY}" -c "import ${mod}" 2>/dev/null || "${PIP}" install --no-cache-dir "${mod}"
done

# ---------------------------------------------------------------- Merizo
if [[ -f "${MERIZO_DIR}/predict.py" ]]; then
  echo "have Merizo at ${MERIZO_DIR}"
else
  echo "cloning Merizo"
  git clone --depth 1 https://github.com/psipred/Merizo.git "${MERIZO_DIR}" \
    || { echo "FAILED: Merizo clone"; exit 1; }
fi
# Merizo's own requirements, minus torch which is already installed above.
if [[ -f "${MERIZO_DIR}/requirements.txt" ]]; then
  grep -ivE "^torch($|[=<>])" "${MERIZO_DIR}/requirements.txt" > "${TMPDIR}/merizo_reqs.txt" || true
  [[ -s "${TMPDIR}/merizo_reqs.txt" ]] && "${PIP}" install --no-cache-dir -r "${TMPDIR}/merizo_reqs.txt"
fi

# ---------------------------------------------------------------- weights, fetched here
# ckpt nodes run with HF_HUB_OFFLINE=1, so anything not cached now is a job failure
# later -- and a slow one, after the job has already waited in the queue.
echo "caching ESMFold weights into ${HF_HOME} (~2.6 GB)"
HF_HOME="${HF_HOME}" "${PY}" - <<'PY' || echo "WARNING: ESMFold weight prefetch failed"
from transformers import AutoTokenizer, EsmForProteinFolding
AutoTokenizer.from_pretrained("facebook/esmfold_v1")
EsmForProteinFolding.from_pretrained("facebook/esmfold_v1", low_cpu_mem_usage=True)
print("esmfold weights cached")
PY

# ---------------------------------------------------------------- verify
echo
echo "=== verification ==="
"${PY}" - <<'PY'
import importlib, sys
ok = True
for m in ("torch", "transformers", "einops", "scipy"):
    try:
        mod = importlib.import_module(m)
        print(f"  ok   {m} {getattr(mod, '__version__', '')}")
    except Exception as e:
        print(f"  FAIL {m}: {e}"); ok = False
try:
    from transformers import EsmForProteinFolding
    print("  ok   EsmForProteinFolding importable")
except Exception as e:
    print(f"  FAIL EsmForProteinFolding: {e}"); ok = False
sys.exit(0 if ok else 1)
PY
VERIFY=$?
[[ -f "${MERIZO_DIR}/predict.py" ]] && echo "  ok   Merizo predict.py" || { echo "  FAIL Merizo predict.py"; VERIFY=1; }

echo
if (( VERIFY == 0 )); then
  echo "Environment ready: ${ENV_DIR}"
  echo "Merizo:            ${MERIZO_DIR}"
else
  echo "Environment INCOMPLETE -- see failures above."
fi
exit ${VERIFY}
