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
# torch MUST be >= 2.6, and this is not a preference. transformers refuses
# torch.load below 2.6 (a CVE mitigation) unless the checkpoint is safetensors, and
# facebook/esmfold_v1 publishes only pytorch_model.bin -- verified against the Hub
# API, there is no safetensors variant. On torch 2.5 the model download succeeds and
# the load raises, which is a slow way to discover a version floor.
#
# cu124 is the CUDA build for torch 2.6+. CUDA 12.x minor-version compatibility means
# any 12.x runtime runs on a driver >= 525, so this is safe on the a40 ckpt nodes.
# Installing on a login node with no GPU is fine; only the wheel matters here, and
# the GPU itself is exercised by the test job rather than assumed.
TORCH_OK=$("${PY}" -c "
try:
    import torch
    v = tuple(int(x) for x in torch.__version__.split('+')[0].split('.')[:2])
    print('yes' if v >= (2, 6) else 'old')
except Exception:
    print('no')" 2>/dev/null)
if [[ "${TORCH_OK}" == "yes" ]]; then
  echo "have torch $(${PY} -c 'import torch; print(torch.__version__)')"
else
  [[ "${TORCH_OK}" == "old" ]] && echo "torch present but < 2.6; upgrading (transformers requires it)"
  echo "installing torch >= 2.6 (cu124) -- several GB"
  "${PIP}" install --no-cache-dir --upgrade "torch>=2.6" \
    --index-url https://download.pytorch.org/whl/cu124 \
    || { echo "FAILED: torch"; exit 1; }
fi

# transformers MUST be pinned below 5: transformers>=5 requires torch>=2.6 and,
# when it finds an older torch, DISABLES the PyTorch backend and carries on. Nothing
# fails -- EsmForProteinFolding still imports, because the class object exists -- but
# no model can be built, and from_pretrained dies much later. ESMFold support has
# been stable in the 4.x line since 4.25, so pinning is cheaper and safer here than
# replacing a working CUDA torch build.
if "${PY}" -c "import transformers, sys; sys.exit(0 if transformers.__version__[0]=='4' else 1)" 2>/dev/null; then
  echo "have transformers $(${PY} -c 'import transformers; print(transformers.__version__)')"
else
  echo "installing transformers<5 (>=5 would disable the torch backend)"
  "${PIP}" install --no-cache-dir "transformers<5" || { echo "FAILED: transformers"; exit 1; }
fi
if "${PY}" -c "import accelerate" 2>/dev/null; then echo "have accelerate"; else
  "${PIP}" install --no-cache-dir accelerate || { echo "FAILED: accelerate"; exit 1; }
fi

# Refuse to go further if transformers cannot actually see torch.
if ! "${PY}" -c "from transformers.utils import is_torch_available; raise SystemExit(0 if is_torch_available() else 1)"; then
  echo "FAILED: transformers has the torch backend disabled; no model can be built."
  exit 1
fi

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
HF_HOME="${HF_HOME}" "${PY}" - <<'PY'
import importlib, sys
ok = True
for m in ("torch", "transformers", "einops", "scipy"):
    try:
        mod = importlib.import_module(m)
        print(f"  ok   {m} {getattr(mod, '__version__', '')}")
    except Exception as e:
        print(f"  FAIL {m}: {e}"); ok = False

# Importing EsmForProteinFolding proves nothing: the class exists even when
# transformers has disabled its torch backend, which is exactly how a broken env
# passed this check before. Test the backend, then actually build the model.
from transformers.utils import is_torch_available
if is_torch_available():
    print("  ok   transformers torch backend enabled")
else:
    print("  FAIL transformers torch backend DISABLED -- no model can be built")
    sys.exit(1)

try:
    from transformers import EsmForProteinFolding
    m = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1", low_cpu_mem_usage=True)
    n = sum(p.numel() for p in m.parameters())
    print(f"  ok   ESMFold model loaded ({n/1e6:.0f}M parameters)")
except Exception as e:
    print(f"  FAIL ESMFold load: {type(e).__name__}: {e}"); ok = False
sys.exit(0 if ok else 1)
PY
VERIFY=$?
# A file existing says nothing about whether it can run. Compile it and resolve its
# imports in the env that will actually execute it.
if "${PY}" -c "
import sys, py_compile
sys.path.insert(0, '${MERIZO_DIR}')
py_compile.compile('${MERIZO_DIR}/predict.py', doraise=True)
import torch, numpy
print('  ok   Merizo predict.py compiles; torch+numpy resolve')
" 2>&1 | tail -3; then :; else
  echo "  FAIL Merizo predict.py"; VERIFY=1
fi

echo
if (( VERIFY == 0 )); then
  echo "Environment ready: ${ENV_DIR}"
  echo "Merizo:            ${MERIZO_DIR}"
else
  echo "Environment INCOMPLETE -- see failures above."
fi
exit ${VERIFY}
