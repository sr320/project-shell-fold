#!/usr/bin/env bash
#SBATCH --job-name=shellfold_envtest
#SBATCH --account=srlab
#SBATCH --partition=ckpt-all
#SBATCH --gpus=a40:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=0:30:00
#SBATCH --requeue
#SBATCH --output=logs/envtest_%j.out
# Prove the structtools env actually works on a GPU node before committing phases 1
# and 2 to the queue. A login-node import proves nothing: there is no GPU there, so
# the CUDA path -- the part that breaks -- is never exercised.
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-/gscratch/srlab/${USER}/project-shell-fold}"
source config/klone.env
mkdir -p logs
export HF_HOME HF_HUB_OFFLINE=1   # as the real jobs run: nothing may be fetched here

echo "host=$(hostname) gpu=${CUDA_VISIBLE_DEVICES:-none}"
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader

"${STRUCT_ENV}/bin/python" - <<'PY'
import torch, sys
print(f"torch {torch.__version__}")
if not torch.cuda.is_available():
    print("FAIL: torch.cuda.is_available() is False"); sys.exit(1)
print(f"ok   CUDA visible: {torch.cuda.get_device_name(0)}")

from transformers import AutoTokenizer, EsmForProteinFolding
tok = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
model = EsmForProteinFolding.from_pretrained(
    "facebook/esmfold_v1", low_cpu_mem_usage=True, torch_dtype="auto").cuda().eval()
print("ok   ESMFold on GPU")

# A real fold of a short peptide, end to end, with the offline cache the jobs use.
seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
with torch.no_grad():
    out = model.infer_pdb(seq)
plddt = [float(l[60:66]) for l in out.splitlines() if l.startswith("ATOM")]
# ESMFold writes output["plddt"] straight into the B-factor column on a 0-1
# scale; scripts/run_esmfold_batch.py normalizes the same way.
mp = sum(plddt) / len(plddt)
mp = mp * 100.0 if mp <= 1.0 else mp
print(f"ok   folded {len(seq)} aa -> {len(out.splitlines())} PDB lines, "
      f"mean pLDDT {mp:.1f}")
PY
RC=$?

echo "--- Merizo ---"
"${STRUCT_ENV}/bin/python" -c "
import sys; sys.path.insert(0, '${MERIZO_DIR}')
import torch, numpy
print('ok   Merizo imports resolve on GPU node')
" || RC=1

echo
(( RC == 0 )) && echo "ENV TEST PASSED" || echo "ENV TEST FAILED (rc=${RC})"
exit ${RC}
