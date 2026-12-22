#!/usr/bin/env python3
"""Fold this task's share of the run list. Built to be killed and restarted.

Three properties make the array survive a preemptible queue, and all three matter:

 1. STRIDED OWNERSHIP. Task i owns rows where index %% ntasks == i. No coordination,
    no shared state, no lock file to go stale when a task is killed mid-write.
 2. SKIP-IF-DONE. Every pass re-reads the run list and drops any run whose final
    structure already exists and is non-empty. A requeued task loses at most the
    batch it had in flight.
 3. WRITE-THEN-RENAME. Each output is written to <uid>.ext.part and os.replace'd
    onto its final name -- atomic on POSIX, so a kill mid-write cannot leave a
    half-file that the skip check would read as success. The structure file is
    copied LAST, so its presence means the whole run landed.

Runs are batched (6 by default) so Boltz loads its model once per batch rather than
once per pair. Model load is a fixed minute or two; amortising it matters more than
it looks. A batch carries one seed, so batches never mix seeds.
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

OOM_MARKERS = ("out of memory", "CUDA out of memory", "torch.cuda.OutOfMemoryError")

# Signs that boltz never ran at all, rather than that one pair was hard to fold.
# An environment failure hits every run in the batch identically, so marking those
# runs failed is the worst possible response: the markers are permanent and later
# passes skip them, so the array drains to the end having folded nothing and exits 0.
ENV_MARKERS = ("ModuleNotFoundError", "ImportError", "No such option", "no such option",
               "command not found", "not found: boltz", "No module named",
               "no CUDA-capable device", "CUDA driver", "cannot open shared object file")
# Backstop for an environment failure whose wording is not in ENV_MARKERS: this many
# consecutive batches that attempt work and land nothing is treated the same way.
MAX_EMPTY_BATCHES = 3


def rows(bundle):
    p = Path(bundle) / "manifest" / "run_list.tsv"
    if not p.exists():
        sys.exit(f"no run list at {p}; run scripts/build_inputs.py first")
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def done(bundle, uid):
    f = Path(bundle) / "results" / "cif" / f"{uid}.cif"
    return f.exists() and f.stat().st_size > 0


def failed(bundle, uid):
    return (Path(bundle) / "results" / "failed" / f"{uid}.txt").exists()


def harvest(bundle, stage_out, stage_name, uid):
    """Copy one run's outputs into results/, structure last, each atomically."""
    pdir = Path(stage_out) / f"boltz_results_{stage_name}" / "predictions" / uid
    src_cif = pdir / f"{uid}_model_0.cif"
    if not src_cif.exists():
        return False
    pairs = [("cif", src_cif, ".cif"),
             ("confidence", pdir / f"confidence_{uid}_model_0.json", ".json"),
             ("pae", pdir / f"pae_{uid}_model_0.npz", ".npz"),
             ("plddt", pdir / f"plddt_{uid}_model_0.npz", ".npz")]
    for sub, src, ext in pairs[::-1]:          # structure last
        if not Path(src).exists():
            continue
        dst_dir = Path(bundle) / "results" / sub
        dst_dir.mkdir(parents=True, exist_ok=True)
        tmp = dst_dir / f"{uid}{ext}.part"
        shutil.copyfile(src, tmp)
        os.replace(tmp, dst_dir / f"{uid}{ext}")
    return True


def run_batch(bundle, batch, boltz, cache, seed, extra=None, tag="b"):
    """One boltz invocation over a staged directory of YAMLs. Returns (rc, log)."""
    stage = Path(bundle) / "results" / "stage" / f"{tag}_{os.getpid()}_{int(time.time())}"
    stage_in, stage_out = stage / "in", stage / "out"
    stage_in.mkdir(parents=True, exist_ok=True)
    stage_out.mkdir(parents=True, exist_ok=True)
    for r in batch:
        shutil.copyfile(Path(bundle) / "yaml" / f"{r['uid']}.yaml", stage_in / f"{r['uid']}.yaml")

    cmd = boltz.split() + ["predict", str(stage_in), "--out_dir", str(stage_out),
                           "--cache", str(cache), "--seed", str(seed),
                           "--output_format", "mmcif", "--write_full_pae",
                           # Boltz's optional cuEquivariance kernels are not installed:
                           # plain `pip install boltz` leaves them out, and the build
                           # that `boltz[cuda]` pulls in failed to import under the
                           # torch that pip resolved on klone. Without this flag every
                           # fold dies on "No module named 'cuequivariance_torch'".
                           "--no_kernels"]
    if extra:
        cmd += extra
    proc = subprocess.run(cmd, capture_output=True, text=True)
    log = (proc.stdout or "") + (proc.stderr or "")

    landed = [r for r in batch if harvest(bundle, stage_out, stage_in.name, r["uid"])]
    shutil.rmtree(stage, ignore_errors=True)
    return proc.returncode, log, landed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--ntasks", type=int, required=True)
    ap.add_argument("--batch", type=int, default=6)
    ap.add_argument("--boltz", default="boltz")
    ap.add_argument("--cache", required=True)
    a = ap.parse_args()

    bundle = Path(a.bundle)
    for sub in ("cif", "confidence", "pae", "plddt", "flags", "failed", "logs", "stage"):
        (bundle / "results" / sub).mkdir(parents=True, exist_ok=True)

    mine = [r for i, r in enumerate(rows(bundle)) if i % a.ntasks == a.task_id]
    todo = [r for r in mine if not done(bundle, r["uid"]) and not failed(bundle, r["uid"])]
    print(f"task {a.task_id}/{a.ntasks}: {len(mine)} owned, {len(todo)} to do", flush=True)

    # Group by seed so one invocation carries one --seed.
    by_seed = {}
    for r in todo:
        by_seed.setdefault(r.get("seed", "1"), []).append(r)

    n_ok, empty_streak = 0, 0
    for seed, group in by_seed.items():
        for i in range(0, len(group), a.batch):
            batch = group[i:i + a.batch]
            # Re-check: another pass of this same task may have done these already.
            batch = [r for r in batch if not done(bundle, r["uid"])]
            if not batch:
                continue
            rc, log, landed = run_batch(bundle, batch, a.boltz, a.cache, seed)
            n_ok += len(landed)
            missing = [r for r in batch if not done(bundle, r["uid"])]
            empty_streak = empty_streak + 1 if (missing and not landed) else 0

            if missing and any(m in log for m in OOM_MARKERS):
                # Retry the stragglers one at a time with a shallower MSA, and FLAG
                # them. Those runs used different settings, so they cannot sit in the
                # same distribution as the rest and must be excluded from control
                # calibration. Recording it here is the only reliable way to know later.
                for r in missing:
                    rc2, log2, landed2 = run_batch(
                        bundle, [r], a.boltz, a.cache, seed, tag="oom",
                        extra=["--subsample_msa", "--num_subsampled_msa", "512",
                               "--max_msa_seqs", "2048"])
                    if landed2:
                        (bundle / "results" / "flags" / f"{r['uid']}.txt").write_text(
                            "reduced_msa_after_oom: subsample 512, max_msa_seqs 2048\n"
                            "EXCLUDE from control calibration: different settings.\n")
                        n_ok += 1
                    else:
                        (bundle / "results" / "failed" / f"{r['uid']}.txt").write_text(
                            f"batch_rc={rc} retry_rc={rc2}\n{log2[-2000:]}\n")
            else:
                # Before blaming the runs, decide whether boltz ran at all. A broken
                # environment fails every batch the same way, and a failed marker is
                # forever: skip-if-done honours it on every later pass, so the whole
                # array would drain "successfully" with nothing folded. Stop instead
                # and leave these runs untouched for the next attempt.
                if not landed and (any(m in log for m in ENV_MARKERS)
                                   or empty_streak >= MAX_EMPTY_BATCHES):
                    diag = bundle / "results" / "logs" / f"env_failure_task{a.task_id}.txt"
                    diag.write_text(f"rc={rc}\nconsecutive_empty_batches={empty_streak}\n"
                                    f"no failed markers were written for these runs\n\n"
                                    f"{log[-4000:]}\n")
                    why = ("the log reads as an environment failure"
                           if any(m in log for m in ENV_MARKERS) else
                           f"{empty_streak} consecutive batches landed nothing")
                    print(f"ABORTING task {a.task_id}: {why}, which is not a per-run "
                          f"failure. No runs were marked failed, so they stay eligible. "
                          f"Fix the environment and resubmit; see {diag}",
                          file=sys.stderr, flush=True)
                    sys.exit(2)
                # A genuine per-run failure gets a marker so later passes skip it;
                # without this a poisoned run loops forever and the array never drains.
                for r in missing:
                    (bundle / "results" / "failed" / f"{r['uid']}.txt").write_text(
                        f"rc={rc}\n{log[-2000:]}\n")
            print(f"  seed {seed} batch {i // a.batch}: {len(landed)}/{len(batch)} landed",
                  flush=True)

    print(f"task {a.task_id}: {n_ok} runs completed this pass", flush=True)


if __name__ == "__main__":
    main()
