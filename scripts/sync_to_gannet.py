#!/usr/bin/env python3
"""Mirror results/ to gannet and refresh the committed snapshots the dashboard reads.

Run on the Tillicum login node (it has outbound network; compute nodes do not).

Tillicum is not an archive: /gpfs/projects/srlab is 100 GB for the whole lab and
/gpfs/scrubbed is purged after 60 days. gannet is where results live. This script
writes a checksum manifest, rsyncs everything across, verifies nothing is left to
send, and then copies only the SMALL summary tables into metadata/results_snapshot/
so the GitHub Actions build can show the same numbers without reaching the cluster.

Structures, Boltz output and the full Foldseek hit tables stay on gannet only -- the
co-folding campaign alone produces tens of GB of PDB and PAE files.

Nothing is deleted on either side.

  python3 scripts/sync_to_gannet.py --dry-run
  python3 scripts/sync_to_gannet.py
"""
import argparse
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
RESULTS = REPO / "results"
SNAPSHOT = REPO / "metadata" / "results_snapshot"
MAX_PLAIN_BYTES = 10 * 1024 * 1024   # bigger tables are gzipped into the snapshot

# The small tables the dashboard reads. Everything else stays on gannet.
SNAPSHOT_FILES = [
    "phase0_triage/oshv1_triage_table.tsv",   # protein -> ORF names for the fold-call table
    "phase1_fold/viral_plddt.tsv",
    "phase2_foldseek/viral_fold_calls.tsv",
    "phase2_foldseek/merizo_domains.tsv",
    "phase3_sizing/campaign_sizing.tsv",
    "phase3_sizing/chain_registry.tsv",
    "phase3_sizing/cost_model.json",
    "phase5_calls/calibration.tsv",
    "phase5_calls/arm_rates.tsv",
    "phase5_calls/hits.tsv",
    "phase6_priming/priming_targets.tsv",
]


def read_env():
    env = {}
    for name in ("tillicum.env", "klone.env"):
        path = REPO / "config" / name
        if path.exists():
            for line in path.read_text().splitlines():
                m = re.match(r'\s*export\s+([A-Z0-9_]+)="?([^"#]*)"?', line)
                if m:
                    env[m.group(1)] = m.group(2).strip()
    return env


def md5(path, chunk=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def write_manifest():
    files = sorted(p for p in RESULTS.rglob("*") if p.is_file() and p.name != "MANIFEST.tsv")
    man = RESULTS / "MANIFEST.tsv"
    with open(man, "w") as fh:
        fh.write("path\tbytes\tmd5\n")
        for p in files:
            fh.write(f"{p.relative_to(RESULTS)}\t{p.stat().st_size}\t{md5(p)}\n")
    total = sum(p.stat().st_size for p in files)
    print(f"manifest: {len(files):,} files, {total / 1e9:.2f} GB")
    return man


def refresh_snapshot():
    """Copy the small summary tables into metadata/, gzipping anything large."""
    n = 0
    for rel in SNAPSHOT_FILES:
        src = RESULTS / rel
        if not src.exists():
            continue
        dest = SNAPSHOT / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        for stale in (dest, dest.with_name(dest.name + ".gz")):
            if stale.exists():
                stale.unlink()
        if src.stat().st_size > MAX_PLAIN_BYTES:
            with open(src, "rb") as fin, gzip.open(str(dest) + ".gz", "wb") as fout:
                shutil.copyfileobj(fin, fout)
        else:
            shutil.copy2(src, dest)
        n += 1
    print(f"snapshot: {n} summary tables into {SNAPSHOT.relative_to(REPO)}/")
    if n:
        print("  commit metadata/ so the scheduled Pages build shows these numbers")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    if not RESULTS.exists():
        sys.exit("no results/ here; run this where the pipeline ran")

    env = read_env()
    dest = env.get("GANNET_RSYNC")
    if not dest:
        sys.exit("GANNET_RSYNC is not set in config/tillicum.env")

    write_manifest()

    cmd = ["rsync", "-avh", "--partial", "--info=progress2",
           f"{RESULTS}/", f"{dest.rstrip('/')}/results/"]
    if args.dry_run:
        cmd.insert(1, "--dry-run")
    print(" ".join(cmd))
    rc = subprocess.call(cmd)
    if rc != 0:
        sys.exit(f"rsync exited {rc}; nothing was deleted, safe to re-run")

    if not args.dry_run:
        # Verify: a second pass that still wants to send something means a short write.
        check = subprocess.run(
            ["rsync", "-an", "--out-format=%n", f"{RESULTS}/", f"{dest.rstrip('/')}/results/"],
            capture_output=True, text=True)
        left = [l for l in check.stdout.splitlines()
                if l.strip() and not l.endswith("/")]
        if left:
            print(f"WARNING: {len(left)} files still differ after the transfer, e.g. {left[:3]}")
        else:
            print("verified: nothing left to send")
        refresh_snapshot()


if __name__ == "__main__":
    main()
