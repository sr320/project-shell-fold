#!/usr/bin/env python3
"""Assemble the self-contained campaign bundle for klone.

Why a bundle instead of submitting jobs directly: klone's login nodes offer only
gssapi-keyex, gssapi-with-mic and keyboard-interactive -- no publickey -- because
Duo 2FA is required. An agent cannot SSH in, and a live ControlMaster socket in the
user's own shell does not rescue it. So everything the campaign needs goes into one
directory, the user rsyncs it, and runs one sbatch.

Once the array is submitted, SLURM does not care whether the SSH session survives.
Results land on disk and can be collected on reconnecting.

  python3 scripts/build_bundle.py            # writes bundle/campaign_v1/
  python3 scripts/build_bundle.py --out /some/path
"""
import argparse
import csv
import hashlib
import io
import os
import re
import shutil
import sys
from pathlib import Path

NONSTANDARD_AA = re.compile(r"[^ACDEFGHIKLMNPQRSTVWY]")

REPO = Path(__file__).resolve().parent.parent
P0 = REPO / "results" / "phase0_triage"
P3 = REPO / "results" / "phase3_sizing"
SRC = REPO / "bundle_src"


def tsv(path):
    if not path.exists():
        return []
    return list(csv.DictReader(io.StringIO(path.read_text()), delimiter="\t"))


def read_fasta(path):
    out, acc, chunks = {}, None, []
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if acc:
                out[acc] = "".join(chunks)
            acc, chunks = line[1:].split()[0], []
        else:
            chunks.append(line.strip())
    if acc:
        out[acc] = "".join(chunks)
    return out


def uid_for(arm, a, b, seed):
    """Short, collision-free and stable across rebuilds."""
    h = hashlib.sha1(f"{arm}|{a}|{b}|{seed}".encode()).hexdigest()[:8]
    return f"{arm}_{h}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(REPO / "bundle" / "campaign_v1"))
    ap.add_argument("--replicate-seeds", default="")
    a = ap.parse_args()

    pairs = tsv(P3 / "pairs_seed1.tsv")
    if not pairs:
        sys.exit("no results/phase3_sizing/pairs_seed1.tsv; run scripts/02_pair_design.py")

    out = Path(a.out)
    for sub in ("manifest", "fasta", "msa", "yaml", "scripts", "env",
                "logs", "results/cif", "results/confidence", "results/pae",
                "results/plddt", "results/flags", "results/failed", "results/logs"):
        (out / sub).mkdir(parents=True, exist_ok=True)

    # Chain sequences, from every phase 0 FASTA.
    seqs = {}
    for f in ("oshv1_proteins.faa", "host_panel.faa", "host_background.faa",
              "host_panel_oversize.faa"):
        seqs.update(read_fasta(P0 / f))
    dom = REPO / "results" / "phase2_foldseek" / "domains.faa"
    seqs.update(read_fasta(dom))
    # Positive-control chains are committed rather than derived from a phase, since
    # they come from the PDB and not from either proteome.
    seqs.update(read_fasta(REPO / "data" / "positive_controls.faa"))

    seeds = ["1"] + [s for s in a.replicate_seeds.split(",") if s.strip()]
    runs, used_chains, missing, bad_aa = [], set(), set(), set()
    for p in pairs:
        A, B = p["viral_protein_id"], p["host_protein_id"]
        if A not in seqs or B not in seqs:
            missing.add(A if A not in seqs else B)
            continue
        if NONSTANDARD_AA.search(seqs[A].upper()):
            bad_aa.add(A)
            continue
        if NONSTANDARD_AA.search(seqs[B].upper()):
            bad_aa.add(B)
            continue
        used_chains.update((A, B))
        for s in seeds:
            runs.append({"uid": uid_for(p["arm"], A, B, s), "arm": p["arm"],
                         "chain_a": A, "chain_b": B, "seed": s,
                         "shuffled": p.get("shuffled", "0"),
                         "combined_tokens": p.get("combined_tokens", "")})

    with open(out / "fasta" / "chains.faa", "w") as fh:
        for c in sorted(used_chains):
            fh.write(f">{c}\n")
            for i in range(0, len(seqs[c]), 60):
                fh.write(seqs[c][i:i + 60] + "\n")

    with open(out / "manifest" / "run_list.tsv", "w") as fh:
        cols = ["uid", "arm", "chain_a", "chain_b", "seed", "shuffled", "combined_tokens"]
        fh.write("\t".join(cols) + "\n")
        for r in runs:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    with open(out / "manifest" / "chain_registry.tsv", "w") as fh:
        fh.write("chain_id\tlength_aa\n")
        for c in sorted(used_chains):
            fh.write(f"{c}\t{len(seqs[c])}\n")

    for name in ("pairs_seed1.tsv", "campaign_sizing.tsv", "cost_model.json"):
        if (P3 / name).exists():
            shutil.copy2(P3 / name, out / "manifest" / name)
    pc = REPO / "data" / "positive_controls.tsv"
    if pc.exists():
        shutil.copy2(pc, out / "manifest" / "controls_provenance.tsv")

    for s in sorted(SRC.glob("scripts/*")):
        if not s.is_file() or s.name.startswith("."):
            continue          # skip __pycache__ and editor droppings
        shutil.copy2(s, out / "scripts" / s.name)
        if s.suffix in (".sh", ".slurm"):
            os.chmod(out / "scripts" / s.name, 0o755)

    shutil.copy2(SRC / "README.md", out / "README.md")

    print(f"bundle at {out}")
    print(f"  {len(runs):,} runs over {len(seeds)} seed(s), {len(used_chains):,} unique chains")
    print(f"  MSAs still to build: {len(used_chains):,} "
          f"(~{len(used_chains) / 20 * 0.5:.0f} h, off-cluster, resumable)")
    if missing:
        print(f"  WARNING: {len(missing)} chains had no sequence and were dropped, "
              f"e.g. {sorted(missing)[:3]}")
    if bad_aa:
        print(f"  WARNING: {len(bad_aa)} chains had non-standard amino acids and were dropped, "
              f"e.g. {sorted(bad_aa)[:3]}")
    print("\nNext, in order:")
    print(f"  python3 {out}/scripts/make_msas.py --bundle {out} --batch 20 --polite 3")
    print(f"  rsync -av --partial --progress {out} "
          "klone.hyak.uw.edu:/gscratch/srlab/$USER/project-shell-fold/")
    print("  then on klone: bash scripts/00_setup.sh && python3 scripts/build_inputs.py "
          "--bundle . && mkdir -p logs && sbatch scripts/array.slurm")


if __name__ == "__main__":
    main()
