#!/usr/bin/env python3
"""Turn the manifest into one Boltz YAML per run. Refuses to run without MSAs.

That refusal is the point. Boltz will happily fold a single-sequence input and
return a confident-looking structure, so a missing msa/ directory does not fail --
it silently produces a campaign of garbage at full GPU cost. A loud failure here
is worth a great deal.

Run on the klone LOGIN node after rsyncing the bundle (it needs no network, but it
is cheap and belongs with the other setup steps).

  python3 scripts/build_inputs.py --bundle .
"""
import argparse
import csv
import hashlib
import random
import re
import sys
from pathlib import Path

NONSTANDARD_AA = re.compile(r"[^ACDEFGHIKLMNPQRSTVWY]")


def read_fasta(path):
    out, acc, chunks = {}, None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if acc:
                out[acc] = "".join(chunks)
            acc, chunks = line[1:].split()[0], []
        else:
            chunks.append(line.strip())
    if acc:
        out[acc] = "".join(chunks)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=".")
    ap.add_argument("--allow-missing-msa", action="store_true",
                    help="fold chains with no alignment. Only for a deliberate "
                         "single-sequence test; never for a campaign.")
    a = ap.parse_args()

    bundle = Path(a.bundle)
    msa_dir, yaml_dir = bundle / "msa", bundle / "yaml"
    seqs = read_fasta(bundle / "fasta" / "chains.faa")

    n_msa = len(list(msa_dir.glob("*.a3m"))) if msa_dir.exists() else 0
    if n_msa == 0 and not a.allow_missing_msa:
        sys.exit("msa/ is empty. Run scripts/make_msas.py on your own machine first.\n"
                 "Boltz folds single sequences without complaint and returns something "
                 "that looks fine, so this refusal is deliberate.")

    runs = list(csv.DictReader(open(bundle / "manifest" / "run_list.tsv"), delimiter="\t"))
    yaml_dir.mkdir(parents=True, exist_ok=True)

    written, missing, missing_msa, bad_aa = 0, set(), set(), set()
    for r in runs:
        uid, A, B = r["uid"], r["chain_a"], r["chain_b"]
        if A not in seqs or B not in seqs:
            missing.add(A if A not in seqs else B)
            continue
        sa, sb = seqs[A].upper(), seqs[B].upper()
        if NONSTANDARD_AA.search(sa):
            bad_aa.add(A)
            continue
        if NONSTANDARD_AA.search(sb):
            bad_aa.add(B)
            continue

        # The shuffled-control arm scrambles chain A with a seed derived from the run
        # itself, so the control is reproducible and two runs never share a scramble.
        # Composition is preserved and order destroyed: anything still scoring is
        # scoring on amino-acid content, not on an interface.
        if r.get("shuffled") == "1":
            rng = random.Random(int(hashlib.sha256(uid.encode()).hexdigest()[:12], 16))
            ch = list(sa)
            rng.shuffle(ch)
            sa = "".join(ch)

        lines = ["version: 1", "sequences:"]
        for cid, seq, label in ((A, sa, "A"), (B, sb, "B")):
            lines += [f"  - protein:", f"      id: {label}", f"      sequence: {seq}"]
            # A shuffled chain must NOT reuse its unshuffled alignment: the MSA would
            # reintroduce exactly the evolutionary signal the shuffle removes, and the
            # control would stop being a control.
            is_shuf_a = (label == "A" and r.get("shuffled") == "1")
            a3m = msa_dir / f"{cid}.a3m"
            if is_shuf_a:
                lines.append("      msa: empty")
            elif a3m.exists() and a3m.stat().st_size > 0:
                lines.append(f"      msa: {a3m.resolve()}")
            else:
                missing_msa.add(cid)
                lines.append("      msa: empty")
        (yaml_dir / f"{uid}.yaml").write_text("\n".join(lines) + "\n")
        written += 1

    print(f"wrote {written} YAML inputs from {len(runs)} runs; {n_msa} alignments on disk")
    if missing:
        print(f"WARNING: {len(missing)} chains absent from fasta/chains.faa, "
              f"e.g. {sorted(missing)[:3]}")
    if bad_aa:
        sys.exit(f"{len(bad_aa)} chains contain non-standard amino acids (e.g. {sorted(bad_aa)[:3]}); "
                 "clean fasta/chains.faa before submitting.")
    if missing_msa and not a.allow_missing_msa:
        sys.exit(f"{len(missing_msa)} chains are missing non-empty .a3m files in msa/ "
                 f"(e.g. {sorted(missing_msa)[:3]}). Finish make_msas.py before submitting, "
                 "or pass --allow-missing-msa for a deliberate single-sequence test.")
    if written < len(runs):
        sys.exit(f"{len(runs) - written} runs could not be written; fix the bundle "
                 "before submitting, or the array will report success on a short campaign.")


if __name__ == "__main__":
    main()
