#!/usr/bin/env python3
"""Write one Boltz-2 YAML input for a viral x host pair.

Called once per pair by slurm/03, 04 and 05. Sequences come from the phase 0 FASTAs,
or from the Merizo domain FASTAs where a protein was too long to fold whole.

--shuffle-viral produces the control arm. The viral chain is scrambled with a seed
derived from the pair itself, so the same control is reproducible on a re-run and two
different pairs do not get the same scramble. Composition is preserved and order is
destroyed, which is the point: anything that still scores is scoring on amino-acid
content, not on an interface.
"""
import argparse
import hashlib
import random
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
P0 = REPO / "results" / "phase0_triage"
P2 = REPO / "results" / "phase2_foldseek"

FASTAS = [
    P0 / "oshv1_proteins.faa",
    P0 / "host_panel.faa",
    P0 / "host_background.faa",
    P0 / "host_panel_oversize.faa",
    P2 / "domains.faa",          # written by the Merizo step for split proteins
]


def load_all():
    seqs = {}
    for path in FASTAS:
        if not path.exists():
            continue
        acc, chunks = None, []
        for line in path.read_text().splitlines():
            if line.startswith(">"):
                if acc:
                    seqs.setdefault(acc, "".join(chunks))
                acc, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
        if acc:
            seqs.setdefault(acc, "".join(chunks))
    return seqs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--viral", required=True)
    ap.add_argument("--host", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--shuffle-viral", action="store_true")
    a = ap.parse_args()

    seqs = load_all()
    missing = [x for x in (a.viral, a.host) if x not in seqs]
    if missing:
        sys.exit(f"no sequence for {', '.join(missing)} in the phase 0/2 FASTAs")

    v, h = seqs[a.viral], seqs[a.host]
    if a.shuffle_viral:
        key = f"{a.viral}|{a.host}".encode()
        rng = random.Random(int(hashlib.sha256(key).hexdigest()[:12], 16))
        chars = list(v)
        rng.shuffle(chars)
        v = "".join(chars)

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        "version: 1\n"
        "sequences:\n"
        f"  - protein:\n      id: A\n      sequence: {v}\n"
        f"  - protein:\n      id: B\n      sequence: {h}\n"
    )
    print(f"{out} ({len(v)} + {len(h)} = {len(v) + len(h)} tokens"
          + (", viral chain shuffled" if a.shuffle_viral else "") + ")")


if __name__ == "__main__":
    main()
