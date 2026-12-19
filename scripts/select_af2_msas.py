#!/usr/bin/env python3
"""Pick the viral proteins whose alignments are deep enough to be worth re-folding.

Raw MSA depth is the wrong criterion here and nearly sent us the wrong way. Nine
OsHV-1 proteins hit the 8,192-sequence ceiling, which looks like an embarrassment
of riches until you read the coverage: ORF118 (YP_024660.1) recruits 8,191
sequences at median coverage 0.23 over a 222-residue protein, because its RING
finger pulls in every RING domain in the database. Thousands of sequences
aligning to a fifty-residue patch constrain that patch and nothing else, and AF2
given such an alignment is doing single-sequence prediction over most of the
chain while being told otherwise.

So the criterion is the number of homologs covering most of the query, not the
number of homologs. On this proteome that separates cleanly: three proteins have
267, 3,639 and 4,397 such homologs, and the fourth-best has 15. The default
threshold sits in that gap rather than on a principle, which is worth knowing if
you point this at a different virus.

Every chain's numbers and verdict go to the selection log, so the cut is
auditable instead of implicit in which files happen to be in the output.
"""
from __future__ import annotations

import argparse
import csv
import os
import shutil
from pathlib import Path


def a3m_stats(path: Path, min_cov: float) -> tuple[int, int, int, str]:
    """Return (depth, homologs_at_min_cov, query_len, query_seq).

    ColabFold's MMseqs2 server writes tab-separated header fields:
      >ID  score  identity  evalue  qstart qend qlen tstart tend tlen
    The query itself is the first record and carries no such fields.
    """
    depth = good = qlen = 0
    query_seq = ""
    first = True
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                depth += 1
                if first:
                    continue
                parts = line[1:].rstrip("\n").split("\t")
                if len(parts) < 10:
                    continue
                try:
                    qs, qe, ql = int(parts[4]), int(parts[5]), int(parts[6])
                except ValueError:
                    continue
                qlen = ql
                if ql and (qe - qs + 1) / ql >= min_cov:
                    good += 1
            elif first:
                query_seq += line.strip()
                first = False
    return depth, good, qlen or len(query_seq), query_seq


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--msa-dir", required=True,
                    help="campaign MSA directory holding <chain_id>.a3m")
    ap.add_argument("--out-dir", required=True,
                    help="where qualifying alignments are written (af2_msas/)")
    ap.add_argument("--selection-log", required=True)
    ap.add_argument("--prefix", default="YP_",
                    help="only consider chains whose id starts with this")
    ap.add_argument("--min-coverage", type=float, default=0.7,
                    help="fraction of the query a homolog must span to count")
    ap.add_argument("--min-homologs", type=int, default=100,
                    help="how many such homologs an alignment needs to qualify")
    args = ap.parse_args()

    msa_dir, out_dir = Path(args.msa_dir), Path(args.out_dir)
    if not msa_dir.is_dir():
        raise SystemExit(f"no such MSA directory: {msa_dir}")
    out_dir.mkdir(parents=True, exist_ok=True)

    rows, selected = [], []
    for path in sorted(msa_dir.glob(f"{args.prefix}*.a3m")):
        cid = path.name[: -len(".a3m")]
        depth, good, qlen, query = a3m_stats(path, args.min_coverage)
        keep = good >= args.min_homologs
        rows.append({
            "chain_id": cid, "length_aa": qlen, "depth": depth,
            "homologs_at_coverage": good, "decision": "selected" if keep else "skipped",
        })
        if not keep:
            continue
        # Rewrite the query header: the server names it ">101" in every file, so
        # the alignment alone cannot say which protein it belongs to. ColabFold
        # takes the job name from the filename, not this line, so the rename is
        # for whoever reads the file next.
        text = path.read_text().split("\n")
        for i, line in enumerate(text):
            if line.startswith(">"):
                text[i] = f">{cid}"
                break
        tmp = out_dir / f".{cid}.a3m.part"
        tmp.write_text("\n".join(text))
        os.replace(tmp, out_dir / f"{cid}.a3m")
        selected.append((cid, qlen, depth, good))

    log = Path(args.selection_log)
    log.parent.mkdir(parents=True, exist_ok=True)
    tmp = log.with_suffix(log.suffix + ".part")
    with tmp.open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]) if rows else
                           ["chain_id", "length_aa", "depth",
                            "homologs_at_coverage", "decision"])
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: -r["homologs_at_coverage"]))
    os.replace(tmp, log)

    print(f"scanned {len(rows)} chains matching {args.prefix}*, "
          f"selected {len(selected)} with >= {args.min_homologs} homologs "
          f"covering >= {args.min_coverage:.0%} of the query:")
    for cid, qlen, depth, good in selected:
        print(f"  {cid:<16} {qlen:>5} aa   depth {depth:>5}   full-coverage {good:>5}")
    if not selected:
        print("  (none -- phase 1B will be a no-op, which is the correct outcome "
              "when no alignment carries covariation)")


if __name__ == "__main__":
    main()
