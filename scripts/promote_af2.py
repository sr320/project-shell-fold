#!/usr/bin/env python3
"""Promote AF2 rescue models into pdbs/ only where they beat the ESMFold model.

Phase 1B re-folds low-confidence monomers with AF2. The original promotion step
copied every AF2 rank_001 model over its ESMFold counterpart unconditionally.
Measured on 61 OsHV-1 proteins that is actively harmful: AF2 in single-sequence
mode won only 26/61, lost on the median (39.0 vs 42.7), and wrecked the best
models (YP_024600.1 73.5 -> 40.2). A co-fold is only as good as its monomers,
so a swap has to earn itself.

Every decision is written to a promotion log, so the choice is auditable rather
than implicit in whichever file happens to be on disk.
"""
from __future__ import annotations

import argparse
import os
import shutil
from pathlib import Path


def mean_ca_plddt(pdb_path: Path) -> float | None:
    """Mean CA B-factor, normalized to 0-100.

    ESMFold writes output["plddt"] straight into the B-factor column on a 0-1
    scale; ColabFold writes 0-100. Normalize both so they are comparable.
    """
    vals = []
    try:
        with pdb_path.open() as fh:
            for line in fh:
                if line.startswith("ATOM") and line[12:16].strip() == "CA":
                    try:
                        vals.append(float(line[60:66]))
                    except ValueError:
                        pass
    except OSError:
        return None
    if not vals:
        return None
    mean_val = sum(vals) / len(vals)
    return mean_val * 100.0 if mean_val <= 1.0 else mean_val


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--af2-dir", required=True)
    ap.add_argument("--pdb-dir", required=True)
    ap.add_argument("--superseded-dir", required=True)
    ap.add_argument("--summary-tsv", required=True,
                    help="viral_plddt.tsv; promoted proteins get their "
                         "mean_plddt rewritten in place so downstream "
                         "consumers do not read a superseded number.")
    ap.add_argument("--promotion-log", required=True)
    ap.add_argument("--min-gain", type=float, default=2.0,
                    help="pLDDT points AF2 must win by; below this the ESMFold "
                         "model stays, since a sub-noise difference is not a reason "
                         "to swap one model for another.")
    args = ap.parse_args()

    af2_dir = Path(args.af2_dir)
    pdb_dir = Path(args.pdb_dir)
    superseded = Path(args.superseded_dir)
    superseded.mkdir(parents=True, exist_ok=True)

    rows = []
    promoted = kept = 0
    for r1 in sorted(af2_dir.glob("*_unrelaxed_rank_001_*.pdb")):
        if r1.stat().st_size == 0:
            continue
        pid = r1.name.split("_unrelaxed_rank_001_")[0]
        cur = pdb_dir / f"{pid}.pdb"
        af2_plddt = mean_ca_plddt(r1)
        if af2_plddt is None:
            continue
        esm_plddt = mean_ca_plddt(cur) if cur.is_file() else None

        if esm_plddt is None:
            # No ESMFold model at all (e.g. over the length cap): AF2 is all we have.
            decision = "promoted_no_esmfold"
        elif af2_plddt >= esm_plddt + args.min_gain:
            decision = "promoted"
        else:
            decision = "kept_esmfold"

        if decision.startswith("promoted"):
            if cur.is_file():
                shutil.move(str(cur), str(superseded / f"{pid}.pdb"))
            tmp = pdb_dir / f"{pid}.pdb.part"
            shutil.copyfile(r1, tmp)
            os.replace(tmp, cur)
            promoted += 1
        else:
            kept += 1

        rows.append((pid,
                     "NA" if esm_plddt is None else f"{esm_plddt:.2f}",
                     f"{af2_plddt:.2f}",
                     decision))

    tmp_log = Path(args.promotion_log + ".part")
    tmp_log.parent.mkdir(parents=True, exist_ok=True)
    with tmp_log.open("w") as out:
        out.write("protein_id\tesmfold_plddt\taf2_plddt\tdecision\n")
        for r in rows:
            out.write("\t".join(r) + "\n")
    os.replace(tmp_log, args.promotion_log)

    # Rewrite mean_plddt for whatever was promoted. Swapping the structure on
    # disk without this leaves viral_plddt.tsv describing a file that no longer
    # exists -- the dashboard, the pair design and the phase 3 sizing all read
    # that column, and they would every one of them read a superseded number.
    new_plddt = {pid: af2 for pid, _esm, af2, dec in rows if dec.startswith("promoted")}
    summary = Path(args.summary_tsv)
    if new_plddt and summary.is_file():
        lines = summary.read_text().splitlines()
        if lines:
            header = lines[0].split("\t")
            try:
                i_id, i_plddt = header.index("protein_id"), header.index("mean_plddt")
            except ValueError:
                print(f"[promote] WARNING: {summary} lacks protein_id/mean_plddt; "
                      f"left untouched and now stale for {len(new_plddt)} protein(s)")
            else:
                updated = 0
                for n, line in enumerate(lines[1:], start=1):
                    f = line.split("\t")
                    if len(f) > max(i_id, i_plddt) and f[i_id] in new_plddt:
                        f[i_plddt] = new_plddt[f[i_id]]
                        lines[n] = "\t".join(f)
                        updated += 1
                tmp = summary.with_suffix(summary.suffix + ".part")
                tmp.write_text("\n".join(lines) + "\n")
                os.replace(tmp, summary)
                print(f"[promote] rewrote mean_plddt for {updated} protein(s) "
                      f"in {summary.name}")

    print(f"[promote] {promoted} promoted, {kept} kept as ESMFold "
          f"(min gain {args.min_gain} pLDDT); log -> {args.promotion_log}")


if __name__ == "__main__":
    main()
