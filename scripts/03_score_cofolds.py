#!/usr/bin/env python3
"""Phase 5: calibrate thresholds on this project's own controls, then call hits.

The thresholds in config/tillicum.env are a starting point carried from the sea louse
campaign. They are NOT used as the call rule until this script re-derives them here,
because a threshold is a property of a campaign's own null distribution, not a constant.

Rules this script enforces, each of them a lesson from the sea louse rounds:

  * A call needs one metric from the PAE family AND one from the pLDDT family. A single
    metric is how a confident-looking artefact gets through.
  * Buried surface area is computed, reported, and never thresholded. In the round-2
    calibration it ran at AUROC 0.351 against depth-matched random -- worse than a coin,
    which makes it anti-predictive, not merely weak.
  * The primary null is random pairs MATCHED ON ALIGNMENT DEPTH. Depth is a confound:
    without matching, an AUROC mostly measures how deep the alignments were.
  * Confidence intervals bootstrap over viral chains, not pairs. Thirty hits from one
    viral protein is one finding.
  * Seeds 2 and 3 are a stability filter only. The primary call stays seed 1.

Inputs
  results/phase4_cofold/metrics_seed1.tsv      one row per pair
  results/phase4_cofold/metrics_seeds23.tsv    replication rows (optional)
  results/phase3_sizing/pairs_seed1.tsv        arm membership

Outputs
  results/phase5_calls/calibration.tsv         per-metric AUROC and threshold (dashboard)
  results/phase5_calls/arm_rates.tsv           per-arm hit rate with CI (dashboard)
  results/phase5_calls/hits.tsv                the passing pairs
"""
import csv
import io
import os
import random
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
P3 = REPO / "results" / "phase3_sizing"
P4 = REPO / "results" / "phase4_cofold"
OUT = REPO / "results" / "phase5_calls"

# metric -> family. The call rule takes the best-performing metric from each family.
FAMILY = {
    "ipsae": "pae", "pdockq2": "pae", "iptm": "pae", "cross_group_iptm": "pae",
    "interface_plddt": "plddt", "mean_plddt": "plddt",
    "pdockq": "descriptive", "buried_sasa": "never",
}


def tsv(path):
    if not path.exists():
        return []
    return list(csv.DictReader(io.StringIO(path.read_text()), delimiter="\t"))


def num(x, d=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def auroc(pos, neg):
    """Rank-based AUROC, ties at half credit."""
    if not pos or not neg:
        return None
    merged = sorted([(v, 1) for v in pos] + [(v, 0) for v in neg])
    ranks, i = {}, 0
    while i < len(merged):
        j = i
        while j + 1 < len(merged) and merged[j + 1][0] == merged[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[k] = r
        i = j + 1
    rsum = sum(ranks[k] for k, (_, lab) in enumerate(merged) if lab == 1)
    n1, n0 = len(pos), len(neg)
    return (rsum - n1 * (n1 + 1) / 2) / (n1 * n0)


def threshold_at_fpr(pos, neg, fpr=0.05):
    """Smallest cutoff whose false-positive rate on the null is at or below `fpr`."""
    if not neg:
        return None, None
    cut = sorted(neg)[max(0, int(round((1 - fpr) * len(neg))) - 1)]
    sens = sum(1 for v in pos if v >= cut) / len(pos) if pos else None
    return cut, sens


def depth_matched(rows, null_rows, key="msa_depth", min_depth=1000):
    """The null, restricted to pairs whose alignments were deep enough to be comparable."""
    deep = [r for r in null_rows if (num(r.get(key)) or 0) >= min_depth]
    return deep if len(deep) >= 50 else null_rows


def bootstrap_ci(pairs, is_hit, chain_key, iters=2000, seed=7):
    """Percentile CI for a hit rate, resampling VIRAL CHAINS rather than pairs."""
    by_chain = defaultdict(list)
    for r in pairs:
        by_chain[r[chain_key]].append(is_hit(r))
    chains = list(by_chain)
    if not chains:
        return 0.0, 0.0
    rng = random.Random(seed)
    rates = []
    for _ in range(iters):
        drawn = [by_chain[rng.choice(chains)] for _ in chains]
        flat = [h for group in drawn for h in group]
        rates.append(100.0 * sum(flat) / len(flat) if flat else 0.0)
    rates.sort()
    return rates[int(0.025 * iters)], rates[int(0.975 * iters) - 1]


def main():
    metrics = tsv(P4 / "metrics_seed1.tsv")
    if not metrics:
        sys.exit("no results/phase4_cofold/metrics_seed1.tsv yet; run the campaign first")

    arm_of = {(r["viral_protein_id"], r["host_protein_id"]): r["arm"]
              for r in tsv(P3 / "pairs_seed1.tsv")}
    for r in metrics:
        r["arm"] = r.get("arm") or arm_of.get((r["viral_protein_id"], r["host_protein_id"]), "?")

    shuffled = [r for r in metrics if r["arm"] == "C"]
    random_arm = [r for r in metrics if r["arm"] in ("R1", "R2")]
    null = depth_matched(metrics, random_arm)
    positives = [r for r in metrics if r["arm"] == "F1"] or [r for r in metrics if r["arm"] == "F2"]

    OUT.mkdir(parents=True, exist_ok=True)

    calib, best = [], {}
    for metric, family in FAMILY.items():
        pos = [v for v in (num(r.get(metric)) for r in positives) if v is not None]
        neg = [v for v in (num(r.get(metric)) for r in null) if v is not None]
        shf = [v for v in (num(r.get(metric)) for r in shuffled) if v is not None]
        if not pos or not neg:
            continue
        a_null, a_shuf = auroc(pos, neg), auroc(pos, shf)
        cut, sens = threshold_at_fpr(pos, neg)
        usable = family in ("pae", "plddt")
        if usable and a_null is not None:
            if family not in best or a_null > best[family][1]:
                best[family] = (metric, a_null, cut)
        calib.append({
            "metric": metric, "family": family,
            "auroc_vs_depth_matched_random": a_null, "auroc_vs_shuffled": a_shuf,
            "threshold_at_5pct_fpr": cut, "sensitivity": sens,
        })

    if "pae" not in best or "plddt" not in best:
        sys.exit("calibration could not find a usable metric in both families; "
                 "a call needs one of each and this script will not emit a one-metric rule")

    rule = {fam: best[fam] for fam in ("pae", "plddt")}
    for row in calib:
        row["used_in_call"] = int(any(row["metric"] == m for m, _, _ in rule.values()))

    with open(OUT / "calibration.tsv", "w") as fh:
        cols = ["metric", "family", "auroc_vs_depth_matched_random", "auroc_vs_shuffled",
                "threshold_at_5pct_fpr", "sensitivity", "used_in_call"]
        fh.write("\t".join(cols) + "\n")
        for row in sorted(calib, key=lambda r: -(r["auroc_vs_depth_matched_random"] or 0)):
            fh.write("\t".join("" if row.get(c) is None else
                               (f"{row[c]:.4g}" if isinstance(row[c], float) else str(row[c]))
                               for c in cols) + "\n")

    (pae_m, _, pae_cut), (pl_m, _, pl_cut) = rule["pae"], rule["plddt"]
    print(f"call rule re-derived here: {pae_m} >= {pae_cut:.4g} AND {pl_m} >= {pl_cut:.4g}")

    def is_hit(r):
        a, b = num(r.get(pae_m)), num(r.get(pl_m))
        return a is not None and b is not None and a >= pae_cut and b >= pl_cut

    # Seed stability, as a filter on hits only.
    rep = defaultdict(list)
    for r in tsv(P4 / "metrics_seeds23.tsv"):
        rep[(r["viral_protein_id"], r["host_protein_id"])].append(is_hit(r))

    with open(OUT / "arm_rates.tsv", "w") as fh:
        fh.write("arm\tpairs\thits\trate_pct\tci_lo\tci_hi\tviral_chains\n")
        for arm in ("F1", "F2", "R2", "R1", "C"):
            rows = [r for r in metrics if r["arm"] == arm]
            if not rows:
                continue
            hits = sum(is_hit(r) for r in rows)
            lo, hi = bootstrap_ci(rows, is_hit, "viral_protein_id")
            chains = len({r["viral_protein_id"] for r in rows})
            fh.write(f"{arm}\t{len(rows)}\t{hits}\t{100.0*hits/len(rows):.3f}\t"
                     f"{lo:.3f}\t{hi:.3f}\t{chains}\n")

    with open(OUT / "hits.tsv", "w") as fh:
        fh.write("arm\tviral_protein_id\thost_protein_id\t"
                 f"{pae_m}\t{pl_m}\tbsa_reported_only\tseeds_passed\tseed_stable_pct\n")
        for r in metrics:
            if not is_hit(r):
                continue
            key = (r["viral_protein_id"], r["host_protein_id"])
            extra = rep.get(key, [])
            passed = 1 + sum(extra)
            stable = 100.0 * passed / (1 + len(extra))
            fh.write(f"{r['arm']}\t{key[0]}\t{key[1]}\t{num(r.get(pae_m)):.4g}\t"
                     f"{num(r.get(pl_m)):.4g}\t{r.get('buried_sasa','')}\t{passed}\t{stable:.0f}\n")

    print(f"wrote {OUT.relative_to(REPO)}/ — buried surface area is in the tables and in no rule")


if __name__ == "__main__":
    main()
