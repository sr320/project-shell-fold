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
import argparse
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
    "ipsae": "pae", "pdockq2": "pae", "iptm": "pae", "iptm_groups": "pae",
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


def pair_msa_depth(r):
    """Effective pair MSA depth: min(msa_depth_a, msa_depth_b), or msa_depth if present."""
    d = num(r.get("msa_depth"))
    if d is not None:
        return d
    da, db = num(r.get("msa_depth_a")), num(r.get("msa_depth_b"))
    if da is not None and db is not None:
        return min(da, db)
    return da if da is not None else db


def depth_matched(target_rows, null_rows):
    """Match null pairs to the alignment-depth distribution of `target_rows`.

    Restricts `null_rows` to pairs falling within the [10th, 90th] percentile depth band
    of `target_rows` (with fallback to full `null_rows` if fewer than 20 null pairs fall
    in-band or depth metadata is absent).
    """
    t_depths = sorted(d for d in (pair_msa_depth(r) for r in target_rows) if d is not None)
    if not t_depths:
        return null_rows
    lo = t_depths[max(0, int(0.10 * len(t_depths)))]
    hi = t_depths[min(len(t_depths) - 1, int(0.90 * len(t_depths)))]
    matched = [r for r in null_rows
               if (d := pair_msa_depth(r)) is not None and lo <= d <= hi]
    return matched if len(matched) >= 20 else null_rows


def normalize_row(r, arm_of):
    """Normalize column aliases between collect_metrics.py and legacy phase4 tables."""
    r = dict(r)
    if not r.get("viral_protein_id") and r.get("chain_a"):
        r["viral_protein_id"] = r["chain_a"]
    if not r.get("host_protein_id") and r.get("chain_b"):
        r["host_protein_id"] = r["chain_b"]
    if not r.get("iptm_groups") and r.get("cross_group_iptm"):
        r["iptm_groups"] = r["cross_group_iptm"]
    r["arm"] = r.get("arm") or arm_of.get((r.get("viral_protein_id", ""),
                                           r.get("host_protein_id", "")), "?")
    return r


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
    ap = argparse.ArgumentParser()
    ap.add_argument("--metrics", default="",
                    help="Path to metrics TSV (defaults to results/phase4_cofold/metrics_seed1.tsv "
                         "or bundle/campaign_v1/results/metrics.tsv)")
    ap.add_argument("--seeds23", default=str(P4 / "metrics_seeds23.tsv"))
    ap.add_argument("--fpr", type=float, default=0.05)
    a = ap.parse_args()

    candidates = ([Path(a.metrics)] if a.metrics else
                  [P4 / "metrics_seed1.tsv", REPO / "bundle" / "campaign_v1" / "results" / "metrics.tsv"])
    src = next((p for p in candidates if p.exists()), None)
    if src is None:
        sys.exit("no metrics TSV found (checked results/phase4_cofold/metrics_seed1.tsv "
                 "and bundle/campaign_v1/results/metrics.tsv); run collect_metrics.py first")

    arm_of = {(r["viral_protein_id"], r["host_protein_id"]): r["arm"]
              for r in tsv(P3 / "pairs_seed1.tsv")}
    all_rows = [normalize_row(r, arm_of) for r in tsv(src)]
    # Primary calls use seed 1 (or rows with no seed column).
    metrics = [r for r in all_rows if (r.get("seed") or "1") == "1"]
    if not metrics:
        sys.exit(f"no seed-1 rows in {src}")

    # Exclude reduced-MSA OOM fallback runs from control calibration (different settings).
    calib_rows = [r for r in metrics if str(r.get("oom_fallback", "0")).strip() not in ("1", "true", "yes")]
    n_oom = len(metrics) - len(calib_rows)
    if n_oom:
        print(f"excluding {n_oom} oom_fallback=1 runs from control calibration")

    shuffled = [r for r in calib_rows if r["arm"] == "C"]
    random_arm = [r for r in calib_rows if r["arm"] in ("R1", "R2")]
    positives = [r for r in calib_rows if r["arm"] == "P"]
    if not positives:
        sys.exit("no positive control (arm P) rows available for calibration. "
                 "Refusing to calibrate thresholds on candidate arms F1/F2.")
    if not random_arm:
        sys.exit("no random null (arm R1/R2) rows available for calibration.")
    null = depth_matched(positives, random_arm)

    OUT.mkdir(parents=True, exist_ok=True)

    calib, best = [], {}
    for metric, family in FAMILY.items():
        pos = [v for v in (num(r.get(metric)) for r in positives) if v is not None]
        neg = [v for v in (num(r.get(metric)) for r in null) if v is not None]
        shf = [v for v in (num(r.get(metric)) for r in shuffled) if v is not None]
        if not pos or not neg:
            continue
        a_null, a_shuf = auroc(pos, neg), auroc(pos, shf)
        cut, sens = threshold_at_fpr(pos, neg, fpr=a.fpr)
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

    def is_hit(r):
        a_v, b_v = num(r.get(pae_m)), num(r.get(pl_m))
        return a_v is not None and b_v is not None and a_v >= pae_cut and b_v >= pl_cut

    joint_fpr = sum(is_hit(r) for r in null) / len(null)
    joint_rec = sum(is_hit(r) for r in positives) / len(positives)
    print(f"call rule re-derived here (on arm P vs depth-matched R1/R2): "
          f"{pae_m} >= {pae_cut:.4g} AND {pl_m} >= {pl_cut:.4g} "
          f"(joint null FPR={joint_fpr:.3f}, P recall={joint_rec:.3f})")

    # Seed stability, as a filter on hits only. Pull seeds 2/3 from metrics_seeds23.tsv
    # or from non-seed-1 rows in the same metrics table.
    rep = defaultdict(list)
    rep_rows = [normalize_row(r, arm_of) for r in tsv(Path(a.seeds23))]
    rep_rows += [r for r in all_rows if (r.get("seed") or "1") != "1"]
    seen_rep, n_ignored = set(), 0
    for r in rep_rows:
        seed = str(r.get("seed", "")).strip()
        # A replicate has to say which seed it is, and must not be seed 1. Without this
        # check, handing the seeds23 file a copy of the seed-1 table reported every hit
        # as "passed 2 of 2" -- replication nobody ran, which is the thing blanking the
        # column was meant to prevent. The same (pair, seed) twice is counted once.
        key3 = (r["viral_protein_id"], r["host_protein_id"], seed)
        if seed in ("", "1") or key3 in seen_rep:
            n_ignored += 1
            continue
        seen_rep.add(key3)
        rep[(r["viral_protein_id"], r["host_protein_id"])].append(is_hit(r))
    if n_ignored:
        print(f"ignored {n_ignored} replicate row(s): no seed, seed 1, or a repeat of a "
              f"(pair, seed) already counted")

    with open(OUT / "arm_rates.tsv", "w") as fh:
        fh.write("arm\tpairs\thits\trate_pct\tci_lo\tci_hi\tviral_chains\n")
        for arm in ("P", "F1", "F2", "R2", "R1", "C"):
            rows = [r for r in metrics if r["arm"] == arm]
            if not rows:
                continue
            hits = sum(is_hit(r) for r in rows)
            lo, hi = bootstrap_ci(rows, is_hit, "viral_protein_id")
            chains = len({r["viral_protein_id"] for r in rows})
            fh.write(f"{arm}\t{len(rows)}\t{hits}\t{100.0*hits/len(rows):.3f}\t"
                     f"{lo:.3f}\t{hi:.3f}\t{chains}\n")

    n_untested = 0
    with open(OUT / "hits.tsv", "w") as fh:
        fh.write("arm\tviral_protein_id\thost_protein_id\t"
                 f"{pae_m}\t{pl_m}\tbsa_reported_only\treplicate_seeds\tseed_stable_pct\toom_fallback\n")
        for r in metrics:
            if not is_hit(r):
                continue
            key = (r["viral_protein_id"], r["host_protein_id"])
            extra = rep.get(key, [])
            if extra:
                # Over the REPLICATES ONLY. Counting the primary seed on both sides of
                # the fraction put a floor of 33% under a pair that failed every
                # replicate -- which then outranked a pair nobody had tested -- and made
                # one passing replicate (2 of 2) read identically to two (3 of 3).
                # Replicates alone: failing them all is 0, and the count sits beside the
                # percentage so one replicate is not mistaken for two.
                passed_s = str(len(extra))
                stable_s = f"{100.0 * sum(extra) / len(extra):.0f}"
            else:
                # No seed 2/3 row for this pair. Counting the primary seed as "1 of 1
                # passed, 100% stable" states a replication result that nothing was done
                # to earn, and it reads as a verified number on the dashboard. Leave both
                # columns empty so a reader and the ranking script can tell it is untested.
                passed_s = stable_s = ""
                n_untested += 1
            fh.write(f"{r['arm']}\t{key[0]}\t{key[1]}\t{num(r.get(pae_m)):.4g}\t"
                     f"{num(r.get(pl_m)):.4g}\t{r.get('buried_sasa','')}\t{passed_s}\t"
                     f"{stable_s}\t{r.get('oom_fallback', 0)}\n")

    if n_untested:
        print(f"{n_untested} hits have no replicate seed: their replicate_seeds and "
              f"seed_stable_pct are blank, not 100. Re-fold those pairs at seeds 2 and 3 "
              f"and re-run this to fill them in.")
    print(f"wrote {OUT.relative_to(REPO)}/ — buried surface area is in the tables and in no rule")


if __name__ == "__main__":
    main()
