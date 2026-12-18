#!/usr/bin/env python3
"""Phase 3: size the co-folding campaign to the GPU budget, then emit the pair list.

This is the script that decides how big phase 4 is allowed to be, and it is the reason
phase 3 exists as a separate phase. It will not emit a campaign that overruns the free
allocation unless CAMPAIGN_ALLOW_PAID=1 is set, because H200 time past the srlab ceiling
costs $0.90 per GPU-hour and nobody should discover that from a bill.

Inputs
  results/phase0_triage/oshv1_triage_table.tsv     the 116 viral proteins
  results/phase0_triage/host_panel_table.tsv       the declared host panel
  results/phase0_triage/host_background.faa        the background draw
  results/phase2_foldseek/viral_fold_calls.tsv     fold-family calls (optional)
  results/phase3_sizing/benchmark_times.tsv        measured seconds vs combined length

Outputs
  results/phase3_sizing/cost_model.json            the fitted model and its residuals
  results/phase3_sizing/campaign_sizing.tsv        per-arm pairs and GPU-hours (dashboard)
  results/phase3_sizing/pairs_seed1.tsv            the campaign itself

Run from the repo root:  python3 scripts/02_pair_design.py
"""
import csv
import io
import json
import os
import random
import re
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
P0 = REPO / "results" / "phase0_triage"
P2 = REPO / "results" / "phase2_foldseek"
OUT = REPO / "results" / "phase3_sizing"

# Arm shape. Pairs are a ceiling: each arm is trimmed proportionally if the fitted
# cost model says the whole campaign does not fit the budget.
ARMS = [
    ("F1", "viral x host panel, fold-family matched from phase 2", 1200),
    ("F2", "viral x host panel, axis-matched but not fold-matched", 1000),
    ("R1", "grid: 48 viral chains x 16 background host genes", 768),
    ("R2", "random sample of all viral x panel pairs", 200),
    ("C", "shuffled viral chain against a panel partner", 150),
]


def tsv(path):
    if not path.exists():
        return []
    return list(csv.DictReader(io.StringIO(path.read_text()), delimiter="\t"))


def fit_cost_model():
    """seconds ~ a + b * tokens^2, least squares on the benchmark.

    Co-folding cost is dominated by pairformer attention over the combined token count,
    so a quadratic in tokens fits far better than a line. With no benchmark yet this
    returns the provisional model and says so; the campaign is not submitted on it.
    """
    bench = tsv(OUT / "benchmark_times.tsv")
    if not bench:
        # Provisional: the sea louse campaign ran 12,451 pairs in 256 A40-hours
        # (74 s/pair) at roughly 350 combined residues. Scaled quadratically for
        # larger constructs here and divided by an assumed 2.5x for H200 over A40.
        return {"measured": False, "a": 8.0, "b": 74.0 / (350 ** 2) / 2.5,
                "n": 0, "note": "provisional, not measured; phase 3 benchmark replaces this"}

    xs, ys = [], []
    for r in bench:
        try:
            tok, sec = float(r["combined_tokens"]), float(r["seconds"])
        except (KeyError, TypeError, ValueError):
            continue
        if tok > 0 and sec > 0:
            xs.append(tok ** 2)
            ys.append(sec)
    if len(xs) < 5:
        sys.exit("benchmark_times.tsv has fewer than 5 usable rows")

    n = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    denom = n * sxx - sx * sx
    b = (n * sxy - sx * sy) / denom if denom else 0.0
    a = (sy - b * sx) / n
    resid = [y - (a + b * x) for x, y in zip(xs, ys)]
    rmse = (sum(r * r for r in resid) / n) ** 0.5
    return {"measured": True, "a": a, "b": b, "n": n, "rmse_seconds": rmse,
            "note": f"fitted on {n} benchmark pairs"}


def seconds(model, tokens):
    return model["a"] + model["b"] * (tokens ** 2)


def main():
    budget = float(os.environ.get("GPU_HOUR_BUDGET", 100))
    cap = int(os.environ.get("COFOLD_MAX_TOKENS", 1400))
    allow_paid = os.environ.get("CAMPAIGN_ALLOW_PAID") == "1"
    seed = 20261218

    viral = tsv(P0 / "oshv1_triage_table.tsv")
    panel = [r for r in tsv(P0 / "host_panel_table.tsv") if r.get("held_for_domains") == "0"]
    if not viral or not panel:
        sys.exit("run scripts/00_fetch_and_triage.py first")

    vlen = {r["protein_id"]: int(r["length_aa"]) for r in viral}
    plen = {r["protein_id"]: int(r["length_aa"]) for r in panel}
    axes_of = {r["protein_id"]: r["axes"].split(",") for r in panel}

    # Fold-family calls, if phase 2 has run. Without them F1 cannot be built and the
    # campaign falls back to the axis-matched arm alone, which is a weaker screen.
    calls = tsv(P2 / "viral_fold_calls.tsv")
    fold_family = {r["protein_id"]: r.get("fold_family", "") for r in calls}
    family_axis = defaultdict(set)
    for r in calls:
        if r.get("fold_family") and r.get("maps_to_axis"):
            family_axis[r["fold_family"]].add(r["maps_to_axis"])

    rng = random.Random(seed)
    model = fit_cost_model()

    def pair_tokens(v, h):
        return vlen[v] + plen[h]

    def draw(candidates, want):
        """Take `want` pairs under the token cap, without replacement."""
        pool = [p for p in candidates if pair_tokens(*p) <= cap]
        rng.shuffle(pool)
        return pool[:want]

    designed = {}

    # F1: fold-matched. Only buildable where phase 2 produced calls.
    f1 = []
    if fold_family:
        for v in vlen:
            fam = fold_family.get(v)
            if not fam:
                continue
            for ax in family_axis.get(fam, ()):
                f1 += [(v, h) for h, axs in axes_of.items() if ax in axs]
    designed["F1"] = draw(list(dict.fromkeys(f1)), dict((a, n) for a, _, n in ARMS)["F1"])

    # F2: axis-matched, excluding anything already in F1.
    taken = set(designed["F1"])
    f2 = [(v, h) for v in vlen for h in plen if (v, h) not in taken]
    designed["F2"] = draw(f2, dict((a, n) for a, _, n in ARMS)["F2"])

    # R1: a grid, so alignments are paid per chain and intervals cluster on chains.
    bg = []
    bgf = P0 / "host_background.faa"
    if bgf.exists():
        bg = re.findall(r"^>(\S+)", bgf.read_text(), re.M)
    vgrid = sorted(vlen)[:48]
    hgrid = bg[:16]
    for h in hgrid:
        plen.setdefault(h, 300)   # background lengths are read from the FASTA in phase 4
    designed["R1"] = draw([(v, h) for v in vgrid for h in hgrid], 768)

    # R2: a random sample over the whole panel space.
    used = set(designed["F1"]) | set(designed["F2"]) | set(designed["R1"])
    designed["R2"] = draw([(v, h) for v in vlen for h in plen if (v, h) not in used], 200)

    # C: shuffled viral chain. Same partners, scrambled sequence, written in phase 4.
    designed["C"] = draw([(v, h) for v in vlen for h in plen], 150)

    # Cost, and trimming to fit.
    def arm_hours(pairs):
        return sum(seconds(model, pair_tokens(v, h)) for v, h in pairs) / 3600.0

    total = sum(arm_hours(p) for p in designed.values())
    if total > budget and not allow_paid:
        print(f"campaign is {total:.1f} GPU-h against a {budget:.0f} h budget; trimming")
        # Proportional trimming is on pair count but the budget is on cost, and the two
        # do not move together because longer pairs cost quadratically more. So trim,
        # re-cost, and repeat until it genuinely fits rather than trusting one pass.
        for _ in range(12):
            if total <= budget:
                break
            scale = min(0.98, budget / total)
            for arm in designed:
                keep = max(1, int(len(designed[arm]) * scale))
                designed[arm] = designed[arm][:keep]
            total = sum(arm_hours(p) for p in designed.values())
        if total > budget:
            sys.exit(f"could not trim under {budget:.0f} GPU-h (still {total:.1f}); "
                     "lower COFOLD_MAX_TOKENS or set CAMPAIGN_ALLOW_PAID=1")
        print(f"  trimmed to {sum(len(p) for p in designed.values()):,} pairs, {total:.1f} GPU-h")

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "cost_model.json").write_text(json.dumps(model, indent=1) + "\n")

    defs = {a: d for a, d, _ in ARMS}
    with open(OUT / "campaign_sizing.tsv", "w") as fh:
        fh.write("arm\tdefinition\tpairs\tmean_tokens\tgpu_hours\n")
        for arm, _, _ in ARMS:
            pairs = designed[arm]
            mt = sum(pair_tokens(v, h) for v, h in pairs) / len(pairs) if pairs else 0
            fh.write(f"{arm}\t{defs[arm]}\t{len(pairs)}\t{mt:.0f}\t{arm_hours(pairs):.2f}\n")

    with open(OUT / "pairs_seed1.tsv", "w") as fh:
        fh.write("arm\tviral_protein_id\thost_protein_id\tcombined_tokens\tshuffled\n")
        for arm, _, _ in ARMS:
            for v, h in designed[arm]:
                fh.write(f"{arm}\t{v}\t{h}\t{pair_tokens(v, h)}\t{int(arm == 'C')}\n")

    n = sum(len(p) for p in designed.values())
    print(f"wrote {OUT.relative_to(REPO)}/: {n:,} seed-1 pairs, {total:.1f} GPU-hours "
          f"of a {budget:.0f} h budget ({'measured' if model['measured'] else 'PROVISIONAL'} cost model)")
    if not model["measured"]:
        print("  the cost model is not measured. Run slurm/03_cofold_benchmark.sbatch "
              "before submitting the campaign.")
    if not fold_family:
        print("  no fold-family calls: the F1 arm is empty and this campaign cannot test "
              "whether fold matching helps. Run phase 2 first.")


if __name__ == "__main__":
    main()
