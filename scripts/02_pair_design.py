#!/usr/bin/env python3
"""Phase 3: design the campaign arms and emit the pair list.

On klone's checkpoint queue GPU time is free -- the account only sets preemption order --
so this no longer trims anything to a spend ceiling. What it reports instead is what
actually constrains the run: wall clock across the concurrent array tasks, the share of the
campaign given to controls, and the unique-chain count that sets the MSA load. Alignments
are per chain and reused across every pair that chain appears in, so that count is far below
the pair count and is nonetheless the critical path.

Runtime is a PRIOR here, not a measurement: t = k*(20 + 0.00012*N^2 + 0.05*N) seconds for N
combined residues, k ~ 1.8 for an A40. Fold one real pair and rerun to rescale the whole
manifest by measured/modelled before committing to the array.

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
# Arm shape. On klone's checkpoint queue GPU time is free -- the account only sets
# preemption order -- so these are no longer trimmed to a spend ceiling. The binding
# constraint is wall-clock across CKPT_ARRAY_TASKS concurrent tasks, which the script
# reports rather than enforces. Controls are ~25% of the campaign, as they must be:
# without them the interface metrics have no threshold and the ranking is indefensible.
ARMS = [
    ("F1", "viral x host panel, fold-family matched from phase 2", 1500),
    ("F2", "viral x host panel, axis-matched but not fold-matched", 1200),
    ("R1", "grid: 48 viral chains x 16 background host genes", 768),
    ("R2", "random sample of all viral x panel pairs", 300),
    ("C", "shuffled viral chain against a panel partner", 300),
    ("P", "solved PDB complexes re-folded, as positive controls", 40),
]
CONTROL_ARMS = {"R1", "R2", "C", "P"}


def tsv(path):
    """Rows of a TSV, ignoring '#' comment lines.

    positive_controls.tsv carries its provenance in a comment header -- how it was
    generated and why titles are not trusted -- and without this the first comment
    line is read as the header and every row comes back as nonsense.
    """
    if not path.exists():
        return []
    body = "\n".join(l for l in path.read_text().splitlines()
                     if not l.lstrip().startswith("#"))
    return list(csv.DictReader(io.StringIO(body), delimiter="\t"))


def modelled_seconds(tokens, k):
    """Prior runtime for one co-fold of N combined residues on an A40.

    t ~= K * (20 + 0.00012*N^2 + 0.05*N). The quadratic term is pairformer
    attention and dominates; K scales an A100-class reference to an A40 (1.8).
    This is a PRIOR, not a measurement.
    """
    return k * (20.0 + 0.00012 * tokens ** 2 + 0.05 * tokens)


def fit_cost_model(k):
    """Rescale the prior by one real timed pair, rather than refitting from scratch.

    The skill's recipe: fold one real pair at production settings and rescale the
    whole manifest by measured/modelled. A single honest ratio beats a curve fitted
    to a handful of points, and it is what the benchmark job is sized to produce.
    In one campaign that ratio came out at 0.60 -- the prior was 67% pessimistic,
    which turned a projected 80 GPU-h into 48.
    """
    bench = tsv(OUT / "benchmark_times.tsv")
    ratios = []
    for r in bench:
        try:
            tok, sec = float(r["combined_tokens"]), float(r["seconds"])
        except (KeyError, TypeError, ValueError):
            continue
        m = modelled_seconds(tok, k)
        if tok > 0 and sec > 0 and m > 0:
            ratios.append(sec / m)
    if not ratios:
        return {"measured": False, "k": k, "ratio": 1.0, "n": 0,
                "note": "prior only, not measured; the campaign job refuses to start on this"}
    ratios.sort()
    med = ratios[len(ratios) // 2]
    return {"measured": True, "k": k, "ratio": med, "n": len(ratios),
            "spread": f"{ratios[0]:.2f}-{ratios[-1]:.2f}",
            "note": f"prior rescaled by {med:.2f} from {len(ratios)} timed pair(s)"}


def seconds(model, tokens):
    return modelled_seconds(tokens, model["k"]) * model["ratio"]


def fasta_lengths(path):
    """Return {acc: length_aa} from a FASTA file."""
    out, acc, n = {}, None, 0
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if acc:
                out[acc] = n
            acc, n = line[1:].split()[0], 0
        else:
            n += len(line.strip())
    if acc:
        out[acc] = n
    return out


def main():
    cap = int(os.environ.get("COFOLD_MAX_TOKENS", 1400))
    tasks = int(os.environ.get("CKPT_ARRAY_TASKS", 32))
    k = float(os.environ.get("COST_K", 1.8))
    seed = 20261218
    arm_caps = {a: n for a, _, n in ARMS}

    viral = tsv(P0 / "oshv1_triage_table.tsv")
    panel = [r for r in tsv(P0 / "host_panel_table.tsv")
             if r.get("held_for_domains") == "0" and r.get("in_screen", "1") == "1"]
    if not viral or not panel:
        sys.exit("run scripts/00_fetch_and_triage.py first")

    vlen = {r["protein_id"]: int(r["length_aa"]) for r in viral}
    # Include Merizo viral domains if Phase 2 has run, so >700 aa viral proteins enter as domains.
    dom_lens = fasta_lengths(P2 / "domains.faa")
    vlen.update(dom_lens)
    plen = {r["protein_id"]: int(r["length_aa"]) for r in panel}
    axes_of = {r["protein_id"]: r["axes"].split(",") for r in panel}

    # Fold-family calls, if phase 2 has run. Without them F1 cannot be built and the
    # campaign falls back to the axis-matched arm alone, which is a weaker screen.
    calls = tsv(P2 / "viral_fold_calls.tsv")
    viral_axes = defaultdict(set)
    for r in calls:
        ax = (r.get("maps_to_axis") or "").strip()
        if not ax:
            continue
        qid = (r.get("query") or r.get("protein_id") or "").strip()
        pid = (r.get("protein_id") or "").strip()
        if qid in vlen:
            viral_axes[qid].add(ax)
        elif pid in vlen:
            viral_axes[pid].add(ax)

    rng = random.Random(seed)
    model = fit_cost_model(k)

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
    if viral_axes:
        for v, axs_v in viral_axes.items():
            for ax in axs_v:
                f1 += [(v, h) for h, axs_h in axes_of.items() if ax in axs_h]
    designed["F1"] = draw(list(dict.fromkeys(f1)), arm_caps["F1"])

    # F2: axis-stratified panel arm, excluding anything already in F1.
    # Draws evenly across host axes (rather than letting the largest axes dominate)
    # so F2 tests axis-level coverage cleanly against the unstratified R2 sample.
    taken = set(designed["F1"])
    by_axis = defaultdict(list)
    for h, axs in axes_of.items():
        for ax in axs:
            by_axis[ax].append(h)
    axis_ids = sorted(by_axis)
    f2_target = arm_caps["F2"]
    per_axis_want = max(1, f2_target // max(1, len(axis_ids)))
    f2_selected = []
    f2_seen = set(taken)
    for ax in axis_ids:
        cand = [(v, h) for v in vlen for h in by_axis[ax]
                if (v, h) not in f2_seen and pair_tokens(v, h) <= cap]
        rng.shuffle(cand)
        pick = cand[:per_axis_want]
        f2_selected.extend(pick)
        f2_seen.update(pick)
    if len(f2_selected) < f2_target:
        rem = [(v, h) for v in vlen for h in plen
               if (v, h) not in f2_seen and pair_tokens(v, h) <= cap]
        rng.shuffle(rem)
        f2_selected.extend(rem[:f2_target - len(f2_selected)])
    designed["F2"] = f2_selected[:f2_target]

    # R1: a grid, so alignments are paid per chain and intervals cluster on chains.
    # Viral chains are sampled randomly (seeded) rather than taking the first 48 ORFs,
    # and actual background chain lengths are read from host_background.faa.
    bg_lens = fasta_lengths(P0 / "host_background.faa")
    bg = sorted(bg_lens)
    viral_fl = sorted(r["protein_id"] for r in viral)
    rng.shuffle(viral_fl)
    vgrid = viral_fl[:48]
    hgrid = bg[:16]
    for h in hgrid:
        plen[h] = bg_lens[h]
    designed["R1"] = draw([(v, h) for v in vgrid for h in hgrid], arm_caps["R1"])

    # R2: unstratified random sample over the whole viral x panel space.
    used = set(designed["F1"]) | set(designed["F2"]) | set(designed["R1"])
    designed["R2"] = draw([(v, h) for v in vlen for h in plen
                           if h in axes_of and (v, h) not in used], arm_caps["R2"])

    # C: shuffled viral chain against a panel partner.
    designed["C"] = draw([(v, h) for v in vlen for h in plen if h in axes_of],
                         arm_caps["C"])

    # P: positive controls -- solved complexes from the PDB, re-folded at identical
    # settings.
    designed["P"] = []
    pc = REPO / "data" / "positive_controls.tsv"
    if pc.exists():
        for r in tsv(pc):
            if (r.get("verified_both_chains") or "").strip() in ("1", "true", "yes"):
                try:
                    la, lb = int(r["chain_a_len"]), int(r["chain_b_len"])
                except (KeyError, TypeError, ValueError):
                    continue
                designed["P"].append((r["chain_a_id"], r["chain_b_id"]))
                vlen.setdefault(r["chain_a_id"], la)
                plen.setdefault(r["chain_b_id"], lb)
        designed["P"] = designed["P"][:arm_caps["P"]]

    # Cost, and trimming to fit.
    def arm_hours(pairs):
        return sum(seconds(model, pair_tokens(v, h)) for v, h in pairs) / 3600.0

    total = sum(arm_hours(p) for p in designed.values())
    n_pairs = sum(len(p) for p in designed.values())
    n_ctrl = sum(len(designed[a]) for a in CONTROL_ARMS if a in designed)

    # On ckpt the spend ceiling is gone, so nothing is trimmed. What matters instead
    # is wall-clock across the concurrent array tasks, and whether the controls are
    # still a big enough share of the campaign to calibrate on.
    wall = total / max(1, tasks)
    ctrl_frac = n_ctrl / n_pairs if n_pairs else 0
    if ctrl_frac < 0.15:
        print(f"WARNING: controls are only {ctrl_frac:.0%} of the campaign. Metrics "
              "cannot be calibrated on that; raise the control arms before submitting.")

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

    # The unique-chain count, which is what the MSA step actually costs. Alignments
    # are per CHAIN and reused across every pair that chain appears in, so this is far
    # below the pair count -- and it, not the pair count, sets the off-cluster wall time.
    chains = sorted({c for pairs in designed.values() for pair in pairs for c in pair})
    batch = int(os.environ.get("MSA_BATCH", 20))
    msa_hours = (len(chains) / max(1, batch)) * 0.5     # ~30 min per 20-sequence batch
    with open(OUT / "chain_registry.tsv", "w") as fh:
        fh.write("chain_id\tside\tlength_aa\n")
        for c in chains:
            side = "viral" if c in vlen else "host"
            fh.write(f"{c}\t{side}\t{vlen.get(c) or plen.get(c, '')}\n")

    print(f"wrote {OUT.relative_to(REPO)}/: {n_pairs:,} seed-1 pairs across {len(ARMS)} arms")
    print(f"  controls           {n_ctrl:,} pairs ({ctrl_frac:.0%} of the campaign)")
    print(f"  GPU time           {total:.0f} A40-hours, ~{wall:.1f} h wall across {tasks} ckpt tasks")
    print(f"  cost model         {model['note']}")
    print(f"  unique chains      {len(chains):,} -> MSAs ~{msa_hours:.0f} h off-cluster, "
          f"and that is the critical path, not the folding")
    if not model["measured"]:
        print("  NOT SIZED YET: the runtime prior has not been checked against a real pair. "
              "Fold one with --task-id 0 --ntasks <total> --batch 1 and rerun this.")
    if not viral_axes:
        print("  no fold-family calls: the F1 arm is empty and this campaign cannot test "
              "whether fold matching helps. Run phase 2 first.")
    if not designed["P"]:
        print("  no positive controls: data/positive_controls.tsv is missing or has no "
              "verified entries. Without them there is nothing to calibrate a TRUE "
              "interface against, only noise.")


if __name__ == "__main__":
    main()
