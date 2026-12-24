#!/usr/bin/env python3
"""Phase 6: turn stable hits into priming hypotheses a hatchery could act on.

A predicted contact is not a target. Three things decide the ranking:

  1. WHICH AXIS, and what the virus appears to be doing to it. A viral protein sitting on
     a sensing or signalling axis reads as suppression, and pre-activating that axis before
     exposure is the rational move. A viral protein sitting on a chaperone or trafficking
     axis reads as dependence, and the intervention is the opposite one.
  2. IS IT PRIMABLE. An axis with an agonist that works in a hatchery tank outranks one
     with no delivery route into seed or broodstock.
  3. IS IT REACHABLE. Expression in the wrong tissue or life stage makes a beautiful
     interface irrelevant.

Negative results are products here. A viral protein that neutralises an antiviral effector
DOWNSTREAM of a sensing axis is a reason NOT to prime that axis: priming upstream of a
blocked effector predicts exactly the neutral field survival the lab already measured under
poly(I:C). Those rows are written with direction="downstream_block" and kept.

Inputs
  results/phase5_calls/hits.tsv                     the passing pairs
  results/phase0_triage/host_panel_table.tsv        axis membership
  results/phase0_triage/oshv1_triage_table.tsv      ORF names
Output
  results/phase6_priming/priming_targets.tsv        ranked, for the dashboard
"""
import csv
import io
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
P0 = REPO / "results" / "phase0_triage"
P5 = REPO / "results" / "phase5_calls"
OUT = REPO / "results" / "phase6_priming"

# How a hit on each axis reads, and whether a hatchery has any way to act on it.
# `primable` is deliberately conservative: "yes" means an agent exists that has been
# used on bivalves in a tank, not that an agonist exists in the literature somewhere.
AXIS_READING = {
    "dna_sensing":        ("suppression", "plausible", "STING-axis agonists; untested in oyster hatchery settings"),
    "tlr_signaling":      ("suppression", "yes", "the axis poly(I:C) already engages; a hit here says which branch matters"),
    "irf_nfkb":           ("suppression", "yes", "downstream of poly(I:C); pre-activation before exposure is testable now"),
    "traf_tnf":           ("suppression", "plausible", "adaptor layer; no direct agent, but a marker for primed state"),
    "apoptosis":          ("suppression", "plausible", "IAP expansion is oyster-specific; selection may beat priming here"),
    "autophagy":          ("suppression", "plausible", "small-molecule inducers exist but are not hatchery-validated"),
    "rna_sensing":        ("suppression", "yes", "poly(I:C) acts directly on this axis; the strongest link to current practice"),
    "ubiquitin":          ("dependence", "no", "host machinery the virus uses; not a priming target, a drug target"),
    "recognition":        ("suppression", "plausible", "humoral; may respond to broodstock conditioning rather than seed priming"),
    "entry_adhesion":     ("dependence", "no", "blocking entry is not something priming does"),
    "antiviral_effector": ("downstream_block", "counter-indicated", "effector neutralised: priming upstream of this will not help and predicts neutral field survival"),
    "chaperone":          ("dependence", "yes", "thermal conditioning already moves this axis; links the two hardening programmes"),
}

PRIMABLE_WEIGHT = {"yes": 1.0, "plausible": 0.6, "no": 0.2, "counter-indicated": 0.0}
SCREEN_ARMS = {"F1", "F2"}


def tsv(path):
    if not path.exists():
        return []
    return list(csv.DictReader(io.StringIO(path.read_text()), delimiter="\t"))


def num(x, d=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def main():
    hits = tsv(P5 / "hits.tsv")
    if not hits:
        sys.exit("no results/phase5_calls/hits.tsv yet; run scripts/03_score_cofolds.py first")

    panel = {r["protein_id"]: r for r in tsv(P0 / "host_panel_table.tsv")}
    viral = {r["protein_id"]: r for r in tsv(P0 / "oshv1_triage_table.tsv")}

    # The two scored metric columns are whatever phase 5 chose; find them by position.
    cols = list(hits[0].keys())
    pae_col, pl_col = cols[3], cols[4]

    # Only rank candidate screen hits (F1/F2), never control arms (R1/R2/C/P).
    screen_hits = [h for h in hits if h.get("arm") in SCREEN_ARMS]
    if not screen_hits:
        sys.exit("no F1/F2 candidate hits in results/phase5_calls/hits.tsv")

    # Hits are grouped by viral chain so one promiscuous viral protein is one finding.
    by_chain = defaultdict(list)
    for h in screen_hits:
        by_chain[h["viral_protein_id"]].append(h)

    rows = []
    for v, group in by_chain.items():
        # A hit's viral chain is often a Merizo domain, "YP_024644.1_merizo_v2_04",
        # while the triage table is keyed by the parent protein. Without the fallback
        # every domain row loses its ORF name and copy count.
        vrow = viral.get(v) or viral.get(v.split("_merizo")[0], {})
        dom = v.split("_merizo")[1].rsplit("_", 1)[-1] if "_merizo" in v else ""
        vlabel = (f"{vrow['orf']} dom {dom}" if vrow.get("orf") and dom
                  else vrow.get("orf") or v)
        for h in group:
            host = panel.get(h["host_protein_id"], {})
            axes = [ax for ax in (host.get("axes") or "").split(",") if ax]
            # For multi-axis genes, prefer downstream_block (antiviral_effector) if present,
            # otherwise pick the highest-primability axis while preserving all_axes.
            if not axes:
                axis = "unassigned"
            elif "antiviral_effector" in axes:
                axis = "antiviral_effector"
            else:
                axis = max(axes, key=lambda ax: PRIMABLE_WEIGHT.get(
                    AXIS_READING.get(ax, ("unknown", "no", ""))[1], 0.0))
            direction, primable, note = AXIS_READING.get(
                axis, ("unknown", "no", "axis not in the declared panel"))
            # A blank seed_stable_pct means no replicate seed was run for this pair.
            # num() would read that as 0.0, which is indistinguishable from a pair that
            # replicated and failed; say "untested" instead and let the term drop out,
            # so the ranking never credits replication nobody did.
            raw_stable = str(h.get("seed_stable_pct", "")).strip()
            stable = num(raw_stable, None) if raw_stable else None
            if stable is not None and stable != stable:   # NaN survives float()
                stable = None
            stable_term = 0.0 if stable is None else stable / 100.0
            n_rep = str(h.get("replicate_seeds", "")).strip()
            pl_val = num(h.get(pl_col))
            pl_norm = pl_val / 100.0 if pl_val > 1.0 else pl_val
            score = (num(h.get(pae_col)) * 2.0
                     + pl_norm
                     + stable_term
                     + PRIMABLE_WEIGHT.get(primable, 0.2)
                     - (0.3 if len(group) > 15 else 0.0))   # promiscuity penalty
            rows.append({
                "viral_protein_id": v,
                "orf": vrow.get("orf", ""),
                "viral_copies": vrow.get("copies", ""),
                "host_protein_id": h["host_protein_id"],
                "host_product": host.get("product", ""),
                "host_symbol": host.get("symbol", ""),
                "axis": axis,
                "all_axes": ",".join(axes) if axes else "unassigned",
                "direction": direction,
                "primable": primable,
                # Name the metric rather than assuming it: 03_score_cofolds.py picks
                # whichever PAE-family metric calibrated best, and on this campaign that
                # was pdockq2, not ipSAE. A column headed "ipsae" holding pdockq2 numbers
                # invites a reader to compare them against the wrong threshold.
                # Merizo domains of one protein share an ORF name, so labelling a row
                # with the ORF alone renders two different domains as the same row.
                "viral_label": vlabel,
                "pae_metric": pae_col,
                "best_pae": h.get(pae_col, ""),
                "best_if_plddt": h.get(pl_col, ""),
                "seed_stable_pct": "untested" if stable is None else f"{stable:.0f}",
                "replicate_seeds": n_rep,
                "partners_for_this_viral_chain": len(group),
                "priming_hypothesis": note,
                "score": round(score, 3),
            })

    # Rank actionable targets first, keeping counter-indicated downstream_block rows
    # clearly separated below them (sorted by score within each group).
    rows.sort(key=lambda r: (r["primable"] == "counter-indicated", -r["score"]))
    OUT.mkdir(parents=True, exist_ok=True)
    cols_out = list(rows[0].keys())
    with open(OUT / "priming_targets.tsv", "w") as fh:
        fh.write("\t".join(cols_out) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols_out) + "\n")

    counter = sum(1 for r in rows if r["direction"] == "downstream_block")
    print(f"wrote {OUT.relative_to(REPO)}/priming_targets.tsv: {len(rows)} hypotheses from "
          f"{len(by_chain)} viral chains")
    if counter:
        print(f"  {counter} are downstream blocks: reasons NOT to prime that axis, kept on purpose")
    print("  none of these is a binding measurement. The exit is recombinant expression "
          "and a binding assay.")


if __name__ == "__main__":
    main()
