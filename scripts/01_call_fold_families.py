#!/usr/bin/env python3
"""Phase 2: collapse Foldseek hits into one fold-family call per viral protein.

This is the step that turns "116 proteins named ORFnn" into something a screen can be
designed around. Each viral protein (or Merizo domain of one) gets at most one call:
the best-scoring hit that lands in a recognised family, with the database it came from
recorded, because where a call comes from changes how much it is worth.

BFVD is weighted above the others. It is the viral fold database, so a hit there is a
hit against another virus's structural solution to the same problem, which is a stronger
reason to expect the oyster-facing surface to behave similarly than a generic CATH match.

A call also carries `maps_to_axis`: which host panel axis a protein of this family would
be expected to engage. That mapping is what `scripts/02_pair_design.py` uses to build the
fold-matched arm, and it is the only place a fold call turns into a pairing decision.

Inputs   results/phase2_foldseek/{fulllength,domains}_vs_{pdb,afdb50,bfvd,cath50}.tsv
Output   results/phase2_foldseek/viral_fold_calls.tsv
"""
import csv
import io
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
P0 = REPO / "results" / "phase0_triage"
P2 = REPO / "results" / "phase2_foldseek"

COLS = ["query", "target", "fident", "alnlen", "evalue", "bits",
        "qcov", "tcov", "alntmscore", "prob", "theader"]

# Minimum Foldseek hit quality cutoffs. Without these, weak/random hits with
# matching keywords pollute viral_fold_calls.tsv and the F1 arm.
MIN_PROB = float(os.environ.get("FOLDSEEK_MIN_PROB", 0.5))
MIN_TM = float(os.environ.get("FOLDSEEK_MIN_TM", 0.4))
MAX_EVALUE = float(os.environ.get("FOLDSEEK_MAX_EVALUE", 1e-3))
MIN_QCOV = float(os.environ.get("FOLDSEEK_MIN_QCOV", 0.25))

# Database weight. A viral-fold hit is worth more than a generic one.
DB_WEIGHT = {"bfvd": 1.25, "pdb": 1.0, "afdb50": 0.95, "cath50": 0.9}

# fold family -> (header patterns, host axis it would be expected to engage).
# Ordered from most specific structural/core-replication folds first so viral
# DNA helicase-primases and capsid maturation proteases are not misassigned to
# host immune axes.
FAMILIES = [
    ("capsid_fold",            r"capsid|major capsid|portal|HK97|triplex|assemblin|maturation protease", ""),
    ("polymerase_fold",        r"polymerase|primase|terminase|helicase-primase|DNA helicase",            ""),
    # Added 2026-12-19. YP_024594.1 matches a ribonucleotide reductase large
    # subunit at TM 0.985, and a genuine remote homolog at 41.7% identity and
    # TM 0.908, and was getting no call at all because nothing here matched one.
    # Like the other core-replication folds above it maps to no host axis, so it
    # adds annotation rather than fold-matched pairs. Sits after polymerase_fold
    # and before nuclease: "ribonucleoSIDE" must not be mistaken for a nuclease.
    ("ribonucleotide_reductase", r"ribonucleotide reductase|ribonucleoside.{0,3}diphosphate reductase|\bRNR\b", ""),
    ("nuclease",               r"nuclease|exonuclease|endonuclease",                                     ""),
    ("ring_e3_ligase",         r"\bRING\b|E3 ubiquitin|U-box|\bTRIM\b",                                  "ubiquitin"),
    ("deubiquitinase",         r"deubiquitinase|ubiquitin.{0,12}hydrolase|\bUSP\d|\bOTU\b",              "ubiquitin"),
    ("bir_iap_like",           r"\bBIR\b|inhibitor of apoptosis|\bIAP\b",                                "apoptosis"),
    ("bcl2_like",              r"Bcl-2|\bBH3\b|apoptosis regulator",                                     "apoptosis"),
    ("caspase_like",           r"caspase|peptidase C14",                                                 "apoptosis"),
    ("tir_domain",             r"TIR domain|Toll/interleukin",                                           "tlr_signaling"),
    ("death_fold",             r"death domain|death effector domain|\bDED\b|pyrin domain",               "traf_tnf"),
    ("traf_meprin",            r"\bTRAF\b|MATH domain|meprin",                                           "traf_tnf"),
    ("ankyrin_repeat",         r"ankyrin repeat",                                                        "irf_nfkb"),
    ("nucleotidyltransferase", r"nucleotidyltransferase|cGAS|OAS1|2'-5'",                                "dna_sensing"),
    ("dsrna_binding",          r"dsRNA.{0,12}binding|double-stranded RNA",                               "rna_sensing"),
    ("rna_helicase",           r"RNA helicase|DEAD box|DExD|RIG-I",                                      "rna_sensing"),
    ("lectin_fold",            r"lectin|fibrinogen|C1q|galectin",                                        "recognition"),
    ("ig_like_adhesion",       r"immunoglobulin.{0,12}like|cadherin|integrin|fibronectin type III",      "entry_adhesion"),
    ("membrane_glycoprotein",  r"envelope glycoprotein|surface glycoprotein|viral fusion|class (I|III) fusion", "entry_adhesion"),
    ("chaperone_fold",         r"heat shock|chaperone|Hsp70|Hsp90|J-domain",                             "chaperone"),
    ("protease",               r"protease|peptidase|proteinase",                                         ""),
]
COMPILED = [(name, re.compile(pat, re.I), axis) for name, pat, axis in FAMILIES]


def rows_of(path):
    if not path.exists():
        return []
    text = path.read_text()
    # foldseek --format-output writes no header row
    first = text.split("\n", 1)[0].split("\t")
    has_header = first[:1] == ["query"]
    buf = io.StringIO(text if has_header else "\t".join(COLS) + "\n" + text)
    return list(csv.DictReader(buf, delimiter="\t"))


def num(x, d=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def classify(header):
    for name, pat, axis in COMPILED:
        if pat.search(header or ""):
            return name, axis
    return None, None


def main():
    if not P2.exists():
        sys.exit("no results/phase2_foldseek/ yet; run slurm/02_domains_and_foldseek.sbatch")

    orf_of = {}
    tri = P0 / "oshv1_triage_table.tsv"
    if tri.exists():
        for r in csv.DictReader(io.StringIO(tri.read_text()), delimiter="\t"):
            orf_of[r["protein_id"]] = r["orf"]

    best = {}
    seen_any = False
    n_filtered = 0
    for unit in ("fulllength", "domains"):
        for db, weight in DB_WEIGHT.items():
            for r in rows_of(P2 / f"{unit}_vs_{db}.tsv"):
                seen_any = True
                prob = num(r.get("prob"))
                tm = num(r.get("alntmscore"))
                ev = num(r.get("evalue"), 1.0)
                qcov = num(r.get("qcov"))
                if prob < MIN_PROB or tm < MIN_TM or ev > MAX_EVALUE or qcov < MIN_QCOV:
                    n_filtered += 1
                    continue
                family, axis = classify(r.get("theader", ""))
                if not family:
                    continue
                q = re.sub(r"\.pdb$", "", r.get("query", ""))
                # Strip Merizo domain suffix only for domain queries; keep one call per
                # query unit so multi-domain viral proteins do not lose secondary domains.
                prot = re.sub(r"_(?:domain)?\d+$", "", q) if unit == "domains" else q
                call_key = (prot, q)
                score = weight * (tm + prob)
                prev = best.get(call_key)
                if prev is None or score > prev["score"]:
                    best[call_key] = {
                        "protein_id": prot,
                        # A domain's id is its protein's plus "_merizo_v2"; look the
                        # ORF up under the protein, or every domain row gets none.
                        "orf": orf_of.get(prot.split("_merizo")[0], ""),
                        "unit": unit,
                        "query": q,
                        "fold_family": family,
                        "maps_to_axis": axis,
                        "source_db": db,
                        "alntmscore": tm,
                        "prob": prob,
                        "fident": num(r.get("fident")) * 100,
                        "evalue": r.get("evalue", ""),
                        "target_header": (r.get("theader") or "")[:160],
                        # BFVD is built from UniProt viral proteins and CONTAINS
                        # OsHV-1 itself, under accessions like Q6R797 "Putative
                        # RING finger protein ORF118" -- which is our own ORF118.
                        # Those hits come back near 100% identical. They are
                        # annotation transfer by sequence, not the remote
                        # structural homology this phase exists to find, so they
                        # are labelled rather than counted as discoveries.
                        "evidence": ("self" if num(r.get("fident")) * 100 >= 95
                                     else "remote"),
                        "score": score,
                    }

    if not seen_any:
        sys.exit("found no Foldseek tables; phase 2 has not produced output")

    rows = sorted(best.values(), key=lambda r: -r["score"])
    cols = ["protein_id", "orf", "unit", "query", "fold_family", "maps_to_axis",
            "source_db", "evidence", "alntmscore", "prob", "fident", "evalue",
            "target_header"]
    with open(P2 / "viral_fold_calls.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.4g}" if isinstance(r[c], float) else str(r[c])
                               for c in cols) + "\n")

    mapped = sum(1 for r in rows if r["maps_to_axis"])
    bfvd = sum(1 for r in rows if r["source_db"] == "bfvd")
    # A protein can be called twice, full-length and through a Merizo domain whose
    # id carries a "_merizo_v2..." suffix, so rows are calls and not proteins.
    prots = {r["protein_id"].split("_merizo")[0] for r in rows}
    remote = sum(1 for r in rows if r["evidence"] == "remote")
    print(f"wrote viral_fold_calls.tsv: {len(rows)} calls over {len(prots)} of 116 "
          f"viral proteins, {mapped} mapping to a host axis ({bfvd} from BFVD). "
          f"{remote} are remote matches; {len(rows) - remote} are near-identical "
          f"self-hits to OsHV-1's own UniProt entries.")
    if mapped == 0:
        print("  no call maps to a host axis: the fold-matched arm cannot be built and "
              "phase 4 will run with the axis-matched arm alone.")


if __name__ == "__main__":
    main()
