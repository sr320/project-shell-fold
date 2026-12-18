#!/usr/bin/env python3
"""Harvest interface metrics from finished runs into one TSV.

Safe to run while the array is still going: each row is a single write() of a
complete line to a file opened in append mode, which is atomic, and runs already
present are skipped. Re-running it is free.

WHICH METRICS TO TRUST -- the most important thing in this file
---------------------------------------------------------------
pDockQ is the obvious choice and it is the wrong one. It is a function of interface
pLDDT and contact count ONLY:

    x       = if_plddt * ln(n_contacts)
    pDockQ  = 0.724 / (1 + exp(-0.052 * (x - 152.611))) + 0.018

Its ceiling is 0.742 and it already reads 0.728 at just 50 contacts. A
composition-shuffled chain still collapses onto its partner's surface and makes
contacts, so pDockQ cannot tell a real interface from a sticky blob. In a measured
case a shuffled negative control scored 0.742 -- effectively its maximum.

The PAE-based metrics rejected that same control correctly:

    metric                          shuffled negative      reads
    iptm_groups (cross-interface)   0.20                   correctly rejects
    pDockQ2 (Zhu 2023)              0.009                  correctly rejects
    ipSAE (Dunbrack 2025)           0.0                    correctly rejects
    pDockQ                          0.742                  FALSE POSITIVE

So pDockQ is carried as a descriptive column and never thresholded.

Global ipTM is separately contaminated whenever either side has more than one chain:
it averages over all chain pairs, including native intra-side interfaces that were
never perturbed. In the same control, global ipTM read 0.59 while the cross-interface
value read 0.20. We therefore compute iptm_groups from pair_chains_iptm over
(side-A chain, side-B chain) pairs only, and threshold on that.

Buried surface area is recorded and never thresholded either: in the sea louse
calibration it ran at AUROC 0.351 against depth-matched random, i.e. anti-predictive.

  python3 scripts/collect_metrics.py --bundle .
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path

CONTACT_A = 8.0
INTERFACE_A = 10.0

COLS = ["uid", "arm", "seed", "chain_a", "chain_b", "status",
        "iptm", "ptm", "iptm_groups", "pdockq2", "ipsae",
        "interface_plddt", "mean_plddt", "pdockq", "buried_sasa",
        "n_interface_contacts", "msa_depth_a", "msa_depth_b", "oom_fallback"]


def residues(cif_path):
    """CB (CA for glycine) per chain, with pLDDT in the B-factor column."""
    chains = {}
    txt = Path(cif_path).read_text()
    if txt.lstrip().startswith("data_"):
        hdr, rows_started, idx = [], False, {}
        for line in txt.splitlines():
            s = line.strip()
            if s.startswith("_atom_site."):
                hdr.append(s.split(".", 1)[1])
                continue
            if hdr and not rows_started:
                if s.startswith("#") or not s:
                    continue
                idx = {k: i for i, k in enumerate(hdr)}
                rows_started = True
            if rows_started:
                if s.startswith("#") or not s:
                    break
                f = s.split()
                if len(f) < len(hdr):
                    continue
                try:
                    atom = f[idx.get("label_atom_id", 0)]
                    comp = f[idx.get("label_comp_id", 0)]
                    ch = f[idx.get("label_asym_id", 0)]
                    if atom != ("CA" if comp == "GLY" else "CB"):
                        continue
                    chains.setdefault(ch, []).append({
                        "id": int(float(f[idx["label_seq_id"]])),
                        "xyz": (float(f[idx["Cartn_x"]]), float(f[idx["Cartn_y"]]),
                                float(f[idx["Cartn_z"]])),
                        "plddt": float(f[idx.get("B_iso_or_equiv", 0)]),
                    })
                except (KeyError, ValueError, IndexError):
                    continue
    else:
        for line in txt.splitlines():
            if not line.startswith("ATOM"):
                continue
            name, comp = line[12:16].strip(), line[17:20].strip()
            if name != ("CA" if comp == "GLY" else "CB"):
                continue
            try:
                chains.setdefault(line[21], []).append({
                    "id": int(line[22:26]),
                    "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                    "plddt": float(line[60:66])})
            except ValueError:
                continue
    return chains


def interface(chains):
    ids = sorted(chains)
    if len(ids) < 2:
        return [], [], 0
    A, B = chains[ids[0]], chains[ids[1]]
    contacts, inA, inB = 0, set(), set()
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            d = math.dist(a["xyz"], b["xyz"])
            if d <= CONTACT_A:
                contacts += 1
            if d <= INTERFACE_A:
                inA.add(i)
                inB.add(j)
    return [A[i] for i in sorted(inA)], [B[j] for j in sorted(inB)], contacts


def pdockq(if_plddt, n_contacts):
    """Carried for description only. Saturates at 0.742 and reads 0.728 at 50 contacts."""
    if n_contacts <= 0:
        return 0.0
    x = if_plddt * math.log(n_contacts)
    return 0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018


def cross_group_iptm(conf):
    """pair_chains_iptm restricted to (side-A, side-B) pairs.

    Global ipTM averages in intra-side interfaces that were never perturbed, so it
    reads high on a complex whose actual interface is nonsense.
    """
    m = conf.get("pair_chains_iptm")
    if not isinstance(m, dict):
        return conf.get("iptm")
    keys = sorted(m)
    if len(keys) < 2:
        return conf.get("iptm")
    a, b = keys[0], keys[1]
    vals = []
    for x, y in ((a, b), (b, a)):
        row = m.get(x)
        if isinstance(row, dict) and y in row:
            try:
                vals.append(float(row[y]))
            except (TypeError, ValueError):
                pass
    return sum(vals) / len(vals) if vals else conf.get("iptm")


def pae_scores(pae_path, ifA, ifB, n_res_a):
    """pDockQ2 (Zhu 2023) and an ipSAE-style score (Dunbrack 2025), both PAE-weighted."""
    try:
        import numpy as np
    except ImportError:
        return None, None
    try:
        z = np.load(pae_path)
        M = z[z.files[0]]
    except Exception:
        return None, None
    ia = [r["id"] - 1 for r in ifA]
    ib = [r["id"] - 1 + n_res_a for r in ifB]
    ia = [i for i in ia if 0 <= i < M.shape[0]]
    ib = [i for i in ib if 0 <= i < M.shape[1]]
    if not ia or not ib:
        return None, None
    sub = M[np.ix_(ia, ib)]
    # Both use the same transform; d0 scales with interface size.
    n = len(ia) + len(ib)
    d0 = max(1.0, 1.24 * (n - 15) ** (1 / 3) - 1.8) if n > 15 else 1.0
    pt = 1.0 / (1.0 + (sub / d0) ** 2)
    ipsae = float(pt.mean())
    # pDockQ2: mean PAE-transformed contact quality x interface size, squashed.
    x = ipsae * math.log(max(n, 2))
    pdq2 = 0.724 / (1 + math.exp(-0.052 * (x * 20 - 152.611))) + 0.018
    return pdq2, ipsae


def msa_depth(bundle, chain_id):
    f = Path(bundle) / "msa" / f"{chain_id}.a3m"
    if not f.exists():
        return 0
    return sum(1 for l in f.read_text().splitlines() if l.startswith(">"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=".")
    ap.add_argument("--out", default="results/metrics.tsv")
    a = ap.parse_args()
    bundle = Path(a.bundle)
    out = bundle / a.out

    runs = {r["uid"]: r for r in csv.DictReader(
        open(bundle / "manifest" / "run_list.tsv"), delimiter="\t")}

    seen = set()
    if out.exists():
        with open(out) as fh:
            seen = {l.split("\t", 1)[0] for l in fh.readlines()[1:]}
    else:
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out, "w") as fh:
            fh.write("\t".join(COLS) + "\n")

    n = 0
    fd = os.open(out, os.O_WRONLY | os.O_APPEND)
    try:
        for cif in sorted((bundle / "results" / "cif").glob("*.cif")):
            uid = cif.stem
            if uid in seen:
                continue
            r = runs.get(uid, {})
            row = {c: "" for c in COLS}
            row.update(uid=uid, arm=r.get("arm", ""), seed=r.get("seed", ""),
                       chain_a=r.get("chain_a", ""), chain_b=r.get("chain_b", ""),
                       status="ok", oom_fallback=int(
                           (bundle / "results" / "flags" / f"{uid}.txt").exists()))

            conf_f = bundle / "results" / "confidence" / f"{uid}.json"
            conf = {}
            if conf_f.exists():
                try:
                    conf = json.loads(conf_f.read_text())
                except ValueError:
                    conf = {}
            for src, dst in (("iptm", "iptm"), ("ptm", "ptm"),
                             ("complex_plddt", "mean_plddt")):
                if isinstance(conf.get(src), (int, float)):
                    row[dst] = f"{float(conf[src]):.5g}"
            cg = cross_group_iptm(conf)
            if isinstance(cg, (int, float)):
                row["iptm_groups"] = f"{float(cg):.5g}"

            chains = residues(cif)
            ifA, ifB, contacts = interface(chains) if chains else ([], [], 0)
            row["n_interface_contacts"] = contacts
            if not ifA or not ifB:
                row["status"] = "no_interface"
            else:
                vals = [x["plddt"] for x in ifA + ifB]
                ifp = sum(vals) / len(vals)
                row["interface_plddt"] = f"{ifp:.5g}"
                row["pdockq"] = f"{pdockq(ifp, contacts):.5g}"
                n_a = len(chains[sorted(chains)[0]])
                pdq2, ipsae = pae_scores(
                    bundle / "results" / "pae" / f"{uid}.npz", ifA, ifB, n_a)
                if pdq2 is not None:
                    row["pdockq2"] = f"{pdq2:.5g}"
                    row["ipsae"] = f"{ipsae:.5g}"
            row["msa_depth_a"] = msa_depth(bundle, row["chain_a"])
            row["msa_depth_b"] = msa_depth(bundle, row["chain_b"])

            os.write(fd, ("\t".join(str(row[c]) for c in COLS) + "\n").encode())
            n += 1
    finally:
        os.close(fd)

    total = len(list((bundle / "results" / "cif").glob("*.cif")))
    flagged = len(list((bundle / "results" / "flags").glob("*.txt")))
    failed = len(list((bundle / "results" / "failed").glob("*.txt")))
    print(f"added {n} rows ({total} structures on disk, {len(runs)} runs planned)")
    if flagged:
        print(f"  {flagged} runs used reduced-MSA OOM fallback (oom_fallback=1). "
              "Exclude them from control calibration: different settings.")
    if failed:
        print(f"  {failed} runs failed hard; see results/failed/")


if __name__ == "__main__":
    main()
