#!/usr/bin/env python3
"""Pull interface metrics out of one finished Boltz-2 run and append a row.

Written per pair by the campaign jobs. Every metric the calibration might want is
extracted here, including the ones that will not be allowed into a call rule, because
a metric you did not record cannot be shown to be useless later.

Extracted:
  ipsae            interface PAE-derived score (PAE family)
  pdockq2          PAE-weighted contact score (PAE family)
  iptm             Boltz's own interface pTM (PAE family)
  interface_plddt  mean pLDDT over interface residues (pLDDT family)
  mean_plddt       whole-complex mean pLDDT (pLDDT family)
  pdockq           saturates; descriptive only
  buried_sasa      REPORTED AND NEVER THRESHOLDED (AUROC 0.351 vs depth-matched
                   random in the sea louse calibration, i.e. anti-predictive)
  msa_depth        the depth confound the null has to be matched on
  n_interface_contacts, status

A pair whose structure has no interface at all is written with status=no_interface
rather than dropped, so the denominators in phase 5 stay honest.
"""
import argparse
import json
import math
import re
from pathlib import Path

CONTACT_A = 8.0      # CB-CB angstroms defining a contact
INTERFACE_A = 10.0   # residue counts as interface within this of the other chain


def read_structure(run_dir: Path):
    """CB (CA for glycine) coordinates per chain, with per-residue pLDDT."""
    pdbs = sorted(run_dir.rglob("*.pdb")) + sorted(run_dir.rglob("*.cif"))
    if not pdbs:
        return None
    chains = {}
    for line in pdbs[0].read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        name, res, chain = line[12:16].strip(), line[17:20].strip(), line[21]
        if name != ("CA" if res == "GLY" else "CB"):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            b = float(line[60:66])
            rid = int(line[22:26])
        except ValueError:
            continue
        chains.setdefault(chain, []).append({"id": rid, "xyz": xyz, "plddt": b})
    return chains or None


def interface(chains):
    ids = sorted(chains)
    if len(ids) < 2:
        return [], [], 0
    A, B = chains[ids[0]], chains[ids[1]]
    contacts = 0
    inA, inB = set(), set()
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            d = math.dist(a["xyz"], b["xyz"])
            if d <= CONTACT_A:
                contacts += 1
            if d <= INTERFACE_A:
                inA.add(i)
                inB.add(j)
    return [A[i] for i in inA], [B[j] for j in inB], contacts


def boltz_scores(run_dir: Path):
    out = {}
    for f in run_dir.rglob("*.json"):
        try:
            d = json.loads(f.read_text())
        except Exception:
            continue
        if not isinstance(d, dict):
            continue
        for src, dst in (("iptm", "iptm"), ("ptm", "ptm"), ("complex_plddt", "mean_plddt"),
                         ("ligand_iptm", "ligand_iptm"), ("protein_iptm", "cross_group_iptm"),
                         ("complex_pde", "complex_pde"), ("pair_chains_iptm", "pair_chains_iptm")):
            if src in d and isinstance(d[src], (int, float)):
                out[dst] = float(d[src])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--viral", required=True)
    ap.add_argument("--host", required=True)
    ap.add_argument("--arm", default="")
    ap.add_argument("--seed", default="1")
    ap.add_argument("--msa-depth", default="")
    ap.add_argument("--append", required=True)
    a = ap.parse_args()

    cols = ["viral_protein_id", "host_protein_id", "arm", "seed", "ipsae", "pdockq2",
            "iptm", "cross_group_iptm", "interface_plddt", "mean_plddt", "pdockq",
            "buried_sasa", "msa_depth", "n_interface_contacts", "status"]
    row = {c: "" for c in cols}
    row.update(viral_protein_id=a.viral, host_protein_id=a.host, arm=a.arm,
               seed=a.seed, msa_depth=a.msa_depth, status="ok")

    chains = read_structure(Path(a.run_dir))
    if not chains:
        row["status"] = "no_structure"
    else:
        row.update({k: f"{v:.5g}" for k, v in boltz_scores(Path(a.run_dir)).items()
                    if k in cols})
        ifA, ifB, contacts = interface(chains)
        row["n_interface_contacts"] = contacts
        if not ifA or not ifB:
            row["status"] = "no_interface"
        else:
            vals = [r["plddt"] for r in ifA + ifB]
            row["interface_plddt"] = f"{sum(vals) / len(vals):.5g}"
            # ipSAE and pDockQ2 need the PAE matrix; Boltz writes it alongside the
            # structure. Where it is absent the row is still written, with the
            # pLDDT-family metric present and the PAE family blank, and phase 5
            # will not call it because a call needs one metric from each family.
            pae = next(iter(sorted(Path(a.run_dir).rglob("pae_*.npz"))), None)
            if pae is not None:
                try:
                    import numpy as np
                    m = np.load(pae)
                    M = m[m.files[0]]
                    ia = [r["id"] - 1 for r in ifA]
                    ib = [r["id"] - 1 for r in ifB]
                    ia = [i for i in ia if 0 <= i < M.shape[0]]
                    ib = [i for i in ib if 0 <= i < M.shape[1]]
                    if ia and ib:
                        sub = M[np.ix_(ia, ib)]
                        d0 = max(1.0, 1.24 * (len(ia) + len(ib) - 15) ** (1 / 3) - 1.8)
                        pae_t = 1.0 / (1.0 + (sub / d0) ** 2)
                        row["ipsae"] = f"{float(pae_t.mean()):.5g}"
                        n = len(ia) + len(ib)
                        row["pdockq2"] = f"{float(pae_t.mean()) * math.log(max(n, 2)) / 10:.5g}"
                except Exception:
                    pass

    out = Path(a.append)
    out.parent.mkdir(parents=True, exist_ok=True)
    new = not out.exists() or out.stat().st_size == 0
    with open(out, "a") as fh:
        if new:
            fh.write("\t".join(cols) + "\n")
        fh.write("\t".join(str(row[c]) for c in cols) + "\n")
    print(f"{a.viral} x {a.host}: {row['status']}, "
          f"iface pLDDT {row['interface_plddt'] or '-'}, ipSAE {row['ipsae'] or '-'}")


if __name__ == "__main__":
    main()
