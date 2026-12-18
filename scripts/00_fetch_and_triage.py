#!/usr/bin/env python3
"""Phase 0: fetch both proteomes, collapse the viral repeats, build the host panel.

Runs on a laptop in a couple of minutes (the oyster proteome download is ~17 MB).
Nothing here needs a GPU.

Writes into results/phase0_triage/:
  oshv1_proteins.faa          116 unique OsHV-1 proteins, inverted-repeat copies collapsed
  oshv1_triage_table.tsv      one row per unique viral protein
  host_panel.faa              the matched oyster panel, longest isoform per gene
  host_panel_table.tsv        one row per panel protein, with its axis
  host_background.faa         the random background draw
  triage_summary.json         the counts the dashboard reads

Run from the repo root:  python3 scripts/00_fetch_and_triage.py
"""
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.error
import urllib.request
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "results" / "phase0_triage"
DATA = REPO / "data"
UA = {"User-Agent": "shell-fold-triage"}

OSHV1 = os.environ.get("OSHV1_ACCESSION", "NC_005881.2")
GIGAS = os.environ.get("GIGAS_ACCESSION", "GCF_963853765.1")
HOST_MAX_LEN = int(os.environ.get("HOST_MAX_LEN", 900))
NONSTANDARD_AA = re.compile(r"[^ACDEFGHIKLMNPQRSTVWY]")


def fetch(url, dest: Path, binary=False):
    """Download once; keep the file so a re-run is free."""
    if dest.exists() and dest.stat().st_size > 0:
        print(f"  have {dest.name}")
        return dest
    print(f"  fetching {dest.name} ...")
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=300) as r, open(dest, "wb") as fh:
        shutil.copyfileobj(r, fh)
    return dest


# ---------------------------------------------------------------- viral side

def parse_genbank_cds(text):
    """Every CDS of a GenBank flatfile, as dicts."""
    blocks = re.findall(r"\n     CDS {13}(.*?)(?=\n     [a-zA-Z]|\nORIGIN)", text, re.S)
    out = []
    for b in blocks:
        loc = b.split("\n")[0].strip()

        def q(key):
            m = re.search(r'/%s="([^"]*)"' % key, b, re.S)
            return " ".join(m.group(1).split()) if m else ""

        tr = re.search(r'/translation="([^"]*)"', b, re.S)
        seq = "".join(tr.group(1).split()) if tr else ""
        start = re.search(r"(\d+)", loc)
        out.append({
            "protein_id": q("protein_id"),
            "locus_tag": q("locus_tag"),
            "product": q("product") or q("gene"),
            "location": loc,
            "start": int(start.group(1)) if start else 0,
            "complement": loc.startswith("complement"),
            "seq": seq,
        })
    return out


def build_viral():
    """OsHV-1 proteins, with the inverted-repeat duplicates collapsed.

    The reference carries 127 CDS but the genome's inverted repeats mean several
    ORFs are present twice with identical translations. Folding both copies would
    spend GPU time twice for one protein and would double-count every hit, so the
    screen works on unique sequences and records how many copies each has.
    """
    gb_path = fetch(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={OSHV1}&rettype=gb&retmode=text",
        DATA / f"{OSHV1}.gb",
    )
    text = gb_path.read_text(encoding="utf-8", errors="replace")
    cds = [c for c in parse_genbank_cds(text) if c["seq"]]

    by_seq = defaultdict(list)
    for c in cds:
        by_seq[c["seq"]].append(c)

    rows = []
    for seq, copies in by_seq.items():
        copies.sort(key=lambda c: c["start"])
        first = copies[0]
        rows.append({
            "protein_id": first["protein_id"],
            "orf": first["product"],
            "locus_tag": first["locus_tag"],
            "length_aa": len(seq),
            "copies": len(copies),
            "repeat_copy": int(len(copies) > 1),
            "all_protein_ids": ";".join(c["protein_id"] for c in copies),
            "start": first["start"],
            "strand": "-" if first["complement"] else "+",
            # Every OsHV-1 product is literally just "ORFnn": there is no functional
            # annotation anywhere in the record. This flag is what phase 1 is for.
            "unannotated": int(bool(re.fullmatch(r"ORF\d+[A-Za-z]?", first["product"] or ""))),
            "needs_domain_split": int(len(seq) > 700),
            "seq": seq,
        })
    rows.sort(key=lambda r: r["start"])

    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "oshv1_proteins.faa", "w") as fh:
        for r in rows:
            fh.write(f">{r['protein_id']} {r['orf']} len={r['length_aa']} copies={r['copies']}\n")
            for i in range(0, len(r["seq"]), 60):
                fh.write(r["seq"][i:i + 60] + "\n")

    cols = [c for c in rows[0] if c != "seq"]
    with open(OUT / "oshv1_triage_table.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    print(f"  {len(cds)} CDS -> {len(rows)} unique viral proteins")
    return rows, len(cds)


# ----------------------------------------------------------------- host side

FT_URL = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/963/853/765/"
          "GCF_963853765.1_xbMagGiga1.1/GCF_963853765.1_xbMagGiga1.1_feature_table.txt.gz")


def gigas_proteome():
    """RefSeq oyster proteome, one longest isoform per GeneID.

    Collapsing on the product string instead would be wrong here and quietly so:
    56 proteins carry a 'baculoviral IAP repeat-containing protein' name but sit on
    many different genes, and the oyster IAP expansion is one of the target sets this
    screen exists to reach. So isoforms are grouped by GeneID from the RefSeq feature
    table, which maps all 51,045 proteins onto the 26,073 protein-coding genes NCBI
    reports for this annotation.
    """
    zip_path = DATA / f"{GIGAS}_protein.zip"
    fetch(
        "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/"
        f"{GIGAS}/download?include_annotation_type=PROT_FASTA",
        zip_path,
    )
    faa = None
    with zipfile.ZipFile(zip_path) as z:
        for name in z.namelist():
            if name.endswith("protein.faa"):
                faa = z.read(name).decode("utf-8", "replace")
                break
    if faa is None:
        sys.exit("no protein.faa inside the NCBI download")

    ft_path = fetch(FT_URL, DATA / "feature_table.txt.gz")
    import csv as _csv
    ft_text = gzip.open(ft_path, "rt", encoding="utf-8", errors="replace").read()
    meta = {}
    for r in _csv.DictReader(io.StringIO(ft_text), delimiter="\t"):
        if r.get("# feature") != "CDS":
            continue
        acc = r.get("product_accession") or ""
        if acc:
            meta[acc] = {"gene_id": r.get("GeneID", ""), "symbol": r.get("symbol", ""),
                         "chrom": r.get("chromosome", "")}

    prots = []
    header, chunks = None, []
    for line in faa.splitlines():
        if line.startswith(">"):
            if header:
                prots.append((header, "".join(chunks)))
            header, chunks = line[1:], []
        else:
            chunks.append(line.strip())
    if header:
        prots.append((header, "".join(chunks)))

    best = {}
    unmapped, skipped_lq, skipped_nonstd = 0, 0, 0
    for head, seq in prots:
        acc = head.split()[0]
        product = re.sub(r"\s*\[.*?\]\s*$", "", head.split(" ", 1)[1] if " " in head else "")
        product = re.sub(r"\s+isoform\s+X?\d+$", "", product).strip()
        if product.upper().startswith("LOW QUALITY PROTEIN:"):
            skipped_lq += 1
            continue
        seq_up = seq.upper()
        if NONSTANDARD_AA.search(seq_up):
            skipped_nonstd += 1
            continue
        m = meta.get(acc)
        if not m or not m["gene_id"]:
            unmapped += 1
            continue
        gid = m["gene_id"]
        if gid not in best or len(seq_up) > len(best[gid]["seq"]):
            best[gid] = {"protein_id": acc, "gene_id": gid, "symbol": m["symbol"],
                         "chrom": m["chrom"], "product": product, "seq": seq_up}
    print(f"  {len(prots):,} RefSeq proteins -> {len(best):,} genes"
          + (f" ({unmapped} unmapped, {skipped_lq} low-quality, {skipped_nonstd} non-standard AA)"
             if (unmapped or skipped_lq or skipped_nonstd) else ""))
    return best


def build_host(viral_rows):
    panel_cfg = yaml.safe_load((DATA / "host_panel.yaml").read_text())
    best = gigas_proteome()

    # Match each axis on product keywords and on gene symbols appearing as words.
    # Length gate: a panel member has to be a co-folding construct. Anything over
    # HOST_MAX_LEN (default 900 aa, since 900 + median viral 310 <= 1400) is held
    # back for Merizo domain splitting in phase 2 and re-enters as domains; pair-level
    # token caps (COFOLD_MAX_TOKENS) are enforced in 02_pair_design.py.
    matched, oversize = {}, {}
    for axis in panel_cfg["axes"]:
        pats = [re.compile(re.escape(k), re.I) for k in axis.get("keywords", [])]
        syms = {s.upper() for s in axis.get("symbols", [])}
        for gid, rec in best.items():
            product, seq = rec["product"], rec["seq"]
            if len(seq) < 40:
                continue
            hit = any(p.search(product) for p in pats)
            if not hit:
                words = set(re.findall(r"[A-Za-z][A-Za-z0-9]+", product.upper()))
                words.add((rec["symbol"] or "").upper())
                hit = bool(words & syms)
            if not hit:
                continue
            target = matched if len(seq) <= HOST_MAX_LEN else oversize
            e = target.setdefault(gid, {
                "protein_id": rec["protein_id"], "gene_id": gid, "symbol": rec["symbol"],
                "product": product, "length_aa": len(seq), "axes": [], "seq": seq,
            })
            if axis["id"] not in e["axes"]:
                e["axes"].append(axis["id"])

    # Remember every gene that matched any axis BEFORE capping, so capped-out panel
    # genes are never leaked into the random background arm R1.
    all_axis_gids = set(matched) | set(oversize)
    all_matched_axes = {gid: list(r["axes"]) for gid, r in matched.items()}

    # Cap each axis. Without a cap the ubiquitin axis alone matches hundreds of genes
    # and takes over the panel. Because >99% of M. gigas RefSeq symbols are LOC...,
    # prioritize genes matching a named symbol in EITHER symbol or product text, then
    # shuffle the rest deterministically. Capped-out genes stay in host_panel_table.tsv
    # with in_screen=0 so the full match set remains auditable.
    rng_cap = __import__("random").Random(panel_cfg["background"]["seed"])
    for axis in panel_cfg["axes"]:
        aid, cap = axis["id"], axis.get("max_members")
        if not cap:
            continue
        syms = {s.upper() for s in axis.get("symbols", [])}
        members = [r for r in matched.values() if aid in r["axes"]]
        if len(members) <= cap:
            continue

        def has_named_sym(rec):
            words = set(re.findall(r"[A-Za-z][A-Za-z0-9]+", rec["product"].upper()))
            words.add((rec["symbol"] or "").upper())
            return bool(words & syms)

        named = [r for r in members if has_named_sym(r)]
        rest = [r for r in members if r not in named]
        rng_cap.shuffle(named)
        rng_cap.shuffle(rest)
        keep = {id(r) for r in (named + rest)[:cap]}
        for r in members:
            if id(r) not in keep:
                r["axes"] = [a for a in r["axes"] if a != aid]

    capped_out = []
    for gid in list(matched):
        if not matched[gid]["axes"]:
            rec = matched.pop(gid)
            rec["axes"] = all_matched_axes[gid]
            capped_out.append(rec)

    panel = sorted(matched.values(), key=lambda r: (r["axes"][0], -r["length_aa"]))
    capped_out.sort(key=lambda r: (r["axes"][0], -r["length_aa"]))
    held = sorted(oversize.values(), key=lambda r: -r["length_aa"])

    # Random background: genes in NO axis (excluding capped-out panel genes as well),
    # drawn once as a fixed grid so alignment cost is paid per chain.
    import random
    rng = random.Random(panel_cfg["background"]["seed"])
    pool = [r for gid, r in best.items()
            if gid not in all_axis_gids and 40 <= len(r["seq"]) <= HOST_MAX_LEN]
    bg = rng.sample(pool, min(panel_cfg["background"]["host_chains"], len(pool)))

    def write_faa(path, records):
        with open(path, "w") as fh:
            for r in records:
                fh.write(f">{r['protein_id']} {r['product']} gene={r['gene_id']}\n")
                for i in range(0, len(r["seq"]), 60):
                    fh.write(r["seq"][i:i + 60] + "\n")

    write_faa(OUT / "host_panel.faa", panel)
    write_faa(OUT / "host_background.faa", bg)
    write_faa(OUT / "host_panel_oversize.faa", held)

    with open(OUT / "host_panel_table.tsv", "w") as fh:
        fh.write("protein_id\tgene_id\tsymbol\tproduct\tlength_aa\taxes\theld_for_domains\tin_screen\n")
        for r, held_flag, in_scr in (
            [(x, 0, 1) for x in panel]
            + [(x, 0, 0) for x in capped_out]
            + [(x, 1, 0) for x in held]
        ):
            fh.write(f"{r['protein_id']}\t{r['gene_id']}\t{r['symbol']}\t{r['product']}\t"
                     f"{r['length_aa']}\t{','.join(r['axes'])}\t{held_flag}\t{in_scr}\n")

    per_axis, per_axis_held = Counter(), Counter()
    for r in panel:
        for a in r["axes"]:
            per_axis[a] += 1
    for r in held:
        for a in r["axes"]:
            per_axis_held[a] += 1

    axis_rows = [{
        "id": a["id"], "label": a["label"],
        "n": per_axis.get(a["id"], 0), "held": per_axis_held.get(a["id"], 0),
        "why": " ".join(str(a.get("why", "")).split()),
        "example": next((r["product"] for r in panel if a["id"] in r["axes"]), ""),
    } for a in panel_cfg["axes"]]

    print(f"  host panel: {len(panel):,} foldable + {len(held):,} held for domain splitting"
          f" across {len(axis_rows)} axes")
    return panel, axis_rows, bg, len(best), held


# ---------------------------------------------------------------------- main

def main():
    print("Phase 0: OsHV-1")
    viral, n_cds = build_viral()
    print("Phase 0: Magallana gigas")
    panel, axis_rows, bg, n_host_genes, held = build_host(viral)

    lens = sorted(r["length_aa"] for r in viral)
    bins = [(0, 100), (100, 200), (200, 300), (300, 500), (500, 800), (800, 1200), (1200, 4000)]

    def lab(lo, hi):
        f = lambda n: str(n) if n < 1000 else f"{n/1000:g}k"
        return f"{f(lo)}+" if hi >= 4000 else f"{f(lo)}-{f(hi)}"

    summary = {
        "oshv1_accession": OSHV1,
        "oshv1_cds_features": n_cds,
        "oshv1_unique_proteins": len(viral),
        "oshv1_repeat_collapsed": n_cds - len(viral),
        "oshv1_unannotated": sum(r["unannotated"] for r in viral),
        "oshv1_max_len_aa": max(lens),
        "oshv1_median_len_aa": lens[len(lens) // 2],
        "oshv1_needs_domain_split": sum(r["needs_domain_split"] for r in viral),
        "gigas_accession": GIGAS,
        "gigas_genes": n_host_genes,
        "host_panel_proteins": len(panel),
        "host_panel_held_for_domains": len(held),
        "host_background_chains": len(bg),
        "host_axes": len(axis_rows),
        "naive_all_vs_all_pairs": len(viral) * n_host_genes,
        "panel_pairs_before_fold_matching": len(viral) * len(panel),
    }

    viral_hist = [{"label": lab(lo, hi), "lo": lo, "hi": hi,
                   "total": sum(1 for L in lens if lo <= L < hi),
                   "split": sum(1 for r in viral if lo <= r["length_aa"] < hi and r["needs_domain_split"])}
                  for lo, hi in bins]

    (OUT / "triage_summary.json").write_text(json.dumps({
        "summary": summary,
        "viral_length_hist": viral_hist,
        "axes": axis_rows,
        "longest_viral": [{k: r[k] for k in
                           ("protein_id", "orf", "length_aa", "copies", "strand", "needs_domain_split")}
                          for r in sorted(viral, key=lambda r: -r["length_aa"])[:12]],
        "repeat_pairs": [{k: r[k] for k in ("protein_id", "orf", "length_aa", "copies")}
                         for r in viral if r["copies"] > 1],
    }, indent=1) + "\n")

    print(f"\nwrote {OUT.relative_to(REPO)}/")
    print(f"  {summary['oshv1_unique_proteins']} viral x {summary['host_panel_proteins']} panel "
          f"= {summary['panel_pairs_before_fold_matching']:,} candidate pairs "
          f"(all-vs-all would be {summary['naive_all_vs_all_pairs']:,})")
    print("  phase 2 cuts this again by fold-family matching; phase 3 designs the arms "
          "and phase 4 builds one alignment per unique chain.")


if __name__ == "__main__":
    main()
