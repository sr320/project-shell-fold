#!/usr/bin/env python3
"""Build site/data.json, the data behind the GitHub Pages dashboard (site/index.html).

Nothing on the page is typed in by hand; it is assembled from:

* data/phases.yaml              where each phase stands, and open decisions
* data/host_panel.yaml          the declared host axes, with the reason for each
* config/tillicum.env           account, partitions, thresholds, GPU budget
* results/phase0_triage/        triage summary, when present locally
* metadata/phase0_snapshot.json committed snapshot of the above, so CI can build
                                without the gitignored results/ tree
* results/ or gannet            phase 1-6 outputs as they appear
* metadata/results_snapshot/    committed copies of the small tables
* NCBI (live)                   whether both reference records are still public

Run from the repo root:  python3 scripts/build_dashboard.py
"""
import csv
import gzip
import io
import json
import re
import subprocess
import urllib.error
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
REPO_URL = "https://github.com/sr320/project-shell-fold"
SNAPSHOT = REPO / "metadata" / "phase0_snapshot.json"
RESULTS_SNAPSHOT = REPO / "metadata" / "results_snapshot"
UA = {"User-Agent": "shell-fold-dashboard"}

ARM_LABELS = {
    "F1": "Fold-matched",
    "F2": "Axis-matched",
    "R1": "Random grid",
    "R2": "Random panel sample",
    "C": "Shuffled control",
    "P": "Positive control",
}

GANNET_DOWN = []
SERVED_FROM = set()


def get(url, timeout=30):
    try:
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        return "" if e.code == 404 else None
    except Exception:
        return None


def tsv_rows(text):
    return list(csv.DictReader(io.StringIO(text), delimiter="\t")) if text else []


def num(x, default=0.0):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return default
    return default if v != v else v  # NaN


def has_columns(text, required):
    """True when `text` is a TSV whose header carries every required column.

    A web server can answer 200 with an error page; without this check that page
    would be parsed as a table and its lines counted as results.
    """
    if not text:
        return False
    if not required:
        return True
    header = text.split("\n", 1)[0].rstrip("\r").split("\t")
    return all(c in header for c in required)


def base_id(protein_id):
    """YP_024638.1_merizo_v2 -> YP_024638.1: a Merizo domain belongs to its protein."""
    return (protein_id or "").split("_merizo")[0]


def read_env(path):
    out = {}
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        m = re.match(r'\s*export\s+([A-Z0-9_]+)="?([^"#]*)"?', line)
        if m:
            out[m.group(1)] = m.group(2).strip()
    return out


def read_snapshot(rel_path):
    snap = RESULTS_SNAPSHOT / Path(rel_path).relative_to("results")
    if snap.exists():
        return snap.read_text()
    gz = snap.with_name(snap.name + ".gz")
    if gz.exists():
        return gzip.decompress(gz.read_bytes()).decode("utf-8", "replace")
    return None


def find_output(rel_path, gannet_base, required=()):
    """Text of a pipeline output: local results/, then gannet, then committed snapshot.

    `required` names the columns a TSV must carry to be believed; a source that
    answers without them is skipped rather than parsed.
    """
    local = REPO / rel_path
    snap = read_snapshot(rel_path)
    if local.exists():
        text = local.read_text()
        if snap is not None and snap != text:
            # CI has no results/ tree and publishes the snapshot, so a difference
            # here means the public page will not match this local build.
            print(f"  warning: {rel_path} differs from its committed snapshot; "
                  "run scripts/sync_to_gannet.py before pushing")
        if has_columns(text, required):
            SERVED_FROM.add("local")
            return text, "local"
        print(f"  warning: local {rel_path} lacks columns {list(required)}; ignored")
    if gannet_base:
        text = get(f"{gannet_base}/{rel_path}")
        if text is None:
            GANNET_DOWN.append(rel_path)
        elif has_columns(text, required):
            SERVED_FROM.add("gannet")
            return text, "gannet"
        elif text:
            print(f"  warning: gannet {rel_path} is not the expected table; ignored")
    if snap and has_columns(snap, required):
        SERVED_FROM.add("snapshot")
        return snap, "snapshot"
    return "", "missing"


def build_phase0():
    path = REPO / "results" / "phase0_triage" / "triage_summary.json"
    if not path.exists():
        if SNAPSHOT.exists():
            snap = json.loads(SNAPSHOT.read_text())
            snap["from_snapshot"] = True
            return snap
        return None
    data = json.loads(path.read_text())
    data["from_snapshot"] = False
    return data


def build_downstream(gannet_base, env):
    """Phase 1-6 outputs, as far as they exist anywhere."""
    out = {"fold": None, "foldseek": None, "sizing": None,
           "campaign": None, "calibration": None, "priming": None}

    # Phase 1: monomer confidence over the viral proteome.
    text, where = find_output("results/phase1_fold/viral_plddt.tsv", gannet_base,
                              required=("protein_id", "mean_plddt"))
    # A row with no usable pLDDT is left out, not counted as zero.
    rows = [r for r in tsv_rows(text) if num(r.get("mean_plddt"), None) is not None]
    if rows:
        plddt = [num(r.get("mean_plddt")) for r in rows]
        cutoff = num(env.get("ESMFOLD_PLDDT_CUTOFF"), 75.0)
        bands = [("90 and above, very high", 90, 101), ("70-90 confident", 70, 90),
                 ("50-70 low", 50, 70), ("under 50, very low", 0, 50)]
        out["fold"] = {
            "where": where, "n": len(rows),
            "mean": round(sum(plddt) / len(plddt), 1),
            "above_cutoff": sum(p >= cutoff for p in plddt),
            "cutoff": cutoff,
            "best": round(max(plddt), 1),
            "bands": [{"label": lab, "n": sum(lo <= p < hi for p in plddt)}
                      for lab, lo, hi in bands],
        }

        # Phase 1B: which monomers had an alignment worth re-folding against, and
        # which of those earned the swap. Both tables are small and either may be
        # absent before 1B has run, which is not an error.
        sel, _ = find_output("results/phase1_fold/af2_msa_selection.tsv", gannet_base,
                             required=("chain_id", "decision"))
        prom, _ = find_output("results/phase1_fold/af2_promotion.tsv", gannet_base,
                              required=("protein_id", "decision"))
        sel_rows, prom_rows = tsv_rows(sel), tsv_rows(prom)
        if sel_rows or prom_rows:
            out["fold"]["af2"] = {
                "scanned": len(sel_rows) or None,
                "msa_backed": sum(r.get("decision") == "selected" for r in sel_rows),
                "promoted": sum((r.get("decision") or "").startswith("promoted")
                                for r in prom_rows),
                "kept": sum(r.get("decision") == "kept_esmfold" for r in prom_rows),
            }

    # Phase 2: fold-family calls per viral protein.
    text, where = find_output("results/phase2_foldseek/viral_fold_calls.tsv", gannet_base,
                              required=("protein_id", "fold_family", "evidence"))
    rows = tsv_rows(text)
    if rows:
        # Domain rows carry no ORF of their own; borrow it from the parent protein,
        # first from full-length rows here and then from the phase 0 triage table.
        orf_of = {r["protein_id"]: r["orf"] for r in rows if r.get("orf")}
        tri, _ = find_output("results/phase0_triage/oshv1_triage_table.tsv", gannet_base,
                             required=("protein_id", "orf"))
        for r in tsv_rows(tri):
            if r.get("protein_id") and r.get("orf"):
                orf_of.setdefault(r["protein_id"], r["orf"])
        fams = Counter(r.get("fold_family", "") or "unassigned" for r in rows)
        dbs = Counter(r.get("source_db", "") for r in rows if r.get("source_db"))
        # BFVD contains OsHV-1's own UniProt entries, so some "calls" are the
        # protein matching itself at ~100% identity. Those are annotation
        # transfer, not remote structural homology: report them apart.
        remote = [r for r in rows if r.get("evidence") == "remote"]
        rem_fams = Counter(r.get("fold_family", "") or "unassigned" for r in remote)
        out["foldseek"] = {
            "where": where,
            # A protein can be called twice: once full-length and once through a
            # Merizo domain, whose id carries a "_merizo_v2..." suffix. Counting
            # raw ids reports 45 proteins where there are 25.
            "viral_proteins_called": len({base_id(r.get("protein_id")) for r in rows}),
            "n_calls": len(rows),
            # Each family split into remote and self, so the chart can lead with
            # the remote count instead of a total that self-matches inflate.
            "families": [{"label": k, "n": v, "remote": rem_fams.get(k, 0),
                          "self": v - rem_fams.get(k, 0)}
                         for k, v in sorted(fams.items(),
                                            key=lambda kv: (-rem_fams.get(kv[0], 0), -kv[1]))],
            "self_matches": len(rows) - len(remote),
            "remote_matches": len(remote),
            "remote_proteins": len({base_id(r.get("protein_id")) for r in remote}),
            "remote_families": [{"label": k, "n": v} for k, v in rem_fams.most_common()],
            "by_db": [{"label": k, "n": v} for k, v in dbs.most_common()],
            # Every call, remote matches first and then by TM-score: the page
            # decides how many to show, and never depends on the file's order.
            "calls": [{
                "protein_id": base_id(r.get("protein_id")),
                "is_domain": "_merizo" in (r.get("protein_id") or ""),
                "orf": r.get("orf") or orf_of.get(base_id(r.get("protein_id")), ""),
                "evidence": r.get("evidence", ""),
                "fold_family": r.get("fold_family", ""), "source_db": r.get("source_db", ""),
                "alntmscore": num(r.get("alntmscore")), "prob": num(r.get("prob")),
                "fident": num(r.get("fident")), "target_header": r.get("target_header", ""),
            } for r in sorted(rows, key=lambda r: (r.get("evidence") != "remote",
                                                   -num(r.get("alntmscore"))))],
        }

    # Phase 3: measured cost model and the campaign it allows.
    text, where = find_output("results/phase3_sizing/campaign_sizing.tsv", gannet_base,
                              required=("arm", "pairs", "gpu_hours"))
    rows = tsv_rows(text)
    if rows:
        out["sizing"] = {
            "where": where,
            "arms": [{
                "arm": r.get("arm", ""), "label": ARM_LABELS.get(r.get("arm", ""), r.get("arm", "")),
                "definition": r.get("definition", ""),
                "pairs": int(num(r.get("pairs"))), "gpu_hours": num(r.get("gpu_hours")),
                "mean_tokens": num(r.get("mean_tokens")),
            } for r in rows],
        }
        out["sizing"]["total_pairs"] = sum(a["pairs"] for a in out["sizing"]["arms"])
        out["sizing"]["total_gpu_hours"] = round(sum(a["gpu_hours"] for a in out["sizing"]["arms"]), 1)
        # Whether these hours were measured or assumed. A sizing table built on the
        # provisional model must not be shown as if a benchmark produced it.
        cm, _ = find_output("results/phase3_sizing/cost_model.json", gannet_base)
        try:
            out["sizing"]["measured"] = bool(json.loads(cm).get("measured")) if cm else False
        except ValueError:
            out["sizing"]["measured"] = False

    # Phase 4/5: arm-wise hit rates.
    text, where = find_output("results/phase5_calls/arm_rates.tsv", gannet_base,
                              required=("arm", "pairs", "hits"))
    rows = tsv_rows(text)
    if rows:
        out["campaign"] = {
            "where": where,
            "arms": [{
                "arm": r.get("arm", ""), "label": ARM_LABELS.get(r.get("arm", ""), r.get("arm", "")),
                "pairs": int(num(r.get("pairs"))), "hits": int(num(r.get("hits"))),
                "rate": num(r.get("rate_pct")),
                "ci_lo": num(r.get("ci_lo")), "ci_hi": num(r.get("ci_hi")),
            } for r in rows],
        }

    # Phase 5: the calibration table that set the thresholds.
    text, where = find_output("results/phase5_calls/calibration.tsv", gannet_base,
                              required=("metric",))
    rows = tsv_rows(text)
    if rows:
        out["calibration"] = {
            "where": where,
            "rows": [{
                "metric": r.get("metric", ""),
                "auroc_random": num(r.get("auroc_vs_depth_matched_random")),
                "auroc_shuffled": num(r.get("auroc_vs_shuffled")),
                "threshold": r.get("threshold_at_5pct_fpr", ""),
                "sensitivity": num(r.get("sensitivity")),
                "used_in_call": (r.get("used_in_call", "") or "").strip().lower() in ("1", "true", "yes"),
            } for r in rows],
        }

    # Phase 6: ranked priming targets.
    text, where = find_output("results/phase6_priming/priming_targets.tsv", gannet_base,
                              required=("viral_protein_id", "host_protein_id"))
    rows = tsv_rows(text)
    if rows:
        out["priming"] = {
            "where": where, "n": len(rows),
            # A table with no pae_metric column is the OLD format, whose best_ipsae
            # column actually held pdockq2. Defaulting to "ipSAE" would restate exactly
            # the mislabel this column was added to remove, so stay neutral.
            "pae_metric": rows[0].get("pae_metric") or "PAE metric",
            "top": [{
                "rank": i,
                "viral_protein": r.get("viral_protein_id", ""), "orf": r.get("orf", ""),
                "viral_label": r.get("viral_label", ""),
                "replicate_seeds": r.get("replicate_seeds", ""),
                "host_protein": r.get("host_protein_id", ""),
                "host_product": r.get("host_product", ""),
                "axis": r.get("axis", ""),
                "direction": r.get("direction", ""),
                # `or`, not get's default: a present-but-empty best_pae must still
                # fall back rather than become 0.0 and render as a measurement.
                "pae_value": num(r.get("best_pae") or r.get("best_ipsae"), None),
                "if_plddt": num(r.get("best_if_plddt")),
                # None, not 0.0: an unreplicated pair rendered as "0%" would read as
                # "failed every seed", the opposite of what is true.
                "seed_stable": num(r.get("seed_stable_pct"), None),
                "primable": r.get("primable", ""),
                "hypothesis": r.get("priming_hypothesis", ""),
            } for i, r in enumerate(rows[:20], 1)],
        }

    out["gannet_reachable"] = not GANNET_DOWN
    return out


def check_sources(env):
    checked = []
    eu = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?retmode=json"
    oshv = env.get("OSHV1_ACCESSION", "NC_005881.2")
    text = get(f"{eu}&db=nuccore&term={oshv.split('.')[0]}")
    try:
        n = int(json.loads(text)["esearchresult"]["count"]) if text else None
    except (ValueError, KeyError, TypeError):
        n = None
    checked.append({"what": f"OsHV-1 reference {oshv}", "found": None if n is None else n > 0})

    gigas = env.get("GIGAS_ACCESSION", "GCF_963853765.1")
    text = get("https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/"
               f"{gigas}/dataset_report")
    ok = None
    if text is not None:
        try:
            ok = bool(json.loads(text).get("reports"))
        except ValueError:
            ok = None
    checked.append({"what": f"Pacific oyster assembly {gigas}", "found": ok})

    text = get("https://bfvd.steineggerlab.workers.dev/", timeout=15)
    # get() returns "" for a 404 and None when the request itself failed.
    checked.append({"what": "BFVD viral fold database (phase 2 target)",
                    "found": None if text is None else bool(text)})
    return checked


def main():
    # klone ckpt is the primary target; tillicum.env is kept for the fallback values.
    env = read_env(REPO / "config" / "tillicum.env")
    env.update(read_env(REPO / "config" / "klone.env"))
    phases_cfg = yaml.safe_load((REPO / "data" / "phases.yaml").read_text())
    panel_cfg = yaml.safe_load((REPO / "data" / "host_panel.yaml").read_text())

    phases = phases_cfg.get("phases", [])

    phase0 = build_phase0()
    if phase0 and not phase0["from_snapshot"]:
        SNAPSHOT.parent.mkdir(parents=True, exist_ok=True)
        SNAPSHOT.write_text(json.dumps(
            {k: v for k, v in phase0.items() if k != "from_snapshot"}, indent=1) + "\n")

    gannet = (env.get("GANNET_URL") or "").rstrip("/")
    downstream = build_downstream(gannet, env)

    try:
        commit, commit_date = subprocess.run(
            ["git", "log", "-1", "--format=%h %cI"], cwd=REPO,
            capture_output=True, text=True, check=True).stdout.split()
    except Exception:
        commit, commit_date = "", ""

    s = (phase0 or {}).get("summary", {})
    planned = (downstream["sizing"] or {}).get("total_gpu_hours", 0)
    tasks = int(num(env.get("CKPT_ARRAY_TASKS"), 32))
    # Unique chains drive the MSA step, which is the project's critical path.
    chain_rows = tsv_rows(find_output("results/phase3_sizing/chain_registry.tsv", gannet)[0])
    msa_batch = int(num(env.get("MSA_BATCH"), 20))
    wall_hours = round(planned / max(1, tasks), 1) if planned else 0
    msa_hours = round(len(chain_rows) / max(1, msa_batch) * 0.5) if chain_rows else 0

    # Numbers the notes in data/phases.yaml may quote as {name}. They are filled in
    # here so the prose cannot drift from the tiles and tables beside it; a note
    # that names something not in this table stops the build.
    arms = {a["arm"]: a for a in (downstream["sizing"] or {}).get("arms", [])}
    fk, fd = downstream["foldseek"] or {}, downstream["fold"] or {}
    facts = {
        "viral_cds": s.get("oshv1_cds_features"),
        "viral_proteins": s.get("oshv1_unique_proteins"),
        "viral_repeat_copies": s.get("oshv1_repeat_collapsed"),
        "host_genes": s.get("gigas_genes"),
        "host_axes": s.get("host_axes"),
        "panel": s.get("host_panel_proteins"),
        "panel_held": s.get("host_panel_held_for_domains"),
        "structures": fd.get("n"),
        "mean_plddt": fd.get("mean"),
        "above_cutoff": fd.get("above_cutoff"),
        "best_plddt": fd.get("best"),
        "af2_msa_backed": (fd.get("af2") or {}).get("msa_backed"),
        "af2_promoted": (fd.get("af2") or {}).get("promoted"),
        "af2_kept": (fd.get("af2") or {}).get("kept"),
        "fold_calls": fk.get("n_calls"),
        "fold_called_proteins": fk.get("viral_proteins_called"),
        "fold_remote_calls": fk.get("remote_matches"),
        "fold_remote_proteins": fk.get("remote_proteins"),
        "fold_self_calls": fk.get("self_matches"),
        "arm_count": len(arms) or None,
        "total_pairs": (downstream["sizing"] or {}).get("total_pairs"),
        "gpu_hours": round(planned) if planned else None,
        "wall_hours": wall_hours or None,
        "array_tasks": tasks,
        "f1_pairs": arms.get("F1", {}).get("pairs"),
        "positive_control_pairs": arms.get("P", {}).get("pairs"),
        "control_pct": (round(100 * sum(arms[k]["pairs"] for k in ("R1", "R2", "C", "P")
                                        if k in arms)
                              / max(1, sum(x["pairs"] for x in arms.values())))
                        if arms else None),
        "unique_chains": len(chain_rows) or None,
        "msa_hours": msa_hours or None,
    }
    facts = {k: ("not yet known" if v is None else f"{v:,}") for k, v in facts.items()}

    def fill(text, where):
        text = " ".join(str(text or "").split())
        try:
            return text.format_map(facts)
        except (KeyError, ValueError, IndexError) as e:
            raise SystemExit(f"data/phases.yaml, {where}: cannot fill {e!r}. "
                             f"Known names: {', '.join(sorted(facts))}")

    for p in phases:
        p["note"] = fill(p.get("note"), f"phase {p.get('id')} note")
        p["summary"] = fill(p.get("summary"), f"phase {p.get('id')} summary")
    decisions = [fill(d, f"open decision {i}")
                 for i, d in enumerate(phases_cfg.get("open_decisions", []), 1)]

    data = {
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "commit": commit,
        "commit_date": commit_date,
        "repo_url": REPO_URL,
        "gannet_url": gannet,
        "gannet_available": downstream["gannet_reachable"],
        # Where the tables on this build actually came from. The page links to
        # gannet only when something was read from it.
        "served_from": sorted(SERVED_FROM),
        "virus": "Ostreid herpesvirus 1",
        "host": "Magallana (Crassostrea) gigas",
        "oshv1_accession": env.get("OSHV1_ACCESSION", "NC_005881.2"),
        "gigas_accession": env.get("GIGAS_ACCESSION", "GCF_963853765.1"),
        "compute": {
            "cluster": "UW Hyak klone",
            "account": env.get("KLONE_ACCOUNT", "srlab"),
            "partition": env.get("CKPT_PARTITION", "ckpt-all"),
            "gpu": "NVIDIA A40 48 GB (ckpt, preemptible)",
            "gpu_alt": env.get("CKPT_GPU_ALT", ""),
            "boltz_version": env.get("BOLTZ_VERSION", ""),
            "preemptible": True,
            "array_tasks": tasks,
            "gpu_hours_planned": planned,
            "wall_hours_estimate": wall_hours,
            "unique_chains": len(chain_rows),
            "msa_hours_estimate": msa_hours,
            "call_ipsae_min": num(env.get("CALL_IPSAE_MIN"), None),
            "call_ifplddt_min": num(env.get("CALL_IFPLDDT_MIN"), None),
            "cofold_max_tokens": int(num(env.get("COFOLD_MAX_TOKENS"), 1400)),
            "plddt_cutoff": num(env.get("ESMFOLD_PLDDT_CUTOFF"), 75.0),
            "fallback_cluster": "UW Hyak Tillicum (gpu-h200, 100 free GPU-hours)",
        },
        "phases": phases,
        "open_decisions": decisions,
        "phase0": phase0,
        "axes_why": {a["id"]: " ".join(str(a.get("why", "")).split())
                     for a in panel_cfg.get("axes", [])},
        "fold": downstream["fold"],
        "foldseek": downstream["foldseek"],
        "sizing": downstream["sizing"],
        "campaign": downstream["campaign"],
        "calibration": downstream["calibration"],
        "priming": downstream["priming"],
        "sources": check_sources(env),
        "totals": {
            "viral_proteins": s.get("oshv1_unique_proteins", 0),
            "viral_unannotated": s.get("oshv1_unannotated", 0),
            "host_genes": s.get("gigas_genes", 0),
            "panel": s.get("host_panel_proteins", 0),
            "panel_held": s.get("host_panel_held_for_domains", 0),
            "all_vs_all": s.get("naive_all_vs_all_pairs", 0),
            "structures_done": (downstream["fold"] or {}).get("n", 0),
            "phases_done": sum(p["status"] == "done" for p in phases),
            "phases": len(phases),
            "in_progress": [p["title"] for p in phases if p["status"] == "in_progress"],
        },
    }

    out = REPO / "site" / "data.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {out.relative_to(REPO)}: {data['totals']['viral_proteins']} viral proteins, "
          f"{data['totals']['panel']} panel genes, phase 0 "
          f"{'from snapshot' if (phase0 or {}).get('from_snapshot') else 'from results/'}, "
          f"{data['totals']['phases_done']} of {data['totals']['phases']} phases done")


if __name__ == "__main__":
    main()
