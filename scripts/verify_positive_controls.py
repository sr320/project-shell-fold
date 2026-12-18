#!/usr/bin/env python3
"""Find and VERIFY solved virus-host complexes to use as positive controls.

The P arm is the only one that says what a TRUE interface scores in this pipeline.
The shuffled and random arms can only say what noise looks like, and a threshold
needs both ends.

Why this is a script and not a hand-written list: deposit titles lie. PDB 3FPT is
titled as an Evasin-1/CCL3 complex but the deposit contains only Evasin-1. Taking a
title at face value would seed the one arm that defines "true" with a monomer, and
every threshold downstream would inherit that. So nothing here is trusted on its
name. Each candidate is opened through the RCSB data API and must satisfy, on the
deposit's own records:

  * an EXPERIMENTAL method -- computed-structure models are excluded, since a
    predicted structure cannot be evidence about what prediction scores;
  * at least two distinct PROTEIN entities (not DNA, RNA or ligand);
  * one entity from a VIRUS and one that is not, by source organism, so the pair is
    genuinely cross-species in the way the screen is;
  * both sequences present, and a combined length inside the token cap.

Anything failing is dropped WITH ITS REASON into the rejected file, so the exclusions
are auditable rather than invisible.

  python3 scripts/verify_positive_controls.py            # search, verify, write
  python3 scripts/verify_positive_controls.py --ids 3CL3,1JMA   # verify just these

Writes data/positive_controls.tsv and data/positive_controls.faa.
"""
import argparse
import json
import os
import re
import ssl
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
API = "https://data.rcsb.org/rest/v1/core"
UA = {"User-Agent": "shell-fold-controls"}
BOLTZ2_CUTOFF = "2023-06-01"
NONSTANDARD_AA = re.compile(r"[^ACDEFGHIKLMNPQRSTVWY]")

# Excluded host descriptions: antibodies/Fabs/nanobodies are not host immune signaling
# targets, and suicide-substrate inhibitors (p35, CrmA, serpins) rely on cleavage-trapped
# covalent intermediates that co-folding cannot represent.
EXCLUDE_DESC_RE = re.compile(
    r"\b(antibody|immunoglobulin|fab|fv|scfv|nanobody|vhh|heavy chain|light chain|"
    r"serpin|crma|early 35 kda|p35)\b",
    re.I,
)

# Searched per host axis, so the controls resemble the screen rather than being
# whatever complexes happened to come to mind: a viral immunomodulator bound to a
# host immune protein. The axis is recorded on each row that survives.
QUERIES = [
    ("irf_nfkb", "viral FLIP IKK NEMO complex"),
    ("irf_nfkb", "viral inhibitor NF-kappaB host complex"),
    ("traf_tnf", "herpesvirus glycoprotein D HVEM receptor complex"),
    ("entry_adhesion", "herpesvirus glycoprotein nectin receptor complex"),
    ("recognition", "viral immunoevasin MHC class I receptor complex"),
    ("recognition", "viral chemokine binding protein complex"),
    ("recognition", "cytomegalovirus natural killer receptor ligand complex"),
    ("apoptosis", "viral Bcl-2 host complex"),
    ("apoptosis", "viral inhibitor apoptosis host complex"),
    ("ubiquitin", "viral ubiquitin ligase host substrate complex"),
    ("autophagy", "viral Bcl-2 Beclin complex"),
    ("chaperone", "viral protein Hsp70 Hsp90 chaperone complex"),
    ("dna_sensing", "viral inhibitor cGAS STING complex"),
    ("dna_sensing", "viral antagonist interferon signalling complex"),
    ("antiviral_effector", "viral protein host antiviral effector complex"),
]

# Candidates nominated by name rather than by search. Full-text search misses good
# entries -- 3CL3 (KSHV vFLIP bound to human NEMO) is a clean two-domain complex on
# the NF-kB axis and no query above surfaced it.
#
# These are NOT trusted any more than search hits. Each goes through inspect() and is
# dropped, with its reason recorded, if the deposit does not hold up.
SEED_IDS = [
    ("irf_nfkb", "3CL3"),      # KSHV vFLIP : human IKK-gamma/NEMO
    ("traf_tnf", "1JMA"),      # HSV-1 gD : human HVEM
    ("recognition", "3D2U"),   # HCMV UL18 : human B2M
    ("ubiquitin", "2B5L"),     # SV5 V : human DDB1
]

VIRUS_WORDS = ("virus", "viral", "viridae", "phage", "virinae")

# Both partners must clear this to count as a folded chain rather than a bound
# peptide. See the note in inspect() -- without it, the length sort actively
# selects epitope and BH3-peptide deposits.
MIN_CHAIN_AA = 50

# OsHV-1 is a herpesvirus, so herpesvirus complexes are the closest analogue to what
# the screen is actually folding. Preferred, not required: breadth across host axes
# matters more than any single family.
HERPES_WORDS = ("herpes", "herpesvirus")


CA_CANDIDATES = [
    "/opt/homebrew/etc/ca-certificates/cert.pem",
    "/usr/local/etc/openssl@3/cert.pem",
    "/usr/local/etc/openssl/cert.pem",
    "/etc/ssl/cert.pem",
    "/etc/ssl/certs/ca-certificates.crt",
]


def ctx():
    """Pick a CA bundle that actually validates RCSB, rather than assuming one.

    This machine's default python is an old Anaconda whose bundled certifi predates
    the root RCSB now chains to, so both the default context and certifi fail with
    CERTIFICATE_VERIFY_FAILED -- while NCBI, on an older chain, still validates,
    which is why phase 0 never hit this. Rather than hard-code an interpreter, probe
    the usual bundles and keep the first that works. Verification is never disabled:
    if none works, the script says so and stops.
    """
    tried = []
    opts = []
    try:
        import certifi
        opts.append(certifi.where())
    except ImportError:
        pass
    opts += CA_CANDIDATES

    for cafile in [None] + opts:
        try:
            c = (ssl.create_default_context() if cafile is None
                 else ssl.create_default_context(cafile=cafile))
        except Exception:
            continue
        try:
            req = urllib.request.Request(f"{API}/entry/3CL3", headers=UA)
            urllib.request.urlopen(req, timeout=30, context=c).read(64)
            return c
        except urllib.error.HTTPError:
            return c                      # reached the server; TLS is fine
        except Exception as e:
            tried.append(f"{cafile or 'system default'}: {type(e).__name__}")

    sys.exit("No usable CA bundle could validate data.rcsb.org:\n  "
             + "\n  ".join(tried)
             + "\nTry a newer interpreter (e.g. /usr/bin/python3), or "
               "`pip install --upgrade certifi`.")


CTX = None


def get_ctx():
    global CTX
    if CTX is None:
        CTX = ctx()
    return CTX


def fetch(url, payload=None, tries=3):
    data = json.dumps(payload).encode() if payload is not None else None
    hdrs = dict(UA)
    if data:
        hdrs["Content-Type"] = "application/json"
    c = get_ctx()
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=hdrs)
            with urllib.request.urlopen(req, timeout=60, context=c) as r:
                body = r.read().decode().strip()
                return json.loads(body) if body else None
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if i == tries - 1:
                raise
        except Exception:
            if i == tries - 1:
                raise
        time.sleep(2 * (i + 1))
    return None


def search(text, rows=8, after_date=None):
    """Entries matching `text` that hold at least two protein entities."""
    nodes = [
        {"type": "terminal", "service": "full_text",
         "parameters": {"value": text}},
        {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_entry_info.polymer_entity_count_protein",
            "operator": "greater_or_equal", "value": 2}},
    ]
    if after_date:
        nodes.append({"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_accession_info.initial_release_date",
            "operator": "greater", "value": after_date}})
    q = {
        "query": {"type": "group", "logical_operator": "and", "nodes": nodes},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": rows}},
    }
    try:
        res = fetch(SEARCH, q)
    except Exception as e:
        print(f"  search failed for {text!r}: {e}", file=sys.stderr)
        return []
    return [h["identifier"] for h in (res or {}).get("result_set", [])]


def is_viral(names):
    return any(any(w in (n or "").lower() for w in VIRUS_WORDS) for n in names)


def inspect(pdb_id, cap):
    """Open one deposit and decide. Returns (row, None) or (None, reason)."""
    entry = fetch(f"{API}/entry/{pdb_id}")
    if not entry:
        return None, "entry not found"

    methods = [m.get("method", "") for m in entry.get("exptl", [])]
    if not methods:
        return None, "no experimental method (computed model?)"
    if any("COMPUTATIONAL" in m.upper() for m in methods):
        return None, f"computed structure model ({'/'.join(methods)})"

    rel_date = ((entry.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]

    ids = (entry.get("rcsb_entry_container_identifiers", {})
                .get("polymer_entity_ids") or [])
    if len(ids) < 2:
        return None, f"only {len(ids)} polymer entity in the deposit"
    if len(ids) > 6:
        return None, f"{len(ids)} polymer entities (large multi-subunit complex)"

    ents = []
    for eid in ids:
        p = fetch(f"{API}/polymer_entity/{pdb_id}/{eid}")
        if not p:
            continue
        poly = p.get("entity_poly", {})
        if poly.get("rcsb_entity_polymer_type") != "Protein":
            continue
        seq = (poly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", "").strip().upper()
        if not seq or NONSTANDARD_AA.search(seq):
            continue
        desc = (p.get("rcsb_polymer_entity", {}).get("pdbx_description") or "")[:70]
        if EXCLUDE_DESC_RE.search(desc):
            return None, f"excluded entity class ({desc})"
        orgs = [o.get("scientific_name") for o in p.get("rcsb_entity_source_organism", [])]
        ents.append({
            "eid": eid,
            "desc": desc,
            "seq": seq,
            "len": len(seq),
            "orgs": orgs,
            "viral": is_viral(orgs),
        })

    if len(ents) < 2:
        return None, f"only {len(ents)} canonical protein entity with a sequence"
    if len(ents) > 3:
        return None, f"{len(ents)} protein entities (multi-subunit complex; pairwise contact unverified)"

    viral = [e for e in ents if e["viral"]]
    host = [e for e in ents if not e["viral"]
            and not any("synthetic" in (o or "").lower() for o in e["orgs"])]
    if not viral:
        return None, f"no viral entity (organisms: {[o for e in ents for o in e['orgs']]})"
    if not host:
        return None, "every entity is viral; no host partner"

    # Both partners must be real folded chains, not peptide fragments. Many deposits
    # of a "complex" are a protein bound to a 3-20 residue epitope or BH3 peptide;
    # folding a 9-mer against a 300-mer is a peptide-binding event, not the kind of
    # two-domain interface this screen looks for, and calibrating "true interface" on
    # one would set the threshold against the wrong thing entirely. This floor is
    # load-bearing: without it, sorting by combined length selects PRECISELY these.
    v_ok = [e for e in viral if e["len"] >= MIN_CHAIN_AA]
    h_ok = [e for e in host if e["len"] >= MIN_CHAIN_AA]
    if not v_ok or not h_ok:
        shortest = min(e["len"] for e in (viral + host))
        return None, (f"a partner is only {shortest} aa; under the {MIN_CHAIN_AA} aa "
                      "floor this is a peptide, not a folded chain")

    # Smallest qualifying pair, to stay inside the token cap.
    v = min(v_ok, key=lambda e: e["len"])
    h = min(h_ok, key=lambda e: e["len"])
    total = v["len"] + h["len"]
    if total > cap:
        return None, f"combined {total} aa over the {cap} cap"

    return {
        "pdb_id": pdb_id,
        "chain_a_id": f"PC_{pdb_id}_{v['eid']}",
        "chain_a_len": v["len"],
        "chain_b_id": f"PC_{pdb_id}_{h['eid']}",
        "chain_b_len": h["len"],
        "viral_organism": "; ".join(x for x in v["orgs"] if x) or "?",
        "host_organism": "; ".join(x for x in h["orgs"] if x) or "?",
        "method": "/".join(methods),
        "release_date": rel_date,
        "post_boltz2_cutoff": "1" if (rel_date and rel_date > BOLTZ2_CUTOFF) else "0",
        "description": f"{v['desc']} + {h['desc']}",
        "verified_both_chains": "1",
        "_herpes": any(w in (v["orgs"][0] or "").lower() if v["orgs"] else False
                       for w in HERPES_WORDS),
        "_vseq": v["seq"],
        "_hseq": h["seq"],
        "_vdesc": re.sub(r"[^a-z0-9]+", " ", v["desc"].lower()).strip(),
        "_hdesc": re.sub(r"[^a-z0-9]+", " ", h["desc"].lower()).strip(),
        "_seqs": {f"PC_{pdb_id}_{v['eid']}": v["seq"],
                  f"PC_{pdb_id}_{h['eid']}": h["seq"]},
    }, None


def kmer_jaccard(a, b, k=5):
    sa = {a[i:i + k] for i in range(max(0, len(a) - k + 1))}
    sb = {b[i:i + k] for i in range(max(0, len(b) - k + 1))}
    if not sa or not sb:
        return 0.0
    return len(sa & sb) / len(sa | sb)


def is_redundant_complex(r, kept):
    """Detect re-refinements, point mutants, and orthologous copies of the same complex."""
    for prev in kept:
        # High sequence overlap on BOTH partners (catches point mutants & N-term truncations)
        if kmer_jaccard(r["_vseq"], prev["_vseq"]) >= 0.35 and kmer_jaccard(r["_hseq"], prev["_hseq"]) >= 0.35:
            return True
        # Orthologous copies of the exact same receptor-ligand complex (e.g. HSV-1/BoHV-1/SuHV-1 gD:Nectin-1)
        if ("glycoprotein d" in r["_vdesc"] or r["_vdesc"] == "gd") and ("glycoprotein d" in prev["_vdesc"] or prev["_vdesc"] == "gd"):
            if ("nectin" in r["_hdesc"] or "poliovirus receptor related" in r["_hdesc"]) and (
                "nectin" in prev["_hdesc"] or "poliovirus receptor related" in prev["_hdesc"]
            ):
                return True
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", default="", help="comma-separated PDB IDs; skips the search")
    ap.add_argument("--max", type=int, default=40, help="how many controls to keep")
    a = ap.parse_args()
    cap = int(os.environ.get("COFOLD_MAX_TOKENS_RELAXED", 1800))

    if a.ids:
        cands = [(None, i.strip().upper()) for i in a.ids.split(",") if i.strip()]
    else:
        cands, seen = [], set()
        for axis, pid in SEED_IDS:
            if pid not in seen:
                seen.add(pid)
                cands.append((axis, pid))
        print(f"  {len(cands)} seeded by name (still verified like any other)\n")
        # First search post-Boltz-2-cutoff (>2023-06-01) deposits to reduce training leakage,
        # then broaden to all dates to fill axes with no recent structures.
        for axis, text in QUERIES:
            hits_new = search(text, rows=6, after_date=BOLTZ2_CUTOFF)
            hits_all = search(text, rows=6)
            hits = list(dict.fromkeys(hits_new + hits_all))
            print(f"  {len(hits):>2} hits ({len(hits_new)} post-{BOLTZ2_CUTOFF})  {axis:<18} {text}")
            for h in hits:
                if h not in seen:
                    seen.add(h)
                    cands.append((axis, h))
            time.sleep(0.4)
        print(f"\n{len(cands)} distinct candidates; opening each\n")

    rows, rejected = [], []
    for axis, pid in cands:
        try:
            row, why = inspect(pid, cap)
        except Exception as e:
            row, why = None, f"error: {e}"
        if row:
            row["axis"] = axis or ""
            rows.append(row)
            print(f"  KEEP   {pid}  {row['chain_a_len']:>4}+{row['chain_b_len']:<4} aa  "
                  f"{row['viral_organism'][:34]}")
        else:
            rejected.append((pid, why))
            print(f"  drop   {pid}  {why}")
        time.sleep(0.2)

    # Deduplicate: prioritize post-cutoff (non-memorized) structures first, then
    # herpesvirus complexes, then shorter combined length.
    deduped, dropped_dup = [], 0
    for r in sorted(rows, key=lambda r: (r["post_boltz2_cutoff"] != "1",
                                         not r["_herpes"],
                                         r["chain_a_len"] + r["chain_b_len"])):
        if is_redundant_complex(r, deduped):
            dropped_dup += 1
            rejected.append((r["pdb_id"], "redundant with a complex already kept"))
            continue
        deduped.append(r)
    rows = deduped[:a.max]
    if dropped_dup:
        print(f"\n  {dropped_dup} dropped as redundant complexes")

    cols = ["pdb_id", "axis", "chain_a_id", "chain_a_len", "chain_b_id", "chain_b_len",
            "viral_organism", "host_organism", "method", "release_date", "post_boltz2_cutoff",
            "description", "verified_both_chains"]
    header = (
        "# Positive controls: solved virus-host complexes, re-folded at identical settings.\n"
        "#\n"
        "# These are the only arm that says what a TRUE interface scores here. The negative\n"
        "# arms can only say what noise looks like, and a threshold needs both ends.\n"
        "#\n"
        "# GENERATED AND VERIFIED by scripts/verify_positive_controls.py against the RCSB\n"
        "# data API -- never from deposit titles, which lie (PDB 3FPT is titled as an\n"
        "# Evasin-1/CCL3 complex but contains only Evasin-1). Every row below was opened\n"
        "# and confirmed to be an experimental structure holding two protein entities, one\n"
        "# viral and one not, both with sequences, within the token cap.\n"
        "#\n"
        "# Sequences are in data/positive_controls.faa, keyed by chain_a_id/chain_b_id.\n"
        "# Set verified_both_chains to 0 to drop a row without deleting it.\n")
    with open(DATA / "positive_controls.tsv", "w") as fh:
        fh.write(header)
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    with open(DATA / "positive_controls.faa", "w") as fh:
        for r in rows:
            for cid, seq in r["_seqs"].items():
                fh.write(f">{cid} {r['pdb_id']}\n")
                for i in range(0, len(seq), 60):
                    fh.write(seq[i:i + 60] + "\n")

    with open(DATA / "positive_controls_rejected.tsv", "w") as fh:
        fh.write("# Candidates opened and REJECTED, with the reason. Kept so the\n"
                 "# exclusions are auditable rather than invisible.\n")
        fh.write("pdb_id\treason\n")
        for pid, why in rejected:
            fh.write(f"{pid}\t{why}\n")

    print(f"\n{len(rows)} verified controls -> data/positive_controls.tsv")
    print(f"{len(rejected)} rejected      -> data/positive_controls_rejected.tsv")
    if rows:
        axes = sorted({r["axis"] for r in rows if r["axis"]})
        print(f"axes covered: {', '.join(axes) if axes else '(none recorded)'}")
    else:
        print("NO CONTROLS VERIFIED. The campaign cannot be calibrated; do not submit it.")


if __name__ == "__main__":
    main()
