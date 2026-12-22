#!/usr/bin/env python3
"""Step 0, and the long pole: one MSA per CHAIN, built OFF the cluster.

Run this on your own machine, not on klone. It is CPU- and I/O-bound, and checkpoint
jobs get throttled under filesystem load; shipping finished alignments in the bundle
means the GPU task does nothing but fold, which is also what makes preemption cheap.

Alignments are per CHAIN and reused by every pair that chain appears in, so the cost
is set by the unique-chain count -- here ~691 -- not by the ~2,400 pairs.

Budget about 30 minutes per 20-sequence batch, so ~691 chains is 17 hours or so of
wall time. It is resumable (chains with an .a3m already present are skipped) and
polite (a pause between batches), so run it overnight and restart it freely.

MSAs are UNPAIRED, per chain. For a virus-against-host screen that is correct rather
than a compromise: pairing algorithms match alignment rows by shared taxonomy ID, and
no species can contribute rows to both an OsHV-1 chain and an oyster chain.

Why the public ColabFold server rather than local databases: ColabFoldDB/UniRef30 is
hundreds of GB and over a terabyte once indexed, which is ruinous on the single-spindle
drives these lab hosts run.

  python3 scripts/make_msas.py --bundle . --batch 20 --polite 3
  ls msa/*.a3m | wc -l        # must equal the unique-chain count before you ship
"""
import argparse
import csv
import io
import json
import os
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

SERVER = "https://api.colabfold.com"
UA = {"User-Agent": "shell-fold-msa"}
MAX_SEQS = 8192     # exactly what Boltz consumes; dedup happens before truncation


def post(url, fields, timeout=120):
    data = urllib.parse.urlencode(fields).encode("utf-8")
    hdrs = dict(UA, **{"Content-Type": "application/x-www-form-urlencoded"})
    req = urllib.request.Request(url, data=data, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


def get_bytes(url, timeout=120):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def get(url, timeout=120):
    return get_bytes(url, timeout=timeout).decode("utf-8", "replace")


def read_fasta(path):
    out, acc, chunks = {}, None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if acc:
                out[acc] = "".join(chunks)
            acc, chunks = line[1:].split()[0], []
        else:
            chunks.append(line.strip())
    if acc:
        out[acc] = "".join(chunks)
    return out


def trim(a3m, max_seqs=MAX_SEQS):
    """Deduplicate, then keep the first max_seqs. Roughly halves the file."""
    kept, seen, head, n = [], set(), True, 0
    cur_h, cur_s = None, []
    def flush():
        nonlocal n
        if cur_h is None:
            return
        s = "".join(cur_s)
        key = s.replace("-", "").upper()
        if key in seen:
            return
        seen.add(key)
        if n < max_seqs:
            kept.append(cur_h)
            kept.append(s)
            n += 1
    for line in a3m.splitlines():
        if line.startswith(">"):
            flush()
            cur_h, cur_s = line, []
        elif line.startswith("#"):
            kept.append(line)
        else:
            cur_s.append(line)
    flush()
    return "\n".join(kept) + "\n"


def extract_a3m_from_tar(raw_bytes):
    """Extract and merge .a3m alignments from the ColabFold MMseqs2 .tar.gz response."""
    # Fallback: if a server or mock returns plain text A3M directly, accept it.
    if raw_bytes.lstrip().startswith((b">", b"#")):
        return raw_bytes.decode("utf-8", "replace").replace("\x00", "")
    parts = []
    with tarfile.open(fileobj=io.BytesIO(raw_bytes), mode="r:gz") as tf:
        a3m_members = [m for m in tf.getmembers() if m.isfile() and m.name.endswith(".a3m")]
        # Prefer uniref.a3m first so the query sequence and UniRef hits come before env DB hits.
        a3m_members.sort(key=lambda m: (0 if "uniref" in m.name.lower() else 1, m.name))
        for m in a3m_members:
            fh = tf.extractfile(m)
            if fh is None:
                continue
            txt = fh.read().decode("utf-8", "replace").replace("\x00", "")
            if txt.strip():
                parts.append(txt)
    if not parts:
        raise RuntimeError("downloaded archive contained no .a3m files")
    return "\n".join(parts)


def submit(seq, mode="env"):
    """Submit to the MMseqs2 server and poll until the result is ready."""
    out = post(f"{SERVER}/ticket/msa", {"q": f">101\n{seq}\n", "mode": mode})
    tic = json.loads(out)
    tid = tic.get("id")
    if not tid:
        raise RuntimeError(f"no ticket id in {out[:200]}")
    for _ in range(600):                       # up to ~20 min per chain
        time.sleep(2)
        st = json.loads(get(f"{SERVER}/ticket/{tid}")).get("status")
        if st in ("COMPLETE", "COMPLETED"):
            raw = get_bytes(f"{SERVER}/result/download/{tid}")
            return extract_a3m_from_tar(raw)
        if st in ("ERROR", "UNKNOWN", "RATELIMIT"):
            raise RuntimeError(f"server said {st}")
    raise RuntimeError("timed out waiting for the server")


BACKOFF = (60, 120, 300, 600, 900)     # seconds to wait after each refusal


def submit_patiently(seq, cid):
    """submit(), but wait and retry when the server says it is being asked too often.

    Short chains come back in seconds, so a run of them raises the request rate until
    the server answers 429. Carrying straight on to the next chain only earns another
    refusal, and the first unattended run lost 206 of 309 chains that way.
    """
    for wait in BACKOFF + (None,):
        try:
            return submit(seq)
        except (urllib.error.HTTPError, RuntimeError) as e:
            limited = getattr(e, "code", None) == 429 or "RATELIMIT" in str(e)
            if not limited or wait is None:
                raise
            print(f"    {cid}: rate limited, waiting {wait} s", flush=True)
            time.sleep(wait)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default=".")
    ap.add_argument("--batch", type=int, default=20)
    ap.add_argument("--polite", type=float, default=3.0)
    ap.add_argument("--max-seqs", type=int, default=MAX_SEQS)
    a = ap.parse_args()

    bundle = Path(a.bundle)
    msa_dir = bundle / "msa"
    msa_dir.mkdir(parents=True, exist_ok=True)

    seqs = read_fasta(bundle / "fasta" / "chains.faa")
    reg = bundle / "manifest" / "chain_registry.tsv"
    wanted = ([r["chain_id"] for r in csv.DictReader(open(reg), delimiter="\t")]
              if reg.exists() else list(seqs))

    todo = [c for c in wanted if c in seqs and not (msa_dir / f"{c}.a3m").exists()]
    print(f"{len(wanted)} chains wanted, {len(wanted) - len(todo)} already have an MSA, "
          f"{len(todo)} to fetch")

    # The failures list describes THIS run, so clear it before starting. It used to be
    # written only when there were failures and never removed, which left a finished
    # bundle carrying the previous run's list -- and the "nothing to do" return below
    # never reached the write at all, so a complete bundle still looked broken.
    fail_tsv = bundle / "manifest" / "msa_failures.tsv"
    fail_tsv.unlink(missing_ok=True)

    if not todo:
        print("nothing to do")
        return

    est = (len(todo) / max(1, a.batch)) * 0.5
    print(f"estimated ~{est:.1f} h. Resumable: re-run this any time.\n")

    failures = []
    for i, cid in enumerate(todo, 1):
        try:
            a3m = submit_patiently(seqs[cid], cid)
            cleaned = trim(a3m, a.max_seqs)
            dst = msa_dir / f"{cid}.a3m"
            tmp = msa_dir / f"{cid}.a3m.part"
            tmp.write_text(cleaned)
            os.replace(tmp, dst)
            depth = sum(1 for l in cleaned.splitlines() if l.startswith(">"))
            print(f"[{i}/{len(todo)}] {cid}: depth {depth}", flush=True)
        except Exception as e:
            failures.append((cid, str(e)))
            print(f"[{i}/{len(todo)}] {cid}: FAILED {e}", flush=True)
        if i % a.batch == 0:
            time.sleep(a.polite)

    have = len(list(msa_dir.glob("*.a3m")))
    print(f"\n{have}/{len(wanted)} chains have an MSA")
    if failures:
        # Collapse whitespace in the error: it can embed a chunk of the server's reply,
        # and a stray tab or newline in there would break the columns of this very file.
        fail_tsv.parent.mkdir(parents=True, exist_ok=True)
        fail_tsv.write_text(
            "chain_id\terror\n"
            + "".join(f"{c}\t{' '.join(str(e).split())}\n" for c, e in failures))
        print(f"{len(failures)} failed; listed in manifest/msa_failures.tsv. "
              "Re-run this script to retry only those.")
    if have < len(wanted):
        print("DO NOT SHIP YET: build_inputs.py will refuse while chains are missing, "
              "because a silent single-sequence fold is worse than a loud failure.")


if __name__ == "__main__":
    main()
