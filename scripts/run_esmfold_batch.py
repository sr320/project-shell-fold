#!/usr/bin/env python3
"""
Batch ESMFold runner optimized for NVIDIA H200 (141 GB HBM3, bf16).
Reads a FASTA file, sorts sequences by length (short -> long), skips already
predicted PDBs, writes PDB files + a pLDDT summary TSV, and emits a FASTA of
low-confidence structures (mean pLDDT < cutoff) for Phase 2 ColabFold rescue.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import time

import torch
from transformers import AutoTokenizer, EsmForProteinFolding


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    rec_id = None
    chunks = []
    with open(path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if rec_id is not None:
                    records.append((rec_id, "".join(chunks)))
                rec_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if rec_id is not None:
            records.append((rec_id, "".join(chunks)))
    return records


def extract_mean_plddt(pdb_str: str) -> float:
    """Extract mean CA B-factor (pLDDT) from ESMFold PDB output."""
    vals = []
    for line in pdb_str.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            try:
                vals.append(float(line[60:66]))
            except ValueError:
                pass
    if not vals:
        return 0.0
    mean_val = sum(vals) / len(vals)
    # ESMFold outputs pLDDT in [0, 1] or [0, 100]; normalize to 0-100
    return mean_val * 100.0 if mean_val <= 1.0 else mean_val


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True, help="Input FASTA (<=1200 aa)")
    parser.add_argument("--out-dir", required=True, help="Output directory for PDBs")
    parser.add_argument("--summary-tsv", required=True, help="Output pLDDT TSV")
    parser.add_argument("--low-plddt-fasta", required=True, help="Output FASTA for pLDDT < cutoff")
    parser.add_argument("--plddt-cutoff", type=float, default=75.0)
    parser.add_argument("--max-len", type=int, default=1200)
    parser.add_argument("--chunk-size", type=int, default=128, help="ESMFold trunk chunk size")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    Path(args.summary_tsv).parent.mkdir(parents=True, exist_ok=True)

    all_records = parse_fasta(Path(args.fasta))
    too_long = [(rid, seq) for rid, seq in all_records if len(seq) > args.max_len]
    records = [(rid, seq) for rid, seq in all_records if len(seq) <= args.max_len]
    records.sort(key=lambda x: len(x[1]))

    print(
        f"[esmfold] Loaded {len(records)} sequences (<= {args.max_len} aa); "
        f"{len(too_long)} sequences > {args.max_len} aa forwarded to rescue FASTA"
    )
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    torch.backends.cuda.matmul.allow_tf32 = True

    local_only = bool(int(os.environ.get("HF_HUB_OFFLINE", "0")))
    tokenizer = AutoTokenizer.from_pretrained("facebook/esmfold_v1", local_files_only=local_only)
    model = EsmForProteinFolding.from_pretrained(
        "facebook/esmfold_v1", low_cpu_mem_usage=True, local_files_only=local_only
    )
    model = model.to(device).eval()
    model.esm = model.esm.half()
    model.trunk.set_chunk_size(args.chunk_size)

    rows = []
    low_plddt = list(too_long)
    t0 = time.time()

    with torch.no_grad():
        for idx, (rid, seq) in enumerate(records, 1):
            pdb_path = out_dir / f"{rid}.pdb"
            if pdb_path.exists() and pdb_path.stat().st_size > 0:
                pdb_str = pdb_path.read_text()
            else:
                tokenized = tokenizer([seq], return_tensors="pt", add_special_tokens=False)
                tokenized = {k: v.to(device) for k, v in tokenized.items()}
                output = model(**tokenized)
                pdb_str = model.output_to_pdb(output)[0]
                tmp_path = out_dir / f"{rid}.pdb.part"
                tmp_path.write_text(pdb_str)
                os.replace(tmp_path, pdb_path)

            mean_plddt = extract_mean_plddt(pdb_str)
            rows.append((rid, len(seq), round(mean_plddt, 2), str(pdb_path)))
            if mean_plddt < args.plddt_cutoff:
                low_plddt.append((rid, seq))

            if idx % 100 == 0 or idx == len(records):
                elapsed = time.time() - t0
                print(
                    f"[esmfold] {idx}/{len(records)} done | last={rid} ({len(seq)} aa, "
                    f"pLDDT={mean_plddt:.1f}) | elapsed={elapsed/60:.1f} min",
                    flush=True,
                )

    with open(args.summary_tsv, "w") as out:
        out.write("protein_id\tlength_aa\tmean_plddt\tpdb_path\n")
        for r in rows:
            out.write("\t".join(map(str, r)) + "\n")

    with open(args.low_plddt_fasta, "w") as out:
        for rid, seq in low_plddt:
            out.write(f">{rid}\n{seq}\n")

    print(
        f"[esmfold] Complete. {len(low_plddt)}/{len(rows)} sequences had pLDDT < {args.plddt_cutoff} "
        f"-> written to {args.low_plddt_fasta}"
    )


if __name__ == "__main__":
    main()
