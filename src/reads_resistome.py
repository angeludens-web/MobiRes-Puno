"""Resumenes de la Fase 1 (QC y resistoma por lecturas).

- fastp_summary: metricas de calidad de un JSON de fastp (lecturas retenidas, Q30, GC, duplicacion).
- summarize_diamond_hits: cuenta lecturas con hit en DIAMOND blastx (BacMet o IntI1) por gen,
  filtrando por identidad y longitud de alineamiento, y normaliza por millon de pares de lecturas.

Uso (CLI):
  python -m src.reads_resistome fastp --json-dir DIR --out results/qc_fastp_resumen.csv
  python -m src.reads_resistome diamond --tsv bacmet_SRR.tsv --sample SRR --read-pairs N --out tabla.csv
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict

import pandas as pd

DIAMOND_COLS = ["qseqid", "sseqid", "pident", "length", "evalue", "bitscore"]


def fastp_summary(json_path: Path | str, sample: str) -> Dict[str, object]:
    """Extrae metricas clave del JSON de fastp. Los conteos de fastp suman R1 + R2."""
    data = json.loads(Path(json_path).read_text(encoding="utf-8"))
    before = data["summary"]["before_filtering"]
    after = data["summary"]["after_filtering"]
    reads_before = int(before["total_reads"])
    reads_after = int(after["total_reads"])
    return {
        "run_accession": sample,
        "read_pairs_before": reads_before // 2,
        "read_pairs_after": reads_after // 2,
        "pct_retained": round(100 * reads_after / reads_before, 2) if reads_before else float("nan"),
        "q30_before_pct": round(100 * float(before["q30_rate"]), 2),
        "q30_after_pct": round(100 * float(after["q30_rate"]), 2),
        "gc_after_pct": round(100 * float(after["gc_content"]), 2),
        "mean_len_r1_after": int(after.get("read1_mean_length", 0)),
        "duplication_pct": round(100 * float(data.get("duplication", {}).get("rate", float("nan"))), 2),
        "insert_size_peak": data.get("insert_size", {}).get("peak"),
    }


def gene_from_sseqid(sseqid: str) -> str:
    """BacMet: 'BAC0001|abeM|tr|Q5FAM9|...' -> 'abeM'. UniProt: 'sp|Q79JW0|INTI1_ECOLX' -> 'Q79JW0'."""
    parts = str(sseqid).split("|")
    if parts[0].startswith("BAC") and len(parts) > 1:
        return parts[1]
    if parts[0] in {"sp", "tr"} and len(parts) > 1:
        return parts[1]
    return parts[0]


def summarize_diamond_hits(
    tsv: Path | str,
    sample: str,
    read_pairs: int,
    min_identity: float = 80.0,
    min_aln_len: int = 25,
) -> pd.DataFrame:
    """Lecturas con hit por gen, normalizadas por millon de pares de lecturas (despues de QC).

    Los dos mates de un par comparten qseqid en los FASTQ de ENA, asi que cada fragmento
    se cuenta una sola vez (su mejor hit).
    """
    hits = pd.read_csv(tsv, sep="\t", names=DIAMOND_COLS, header=None)
    hits = hits[(hits["pident"] >= min_identity) & (hits["length"] >= min_aln_len)]
    hits = hits.sort_values("bitscore", ascending=False).drop_duplicates("qseqid")
    hits["gene"] = hits["sseqid"].map(gene_from_sseqid)
    out = hits.groupby("gene").size().rename("reads").reset_index()
    out.insert(0, "run_accession", sample)
    out["reads_per_million_pairs"] = (out["reads"] / read_pairs * 1e6).round(3)
    return out.sort_values("reads", ascending=False).reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Resumenes de la Fase 1.")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_fastp = sub.add_parser("fastp", help="Tabla de QC a partir de los JSON de fastp.")
    p_fastp.add_argument("--json-dir", type=Path, required=True)
    p_fastp.add_argument("--out", type=Path, required=True)

    p_dmnd = sub.add_parser("diamond", help="Conteo por gen de un TSV de DIAMOND blastx.")
    p_dmnd.add_argument("--tsv", type=Path, required=True)
    p_dmnd.add_argument("--sample", required=True)
    p_dmnd.add_argument("--read-pairs", type=int, required=True)
    p_dmnd.add_argument("--min-identity", type=float, default=80.0)
    p_dmnd.add_argument("--min-aln-len", type=int, default=25)
    p_dmnd.add_argument("--out", type=Path, required=True)

    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    if args.cmd == "fastp":
        rows = [fastp_summary(p, p.name.split("_")[0]) for p in sorted(args.json_dir.glob("*_fastp.json"))]
        table = pd.DataFrame(rows)
    else:
        table = summarize_diamond_hits(args.tsv, args.sample, args.read_pairs, args.min_identity, args.min_aln_len)
    table.to_csv(args.out, index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
