"""Resumenes de la Fase 2: ensamblaje (MEGAHIT) y mobiloma por muestra.

- assembly_stats: N50, n de contigs, contigs >= 1 kb, etc. a partir del FASTA de contigs.
- parse_flagstat: % de lecturas que mapean de vuelta (samtools flagstat).
- mobilome_counts: conteos de geNomad (plasmido / virus / provirus), calidad CheckV,
  movilidad MOB-suite y tipos de integron (IntegronFinder) por muestra.

Uso (CLI):
  python -m src.mobilome_summary assembly --asm-dir 02_assembly --runs SRR... --out ensamblaje_resumen.csv
  python -m src.mobilome_summary mobilome --mobilome-dir 03_mobilome --runs SRR... --out mobiloma_resumen.csv
"""

from __future__ import annotations

import argparse
import glob
import gzip
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional

import pandas as pd

DEFAULT_RUNS = ["SRR41376980", "SRR41376979", "SRR41599513", "SRR41599514"]
CHECKV_MEDIUM_OR_BETTER = {"Complete", "High-quality", "Medium-quality"}


def _open_text(path: Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def contig_lengths(fasta: Path) -> List[int]:
    lengths: List[int] = []
    current = -1
    with _open_text(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if current >= 0:
                    lengths.append(current)
                current = 0
            elif current >= 0:
                current += len(line.strip())
    if current >= 0:
        lengths.append(current)
    return lengths


def n50(lengths: Iterable[int]) -> int:
    ordered = sorted(lengths, reverse=True)
    half = sum(ordered) / 2
    acc = 0
    for length in ordered:
        acc += length
        if acc >= half:
            return length
    return 0


def assembly_stats(fasta: Path, sample: str) -> Dict[str, object]:
    lengths = contig_lengths(fasta)
    ge1k = [x for x in lengths if x >= 1000]
    return {
        "sample": sample,
        "n_contigs": len(lengths),
        "total_bp": sum(lengths),
        "n50": n50(lengths),
        "max_contig_bp": max(lengths) if lengths else 0,
        "n_contigs_ge_1kb": len(ge1k),
        "bp_ge_1kb": sum(ge1k),
        "n_contigs_ge_10kb": sum(1 for x in lengths if x >= 10_000),
    }


def parse_flagstat(path: Path) -> Optional[float]:
    """% de lecturas mapeadas (primary si existe, si no la linea 'mapped')."""
    path = Path(path)
    if not path.exists():
        return None
    text = path.read_text(encoding="utf-8")
    for pattern in (r"primary mapped \(([\d.]+)%", r"\d+ \+ \d+ mapped \(([\d.]+)%"):
        m = re.search(pattern, text)
        if m:
            return float(m.group(1))
    return None


def _first(patterns: List[str]) -> Optional[Path]:
    for pat in patterns:
        hits = sorted(glob.glob(pat, recursive=True))
        if hits:
            return Path(hits[0])
    return None


def _read_tsv(path: Optional[Path]) -> pd.DataFrame:
    if path is None or not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", comment=None)


def mobilome_counts(sample: str, mobilome_dir: Path) -> Dict[str, object]:
    mobilome_dir = Path(mobilome_dir)
    gdir = mobilome_dir / f"genomad_{sample}"
    plas = _read_tsv(_first([str(gdir / "*_summary" / "*_plasmid_summary.tsv")]))
    vir = _read_tsv(_first([str(gdir / "*_summary" / "*_virus_summary.tsv")]))
    row: Dict[str, object] = {"sample": sample, "genomad_ok": gdir.is_dir()}

    row["n_plasmid_contigs"] = len(plas)
    if not vir.empty and "seq_name" in vir.columns:
        is_pro = vir["seq_name"].astype(str).str.contains(r"\|provirus", regex=True)
        row["n_virus_contigs"] = int((~is_pro).sum())
        row["n_provirus"] = int(is_pro.sum())
    else:
        row["n_virus_contigs"] = 0
        row["n_provirus"] = 0

    cv = _read_tsv(_first([str(mobilome_dir / f"checkv_{sample}" / "quality_summary.tsv")]))
    if not cv.empty and "checkv_quality" in cv.columns:
        q = cv["checkv_quality"].astype(str)
        row["n_checkv_evaluated"] = len(cv)
        row["n_checkv_medium_or_better"] = int(q.isin(CHECKV_MEDIUM_OR_BETTER).sum())
        row["n_checkv_complete_or_high"] = int(q.isin({"Complete", "High-quality"}).sum())
    else:
        row["n_checkv_evaluated"] = 0
        row["n_checkv_medium_or_better"] = 0
        row["n_checkv_complete_or_high"] = 0

    mob = _read_tsv(_first([str(mobilome_dir / f"mobtyper_{sample}.tsv")]))
    for label in ("conjugative", "mobilizable", "non-mobilizable"):
        key = "n_mob_" + label.replace("-", "_")
        if not mob.empty and "predicted_mobility" in mob.columns:
            row[key] = int((mob["predicted_mobility"].astype(str) == label).sum())
        else:
            row[key] = 0

    frames = []
    for fpath in sorted(glob.glob(str(mobilome_dir / f"integrons_{sample}" / "**" / "*.integrons"), recursive=True)):
        try:
            df = pd.read_csv(fpath, sep="\t", comment="#")
        except pd.errors.EmptyDataError:  # trozo sin integrones: solo líneas de comentario
            continue
        if not df.empty and {"ID_replicon", "ID_integron", "type"} <= set(df.columns):
            frames.append(df[["ID_replicon", "ID_integron", "type"]])
    integ = pd.concat(frames, ignore_index=True).drop_duplicates() if frames else pd.DataFrame()
    for label in ("complete", "CALIN", "In0"):
        row[f"n_integron_{label}"] = int((integ["type"] == label).sum()) if not integ.empty else 0
    row["n_contigs_with_integron"] = int(integ["ID_replicon"].nunique()) if not integ.empty else 0
    return row


def main() -> None:
    parser = argparse.ArgumentParser(description="Resumenes de ensamblaje y mobiloma (Fase 2).")
    sub = parser.add_subparsers(dest="cmd", required=True)

    pa = sub.add_parser("assembly", help="N50, contigs >= 1 kb y %% de lecturas mapeadas")
    pa.add_argument("--asm-dir", type=Path, required=True, help="Carpeta con contigs_<SRR>.fna y <SRR>.flagstat.txt")
    pa.add_argument("--runs", nargs="+", default=DEFAULT_RUNS)
    pa.add_argument("--out", type=Path, required=True)

    pm = sub.add_parser("mobilome", help="Conteos geNomad / CheckV / MOB-suite / IntegronFinder")
    pm.add_argument("--mobilome-dir", type=Path, required=True)
    pm.add_argument("--runs", nargs="+", default=DEFAULT_RUNS)
    pm.add_argument("--out", type=Path, required=True)

    args = parser.parse_args()
    rows = []
    if args.cmd == "assembly":
        for s in args.runs:
            fasta = args.asm_dir / f"contigs_{s}.fna"
            if not fasta.exists():
                print(f"[skip] falta {fasta}")
                continue
            row = assembly_stats(fasta, s)
            row["pct_reads_mapped_back"] = parse_flagstat(args.asm_dir / f"{s}.flagstat.txt")
            rows.append(row)
    else:
        rows = [mobilome_counts(s, args.mobilome_dir) for s in args.runs]

    out = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
