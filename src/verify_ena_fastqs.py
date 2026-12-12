"""Descarga verificada desde ENA, validacion MD5 y auditoria de lotes de secuenciacion.

Uso tipico (Fase 0, Colab o servidor Linux):
    python src/verify_ena_fastqs.py \
        --manifest config/urls_md5.tsv \
        --out-dir /content/work/raw \
        --audit-batches \
        --batches-out results/lotes_secuenciacion.csv
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import shutil
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import pandas as pd


def load_manifest(manifest_path: Path) -> List[Tuple[str, str, str]]:
    """Lee config/urls_md5.tsv con formato: filename<TAB>ftp_url<TAB>md5."""
    rows: List[Tuple[str, str, str]] = []
    with manifest_path.open("r", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) != 3:
                raise ValueError(
                    f"Linea {line_no} invalida en {manifest_path}: se esperaban 3 columnas TSV."
                )
            rows.append((parts[0], parts[1], parts[2].lower()))
    return rows


def compute_md5(file_path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    """Calcula el MD5 hexadecimal de un archivo en streaming."""
    digest = hashlib.md5()
    with file_path.open("rb") as fh:
        while True:
            block = fh.read(chunk_size)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest().lower()


def download_file(url: str, dest: Path, timeout: int = 120) -> None:
    """Descarga por HTTPS desde ENA de forma atomica (archivo temporal -> rename)."""
    https_url = url if url.startswith(("http://", "https://")) else f"https://{url}"
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_dest = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(https_url, headers={"User-Agent": "MobiRes-Puno/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp, tmp_dest.open("wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    tmp_dest.replace(dest)


def parse_illumina_batch_from_header(header_line: str) -> str:
    """Extrae instrumento:flowcell:carril de un encabezado FASTQ (ENA o SRA).

    Soporta:
      - '@SRR41376980.1 A00126:123:HLGGLDSX3:2:1101:1000:2000 ...'
      - '@A00126:123:HLGGLDSX3:2:1101:1000:2000 1:N:0:ATCG'
    """
    text = header_line.strip().lstrip("@")
    tokens = text.split()
    # Un identificador Illumina estandar tiene >=7 campos separados por ':'
    # (instrument:run:flowcell:lane:tile:x:y), a diferencia de '1:N:0:ATCG' (4 campos).
    for tok in tokens:
        fields = tok.split(":")
        if len(fields) >= 7 and fields[2] and fields[3]:
            return f"{fields[0]}:{fields[2]}:{fields[3]}"
    for tok in tokens:
        fields = tok.split(":")
        if len(fields) >= 4 and fields[2] and fields[3] and fields[1] not in {"N", "Y"}:
            return f"{fields[0]}:{fields[2]}:{fields[3]}"
    return "desconocido"


def audit_fastq_batches(fastq_gz_path: Path, max_reads: int | None = None) -> Counter:
    """Cuenta combinaciones equipo:flowcell:carril en un archivo FASTQ(.gz)."""
    counts: Counter = Counter()
    opener = gzip.open if str(fastq_gz_path).endswith(".gz") else open
    reads_seen = 0
    with opener(fastq_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for idx, line in enumerate(fh):
            if idx % 4 == 0:
                counts[parse_illumina_batch_from_header(line)] += 1
                reads_seen += 1
                if max_reads is not None and reads_seen >= max_reads:
                    break
    return counts


def verify_and_download_all(
    manifest_path: Path,
    out_dir: Path,
    skip_download: bool = False,
) -> pd.DataFrame:
    """Descarga (si falta) y verifica MD5 de todos los FASTQ del manifiesto."""
    records = load_manifest(manifest_path)
    out_dir.mkdir(parents=True, exist_ok=True)
    results: List[Dict[str, object]] = []

    for filename, url, expected_md5 in records:
        dest = out_dir / filename
        if not dest.exists() and not skip_download:
            print(f"[download] {filename} <- https://{url}")
            download_file(url, dest)

        if not dest.exists():
            results.append(
                {
                    "filename": filename,
                    "expected_md5": expected_md5,
                    "observed_md5": None,
                    "md5_ok": False,
                    "size_bytes": 0,
                }
            )
            continue

        observed_md5 = compute_md5(dest)
        ok = observed_md5 == expected_md5
        status = "OK" if ok else "MISMATCH"
        print(f"[md5 {status}] {filename} ({dest.stat().st_size:,} bytes)")
        results.append(
            {
                "filename": filename,
                "expected_md5": expected_md5,
                "observed_md5": observed_md5,
                "md5_ok": ok,
                "size_bytes": dest.stat().st_size,
            }
        )

    return pd.DataFrame(results)


def summarize_batches(fastq_files: Iterable[Path], max_reads: int | None = None) -> pd.DataFrame:
    """Genera tabla ordenada de lotes equipo:flowcell:carril para multiples FASTQ."""
    rows: List[Dict[str, object]] = []
    for path in sorted(fastq_files):
        run_id = path.name.split("_")[0]
        counts = audit_fastq_batches(path, max_reads=max_reads)
        total = sum(counts.values())
        for batch, n_reads in counts.most_common():
            rows.append(
                {
                    "run_accession": run_id,
                    "filename": path.name,
                    "instrument_flowcell_lane": batch,
                    "read_count": n_reads,
                    "fraction": round(n_reads / total, 6) if total else 0.0,
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Descarga ENA, verificacion MD5 y auditoria de lotes.")
    parser.add_argument("--manifest", type=Path, default=Path("config/urls_md5.tsv"))
    parser.add_argument("--out-dir", type=Path, default=Path("00_raw"))
    parser.add_argument("--skip-download", action="store_true")
    parser.add_argument("--md5-report", type=Path, default=Path("results/md5_verification.csv"))
    parser.add_argument("--audit-batches", action="store_true")
    parser.add_argument("--max-reads", type=int, default=None, help="Opcional: limitar lecturas por archivo en pruebas.")
    parser.add_argument("--batches-out", type=Path, default=Path("results/lotes_secuenciacion.csv"))
    args = parser.parse_args()

    md5_df = verify_and_download_all(args.manifest, args.out_dir, skip_download=args.skip_download)
    args.md5_report.parent.mkdir(parents=True, exist_ok=True)
    md5_df.to_csv(args.md5_report, index=False)
    print(f"Reporte MD5 guardado en {args.md5_report}")

    if not md5_df["md5_ok"].all():
        failed = md5_df.loc[~md5_df["md5_ok"], "filename"].tolist()
        raise SystemExit(f"Verificacion MD5 fallida para: {failed}")

    if args.audit_batches:
        r1_files = sorted(args.out_dir.glob("*_1.fastq.gz"))
        batches_df = summarize_batches(r1_files, max_reads=args.max_reads)
        args.batches_out.parent.mkdir(parents=True, exist_ok=True)
        batches_df.to_csv(args.batches_out, index=False)
        print(f"Tabla de lotes guardada en {args.batches_out}")


if __name__ == "__main__":
    main()
