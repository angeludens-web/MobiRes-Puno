"""Extractor reanudable de embeddings ESM-2 para proteinas desconocidas del mobiloma (Fase 5, opcional).

Caracteristicas (adaptado del roadmap v2 seccion 5.2 para MobiRes-Puno v3):
  - Filtra proteinas por longitud (por defecto 80-500 aa) y las ordena de forma determinista.
  - Construye lotes por presupuesto de tokens (minimiza padding en GPU T4).
  - Excluye los tokens especiales <cls> y <eos> del promedio por residuo.
  - Escribe bloques de forma atomica (.tmp -> .npy) para reanudar si Colab se desconecta.

Uso en Colab GPU:
    python src/esm_extractor.py \
        --fasta /content/drive/MyDrive/MobiRes_Data/06_esm/mobilome_unknown_nr90.faa \
        --out-dir /content/drive/MyDrive/MobiRes_Data/06_esm/embeddings_35M \
        --model-id facebook/esm2_t12_35M_UR50D
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
from typing import Iterator, List, Tuple

import numpy as np
import pandas as pd


def load_and_sort_fasta(fasta_path: Path, min_len: int = 80, max_len: int = 500) -> List[Tuple[str, str]]:
    """Lee secuencias FASTA, limpia '*' y ordena de forma determinista por (longitud, id)."""
    from Bio import SeqIO

    records: List[Tuple[str, str]] = []
    for rec in SeqIO.parse(str(fasta_path), "fasta"):
        seq = str(rec.seq).replace("*", "").strip().upper()
        if min_len <= len(seq) <= max_len:
            records.append((rec.id, seq))
    records.sort(key=lambda item: (len(item[1]), item[0]))
    return records


def token_batches(records: List[Tuple[str, str]], max_tokens: int) -> Iterator[List[Tuple[str, str]]]:
    """Agrupa secuencias ordenadas en lotes que no excedan max_tokens (incluyendo <cls>/<eos>)."""
    batch: List[Tuple[str, str]] = []
    max_len = 0
    for rid, seq in records:
        seq_len = len(seq) + 2
        if batch and max(max_len, seq_len) * (len(batch) + 1) > max_tokens:
            yield batch
            batch, max_len = [], 0
        batch.append((rid, seq))
        max_len = max(max_len, seq_len)
    if batch:
        yield batch


def extract_embeddings(
    fasta_path: Path,
    out_dir: Path,
    model_id: str = "facebook/esm2_t12_35M_UR50D",
    tokens_per_batch: int = 16_000,
    chunk_size: int = 5_000,
    min_len: int = 80,
    max_len: int = 500,
) -> None:
    """Extrae y guarda embeddings ESM-2 por bloques reanudables."""
    import torch
    from tqdm import tqdm
    from transformers import AutoModel, AutoTokenizer

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Dispositivo: {device} | Modelo: {model_id}")

    tokenizer = AutoTokenizer.from_pretrained(model_id)
    dtype = torch.float16 if device.type == "cuda" else torch.float32
    model = AutoModel.from_pretrained(model_id, torch_dtype=dtype).to(device).eval()

    records = load_and_sort_fasta(fasta_path, min_len=min_len, max_len=max_len)
    print(f"Proteinas filtradas ({min_len}-{max_len} aa): {len(records)}")
    if not records:
        print("No se encontraron proteinas en el rango especificado.")
        return

    @torch.no_grad()
    def _embed_batch(batch: List[Tuple[str, str]]) -> np.ndarray:
        enc = tokenizer([seq for _, seq in batch], return_tensors="pt", padding=True)
        enc = {k: v.to(device) for k, v in enc.items()}
        hidden = model(**enc).last_hidden_state.float()
        mask = enc["attention_mask"].clone()
        mask[:, 0] = 0  # excluir <cls>
        last_idx = enc["attention_mask"].sum(dim=1) - 1
        mask[torch.arange(mask.size(0), device=device), last_idx] = 0  # excluir <eos>
        mask = mask.unsqueeze(-1).float()
        pooled = (hidden * mask).sum(dim=1) / mask.sum(dim=1).clamp(min=1.0)
        return pooled.cpu().numpy()

    out_dir.mkdir(parents=True, exist_ok=True)
    n_chunks = (len(records) + chunk_size - 1) // chunk_size
    for c in tqdm(range(n_chunks), desc="Bloques ESM-2"):
        vec_path = out_dir / f"chunk_{c:05d}.npy"
        if vec_path.exists():
            continue
        part = records[c * chunk_size : (c + 1) * chunk_size]
        vecs, ids = [], []
        for batch in token_batches(part, tokens_per_batch):
            vecs.append(_embed_batch(batch))
            ids.extend(rid for rid, _ in batch)

        pd.DataFrame({"protein_id": ids}).to_parquet(
            out_dir / f"chunk_{c:05d}_ids.parquet", index=False
        )
        tmp_path = out_dir / f"chunk_{c:05d}.npy.tmp"
        with tmp_path.open("wb") as fh:
            np.save(fh, np.vstack(vecs).astype(np.float16))
        os.replace(tmp_path, vec_path)

    print(f"Embeddings completados en: {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Extractor reanudable ESM-2 para mobiloma desconocido.")
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--model-id", default="facebook/esm2_t12_35M_UR50D")
    parser.add_argument("--tokens-per-batch", type=int, default=16_000)
    parser.add_argument("--chunk-size", type=int, default=5_000)
    parser.add_argument("--min-len", type=int, default=80)
    parser.add_argument("--max-len", type=int, default=500)
    args = parser.parse_args()

    extract_embeddings(
        fasta_path=args.fasta,
        out_dir=args.out_dir,
        model_id=args.model_id,
        tokens_per_batch=args.tokens_per_batch,
        chunk_size=args.chunk_size,
        min_len=args.min_len,
        max_len=args.max_len,
    )


if __name__ == "__main__":
    main()
