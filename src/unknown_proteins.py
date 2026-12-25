"""Fase 5 (opcional): proteinas desconocidas del mobiloma.

Pasos (roadmap v3, seccion 4, Fase 5):
  1. Proteinas de contigs de plasmido y virus (geNomad), >= 80 aa.
  2. Se descartan las que tienen hit en Pfam (hmmsearch, E <= 1e-5), AMRFinderPlus o BacMet.
  3. Deduplicacion con MMseqs2 (--min-seq-id 0.9 -c 0.8): se conserva un representante por cluster.
  4. Referencia etiquetada: proteinas con hit Pfam cuya descripcion indica relaxasa, integrasa o
     proteina de fago, mas los ARG/MRG de la tabla maestra.
  5. kNN sobre embeddings ESM-2 con validacion por clusteres al 30 % de identidad (se reserva ~10 %
     de los clusteres) y secuencias barajadas como control negativo.
  6. Umbral de similitud calibrado en la reserva (precision objetivo) para aceptar predicciones.

Todas las salidas son hipotesis priorizadas, nunca funciones confirmadas.

Dependencias: numpy, pandas, biopython. No requiere torch ni sklearn (los embeddings se
generan en Colab con src/esm_extractor.py).
"""

from __future__ import annotations

import random
import re
from collections import Counter
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

MIN_AA = 80
PFAM_EVALUE = 1e-5
MMSEQS_DEDUP_ID = 0.9
MMSEQS_DEDUP_COV = 0.8
MMSEQS_CLUSTER_ID = 0.3
MMSEQS_CLUSTER_COV = 0.8

# Reglas sobre la descripcion de Pfam. El orden importa: la primera que coincide gana.
LABEL_RULES: List[Tuple[str, str]] = [
    ("relaxasa", r"relaxase|mobili[sz]ation"),
    ("integrasa", r"integrase"),
    ("fago", r"phage|capsid|portal|terminase|tail"),
]
ARG_MRG_LABEL = "ARG_MRG"


# ---------------------------------------------------------------------------
# Proteinas y contigs
# ---------------------------------------------------------------------------

def contig_of(protein_id: str) -> str:
    """Prodigal nombra las proteinas '<contig>_<n>'; el contig es todo menos el ultimo sufijo."""
    return protein_id.rsplit("_", 1)[0]


def contigs_from_genomad_fasta(paths: Iterable[Path]) -> Set[str]:
    """Nombres de contig en los FASTA de geNomad (plasmid.fna / virus.fna).

    En los proviruses el encabezado trae '|provirus_...'; se conserva solo el contig.
    """
    names: Set[str] = set()
    for path in paths:
        path = Path(path)
        if not path.is_file():
            continue
        with path.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith(">"):
                    names.add(line[1:].split()[0].split("|")[0])
    return names


def candidate_proteins(
    proteins: Dict[str, str], contigs: Set[str], min_aa: int = MIN_AA
) -> Dict[str, str]:
    """Proteinas de contigs de plasmido/virus con al menos min_aa residuos (sin '*')."""
    out: Dict[str, str] = {}
    for pid, seq in proteins.items():
        if contig_of(pid) not in contigs:
            continue
        clean = seq.replace("*", "").strip().upper()
        if len(clean) >= min_aa:
            out[pid] = clean
    return out


# ---------------------------------------------------------------------------
# Pfam (hmmsearch) y descripciones
# ---------------------------------------------------------------------------

def hmmer_hits(tblout: Path, evalue: float = PFAM_EVALUE) -> pd.DataFrame:
    """Hits de 'hmmsearch --tblout' (proteina como target, HMM como query).

    Columnas usadas: 0 = target (proteina), 2 = query (nombre del HMM), 4 = E-value de secuencia completa.
    """
    rows = []
    with Path(tblout).open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            rows.append((fields[0], fields[2], float(fields[4])))
    df = pd.DataFrame(rows, columns=["protein_id", "hmm_name", "evalue"])
    return df[df["evalue"] <= evalue].reset_index(drop=True)


def pfam_descriptions(hmm_file: Path) -> Dict[str, str]:
    """NAME -> DESC de Pfam-A.hmm (lee solo las cabeceras de cada modelo)."""
    out: Dict[str, str] = {}
    name: Optional[str] = None
    desc = ""
    with Path(hmm_file).open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("NAME "):
                name = line[5:].strip()
            elif line.startswith("DESC "):
                desc = line[5:].strip()
            elif line.startswith("//"):
                if name:
                    out[name] = desc
                name, desc = None, ""
    return out


def classify_description(desc: str) -> Optional[str]:
    """Etiqueta funcional a partir de la descripcion de Pfam, o None si no encaja en ninguna regla."""
    for label, pattern in LABEL_RULES:
        if re.search(pattern, desc or "", re.IGNORECASE):
            return label
    return None


def reference_labels(
    hits: pd.DataFrame, descriptions: Dict[str, str], arg_mrg_ids: Iterable[str] = ()
) -> pd.DataFrame:
    """Tabla protein_id -> label para la referencia etiquetada.

    Una proteina con varios hits Pfam se etiqueta con el hit de menor E-value que cae en una regla.
    Los ARG/MRG de la tabla maestra tienen prioridad y se etiquetan ARG_MRG.
    """
    labels: Dict[str, str] = {}
    if not hits.empty:
        for pid, hmm, _ in hits.sort_values("evalue").itertuples(index=False):
            if pid in labels:
                continue
            label = classify_description(descriptions.get(hmm, ""))
            if label:
                labels[pid] = label
    for pid in arg_mrg_ids:
        labels[pid] = ARG_MRG_LABEL
    return pd.DataFrame(sorted(labels.items()), columns=["protein_id", "label"])


def select_unknown(
    proteins: Dict[str, str], pfam_hit_ids: Set[str], known_ids: Set[str]
) -> Dict[str, str]:
    """Proteinas sin hit Pfam ni hit AMRFinderPlus/BacMet (known_ids)."""
    return {p: s for p, s in proteins.items() if p not in pfam_hit_ids and p not in known_ids}


# ---------------------------------------------------------------------------
# Deduplicacion y particion por clusteres (MMseqs2)
# ---------------------------------------------------------------------------

def read_mmseqs_clusters(cluster_tsv: Path) -> pd.DataFrame:
    """Salida de 'mmseqs easy-cluster' (representante <tab> miembro) -> columnas cluster y protein_id."""
    df = pd.read_csv(cluster_tsv, sep="\t", header=None, names=["cluster", "protein_id"], dtype=str)
    return df


def representatives(clusters: pd.DataFrame) -> Set[str]:
    return set(clusters["cluster"].unique())


def group_holdout(groups: Sequence[str], frac: float = 0.10, seed: int = 11) -> Set[str]:
    """Reserva clusteres completos hasta cubrir ~frac de las proteinas (validacion sin fuga por homologia).

    groups: cluster de cada proteina de referencia (una entrada por proteina).
    Devuelve el conjunto de clusteres reservados.
    """
    counts = Counter(groups)
    ordered = sorted(counts)  # orden determinista antes de barajar
    random.Random(seed).shuffle(ordered)
    target = frac * len(groups)
    held: Set[str] = set()
    used = 0
    for g in ordered:
        if used >= target:
            break
        held.add(g)
        used += counts[g]
    return held


# ---------------------------------------------------------------------------
# kNN sobre embeddings y calibracion
# ---------------------------------------------------------------------------

def _normalize(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float32)
    norms = np.linalg.norm(x, axis=1, keepdims=True)
    return x / np.clip(norms, 1e-12, None)


def knn_predict(
    train_x: np.ndarray,
    train_y: Sequence[str],
    test_x: np.ndarray,
    k: int = 5,
    chunk: int = 2000,
) -> pd.DataFrame:
    """Prediccion por voto mayoritario de los k vecinos de mayor similitud coseno.

    Devuelve label (voto mayoritario), vote_frac (fraccion de votos) y sim_mean (media de la similitud
    de los k vecinos). Procesa en bloques para no reservar matrices enormes.
    """
    if len(train_y) == 0:
        raise ValueError("La referencia de entrenamiento esta vacia.")
    k = min(k, len(train_y))
    tr = _normalize(train_x)
    te = _normalize(test_x)
    y = np.asarray(train_y, dtype=object)
    labels, vote_frac, sim_mean = [], [], []
    for start in range(0, te.shape[0], chunk):
        sims = te[start : start + chunk] @ tr.T
        top = np.argpartition(-sims, k - 1, axis=1)[:, :k]
        for row, idx in enumerate(top):
            votes = Counter(y[idx])
            label, n = votes.most_common(1)[0]
            labels.append(label)
            vote_frac.append(n / k)
            sim_mean.append(float(sims[row, idx].mean()))
    return pd.DataFrame({"label": labels, "vote_frac": vote_frac, "sim_mean": sim_mean})


def calibrate_threshold(sim: Sequence[float], correct: Sequence[bool], min_precision: float = 0.9) -> float:
    """Menor similitud umbral con precision >= min_precision en la reserva. NaN si no se alcanza.

    Se acepta una prediccion si sim >= umbral. Elegir el menor umbral que cumple la precision
    maximiza la cobertura sin perder la precision objetivo.
    """
    sim_arr = np.asarray(sim, dtype=float)
    ok = np.asarray(correct, dtype=bool)
    if sim_arr.size == 0:
        return float("nan")
    order = np.argsort(-sim_arr, kind="stable")
    sim_sorted = sim_arr[order]
    ok_sorted = ok[order]
    cum_correct = np.cumsum(ok_sorted)
    cum_n = np.arange(1, len(ok_sorted) + 1)
    precision = cum_correct / cum_n
    # Solo cortes entre valores distintos de similitud (el ultimo de cada grupo de empates)
    last_of_tie = np.r_[sim_sorted[1:] != sim_sorted[:-1], True]
    valid = np.where((precision >= min_precision) & last_of_tie)[0]
    if valid.size == 0:
        return float("nan")
    return float(sim_sorted[valid[-1]])


def shuffle_sequence(seq: str, seed: int = 0) -> str:
    """Control negativo: mismos residuos y composicion, orden aleatorio."""
    chars = list(seq)
    random.Random(seed).shuffle(chars)
    return "".join(chars)


# ---------------------------------------------------------------------------
# Seleccion para plegado (ESMFold)
# ---------------------------------------------------------------------------

def select_fold_candidates(predictions: pd.DataFrame, n: int = 30) -> pd.DataFrame:
    """Las n candidatas aceptadas con mayor similitud media, para plegar con ESMFold.

    predictions debe traer protein_id, sim_mean y accepted (bool, tras aplicar el umbral calibrado).
    """
    acc = predictions[predictions["accepted"]].sort_values(["sim_mean", "protein_id"], ascending=[False, True])
    return acc.head(n).reset_index(drop=True)


def passes_plddt(folded: pd.DataFrame, min_plddt: float = 70.0) -> pd.DataFrame:
    """Marca las estructuras con pLDDT medio >= min_plddt (columna plddt_mean)."""
    out = folded.copy()
    out["plddt_ok"] = out["plddt_mean"] >= min_plddt
    return out
