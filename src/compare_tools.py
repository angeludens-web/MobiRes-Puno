"""Validacion metodologica: concordancia entre herramientas, reproduccion UCSM y comparacion por pares (Fase 4).

Funciones principales:
  - normalize_gene_name / normalize_drug_class: armonizacion ligera para comparar RGI, AMRFinderPlus y ARGs-OAP.
  - pairwise_jaccard: matriz de indice de Jaccard entre herramientas por muestra.
  - upset_membership_table: tabla binaria de presencia por herramienta (para UpSet/Venn).
  - validate_ucsm_reproduction: cruza config/ucsm_args_anexos.csv con RGI (CARD 3.2.6) bajo criterio laxo vs. estricto.
  - paired_descriptive_fold_change: fold-change descriptivo dentro de Par A (Espinar P vs S) y Par B (Bahia vs Chimu).
"""

from __future__ import annotations

import argparse
import re
from itertools import combinations
from pathlib import Path
from typing import Dict, Iterable, List, Set

import numpy as np
import pandas as pd


def normalize_gene_name(name: str) -> str:
    """Normaliza nombres de genes para comparacion conservadora entre bases."""
    cleaned = re.sub(r"[^a-z0-9]+", "", str(name).strip().lower())
    return cleaned


def normalize_drug_class(drug_class: str) -> str:
    """Estandariza clases de antibioticos comunes entre CARD, NCBI y SARG."""
    text = str(drug_class).strip().lower()
    mapping = {
        "beta-lactam": "beta-lactam",
        "cephalosporin": "beta-lactam",
        "carbapenem": "beta-lactam",
        "penam": "beta-lactam",
        "aminoglycoside": "aminoglycoside",
        "tetracycline": "tetracycline",
        "sulfonamide": "sulfonamide",
        "macrolide": "mls",
        "lincosamide": "mls",
        "streptogramin": "mls",
        "macrolide-lincosamide-streptogramin": "mls",
        "fluoroquinolone": "quinolone",
        "quinolone": "quinolone",
        "phenicol": "phenicol",
        "glycopeptide": "glycopeptide",
        "trimethoprim": "trimethoprim",
        "diaminopyrimidine": "trimethoprim",
        "polymyxin": "polymyxin",
        "peptide": "polymyxin",
        "multidrug": "multidrug",
        "efflux": "multidrug",
    }
    for key, canonical in mapping.items():
        if key in text:
            return canonical
    return text or "unclassified"


def jaccard_index(set_a: Set[str], set_b: Set[str]) -> float:
    """Calcula el indice de Jaccard |A n B| / |A u B|."""
    union = set_a | set_b
    if not union:
        return 1.0
    return len(set_a & set_b) / len(union)


def pairwise_jaccard(tool_sets: Dict[str, Iterable[str]]) -> pd.DataFrame:
    """Devuelve tabla de Jaccard e intersecciones para todos los pares de herramientas."""
    normalized = {tool: {x for x in items if pd.notna(x) and str(x).strip()} for tool, items in tool_sets.items()}
    rows: List[Dict[str, object]] = []
    for t1, t2 in combinations(sorted(normalized.keys()), 2):
        s1, s2 = normalized[t1], normalized[t2]
        inter = s1 & s2
        union = s1 | s2
        rows.append(
            {
                "tool_a": t1,
                "tool_b": t2,
                "n_tool_a": len(s1),
                "n_tool_b": len(s2),
                "n_shared": len(inter),
                "n_union": len(union),
                "jaccard": round(jaccard_index(s1, s2), 4),
            }
        )
    return pd.DataFrame(rows)


def upset_membership_table(tool_sets: Dict[str, Iterable[str]], item_col: str = "item") -> pd.DataFrame:
    """Construye tabla booleana item x herramienta lista para graficos UpSet."""
    tools = sorted(tool_sets.keys())
    norm_sets = {t: {str(x) for x in tool_sets[t] if pd.notna(x) and str(x).strip()} for t in tools}
    universe = sorted(set().union(*norm_sets.values())) if norm_sets else []
    rows = []
    for item in universe:
        row: Dict[str, object] = {item_col: item}
        for t in tools:
            row[t] = item in norm_sets[t]
        rows.append(row)
    return pd.DataFrame(rows)


def validate_ucsm_reproduction(
    ucsm_df: pd.DataFrame,
    rgi_contigs_df: pd.DataFrame,
    min_breadth_pct: float = 80.0,
    min_identity_pct: float = 80.0,
    strict_cuts: Iterable[str] = ("Perfect", "Strict"),
) -> pd.DataFrame:
    """Cruza los ARGs de la tesis UCSM (Anexos 2 y 3) con RGI sobre contigs (CARD 3.2.6).

    Columnas esperadas en ucsm_df:
      site, run_accession, gene, contig_coverage_breadth, contig_percent_id
    Columnas esperadas en rgi_contigs_df:
      run_accession, Best_Hit_ARO (o gene), Cut_Off, Percentage Length of Reference Sequence, Best_Identities
    """
    strict_set = {c.lower() for c in strict_cuts}

    ucsm = ucsm_df.copy()
    ucsm["gene_norm"] = ucsm["gene"].map(normalize_gene_name)
    ucsm["ucsm_passes_strict"] = (
        (pd.to_numeric(ucsm["contig_coverage_breadth"], errors="coerce") >= min_breadth_pct)
        & (pd.to_numeric(ucsm["contig_percent_id"], errors="coerce") >= min_identity_pct)
    )

    rgi = rgi_contigs_df.copy()
    gene_col = "Best_Hit_ARO" if "Best_Hit_ARO" in rgi.columns else "gene"
    breadth_col = next(
        (c for c in ["Percentage Length of Reference Sequence", "coverage_breadth", "qcov"] if c in rgi.columns),
        None,
    )
    id_col = next((c for c in ["Best_Identities", "percent_id", "pident"] if c in rgi.columns), None)
    cut_col = "Cut_Off" if "Cut_Off" in rgi.columns else None

    rgi["gene_norm"] = rgi[gene_col].map(normalize_gene_name)
    rgi["_breadth"] = pd.to_numeric(rgi[breadth_col], errors="coerce") if breadth_col else np.nan
    rgi["_ident"] = pd.to_numeric(rgi[id_col], errors="coerce") if id_col else np.nan
    rgi["_cut_ok"] = rgi[cut_col].astype(str).str.lower().isin(strict_set) if cut_col else True
    rgi["rgi_passes_strict"] = (
        rgi["_cut_ok"] & (rgi["_breadth"] >= min_breadth_pct) & (rgi["_ident"] >= min_identity_pct)
    )

    best_rgi = (
        rgi.sort_values(["rgi_passes_strict", "_breadth", "_ident"], ascending=False)
        .drop_duplicates(["run_accession", "gene_norm"], keep="first")[
            ["run_accession", "gene_norm", gene_col, "_breadth", "_ident", "rgi_passes_strict"]
        ]
        .rename(
            columns={
                gene_col: "rgi_matched_gene",
                "_breadth": "rgi_coverage_breadth",
                "_ident": "rgi_percent_id",
            }
        )
    )

    merged = ucsm.merge(best_rgi, on=["run_accession", "gene_norm"], how="left")
    merged["reproduced_any"] = merged["rgi_matched_gene"].notna()
    merged["reproduced_strict"] = merged["rgi_passes_strict"].fillna(False).astype(bool)
    return merged


def paired_descriptive_fold_change(
    abundance_df: pd.DataFrame,
    value_col: str,
    group_col: str = "drug_class",
    pseudocount: float = 1e-6,
) -> pd.DataFrame:
    """Calcula fold-change descriptivo dentro de cada par independiente.

    Par A: Espinar Secundaria (SRR41376979) / Espinar Primaria (SRR41376980)
    Par B: Captacion Chimu (SRR41599514) / Bahia Interior (SRR41599513)

    No calcula p-valores (n = 1 muestra compuesta por sitio).
    """
    piv = (
        abundance_df.pivot_table(
            index=group_col, columns="run_accession", values=value_col, aggfunc="sum", fill_value=0.0
        )
        .reset_index()
    )

    def _safe_fc(num: pd.Series, den: pd.Series) -> pd.Series:
        return (num + pseudocount) / (den + pseudocount)

    if {"SRR41376980", "SRR41376979"}.issubset(piv.columns):
        piv["pairA_log2fc_sec_vs_prim"] = np.log2(
            _safe_fc(piv["SRR41376979"], piv["SRR41376980"])
        ).round(4)
    if {"SRR41599513", "SRR41599514"}.issubset(piv.columns):
        piv["pairB_log2fc_chimu_vs_bahia"] = np.log2(
            _safe_fc(piv["SRR41599514"], piv["SRR41599513"])
        ).round(4)

    return piv


def main() -> None:
    parser = argparse.ArgumentParser(description="Comparacion de herramientas y validacion UCSM (Fase 4).")
    parser.add_argument("--ucsm-csv", type=Path, default=Path("config/ucsm_args_anexos.csv"))
    parser.add_argument("--rgi-contigs-csv", type=Path, required=True, help="CSV consolidado de RGI (CARD 3.2.6) con columna run_accession.")
    parser.add_argument("--out-csv", type=Path, default=Path("results/ucsm_validation.csv"))
    args = parser.parse_args()

    ucsm_df = pd.read_csv(args.ucsm_csv)
    rgi_df = pd.read_csv(args.rgi_contigs_csv)
    if ucsm_df.empty:
        raise SystemExit(
            f"{args.ucsm_csv} esta vacio. Transcribe primero los Anexos 2 y 3 de la tesis UCSM."
        )

    res = validate_ucsm_reproduction(ucsm_df, rgi_df)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(args.out_csv, index=False)
    print(f"Validacion UCSM guardada en {args.out_csv} ({len(res)} filas)")


if __name__ == "__main__":
    main()
