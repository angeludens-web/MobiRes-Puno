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


BREADTH_BINS = [0.0, 5.0, 20.0, 80.0, float("inf")]
BREADTH_LABELS = ["<5%", "5-20%", "20-80%", ">=80%"]


def audit_ucsm_reported(
    ucsm_df: pd.DataFrame,
    min_breadth_pct: float = 80.0,
    min_identity_pct: float = 80.0,
) -> pd.DataFrame:
    """Pre-auditoria de los Anexos 2 y 3 usando solo las metricas que reporta la tesis.

    No requiere datos nuevos: clasifica cada ARG por amplitud de cobertura del contig
    y por identidad, y marca si cumpliria el criterio estricto (amplitud e identidad
    >= umbral). Es una diferencia de criterio, no una correccion de la tesis.
    """
    df = ucsm_df.copy()
    breadth = pd.to_numeric(df["contig_coverage_breadth"], errors="coerce")
    ident = pd.to_numeric(df["contig_percent_id"], errors="coerce")
    df["has_metrics"] = breadth.notna() & ident.notna()
    df["breadth_bin"] = pd.cut(breadth, bins=BREADTH_BINS, labels=BREADTH_LABELS, right=False).astype(object)
    df.loc[~df["has_metrics"], "breadth_bin"] = "sin_metricas"
    df["identity_ok"] = ident >= min_identity_pct
    df["breadth_ok"] = breadth >= min_breadth_pct
    df["passes_strict_reported"] = df["identity_ok"] & df["breadth_ok"]
    return df


def summarize_ucsm_audit(audited: pd.DataFrame) -> pd.DataFrame:
    """Resumen por sitio de la pre-auditoria (una fila por sitio + total)."""

    def _row(g: pd.DataFrame, label: str, run: str) -> Dict[str, object]:
        m = g[g["has_metrics"]]
        breadth = pd.to_numeric(m["contig_coverage_breadth"], errors="coerce")
        row: Dict[str, object] = {
            "site": label,
            "run_accession": run,
            "n_args_anexo": len(g),
            "n_con_metricas": len(m),
            "n_sin_metricas": int((~g["has_metrics"]).sum()),
            "amplitud_mediana_pct": round(float(breadth.median()), 2) if len(m) else np.nan,
            "amplitud_max_pct": round(float(breadth.max()), 2) if len(m) else np.nan,
        }
        for lab in BREADTH_LABELS:
            row[f"n_amplitud_{lab}"] = int((m["breadth_bin"] == lab).sum())
        row["n_identidad_lt80"] = int((~m["identity_ok"]).sum())
        row["n_cumple_estricto"] = int(m["passes_strict_reported"].sum())
        return row

    rows = [_row(g, site, g["run_accession"].iloc[0]) for site, g in audited.groupby("site", sort=False)]
    rows.append(_row(audited, "total", "-"))
    return pd.DataFrame(rows)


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
    parser.add_argument(
        "--rgi-contigs-csv",
        type=Path,
        default=None,
        help="CSV consolidado de RGI (CARD 3.2.6) con columna run_accession. Sin el, solo se hace la pre-auditoria.",
    )
    parser.add_argument("--out-csv", type=Path, default=Path("results/ucsm_validation.csv"))
    parser.add_argument("--audit-prefix", type=Path, default=Path("results/ucsm_preauditoria"))
    args = parser.parse_args()

    ucsm_df = pd.read_csv(args.ucsm_csv)
    if ucsm_df.empty:
        raise SystemExit(
            f"{args.ucsm_csv} esta vacio. Transcribe primero los Anexos 2 y 3 de la tesis UCSM."
        )

    audited = audit_ucsm_reported(ucsm_df)
    summary = summarize_ucsm_audit(audited)
    args.audit_prefix.parent.mkdir(parents=True, exist_ok=True)
    audited.to_csv(f"{args.audit_prefix}_genes.csv", index=False)
    summary.to_csv(f"{args.audit_prefix}_resumen.csv", index=False)
    print(summary.to_string(index=False))

    if args.rgi_contigs_csv is None:
        return
    rgi_df = pd.read_csv(args.rgi_contigs_csv)
    res = validate_ucsm_reproduction(ucsm_df, rgi_df)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(args.out_csv, index=False)
    print(f"Validacion UCSM guardada en {args.out_csv} ({len(res)} filas)")


if __name__ == "__main__":
    main()
