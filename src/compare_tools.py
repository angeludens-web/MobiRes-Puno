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
from typing import Dict, Iterable, List, Optional, Set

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


# --------------------------------------------------------------------------------------
# Comparacion de herramientas (RGI lecturas, RGI contigs, AMRFinderPlus, ARGs-OAP)
# --------------------------------------------------------------------------------------
CLASS_KEYS = [
    ("cephalosporin", "beta-lactam"), ("carbapenem", "beta-lactam"), ("penam", "beta-lactam"),
    ("penem", "beta-lactam"), ("monobactam", "beta-lactam"), ("beta-lactam", "beta-lactam"),
    ("beta_lactam", "beta-lactam"), ("aminoglycoside", "aminoglycoside"), ("tetracycline", "tetracycline"),
    ("glycylcycline", "tetracycline"), ("sulfonamide", "sulfonamide"), ("sulphonamide", "sulfonamide"),
    ("macrolide", "mls"), ("lincosamide", "mls"), ("streptogramin", "mls"), ("pleuromutilin", "mls"),
    ("fluoroquinolone", "quinolone"), ("quinolone", "quinolone"), ("phenicol", "phenicol"),
    ("chloramphenicol", "phenicol"), ("glycopeptide", "glycopeptide"), ("vancomycin", "glycopeptide"),
    ("trimethoprim", "trimethoprim"), ("diaminopyrimidine", "trimethoprim"), ("polymyxin", "polymyxin"),
    ("colistin", "polymyxin"), ("fosfomycin", "fosfomycin"), ("rifamycin", "rifamycin"), ("rifampin", "rifamycin"),
    ("nitroimidazole", "nitroimidazole"), ("nitrofuran", "nitrofuran"), ("bacitracin", "bacitracin"),
    ("fusidic", "fusidic acid"), ("mupirocin", "mupirocin"), ("aminocoumarin", "aminocoumarin"),
    ("disinfecting", "biocide"), ("antiseptic", "biocide"), ("quaternary ammonium", "biocide"),
    ("phosphonic", "fosfomycin"), ("florfenicol", "phenicol"), ("novobiocin", "aminocoumarin"),
    ("defensin", "peptide"), ("peptide", "peptide"),
    ("multidrug", "multidrug"), ("efflux", "multidrug"), ("bleomycin", "bleomycin"), ("streptothricin", "streptothricin"),
]


def canonical_classes(text: object, multidrug_min: int = 3) -> List[str]:
    """Clases canonicas de un texto de clase (CARD: 'a; b', NCBI: 'A/B', SARG: 'a').

    Un gen con >= `multidrug_min` clases distintas se cuenta como 'multidrug' (criterio de SARG),
    para no inflar la comparacion por clase con bombas de eflujo de amplio espectro.
    """
    if text is None or (isinstance(text, float) and np.isnan(text)):
        return ["unclassified"]
    out: List[str] = []
    for part in re.split(r"[;/,]", str(text).lower()):
        part = part.replace(" antibiotic", "").strip()
        if not part:
            continue
        canon = next((v for k, v in CLASS_KEYS if k in part), part)
        if canon not in out:
            out.append(canon)
    if len(out) >= multidrug_min:
        return ["multidrug"]
    return out or ["unclassified"]


def gene_key(name: object) -> str:
    """Clave de gen comparable entre CARD, NCBI y SARG: minusculas, sin 'bla' ni signos."""
    key = normalize_gene_name(name)
    return key[3:] if key.startswith("bla") and len(key) > 3 else key


LONG_COLS = ["sample", "tool", "gene", "gene_key", "drug_class"]


def _long(df: pd.DataFrame, sample: str, tool: str, gene_col: str, class_col: Optional[str]) -> pd.DataFrame:
    if df.empty:
        return pd.DataFrame(columns=LONG_COLS)
    out = pd.DataFrame(
        {
            "sample": sample,
            "tool": tool,
            "gene": df[gene_col].astype(str).to_numpy(),
            "drug_class": df[class_col].to_numpy() if class_col and class_col in df.columns else None,
        }
    )
    out["gene_key"] = out["gene"].map(gene_key)
    return out[LONG_COLS].drop_duplicates(["sample", "tool", "gene_key"])


def load_amrfinder_args(path: Path | str, sample: str) -> pd.DataFrame:
    """ARGs de AMRFinderPlus (Type == AMR)."""
    df = pd.read_csv(path, sep="\t", dtype=str)
    sym = "Element symbol" if "Element symbol" in df.columns else "Gene symbol"
    df = df[df.get("Type", pd.Series("AMR", index=df.index)).astype(str) == "AMR"]
    return _long(df, sample, "AMRFinderPlus", sym, "Class")


def load_rgi_main(path: Path | str, sample: str, tool: str = "RGI contigs",
                  cuts: Iterable[str] = ("Perfect", "Strict")) -> pd.DataFrame:
    """Hits de `rgi main` (por defecto Perfect + Strict)."""
    df = pd.read_csv(path, sep="\t", dtype=str)
    if "Cut_Off" in df.columns:
        df = df[df["Cut_Off"].isin(list(cuts))]
    return _long(df, sample, tool, "Best_Hit_ARO", "Drug Class")


def load_rgi_bwt(path: Path | str, sample: str, min_cov_pct: float = 10.0, min_reads: float = 2.0,
                 tool: str = "RGI lecturas") -> pd.DataFrame:
    """Genes de `rgi bwt` con cobertura media >= min_cov_pct y >= min_reads lecturas mapeadas."""
    df = pd.read_csv(path, sep="\t", dtype=str)
    cov = pd.to_numeric(df["Average Percent Coverage"], errors="coerce")
    reads = pd.to_numeric(df["All Mapped Reads"], errors="coerce")
    df = df[(cov >= min_cov_pct) & (reads >= min_reads)]
    return _long(df, sample, tool, "ARO Term", "Drug Class")


def load_args_oap(path: Path | str, samples: Optional[Iterable[str]] = None, min_value: float = 0.0,
                  tool: str = "ARGs-OAP") -> pd.DataFrame:
    """Subtipos de ARGs-OAP (tabla subtype: filas 'tipo__subtipo', una columna por muestra)."""
    df = pd.read_csv(path, sep="\t")
    first = df.columns[0]
    cols = [c for c in df.columns[1:] if samples is None or c in set(samples)]
    parts = df[first].astype(str).str.split("__", n=1, expand=True)
    df["_type"] = parts[0]
    df["_gene"] = parts[1] if parts.shape[1] > 1 else parts[0]
    frames = []
    for c in cols:
        sub = df[pd.to_numeric(df[c], errors="coerce").fillna(0) > min_value]
        frames.append(_long(sub, str(c), tool, "_gene", "_type"))
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=LONG_COLS)


def explode_classes(long_df: pd.DataFrame) -> pd.DataFrame:
    """Una fila por (muestra, herramienta, gen, clase canonica)."""
    d = long_df.copy()
    d["class"] = d["drug_class"].map(canonical_classes)
    return d.explode("class")


def tool_comparison(long_df: pd.DataFrame) -> Dict[str, pd.DataFrame]:
    """Jaccard por muestra entre herramientas, a nivel de gen y de clase, y tablas de pertenencia."""
    jac_rows, memb = [], []
    classes = explode_classes(long_df)
    for sample in sorted(long_df["sample"].unique()):
        d = long_df[long_df["sample"] == sample]
        c = classes[classes["sample"] == sample]
        tools = sorted(long_df["tool"].unique())
        for level, sets in [
            ("gen", {t: set(d.loc[d["tool"] == t, "gene_key"]) for t in tools}),
            ("clase", {t: set(c.loc[c["tool"] == t, "class"]) for t in tools}),
        ]:
            j = pairwise_jaccard(sets)
            j.insert(0, "level", level)
            j.insert(0, "sample", sample)
            jac_rows.append(j)
            m = upset_membership_table(sets, item_col="item")
            m.insert(0, "level", level)
            m.insert(0, "sample", sample)
            memb.append(m)
    counts = (
        long_df.groupby(["sample", "tool"]).size().rename("n_genes").reset_index()
        .merge(classes.groupby(["sample", "tool"])["class"].nunique().rename("n_classes").reset_index(),
               on=["sample", "tool"], how="outer")
    )
    return {
        "jaccard": pd.concat(jac_rows, ignore_index=True) if jac_rows else pd.DataFrame(),
        "membership": pd.concat(memb, ignore_index=True) if memb else pd.DataFrame(),
        "counts": counts,
    }


def summarize_ucsm_validation(res: pd.DataFrame) -> pd.DataFrame:
    """Resumen por sitio de la reproduccion UCSM (cuantos ARGs del anexo reaparecen)."""
    rows = []
    for site, g in list(res.groupby("site", sort=False)) + [("total", res)]:
        rows.append(
            {
                "site": site,
                "n_args_anexo": len(g),
                "n_reproducidos_cualquier_corte": int(g["reproduced_any"].sum()),
                "n_reproducidos_estricto": int(g["reproduced_strict"].sum()),
                "n_anexo_cumple_estricto": int(g["ucsm_passes_strict"].sum()),
            }
        )
    return pd.DataFrame(rows)


def plot_tool_comparison(comp: Dict[str, pd.DataFrame], labels: Dict[str, str], out: Path) -> Optional[Path]:
    """Matrices de Jaccard por muestra (fila 1: genes, fila 2: clases) y conteos por herramienta."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    jac = comp["jaccard"]
    if jac.empty:
        return None
    samples = list(dict.fromkeys(jac["sample"]))
    tools = sorted(set(jac["tool_a"]) | set(jac["tool_b"]))
    fig, axes = plt.subplots(2, len(samples), figsize=(3.3 * len(samples) + 1.2, 6.6), squeeze=False)
    for col, sample in enumerate(samples):
        for row, level in enumerate(["gen", "clase"]):
            ax = axes[row][col]
            mat = np.eye(len(tools))
            sub = jac[(jac["sample"] == sample) & (jac["level"] == level)]
            for r in sub.itertuples(index=False):
                a, b = tools.index(r.tool_a), tools.index(r.tool_b)
                mat[a, b] = mat[b, a] = r.jaccard
            im = ax.imshow(mat, vmin=0, vmax=1, cmap="Blues")
            for a in range(len(tools)):
                for b in range(len(tools)):
                    ax.text(b, a, f"{mat[a, b]:.2f}", ha="center", va="center", fontsize=7.5,
                            color="white" if mat[a, b] > 0.6 else "#191919")
            ax.set_xticks(range(len(tools)), tools if row == 1 else [""] * len(tools), rotation=40, ha="right", fontsize=7.5)
            ax.set_yticks(range(len(tools)), tools if col == 0 else [""] * len(tools), fontsize=7.5)
            if row == 0:
                ax.set_title(labels.get(sample, sample), fontsize=9.5, color="#191919")
            if col == 0:
                ax.set_ylabel("Jaccard por " + ("gen" if level == "gen" else "clase de fármaco"), fontsize=8.5)
    fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.6, label="Índice de Jaccard")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Validacion metodologica (Fase 4): reproduccion UCSM y comparacion de herramientas.")
    sub = parser.add_subparsers(dest="cmd")

    pu = sub.add_parser("ucsm", help="Pre-auditoria de los anexos y, con --rgi-dir, reproduccion con RGI (CARD 3.2.6).")
    pu.add_argument("--ucsm-csv", type=Path, default=Path("config/ucsm_args_anexos.csv"))
    pu.add_argument("--rgi-dir", type=Path, default=None, help="Carpeta con rgi_main_card326_<SRR>.txt")
    pu.add_argument("--out-dir", type=Path, default=Path("results"))

    pt = sub.add_parser("tools", help="Jaccard RGI (lecturas y contigs) vs AMRFinderPlus vs ARGs-OAP.")
    pt.add_argument("--samples", type=Path, default=Path("config/samples.csv"))
    pt.add_argument("--rgi-bwt-dir", type=Path, required=True)
    pt.add_argument("--rgi-main-dir", type=Path, required=True, help="Carpeta con rgi_main_card<ver>_<SRR>.txt")
    pt.add_argument("--rgi-main-tag", default="card402")
    pt.add_argument("--amrfinder-dir", type=Path, required=True)
    pt.add_argument("--args-oap-table", type=Path, required=True, help="unnormalized_count.subtype.txt")
    pt.add_argument("--min-cov-bwt", type=float, default=10.0)
    pt.add_argument("--out-dir", type=Path, default=Path("results"))
    pt.add_argument("--fig-dir", type=Path, default=None)
    args = parser.parse_args()

    if args.cmd == "tools":
        samples = pd.read_csv(args.samples)
        runs = list(samples["run_accession"])
        frames = []
        for s in runs:
            frames.append(load_rgi_bwt(args.rgi_bwt_dir / f"{s}.gene_mapping_data.txt", s, min_cov_pct=args.min_cov_bwt))
            frames.append(load_rgi_main(args.rgi_main_dir / f"rgi_main_{args.rgi_main_tag}_{s}.txt", s))
            frames.append(load_amrfinder_args(args.amrfinder_dir / f"amrfinder_{s}.tsv", s))
        frames.append(load_args_oap(args.args_oap_table, samples=runs))
        long_df = pd.concat(frames, ignore_index=True)
        comp = tool_comparison(long_df)
        args.out_dir.mkdir(parents=True, exist_ok=True)
        long_df.to_csv(args.out_dir / "tool_genes_long.csv", index=False)
        comp["jaccard"].to_csv(args.out_dir / "tool_jaccard.csv", index=False)
        comp["membership"].to_csv(args.out_dir / "tool_membership.csv", index=False)
        comp["counts"].to_csv(args.out_dir / "tool_counts.csv", index=False)
        print(comp["counts"].pivot(index="sample", columns="tool", values="n_genes").to_string())
        if args.fig_dir:
            args.fig_dir.mkdir(parents=True, exist_ok=True)
            labels = dict(zip(samples["run_accession"], samples["site_name"]))
            f = plot_tool_comparison(comp, labels, args.fig_dir / "tool_jaccard.png")
            print(f"figura: {f}")
        return

    # por defecto (o 'ucsm'): pre-auditoria + reproduccion si hay salidas de RGI
    ucsm_csv = getattr(args, "ucsm_csv", Path("config/ucsm_args_anexos.csv"))
    out_dir = getattr(args, "out_dir", Path("results"))
    rgi_dir = getattr(args, "rgi_dir", None)
    ucsm_df = pd.read_csv(ucsm_csv)
    if ucsm_df.empty:
        raise SystemExit(f"{ucsm_csv} esta vacio. Transcribe primero los Anexos 2 y 3 de la tesis UCSM.")
    out_dir.mkdir(parents=True, exist_ok=True)
    audited = audit_ucsm_reported(ucsm_df)
    audited.to_csv(out_dir / "ucsm_preauditoria_genes.csv", index=False)
    summary = summarize_ucsm_audit(audited)
    summary.to_csv(out_dir / "ucsm_preauditoria_resumen.csv", index=False)
    print(summary.to_string(index=False))
    if rgi_dir is None:
        return
    frames = []
    for run in ucsm_df["run_accession"].unique():
        f = rgi_dir / f"rgi_main_card326_{run}.txt"
        if f.is_file():
            d = pd.read_csv(f, sep="\t", dtype=str)
            d["run_accession"] = run
            frames.append(d)
        else:
            print(f"[aviso] falta {f}")
    if not frames:
        return
    res = validate_ucsm_reproduction(ucsm_df, pd.concat(frames, ignore_index=True))
    res.to_csv(out_dir / "ucsm_validation.csv", index=False)
    rs = summarize_ucsm_validation(res)
    rs.to_csv(out_dir / "ucsm_validation_resumen.csv", index=False)
    print(rs.to_string(index=False))


if __name__ == "__main__":
    main()
