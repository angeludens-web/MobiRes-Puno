"""Figuras de la Fase 3 a partir de las tablas de src/master_table.py.

1. context_bars.png         barras apiladas: fraccion de ARGs y MRGs por contexto en cada muestra
2. contig_maps.png          mapas de contigs (estilo gggenes) con ARG, MRG y tramos de integron/provirus
3. pair_comparison.png      log2 fold-change por clase dentro de cada par
4. gene_element_network.png red bipartita gen - elemento movil (aristas por muestra)

Uso:
  python -m src.context_figures --results-dir 07_results --annotation-dir 04_annotation \
      --mobilome-dir 03_mobilome --samples config/samples.csv --out-dir 07_results/figuras_fase3
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Optional

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import FancyArrow, Patch, Rectangle  # noqa: E402

from src.master_table import (  # noqa: E402
    CONTEXT_ORDER,
    load_genomad_proviruses,
    load_integron_spans,
    parse_prodigal_gff,
)

# Paleta categorica validada (slots 1-4 en orden fijo) + gris neutro para "cromosoma"
CONTEXT_COLORS = {
    "plasmid": "#257de0",
    "virus": "#f47230",
    "provirus": "#00b894",
    "integron": "#f2a600",
    "chromosome/unclassified": "#c9c9c9",
}
CONTEXT_LABELS = {
    "plasmid": "Plásmido",
    "virus": "Virus",
    "provirus": "Provirus",
    "integron": "Integrón (fuera de plásmido/virus)",
    "chromosome/unclassified": "Cromosoma / sin clasificar",
}
GENE_COLORS = {"ARG": "#257de0", "MRG": "#f47230", "other": "#d6d6d6"}
SAMPLE_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600"]
TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"


def _style(ax: plt.Axes) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=TEXT_2, labelsize=9)
    ax.yaxis.label.set_color(TEXT_2)
    ax.xaxis.label.set_color(TEXT_2)


def _sample_labels(samples: pd.DataFrame) -> Dict[str, str]:
    if samples is None or samples.empty:
        return {}
    return {r.run_accession: r.site_name.replace(" ", "\n", 1) + f"\n(Par {r.pair})" for r in samples.itertuples()}


# --------------------------------------------------------------------------------------
def plot_context_bars(context_summary: pd.DataFrame, samples: pd.DataFrame, out: Path) -> Optional[Path]:
    """Barras apiladas al 100 % por muestra, un panel para ARG y otro para MRG."""
    if context_summary.empty:
        return None
    labels = _sample_labels(samples)
    order = list(samples["run_accession"]) if samples is not None and not samples.empty else sorted(context_summary["sample"].unique())
    cats = [c for c in ["ARG", "MRG"] if c in set(context_summary["gene_category"])]
    fig, axes = plt.subplots(1, len(cats), figsize=(5.2 * len(cats), 4.4), sharey=True, squeeze=False)
    for ax, cat in zip(axes[0], cats):
        sub = context_summary[context_summary["gene_category"] == cat]
        piv = sub.pivot_table(index="sample", columns="context_label", values="fraction", aggfunc="sum", observed=False).reindex(order).fillna(0)
        n = sub.groupby("sample")["n_genes"].sum().reindex(order).fillna(0).astype(int)
        x = np.arange(len(order))
        bottom = np.zeros(len(order))
        for ctx in CONTEXT_ORDER:
            vals = piv[ctx].to_numpy() if ctx in piv.columns else np.zeros(len(order))
            ax.bar(x, vals, bottom=bottom, width=0.62, color=CONTEXT_COLORS[ctx],
                   edgecolor="white", linewidth=2, label=CONTEXT_LABELS[ctx])
            bottom += vals
        chrom = piv["chromosome/unclassified"].to_numpy() if "chromosome/unclassified" in piv.columns else np.zeros(len(order))
        for xi, ni, mv in zip(x, n, 1 - chrom):
            ax.text(xi, 1.02, f"móvil {mv:.0%}\nn = {ni}", ha="center", va="bottom", fontsize=8, color=TEXT, linespacing=1.3)
        ax.set_xticks(x, [labels.get(s, s) for s in order], fontsize=8.5)
        ax.set_ylim(0, 1.16)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0], ["0 %", "25 %", "50 %", "75 %", "100 %"])
        ax.set_title(f"{cat}s por contexto genético", fontsize=11, color=TEXT, loc="left")
        _style(ax)
    axes[0][0].set_ylabel("Fracción de genes detectados")
    handles = [Patch(color=CONTEXT_COLORS[c], label=CONTEXT_LABELS[c]) for c in CONTEXT_ORDER]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


# --------------------------------------------------------------------------------------
def select_contigs_for_maps(master: pd.DataFrame, coloc: pd.DataFrame, max_contigs: int = 8) -> pd.DataFrame:
    """Prioriza contigs con co-localizacion ARG-MRG y luego contigs moviles con mas genes ARG/MRG."""
    sub = master[master["gene_category"].isin(["ARG", "MRG"])]
    if sub.empty:
        return pd.DataFrame(columns=["sample", "contig"])
    score = sub.groupby(["sample", "contig"]).agg(
        n_genes=("gene", "size"), mobile=("is_mobile", "max"), n_cat=("gene_category", "nunique")
    ).reset_index()
    coloc_set = set(zip(coloc["sample"], coloc["contig"])) if not coloc.empty else set()
    score["coloc"] = [(s, c) in coloc_set for s, c in zip(score["sample"], score["contig"])]
    score["mobile"] = score["mobile"].astype(bool)
    score = score[score["coloc"] | score["mobile"]]
    score["both"] = score["coloc"] & score["mobile"]
    return score.sort_values(["both", "mobile", "coloc", "n_cat", "n_genes"], ascending=False).head(max_contigs)[["sample", "contig"]]


def plot_contig_maps(
    master: pd.DataFrame,
    contigs: pd.DataFrame,
    annotation_dir: Path,
    mobilome_dir: Path,
    out: Path,
    window_bp: int = 20_000,
) -> Optional[Path]:
    """Mapas lineales de contigs: CDS de Prodigal en gris, ARG y MRG coloreados y rotulados."""
    if contigs.empty:
        return None
    gff_cache: Dict[str, pd.DataFrame] = {}
    fig, axes = plt.subplots(len(contigs), 1, figsize=(10, 1.25 * len(contigs) + 0.9), squeeze=False)
    for ax, (sample, contig) in zip(axes[:, 0], contigs.itertuples(index=False)):
        if sample not in gff_cache:
            gff_cache[sample] = parse_prodigal_gff(Path(annotation_dir) / f"{sample}.gff")
        cds = gff_cache[sample]
        cds = cds[cds["contig"] == contig]
        genes = master[(master["sample"] == sample) & (master["contig"] == contig) & master["gene_category"].isin(["ARG", "MRG"])]
        # ventana centrada en los genes de interes (contigs largos)
        g_lo, g_hi = genes["start"].min(), genes["end"].max()
        length = genes["contig_length"].dropna().iloc[0] if "contig_length" in genes and genes["contig_length"].notna().any() else (cds["end"].max() if not cds.empty else g_hi)
        mid = (g_lo + g_hi) / 2 if pd.notna(g_lo) else length / 2
        lo = max(0, mid - window_bp / 2) if length > window_bp else 0
        hi = min(length, lo + window_bp) if length > window_bp else length

        ax.plot([lo, hi], [0, 0], color=TEXT_2, linewidth=1, zorder=1)
        integ = load_integron_spans(sample, mobilome_dir)
        for r in integ[integ["contig"] == contig].itertuples():
            if pd.notna(r.int_start):
                ax.add_patch(Rectangle((r.int_start, -0.55), r.int_end - r.int_start, 1.1, color=CONTEXT_COLORS["integron"], alpha=0.25, linewidth=0, zorder=0))
        prov = load_genomad_proviruses(sample, mobilome_dir)
        for r in prov[prov["contig"] == contig].itertuples():
            ax.add_patch(Rectangle((r.prov_start, -0.55), r.prov_end - r.prov_start, 1.1, color=CONTEXT_COLORS["provirus"], alpha=0.2, linewidth=0, zorder=0))

        # misma CDS con dos anotaciones (ARG y MRG): un solo rotulo "gen1/gen2", color del ARG
        key: Dict[tuple, tuple] = {}
        for s_, e_, cat, g in genes[["start", "end", "gene_category", "gene"]].dropna().itertuples(index=False):
            k = (int(s_), int(e_))
            if k in key:
                c0, g0 = key[k]
                key[k] = ("ARG" if "ARG" in (c0, cat) else c0, f"{g0}/{g}")
            else:
                key[k] = (cat, g)
        drawn = set()
        for r in cds.itertuples():
            if r.end < lo or r.start > hi:
                continue
            cat, gname = key.get((int(r.start), int(r.end)), ("other", None))
            _arrow(ax, r.start, r.end, r.strand, GENE_COLORS[cat])
            if gname:
                drawn.add((int(r.start), int(r.end)))
                ax.text((r.start + r.end) / 2, 0.62, gname, ha="center", va="bottom", fontsize=7.5, color=TEXT, rotation=20)
        for (s, e), (cat, gname) in key.items():  # hits sin CDS de Prodigal (modo nucleotido)
            if (s, e) not in drawn and s <= hi and e >= lo:
                _arrow(ax, s, e, "+", GENE_COLORS[cat])
                ax.text((s + e) / 2, 0.62, gname, ha="center", va="bottom", fontsize=7.5, color=TEXT, rotation=20)

        row = genes.iloc[0]
        ctx = row["context"] if row["context"] in ("plasmid", "virus") else "chromosome/unclassified"
        if ctx == "chromosome/unclassified" and (prov["contig"] == contig).any():
            extra_prov = " con región proviral"
        else:
            extra_prov = ""
        extra = f" · MOB: {row['mob_predicted_mobility']}" if pd.notna(row.get("mob_predicted_mobility")) else ""
        ax.set_title(f"{sample} · {contig} · {CONTEXT_LABELS.get(ctx, ctx)}{extra_prov}{extra} · {int(length):,} pb".replace(",", " "),
                     fontsize=8.5, color=TEXT, loc="left")
        ax.set_xlim(lo, hi)
        ax.set_ylim(-0.8, 1.6)
        ax.set_yticks([])
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.tick_params(axis="x", colors=TEXT_2, labelsize=7.5)
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v / 1000:.0f} kb"))
    handles = [
        Patch(color=GENE_COLORS["ARG"], label="ARG"),
        Patch(color=GENE_COLORS["MRG"], label="MRG (metal/biocida)"),
        Patch(color=GENE_COLORS["other"], label="Otra CDS"),
        Patch(color=CONTEXT_COLORS["integron"], alpha=0.35, label="Tramo de integrón"),
        Patch(color=CONTEXT_COLORS["provirus"], alpha=0.3, label="Región proviral"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def _arrow(ax: plt.Axes, start: float, end: float, strand: str, color: str) -> None:
    length = end - start
    head = min(abs(length) * 0.35, 250)
    if strand == "-":
        ax.add_patch(FancyArrow(end, 0, -length, 0, width=0.5, head_width=0.8, head_length=head,
                                length_includes_head=True, color=color, linewidth=0, zorder=2))
    else:
        ax.add_patch(FancyArrow(start, 0, length, 0, width=0.5, head_width=0.8, head_length=head,
                                length_includes_head=True, color=color, linewidth=0, zorder=2))


# --------------------------------------------------------------------------------------
def plot_pair_comparison(pairs: pd.DataFrame, out: Path, top: int = 12) -> Optional[Path]:
    """log2 fold-change (sample_2 / sample_1) por clase, un panel por par y categoria."""
    sub = pairs[(pairs["level"] == "class")].copy()
    if sub.empty:
        return None
    sub["metric"] = sub["log2fc_abund"].where(sub["log2fc_abund"].notna(), sub["log2fc_n_genes"])
    panels = [(p, c) for p in sorted(sub["pair"].unique()) for c in ["ARG", "MRG"] if ((sub["pair"] == p) & (sub["gene_category"] == c)).any()]
    fig, axes = plt.subplots(1, len(panels), figsize=(4.3 * len(panels), 5), squeeze=False)
    for ax, (pair, cat) in zip(axes[0], panels):
        d = sub[(sub["pair"] == pair) & (sub["gene_category"] == cat)].copy()
        d["tot"] = d["n_genes_1"] + d["n_genes_2"]
        d = d.sort_values("tot", ascending=False).head(top).iloc[::-1]
        y = np.arange(len(d))
        vals = d["metric"].fillna(0).to_numpy()
        colors = np.where(vals >= 0, "#f47230", "#257de0")
        ax.barh(y, vals, color=colors, height=0.6)
        ax.axvline(0, color=TEXT_2, linewidth=0.8)
        for yi, (v, note) in enumerate(zip(d["metric"], d["note"])):
            if pd.isna(v):
                ax.text(0.1, yi, note or "sin abundancia", va="center", fontsize=7, color=TEXT_2)
        ax.set_yticks(y, [str(c)[:28] for c in d["class"]], fontsize=7.5)
        l1, l2 = d["label_1"].iloc[0], d["label_2"].iloc[0]
        ax.set_title(f"Par {pair} · {cat}", fontsize=10, color=TEXT, loc="left")
        ax.set_xlabel(f"log2({l2} / {l1})", fontsize=8.5)
        _style(ax)
        ax.xaxis.grid(True, color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
    fig.text(0.5, -0.02, "Fold-change descriptivo de la abundancia (profundidad del contig por millón de pares); n = 1 por sitio, sin inferencia.",
             ha="center", fontsize=8, color=TEXT_2)
    fig.tight_layout()
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


# --------------------------------------------------------------------------------------
def plot_gene_element_network(edges: pd.DataFrame, samples: pd.DataFrame, out: Path, max_genes: int = 40) -> Optional[Path]:
    """Red bipartita: genes moviles (izquierda) - tipo de elemento (derecha); color = muestra."""
    if edges.empty:
        return None
    gene_tot = edges.groupby(["gene", "gene_category"])["n_genes"].sum().reset_index()
    gene_tot = gene_tot.sort_values(["gene_category", "n_genes"], ascending=[True, False]).groupby("gene_category").head(max_genes // 2)
    e = edges.merge(gene_tot[["gene"]], on="gene")
    genes = list(gene_tot.sort_values(["gene_category", "gene"])["gene"])
    elements = sorted(e["element"].unique())
    gy = dict(zip(genes, np.linspace(1, 0, max(len(genes), 2))[: len(genes)]))
    ey = dict(zip(elements, np.linspace(0.9, 0.1, max(len(elements), 2))[: len(elements)]))
    order = list(samples["run_accession"]) if samples is not None and not samples.empty else sorted(e["sample"].unique())
    scol = {s: SAMPLE_COLORS[i % len(SAMPLE_COLORS)] for i, s in enumerate(order)}
    names = _sample_labels(samples)

    fig, ax = plt.subplots(figsize=(8, max(4.5, 0.22 * len(genes) + 1)))
    offsets = {s: (i - (len(order) - 1) / 2) * 0.004 for i, s in enumerate(order)}
    for r in e.itertuples():
        ax.plot([0, 1], [gy[r.gene] + offsets.get(r.sample, 0), ey[r.element]], color=scol.get(r.sample, TEXT_2),
                linewidth=0.6 + 0.6 * np.log1p(r.n_genes), alpha=0.75)
    cat_of = dict(zip(gene_tot["gene"], gene_tot["gene_category"]))
    for g, y in gy.items():
        ax.plot(0, y, "o", color=GENE_COLORS.get(cat_of[g], TEXT_2), markersize=6, markeredgecolor="white", markeredgewidth=1.5, zorder=3)
        ax.text(-0.02, y, g, ha="right", va="center", fontsize=7.5, color=TEXT)
    for el, y in ey.items():
        ax.plot(1, y, "s", color=TEXT_2, markersize=8, zorder=3)
        ax.text(1.02, y, el, ha="left", va="center", fontsize=8.5, color=TEXT)
    ax.set_xlim(-0.35, 1.45)
    ax.axis("off")
    handles = [plt.Line2D([], [], color=scol[s], linewidth=2, label=names.get(s, s).replace("\n", " ")) for s in order if s in set(e["sample"])]
    handles += [plt.Line2D([], [], marker="o", linestyle="", color=GENE_COLORS[c], label=c) for c in ["ARG", "MRG"]]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=3, frameon=False, fontsize=8)
    ax.set_title("Genes de resistencia en elementos móviles", fontsize=11, color=TEXT, loc="left")
    fig.tight_layout()
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def main() -> None:
    p = argparse.ArgumentParser(description="Figuras de contexto de la Fase 3.")
    p.add_argument("--results-dir", type=Path, required=True)
    p.add_argument("--annotation-dir", type=Path, required=True)
    p.add_argument("--mobilome-dir", type=Path, required=True)
    p.add_argument("--samples", type=Path, default=Path("config/samples.csv"))
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--max-contigs", type=int, default=8)
    a = p.parse_args()

    r = a.results_dir
    samples = pd.read_csv(a.samples) if a.samples.exists() else pd.DataFrame()
    master = pd.read_csv(r / "master_table.csv", low_memory=False)
    coloc = pd.read_csv(r / "colocalization_arg_mrg.csv")
    a.out_dir.mkdir(parents=True, exist_ok=True)
    made: List[Optional[Path]] = [
        plot_context_bars(pd.read_csv(r / "context_summary.csv"), samples, a.out_dir / "context_bars.png"),
        plot_contig_maps(master, select_contigs_for_maps(master, coloc, a.max_contigs), a.annotation_dir, a.mobilome_dir, a.out_dir / "contig_maps.png"),
        plot_pair_comparison(pd.read_csv(r / "pair_comparison.csv"), a.out_dir / "pair_comparison.png"),
        plot_gene_element_network(pd.read_csv(r / "gene_element_edges.csv"), samples, a.out_dir / "gene_element_network.png"),
    ]
    for f in made:
        print("figura:", f if f else "(sin datos, omitida)")


if __name__ == "__main__":
    main()
