"""Heatmaps de Fase 1: clases de ARGs (presencia) y MRGs (abundancia) por muestra.

Entradas (results/):
  - args_oap_normalized_cell.txt : abundancia de ARGs por clase normalizada por célula (ARGs-OAP v3)
  - tool_genes_long.csv      : presencia de genes ARG por muestra (ARGs-OAP, sin abundancia)
  - mrg_bacmet_lecturas.csv  : lecturas y RPM por gen MRG (BacMet, DIAMOND)

Salidas (results/figuras_fase1/):
  - heatmap_arg_clases_abundancia.png : abundancia ARG por clase y muestra (ARGs-OAP normalizado por célula)
  - heatmap_arg_clases_presencia.png  : nº de genes ARG distintos por clase y muestra
  - heatmap_mrg_rpm.png               : log10(RPM + 1) de MRG por muestra (top 40 genes)
  - matriz_arg_clases_presencia.csv
  - matriz_mrg_rpm.csv
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "figuras_fase1"
OUT.mkdir(parents=True, exist_ok=True)

TOP_MRG = 40


def heatmap_arg_clases() -> pd.DataFrame:
    genes = pd.read_csv(RESULTS / "tool_genes_long.csv")
    arg = genes[genes["tool"] == "ARGs-OAP"]
    mat = (
        arg.groupby(["drug_class", "sample"])["gene_key"]
        .nunique()
        .unstack("sample", fill_value=0)
    )
    mat = mat.loc[mat.sum(axis=1).sort_values(ascending=False).index]
    mat.to_csv(OUT / "matriz_arg_clases_presencia.csv")

    fig_h = max(4, 0.28 * len(mat) + 2)
    fig, ax = plt.subplots(figsize=(9, fig_h))
    sns.heatmap(mat, annot=True, fmt="d", cmap="Blues", linewidths=0.4,
                cbar_kws={"label": "Nº de genes ARG distintos"}, ax=ax)
    ax.set_title("ARGs por clase y muestra (ARGs-OAP, presencia)", fontsize=11)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=30, ha="right")
    ax.set_xlabel("Muestra (run)")
    ax.set_ylabel("Clase de fármaco")
    fig.tight_layout()
    fig.savefig(OUT / "heatmap_arg_clases_presencia.png", dpi=300)
    plt.close(fig)
    return mat


def heatmap_arg_abundancia() -> pd.DataFrame:
    """Abundancia de ARGs por clase normalizada por célula (ARGs-OAP v3, normalized_cell.type)."""
    mat = pd.read_csv(RESULTS / "args_oap_normalized_cell.txt", sep="\t", index_col="type")
    mat = mat.loc[mat.sum(axis=1).sort_values(ascending=False).index]
    mat.to_csv(OUT / "matriz_arg_clases_abundancia.csv")

    fig_h = max(4, 0.28 * len(mat) + 2)
    fig, ax = plt.subplots(figsize=(9, fig_h))
    sns.heatmap(mat, annot=True, fmt=".3f", cmap="Blues", linewidths=0.4,
                cbar_kws={"label": "Abundancia normalizada por célula (ARGs-OAP)"}, ax=ax)
    ax.set_title("ARGs por clase y muestra (ARGs-OAP v3, normalizado por célula)", fontsize=11)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=30, ha="right")
    ax.set_xlabel("Muestra (run)")
    ax.set_ylabel("Clase de fármaco")
    fig.tight_layout()
    fig.savefig(OUT / "heatmap_arg_clases_abundancia.png", dpi=300)
    plt.close(fig)
    return mat


def heatmap_mrg() -> pd.DataFrame:
    mrg = pd.read_csv(RESULTS / "mrg_bacmet_lecturas.csv")
    pivot = mrg.pivot_table(index="gene", columns="run_accession",
                            values="reads_per_million_pairs", aggfunc="sum",
                            fill_value=0)
    top = pivot.sum(axis=1).sort_values(ascending=False).head(TOP_MRG).index
    pivot = pivot.loc[top]
    pivot.to_csv(OUT / "matriz_mrg_rpm.csv")

    logm = np.log10(pivot + 1)
    fig_h = max(5, 0.25 * len(logm) + 2)
    fig, ax = plt.subplots(figsize=(7, fig_h))
    sns.heatmap(logm, cmap="viridis", linewidths=0.2,
                cbar_kws={"label": "log10(RPM + 1)"}, ax=ax)
    ax.set_title(f"MRG por muestra (top {len(logm)} genes, BacMet/DIAMOND)")
    ax.set_xlabel("Muestra (run)")
    ax.set_ylabel("Gen MRG")
    fig.tight_layout()
    fig.savefig(OUT / "heatmap_mrg_rpm.png", dpi=300)
    plt.close(fig)
    return pivot


if __name__ == "__main__":
    try:
        a = heatmap_arg_clases()
        ab = heatmap_arg_abundancia()
        m = heatmap_mrg()
    except FileNotFoundError as e:
        print(f"Falta un archivo de entrada: {e}", file=sys.stderr)
        sys.exit(1)
    print(f"ARG presencia: {a.shape[0]} clases x {a.shape[1]} muestras")
    print(f"ARG abundancia: {ab.shape[0]} clases x {ab.shape[1]} muestras")
    print(f"MRG: {m.shape[0]} genes x {m.shape[1]} muestras")
