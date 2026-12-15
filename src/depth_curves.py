"""Curvas de profundidad (Fase 4): riqueza de ARGs detectados vs. pares de lecturas.

Entradas (todas reanudables desde Drive):
  - ARGs-OAP sobre los submuestreos: una tabla `unnormalized_count.subtype.txt` con columnas
    `<SRR>_p<pct>_s<semilla>`; y la tabla de la Fase 1 (profundidad completa, columnas `<SRR>`).
  - RGI bwt sobre los submuestreos: `<SRR>_p<pct>_s<semilla>.gene_mapping_data.txt`; y los de la
    Fase 1 (`<SRR>.gene_mapping_data.txt`).

Salidas:
  - depth_curves.csv: una fila por muestra x herramienta x fraccion x semilla (n_genes, n_classes).
  - depth_curves_resumen.csv: mediana / min / max por fraccion y fraccion respecto a la profundidad completa.
  - depth_recommendation.csv: profundidad minima con la que se recupera >= 90 % de los genes vistos a
    profundidad completa, y asintota de un ajuste de saturacion (Michaelis-Menten) como referencia.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

from src.compare_tools import explode_classes, load_args_oap, load_rgi_bwt

NAME_RE = re.compile(r"^(?P<run>SRR\d+)(?:_p(?P<pct>\d+)_s(?P<seed>\d+))?$")


def parse_name(name: str) -> Optional[Dict[str, object]]:
    """'SRR1_p25_s11' -> {run, pct=25, seed=11}; 'SRR1' -> pct=100, seed=0."""
    m = NAME_RE.match(str(name))
    if not m:
        return None
    return {
        "run": m["run"],
        "pct": int(m["pct"]) if m["pct"] else 100,
        "seed": int(m["seed"]) if m["seed"] else 0,
    }


def richness_rows(long_df: pd.DataFrame) -> pd.DataFrame:
    """n_genes y n_classes por (sample, tool) a partir de la tabla larga de compare_tools."""
    if long_df.empty:
        return pd.DataFrame(columns=["sample", "tool", "n_genes", "n_classes"])
    cls = explode_classes(long_df)
    g = long_df.groupby(["sample", "tool"])["gene_key"].nunique().rename("n_genes")
    c = cls.groupby(["sample", "tool"])["class"].nunique().rename("n_classes")
    return pd.concat([g, c], axis=1).reset_index()


def collect(
    args_oap_tables: List[Path],
    rgi_bwt_dirs: List[Path],
    runs: List[str],
    min_cov_bwt: float = 10.0,
) -> pd.DataFrame:
    """Riqueza por muestra/herramienta/fraccion/semilla (incluye la profundidad completa)."""
    frames = []
    for t in args_oap_tables:
        if Path(t).is_file():
            frames.append(load_args_oap(t))
    for d in rgi_bwt_dirs:
        for f in sorted(Path(d).glob("*.gene_mapping_data.txt")):
            name = f.name.replace(".gene_mapping_data.txt", "")
            if parse_name(name):
                frames.append(load_rgi_bwt(f, name, min_cov_pct=min_cov_bwt))
    if not frames:
        return pd.DataFrame()
    rich = richness_rows(pd.concat(frames, ignore_index=True))
    meta = rich["sample"].map(parse_name)
    rich = rich[meta.notna()].copy()
    meta = pd.DataFrame(list(meta.dropna()), index=rich.index)
    rich = pd.concat([meta, rich], axis=1)
    rich = rich[rich["run"].isin(runs)]
    return rich.sort_values(["run", "tool", "pct", "seed"]).reset_index(drop=True)


def add_zero_rows(rich: pd.DataFrame, names_by_tool: Dict[str, List[str]]) -> pd.DataFrame:
    """Agrega filas con 0 genes para submuestreos procesados que no detectaron nada."""
    rows = []
    have = set(zip(rich["tool"], rich["sample"]))
    for tool, names in names_by_tool.items():
        for n in names:
            meta = parse_name(n)
            if meta and (tool, n) not in have:
                rows.append({**meta, "sample": n, "tool": tool, "n_genes": 0, "n_classes": 0})
    return pd.concat([rich, pd.DataFrame(rows)], ignore_index=True) if rows else rich


def summarize(rich: pd.DataFrame, read_pairs: Dict[str, int]) -> pd.DataFrame:
    """Mediana/min/max por fraccion y fraccion de la riqueza a profundidad completa."""
    g = rich.groupby(["run", "tool", "pct"])["n_genes"]
    s = pd.concat([g.median().rename("median"), g.min().rename("min"), g.max().rename("max"),
                   g.size().rename("n_reps")], axis=1).reset_index()
    full = s[s["pct"] == 100].set_index(["run", "tool"])["median"]
    s["full_depth"] = [full.get((r, t), np.nan) for r, t in zip(s["run"], s["tool"])]
    s["frac_of_full"] = (s["median"] / s["full_depth"].replace(0, np.nan)).round(3)
    s["read_pairs"] = [int(round(read_pairs.get(r, np.nan) * p / 100)) if r in read_pairs else np.nan
                       for r, p in zip(s["run"], s["pct"])]
    return s


def _mm_fit(x: np.ndarray, y: np.ndarray):
    """Ajuste Michaelis-Menten y = a*x/(b+x). Devuelve (a, b) o None."""
    try:
        from scipy.optimize import curve_fit
    except ImportError:  # pragma: no cover
        return None
    if len(x) < 3 or np.nanmax(y) <= 0:
        return None
    try:
        (a, b), _ = curve_fit(lambda xx, a, b: a * xx / (b + xx), x, y,
                              p0=[np.nanmax(y) * 1.2, np.nanmedian(x)], bounds=([0, 0], [np.inf, np.inf]), maxfev=20000)
        return float(a), float(b)
    except Exception:
        return None


def recommend(rich: pd.DataFrame, summary: pd.DataFrame, read_pairs: Dict[str, int], target: float = 0.9) -> pd.DataFrame:
    """Profundidad minima para recuperar >= target de los genes vistos a profundidad completa."""
    rows = []
    for (run, tool), s in summary.groupby(["run", "tool"]):
        s = s.sort_values("pct")
        ok = s[(s["frac_of_full"] >= target) & (s["pct"] < 100)]
        r = rich[(rich["run"] == run) & (rich["tool"] == tool)]
        x = (r["pct"] / 100 * read_pairs.get(run, np.nan) / 1e6).to_numpy(dtype=float)
        fit = _mm_fit(x, r["n_genes"].to_numpy(dtype=float))
        full_m = read_pairs.get(run, np.nan) / 1e6
        row = {
            "run": run, "tool": tool,
            "n_genes_full": s.loc[s["pct"] == 100, "median"].max(),
            f"min_pct_{int(target * 100)}": int(ok["pct"].min()) if len(ok) else np.nan,
            f"min_read_pairs_M_{int(target * 100)}": round(float(ok["pct"].min()) / 100 * full_m, 2) if len(ok) else np.nan,
            "full_read_pairs_M": round(full_m, 2),
        }
        if fit:
            a, b = fit
            row["mm_asymptote"] = round(a, 1)
            row["mm_frac_observed_at_full"] = round((a * full_m / (b + full_m)) / a, 3) if a > 0 else np.nan
            # pares necesarios para llegar al target de la asintota: x = target*b/(1-target)
            row[f"mm_read_pairs_M_{int(target * 100)}pct_asymptote"] = round(target * b / (1 - target), 2)
        rows.append(row)
    return pd.DataFrame(rows)


def plot_curves(rich: pd.DataFrame, read_pairs: Dict[str, int], labels: Dict[str, str], out: Path) -> Optional[Path]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if rich.empty:
        return None
    tools = sorted(rich["tool"].unique())
    runs = [r for r in labels if r in set(rich["run"])] or list(dict.fromkeys(rich["run"]))
    colors = ["#257de0", "#f47230", "#00b894", "#f2a600"]
    fig, axes = plt.subplots(1, len(tools), figsize=(5.2 * len(tools), 4.2), squeeze=False)
    for ax, tool in zip(axes[0], tools):
        for i, run in enumerate(runs):
            r = rich[(rich["run"] == run) & (rich["tool"] == tool)].copy()
            if r.empty:
                continue
            r["x"] = r["pct"] / 100 * read_pairs.get(run, np.nan) / 1e6
            ax.scatter(r["x"], r["n_genes"], s=14, color=colors[i % 4], alpha=0.55, linewidths=0)
            med = r.groupby("x")["n_genes"].median()
            ax.plot(med.index, med.values, color=colors[i % 4], linewidth=2, label=labels.get(run, run))
        ax.set_title(tool, fontsize=10, loc="left", color="#191919")
        ax.set_xlabel("Pares de lecturas (millones)", fontsize=8.5)
        ax.set_ylabel("ARGs detectados", fontsize=8.5)
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        ax.grid(True, color="#e6e6e6", linewidth=0.6)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(labelsize=7.5)
    axes[0][-1].legend(fontsize=7.5, frameon=False, loc="lower right")
    fig.text(0.5, -0.03, "Submuestreo pareado al 10, 25, 50 y 75 % (3 semillas; puntos) y profundidad completa; línea = mediana.",
             ha="center", fontsize=8, color="#666666")
    fig.tight_layout()
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description="Curvas de profundidad de ARGs (Fase 4).")
    ap.add_argument("--samples", type=Path, default=Path("config/samples.csv"))
    ap.add_argument("--qc-csv", type=Path, required=True, help="qc_fastp_resumen.csv (read_pairs_after)")
    ap.add_argument("--args-oap-tables", type=Path, nargs="+", required=True,
                    help="unnormalized_count.subtype.txt de los submuestreos y de la Fase 1")
    ap.add_argument("--rgi-bwt-dirs", type=Path, nargs="+", required=True)
    ap.add_argument("--min-cov-bwt", type=float, default=10.0)
    ap.add_argument("--out-dir", type=Path, default=Path("results"))
    ap.add_argument("--fig-dir", type=Path, default=None)
    a = ap.parse_args()

    samples = pd.read_csv(a.samples)
    runs = list(samples["run_accession"])
    labels = dict(zip(samples["run_accession"], samples["site_name"]))
    qc = pd.read_csv(a.qc_csv)
    read_pairs = dict(zip(qc["run_accession"], qc["read_pairs_after"].astype(int)))

    rich = collect(a.args_oap_tables, a.rgi_bwt_dirs, runs, a.min_cov_bwt)
    names: Dict[str, List[str]] = {"ARGs-OAP": [], "RGI lecturas": []}
    for t in a.args_oap_tables:
        if t.is_file():
            names["ARGs-OAP"] += list(pd.read_csv(t, sep="\t", nrows=0).columns[1:])
    for d in a.rgi_bwt_dirs:
        names["RGI lecturas"] += [f.name.replace(".gene_mapping_data.txt", "") for f in d.glob("*.gene_mapping_data.txt")]
    rich = add_zero_rows(rich, names)
    rich = rich[rich["run"].isin(runs)].sort_values(["run", "tool", "pct", "seed"]).reset_index(drop=True)

    summ = summarize(rich, read_pairs)
    rec = recommend(rich, summ, read_pairs)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    rich.to_csv(a.out_dir / "depth_curves.csv", index=False)
    summ.to_csv(a.out_dir / "depth_curves_resumen.csv", index=False)
    rec.to_csv(a.out_dir / "depth_recommendation.csv", index=False)
    print(summ.to_string(index=False))
    print(rec.to_string(index=False))
    if a.fig_dir:
        a.fig_dir.mkdir(parents=True, exist_ok=True)
        print("figura:", plot_curves(rich, read_pairs, labels, a.fig_dir / "depth_curves.png"))


if __name__ == "__main__":
    main()
