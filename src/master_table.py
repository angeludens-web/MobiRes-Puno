"""Construccion de la tabla maestra del mobiloma y resistoma (Fase 3).

Integra por muestra:
  - AMRFinderPlus (--plus, modo combinado proteina + nucleotido): ARGs + genes de estres/metales/biocidas
  - DIAMOND blastp vs BacMet2 (EXP): MRGs/biocidas (identidad >= 50 %, cobertura de la proteina >= 80 %)
  - Prodigal (.gff): coordenadas de cada proteina y longitud de cada contig
  - geNomad: plasmido / virus / provirus (el provirus solo cuenta si el gen cae dentro de sus coordenadas)
  - CheckV: calidad de los contigs virales (contexto viral "estricto" = calidad media o superior)
  - MOB-suite (mob_typer): movilidad predicha (conjugative / mobilizable / non-mobilizable), MOB, Inc
  - IntegronFinder: integrones (complete / CALIN / In0); el gen esta "en integron" si cae dentro de su tramo
  - Profundidad media por contig (minimap2 + samtools coverage, notebook 02)
  - Opcional: taxonomia de contigs

Genera (en --out-dir):
  1. master_table.csv                una fila por gen detectado (protein/locus x categoria)
  2. mobile_fraction_summary.csv     fraccion movil por muestra y categoria (+ IC bootstrap 95 %)
  3. context_summary.csv             genes por contexto (para barras apiladas)
  4. colocalization_arg_mrg.csv      pares ARG-MRG en el mismo contig a <= 10 kb
  5. pair_comparison.csv             comparacion descriptiva dentro de cada par (fold-change)
  6. gene_element_edges.csv          aristas gen - elemento - muestra (red)

Uso:
  python -m src.master_table --annotation-dir 04_annotation --mobilome-dir 03_mobilome \
      --qc-csv results/qc_fastp_resumen.csv --samples config/samples.csv --out-dir 07_results
"""

from __future__ import annotations

import argparse
import glob
import re
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
import pandas as pd

DEFAULT_RUNS = ["SRR41376980", "SRR41376979", "SRR41599513", "SRR41599514"]
MOBILE_CONTEXTS = {"plasmid", "virus", "provirus"}
CHECKV_MEDIUM_OR_BETTER = {"Complete", "High-quality", "Medium-quality"}
CONTEXT_ORDER = ["plasmid", "virus", "provirus", "integron", "chromosome/unclassified"]

GENE_COLS = [
    "protein_id",
    "contig",
    "gene",
    "gene_name",
    "gene_category",
    "drug_or_metal_class",
    "subclass",
    "method",
    "pident",
    "qcov",
    "scov",
    "start",
    "end",
    "source",
]


# --------------------------------------------------------------------------------------
# Utilidades
# --------------------------------------------------------------------------------------
def contig_of(protein_id: str) -> str:
    """Extrae el nombre del contig desde un ID de Prodigal (<contig>_<n>)."""
    text = str(protein_id).strip()
    if "_" in text:
        return text.rsplit("_", 1)[0]
    return text


def _find_first(patterns: List[str]) -> Optional[Path]:
    for pat in patterns:
        matches = sorted(glob.glob(pat))
        if matches:
            return Path(matches[0])
    return None


def _read_tsv(path: Path, **kwargs) -> pd.DataFrame:
    """Lee un TSV devolviendo un DataFrame vacio si el archivo no tiene datos."""
    try:
        return pd.read_csv(path, sep="\t", **kwargs)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def _overlaps(start: float, end: float, s2: float, e2: float) -> bool:
    if pd.isna(start) or pd.isna(end):
        return False
    lo, hi = min(start, end), max(start, end)
    return not (hi < s2 or lo > e2)


def _na_id(value: object) -> bool:
    return pd.isna(value) or str(value).strip() in {"", "NA", "nan", "None"}


# --------------------------------------------------------------------------------------
# Prodigal
# --------------------------------------------------------------------------------------
def parse_prodigal_gff(gff_path: Path) -> pd.DataFrame:
    """Extrae protein_id, contig, start, end y strand de los CDS de un GFF de Prodigal."""
    rows: List[Dict[str, object]] = []
    if not Path(gff_path).exists():
        return pd.DataFrame(columns=["protein_id", "contig", "start", "end", "strand"])

    with Path(gff_path).open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            m = re.search(r"ID=([^;]+)", parts[8])
            if not m:
                continue
            # Prodigal GFF usa ID=<contig_idx>_<orf_idx>; el .faa usa <contig>_<orf_idx>
            orf_idx = m.group(1).rsplit("_", 1)[-1]
            rows.append(
                {
                    "protein_id": f"{parts[0]}_{orf_idx}",
                    "contig": parts[0],
                    "start": int(parts[3]),
                    "end": int(parts[4]),
                    "strand": parts[6],
                }
            )
    return pd.DataFrame(rows, columns=["protein_id", "contig", "start", "end", "strand"])


def parse_gff_contig_lengths(gff_path: Path) -> pd.DataFrame:
    """Longitud de cada contig desde las lineas '# Sequence Data: ...seqlen=N;seqhdr="X"' de Prodigal."""
    rows: List[Dict[str, object]] = []
    if not Path(gff_path).exists():
        return pd.DataFrame(columns=["contig", "contig_length"])
    pat = re.compile(r'seqlen=(\d+);seqhdr="([^"]*)"')
    with Path(gff_path).open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("# Sequence Data:"):
                m = pat.search(line)
                if m:
                    rows.append({"contig": m.group(2).split()[0], "contig_length": int(m.group(1))})
    return pd.DataFrame(rows, columns=["contig", "contig_length"]).drop_duplicates("contig")


# --------------------------------------------------------------------------------------
# Mobiloma (geNomad, CheckV, MOB-suite, IntegronFinder)
# --------------------------------------------------------------------------------------
def _genomad_summary(sample: str, mobilome_dir: Path, kind: str) -> Optional[Path]:
    return _find_first(
        [
            str(mobilome_dir / f"genomad_{sample}" / "*_summary" / f"*_{kind}_summary.tsv"),
            str(mobilome_dir / f"genomad_{sample}" / f"*_{kind}_summary.tsv"),
        ]
    )


def load_genomad_context(sample: str, mobilome_dir: Path) -> pd.DataFrame:
    """Contigs completos clasificados como plasmido o virus (una fila por contig).

    Los provirus (regiones dentro de un contig) se cargan aparte con load_genomad_proviruses.
    """
    cols = ["contig", "context", "genomad_score"]
    frames: List[pd.DataFrame] = []

    plas_file = _genomad_summary(sample, mobilome_dir, "plasmid")
    if plas_file:
        plas = _read_tsv(plas_file)
        if not plas.empty and "seq_name" in plas.columns:
            frames.append(
                pd.DataFrame(
                    {
                        "contig": plas["seq_name"].astype(str),
                        "context": "plasmid",
                        "genomad_score": plas.get("plasmid_score", pd.NA),
                    }
                )
            )

    vir_file = _genomad_summary(sample, mobilome_dir, "virus")
    if vir_file:
        vir = _read_tsv(vir_file)
        if not vir.empty and "seq_name" in vir.columns:
            names = vir["seq_name"].astype(str)
            whole = ~names.str.contains(r"\|provirus", regex=True)
            frames.append(
                pd.DataFrame(
                    {
                        "contig": names[whole],
                        "context": "virus",
                        "genomad_score": vir.loc[whole, "virus_score"] if "virus_score" in vir.columns else pd.NA,
                    }
                )
            )

    if not frames:
        return pd.DataFrame(columns=cols)
    combined = pd.concat(frames, ignore_index=True)
    prio = {"plasmid": 0, "virus": 1}
    combined["_p"] = combined["context"].map(prio)
    return combined.sort_values(["contig", "_p"]).drop_duplicates("contig").drop(columns="_p")[cols]


def load_genomad_proviruses(sample: str, mobilome_dir: Path) -> pd.DataFrame:
    """Regiones provirales: 'contig|provirus_<inicio>_<fin>' -> contig, prov_start, prov_end."""
    cols = ["contig", "provirus_id", "prov_start", "prov_end", "genomad_score"]
    vir_file = _genomad_summary(sample, mobilome_dir, "virus")
    if not vir_file:
        return pd.DataFrame(columns=cols)
    vir = _read_tsv(vir_file)
    if vir.empty or "seq_name" not in vir.columns:
        return pd.DataFrame(columns=cols)
    rows = []
    for _, r in vir.iterrows():
        name = str(r["seq_name"])
        m = re.search(r"^(.*)\|provirus_(\d+)_(\d+)$", name)
        if m:
            rows.append(
                {
                    "contig": m.group(1),
                    "provirus_id": name,
                    "prov_start": int(m.group(2)),
                    "prov_end": int(m.group(3)),
                    "genomad_score": r.get("virus_score", pd.NA),
                }
            )
    return pd.DataFrame(rows, columns=cols)


def load_checkv(sample: str, mobilome_dir: Path) -> pd.DataFrame:
    """Calidad y completitud viral desde CheckV (quality_summary.tsv), indexada por seq_name de geNomad."""
    cols = ["seq_name", "checkv_quality", "checkv_completeness"]
    cv_file = _find_first(
        [
            str(mobilome_dir / f"checkv_{sample}" / "quality_summary.tsv"),
            str(mobilome_dir / f"checkv_{sample}_quality_summary.tsv"),
        ]
    )
    if not cv_file:
        return pd.DataFrame(columns=cols)
    cv = _read_tsv(cv_file)
    if cv.empty or "contig_id" not in cv.columns:
        return pd.DataFrame(columns=cols)
    return pd.DataFrame(
        {
            "seq_name": cv["contig_id"].astype(str),
            "checkv_quality": cv.get("checkv_quality", pd.NA),
            "checkv_completeness": cv.get("completeness", pd.NA),
        }
    ).drop_duplicates("seq_name")


def load_mob_typer(sample: str, mobilome_dir: Path) -> pd.DataFrame:
    """Movilidad, relaxasa (MOB) y replicon (Inc) desde MOB-suite mob_typer --multi."""
    cols = ["contig", "mob_predicted_mobility", "mob_relaxase_type", "mob_rep_type"]
    mob_file = _find_first(
        [
            str(mobilome_dir / f"mobtyper_{sample}.tsv"),
            str(mobilome_dir / f"mob_{sample}" / "mobtyper_results.txt"),
        ]
    )
    if not mob_file:
        return pd.DataFrame(columns=cols)
    mob = _read_tsv(mob_file)
    if mob.empty or "sample_id" not in mob.columns:
        return pd.DataFrame(columns=cols)
    return pd.DataFrame(
        {
            "contig": mob["sample_id"].astype(str).str.split().str[0],
            "mob_predicted_mobility": mob.get("predicted_mobility", pd.NA),
            "mob_relaxase_type": mob.get("relaxase_type(s)", pd.NA),
            "mob_rep_type": mob.get("rep_type(s)", pd.NA),
        }
    ).drop_duplicates("contig")


def load_integron_spans(sample: str, mobilome_dir: Path) -> pd.DataFrame:
    """Tramos de integron: una fila por (contig, ID_integron) con tipo y coordenadas min/max.

    Si el archivo no trae pos_beg/pos_end, el tramo queda sin coordenadas (se usa a nivel de contig).
    """
    cols = ["contig", "integron_id", "integron_type", "int_start", "int_end"]
    files = sorted(glob.glob(str(mobilome_dir / f"integrons_{sample}" / "**" / "*.integrons"), recursive=True))
    frames: List[pd.DataFrame] = []
    for fpath in files:
        df = _read_tsv(Path(fpath), comment="#")
        if df.empty or "ID_replicon" not in df.columns:
            continue
        sub = pd.DataFrame(
            {
                "contig": df["ID_replicon"].astype(str),
                "integron_id": df["ID_integron"].astype(str) if "ID_integron" in df.columns else "integron_1",
                "integron_type": df["type"].astype(str) if "type" in df.columns else "integron",
                "int_start": pd.to_numeric(df["pos_beg"], errors="coerce") if "pos_beg" in df.columns else np.nan,
                "int_end": pd.to_numeric(df["pos_end"], errors="coerce") if "pos_end" in df.columns else np.nan,
            }
        )
        frames.append(sub)
    if not frames:
        return pd.DataFrame(columns=cols)
    allint = pd.concat(frames, ignore_index=True)
    spans = (
        allint.groupby(["contig", "integron_id"], as_index=False)
        .agg(
            integron_type=("integron_type", "first"),
            int_start=("int_start", "min"),
            int_end=("int_end", "max"),
        )
    )
    return spans[cols]


def load_optional_contig_table(path: Optional[Path], rename_map: Dict[str, str]) -> pd.DataFrame:
    targets = [t for t in dict.fromkeys(rename_map.values()) if t != "contig"]
    if path is None or not Path(path).exists():
        return pd.DataFrame(columns=["contig"] + targets)
    df = pd.read_csv(path, sep="\t" if Path(path).suffix in {".tsv", ".txt"} else ",")
    df = df.rename(columns={k: v for k, v in rename_map.items() if k in df.columns})
    df = df.loc[:, ~df.columns.duplicated()]
    keep = [c for c in ["contig"] + targets if c in df.columns]
    return df[keep].drop_duplicates("contig")


# --------------------------------------------------------------------------------------
# Anotacion (AMRFinderPlus y BacMet)
# --------------------------------------------------------------------------------------
def _classify_amrfinder(row_type: str, row_subtype: str) -> str:
    t = str(row_type).upper()
    st = str(row_subtype).upper()
    if t == "AMR":
        return "ARG"
    if t == "STRESS" and ("METAL" in st or "BIOCIDE" in st):
        return "MRG"
    if t == "STRESS":
        return "STRESS"
    return t or "ARG"


def load_amrfinder(sample: str, annotation_dir: Path) -> pd.DataFrame:
    """Carga AMRFinderPlus (--plus) normalizando nombres de columna entre versiones 3.x y 4.x."""
    amr_file = Path(annotation_dir) / f"amrfinder_{sample}.tsv"
    if not amr_file.exists():
        return pd.DataFrame(columns=GENE_COLS)
    amr = _read_tsv(amr_file)
    if amr.empty:
        return pd.DataFrame(columns=GENE_COLS)

    def pick(*names: str) -> Optional[str]:
        return next((c for c in names if c in amr.columns), None)

    pid_col = pick("Protein id", "Protein identifier")
    contig_col = pick("Contig id", "Contig identifier")
    sym_col = pick("Element symbol", "Gene symbol")
    name_col = pick("Element name", "Sequence name")
    type_col = pick("Type", "Element type")
    subtype_col = pick("Subtype", "Element subtype")
    id_col = pick("% Identity to reference", "% Identity to reference sequence")
    cov_col = pick("% Coverage of reference", "% Coverage of reference sequence")
    if sym_col is None:
        raise ValueError(f"Columnas inesperadas en {amr_file}: {list(amr.columns)}")

    n = len(amr)
    proteins = amr[pid_col].map(lambda v: pd.NA if _na_id(v) else str(v)) if pid_col else pd.Series([pd.NA] * n)
    if contig_col and amr[contig_col].notna().any():
        contigs = amr[contig_col].astype(str)
    else:
        contigs = proteins.map(lambda p: pd.NA if pd.isna(p) else contig_of(p))
    raw_types = amr[type_col].fillna("AMR") if type_col else pd.Series(["AMR"] * n)
    raw_sub = amr[subtype_col].fillna("") if subtype_col else pd.Series([""] * n)

    return pd.DataFrame(
        {
            "protein_id": proteins.values,
            "contig": contigs.values,
            "gene": amr[sym_col].astype(str).values,
            "gene_name": amr[name_col].astype(str).values if name_col else pd.NA,
            "gene_category": [_classify_amrfinder(t, s) for t, s in zip(raw_types, raw_sub)],
            "drug_or_metal_class": amr["Class"].astype(str).values if "Class" in amr.columns else pd.NA,
            "subclass": amr["Subclass"].astype(str).values if "Subclass" in amr.columns else pd.NA,
            "method": amr["Method"].astype(str).values if "Method" in amr.columns else pd.NA,
            "pident": pd.to_numeric(amr[id_col], errors="coerce").values if id_col else np.nan,
            "qcov": pd.to_numeric(amr[cov_col], errors="coerce").values if cov_col else np.nan,
            "scov": np.nan,
            "start": pd.to_numeric(amr["Start"], errors="coerce").values if "Start" in amr.columns else np.nan,
            "end": pd.to_numeric(amr["Stop"], errors="coerce").values if "Stop" in amr.columns else np.nan,
            "source": "AMRFinderPlus",
        }
    )[GENE_COLS]


def load_bacmet_mapping(path: Optional[Path]) -> Dict[str, str]:
    """BacMet_ID -> compuestos (archivo BacMet2_EXP.*.mapping.txt). Vacio si no existe."""
    if path is None or not Path(path).exists():
        return {}
    df = _read_tsv(Path(path))
    if df.empty:
        return {}
    id_col = next((c for c in df.columns if re.search(r"bacmet.*id", c, re.I)), df.columns[0])
    comp_col = next((c for c in df.columns if re.search(r"compound", c, re.I)), None)
    if comp_col is None:
        return {}
    return dict(zip(df[id_col].astype(str).str.strip(), df[comp_col].astype(str).str.strip()))


def load_bacmet(
    sample: str,
    annotation_dir: Path,
    min_pident: float = 50.0,
    min_qcov: float = 80.0,
    mapping: Optional[Dict[str, str]] = None,
) -> pd.DataFrame:
    """DIAMOND blastp vs BacMet2 EXP.

    Acepta outfmt 6 de 6 columnas (qseqid sseqid pident length qcovhsp evalue) o de 8
    (qseqid sseqid pident length qcovhsp scovhsp evalue bitscore).
    """
    bac_file = Path(annotation_dir) / f"bacmet_{sample}.tsv"
    if not bac_file.exists():
        return pd.DataFrame(columns=GENE_COLS)
    raw = _read_tsv(bac_file, header=None)
    if raw.empty:
        return pd.DataFrame(columns=GENE_COLS)
    if raw.shape[1] >= 8:
        names = ["protein_id", "hit", "pident", "length", "qcov", "scov", "evalue", "bitscore"]
    else:
        names = ["protein_id", "hit", "pident", "length", "qcov", "evalue"]
    bac = raw.iloc[:, : len(names)].copy()
    bac.columns = names
    if "scov" not in bac.columns:
        bac["scov"] = np.nan
    bac = bac[(bac["pident"] >= min_pident) & (bac["qcov"] >= min_qcov)]
    if "bitscore" in bac.columns:
        bac = bac.sort_values("bitscore", ascending=False)
    bac = bac.drop_duplicates("protein_id")
    if bac.empty:
        return pd.DataFrame(columns=GENE_COLS)

    # Cabecera BacMet: BAC0001|abeM|tr|Q5FAM9|... -> gen = abeM; compuestos desde el mapping.
    # Las entradas sin nombre de gen traen BAC0750|tr|Q7X4G1|...: el 2.º campo es la etiqueta
    # de UniProt (tr/sp), no un gen, y se usa el ID de BacMet como nombre
    parts = bac["hit"].astype(str).str.split("|")
    bac_ids = parts.str[0]
    genes = parts.map(lambda p: p[1] if len(p) > 1 and p[1] not in ("tr", "sp") else p[0])
    mapping = mapping or {}
    classes = bac_ids.map(lambda i: mapping.get(i, "metal/biocide"))

    return pd.DataFrame(
        {
            "protein_id": bac["protein_id"].astype(str).values,
            "contig": bac["protein_id"].astype(str).map(contig_of).values,
            "gene": genes.values,
            "gene_name": bac_ids.values,
            "gene_category": "MRG",
            "drug_or_metal_class": classes.values,
            "subclass": pd.NA,
            "method": "DIAMOND_blastp",
            "pident": pd.to_numeric(bac["pident"], errors="coerce").values,
            "qcov": pd.to_numeric(bac["qcov"], errors="coerce").values,
            "scov": pd.to_numeric(bac["scov"], errors="coerce").values,
            "start": np.nan,
            "end": np.nan,
            "source": "BacMet",
        }
    )[GENE_COLS]


def merge_annotations(amr: pd.DataFrame, bac: pd.DataFrame) -> pd.DataFrame:
    """Une AMRFinderPlus y BacMet sin contar dos veces la misma proteina.

    - Si AMRFinderPlus ya llama MRG a una proteina, el hit de BacMet se fusiona en esa fila
      (annotation_sources = "AMRFinderPlus;BacMet").
    - Si AMRFinderPlus la llama ARG y BacMet MRG (p. ej. bombas de eflujo multidroga), se
      conservan ambas filas con dual_arg_mrg = True; no cuentan como co-localizacion.
    """
    amr = amr.copy()
    bac = bac.copy()
    amr["annotation_sources"] = "AMRFinderPlus"
    bac["annotation_sources"] = "BacMet"

    amr_mrg = set(amr.loc[amr["gene_category"] == "MRG", "protein_id"].dropna())
    amr_arg = set(amr.loc[amr["gene_category"] == "ARG", "protein_id"].dropna())
    bac_ids = set(bac["protein_id"].dropna())

    both_mrg = amr["protein_id"].isin(bac_ids) & (amr["gene_category"] == "MRG")
    amr.loc[both_mrg, "annotation_sources"] = "AMRFinderPlus;BacMet"
    bac = bac[~bac["protein_id"].isin(amr_mrg)]

    dual = amr_arg & set(bac["protein_id"])
    frames = [df for df in (amr, bac) if not df.empty]
    genes = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=GENE_COLS + ["annotation_sources"])
    genes["dual_arg_mrg"] = genes["protein_id"].isin(dual) & genes["gene_category"].isin(["ARG", "MRG"])
    return genes


# --------------------------------------------------------------------------------------
# Tabla maestra por muestra
# --------------------------------------------------------------------------------------
def _assign_proviruses(genes: pd.DataFrame, prov: pd.DataFrame) -> pd.DataFrame:
    genes = genes.copy()
    genes["provirus_id"] = pd.NA
    if prov.empty:
        return genes
    by_contig = {c: g for c, g in prov.groupby("contig")}
    for idx, row in genes.iterrows():
        regions = by_contig.get(row["contig"])
        if regions is None:
            continue
        for _, reg in regions.iterrows():
            if _overlaps(row["start"], row["end"], reg["prov_start"], reg["prov_end"]):
                genes.at[idx, "provirus_id"] = reg["provirus_id"]
                break
    return genes


def _assign_integrons(genes: pd.DataFrame, spans: pd.DataFrame) -> pd.DataFrame:
    genes = genes.copy()
    genes["in_integron_contig"] = genes["contig"].isin(set(spans["contig"])) if not spans.empty else False
    genes["in_integron"] = False
    genes["integron_type"] = pd.NA
    if spans.empty:
        return genes
    by_contig = {c: g for c, g in spans.groupby("contig")}
    for idx, row in genes.iterrows():
        regions = by_contig.get(row["contig"])
        if regions is None:
            continue
        for _, reg in regions.iterrows():
            no_coords = pd.isna(reg["int_start"]) or pd.isna(reg["int_end"])
            # sin coordenadas de IntegronFinder se usa el contig completo
            if no_coords or _overlaps(row["start"], row["end"], reg["int_start"], reg["int_end"]):
                genes.at[idx, "in_integron"] = True
                genes.at[idx, "integron_type"] = reg["integron_type"]
                break
    return genes


def build_sample_master_table(
    sample: str,
    annotation_dir: Path,
    mobilome_dir: Path,
    min_bacmet_id: float = 50.0,
    min_bacmet_cov: float = 80.0,
    bacmet_mapping: Optional[Dict[str, str]] = None,
    read_pairs: Optional[int] = None,
) -> pd.DataFrame:
    """Construye la tabla maestra integrada para una muestra."""
    annotation_dir = Path(annotation_dir)
    mobilome_dir = Path(mobilome_dir)
    amr = load_amrfinder(sample, annotation_dir)
    bac = load_bacmet(sample, annotation_dir, min_bacmet_id, min_bacmet_cov, bacmet_mapping)
    genes = merge_annotations(amr, bac)
    if genes.empty:
        return genes

    # Coordenadas y hebra desde Prodigal (BacMet no las trae; AMRFinderPlus si)
    gff_path = annotation_dir / f"{sample}.gff"
    coords = parse_prodigal_gff(gff_path)
    genes["strand"] = pd.NA
    if not coords.empty:
        c = coords.drop_duplicates("protein_id").set_index("protein_id")
        known = genes["protein_id"].isin(c.index)
        pids = genes.loc[known, "protein_id"]
        genes.loc[known, "start"] = genes.loc[known, "start"].fillna(pids.map(c["start"]))
        genes.loc[known, "end"] = genes.loc[known, "end"].fillna(pids.map(c["end"]))
        genes.loc[known, "strand"] = pids.map(c["strand"]).values
    genes["start"] = pd.to_numeric(genes["start"], errors="coerce")
    genes["end"] = pd.to_numeric(genes["end"], errors="coerce")
    genes["gene_key"] = [
        p if not _na_id(p) else f"{ct}:{int(s) if pd.notna(s) else 'NA'}-{int(e) if pd.notna(e) else 'NA'}"
        for p, ct, s, e in zip(genes["protein_id"], genes["contig"], genes["start"], genes["end"])
    ]

    # Contexto: contig plasmido/virus completo > provirus (por coordenadas) > integron > cromosoma
    ctx = load_genomad_context(sample, mobilome_dir)
    prov = load_genomad_proviruses(sample, mobilome_dir)
    out = genes.merge(ctx, on="contig", how="left")
    out = _assign_proviruses(out, prov)
    is_prov = out["context"].isna() & out["provirus_id"].notna()
    out.loc[is_prov, "context"] = "provirus"
    if not prov.empty:
        pscore = prov.set_index("provirus_id")["genomad_score"]
        out.loc[is_prov, "genomad_score"] = out.loc[is_prov, "provirus_id"].map(pscore)
    out["context"] = out["context"].fillna("chromosome/unclassified")

    # CheckV: se busca por seq_name de geNomad (contig o contig|provirus_x_y)
    cv = load_checkv(sample, mobilome_dir).set_index("seq_name")
    seq_name = out["provirus_id"].where(out["context"] == "provirus", out["contig"])
    viral = out["context"].isin(["virus", "provirus"])
    out["checkv_quality"] = seq_name.map(cv["checkv_quality"]).where(viral) if not cv.empty else pd.NA
    out["checkv_completeness"] = seq_name.map(cv["checkv_completeness"]).where(viral) if not cv.empty else pd.NA

    out = out.merge(load_mob_typer(sample, mobilome_dir), on="contig", how="left")
    out = _assign_integrons(out, load_integron_spans(sample, mobilome_dir))

    out["is_mobile"] = out["context"].isin(MOBILE_CONTEXTS) | out["in_integron"]
    strict_viral = viral & out["checkv_quality"].isin(CHECKV_MEDIUM_OR_BETTER)
    out["is_mobile_strict"] = (out["context"] == "plasmid") | strict_viral | out["in_integron"]
    out["context_label"] = np.where(
        out["context"].isin(MOBILE_CONTEXTS),
        out["context"],
        np.where(out["in_integron"], "integron", "chromosome/unclassified"),
    )

    # Longitud y profundidad del contig
    out = out.merge(parse_gff_contig_lengths(gff_path), on="contig", how="left")
    cov_path = _find_first([str(mobilome_dir / f"coverage_{sample}.tsv"), str(annotation_dir / f"coverage_{sample}.tsv")])
    cov_df = load_optional_contig_table(
        cov_path,
        {"contig_id": "contig", "#rname": "contig", "meandepth": "contig_coverage", "breadth_pct": "contig_breadth_pct"},
    )
    out = out.merge(cov_df[[c for c in ["contig", "contig_coverage"] if c in cov_df.columns]], on="contig", how="left")
    out["contig_coverage"] = pd.to_numeric(out["contig_coverage"], errors="coerce")
    # Profundidad por millon de pares de lecturas (comparable entre muestras con distinta profundidad)
    out["depth_per_million_pairs"] = (
        out["contig_coverage"] / (read_pairs / 1e6) if read_pairs else np.nan
    )

    tax_path = _find_first([str(mobilome_dir / f"taxonomy_{sample}.tsv"), str(annotation_dir / f"taxonomy_{sample}.tsv")])
    tax_df = load_optional_contig_table(tax_path, {"contig_id": "contig", "taxon": "contig_taxonomy", "taxonomy": "contig_taxonomy"})
    out = out.merge(tax_df[[c for c in ["contig", "contig_taxonomy"] if c in tax_df.columns]], on="contig", how="left")
    if "contig_taxonomy" not in out.columns:
        out["contig_taxonomy"] = pd.NA

    out["sample"] = sample
    first = ["sample", "gene_key", "contig", "gene", "gene_category", "drug_or_metal_class", "context_label", "is_mobile"]
    return out[first + [c for c in out.columns if c not in first]]


# --------------------------------------------------------------------------------------
# Resumenes
# --------------------------------------------------------------------------------------
def _bootstrap_ci(flags: np.ndarray, n_boot: int, rng: np.random.Generator) -> tuple:
    if len(flags) == 0 or n_boot <= 0:
        return (np.nan, np.nan)
    idx = rng.integers(0, len(flags), size=(n_boot, len(flags)))
    means = flags[idx].mean(axis=1)
    return (round(float(np.percentile(means, 2.5)), 4), round(float(np.percentile(means, 97.5)), 4))


def compute_mobile_fraction(master_df: pd.DataFrame, n_boot: int = 1000, seed: int = 42) -> pd.DataFrame:
    """Fraccion movil de ARGs y MRGs por muestra.

    - mobile_fraction: genes en plasmido, virus, provirus o integron / total.
    - mobile_fraction_strict: igual, pero virus/provirus solo con CheckV de calidad media o superior.
    - mobile_fraction_depth: ponderada por la profundidad media del contig (aprox. abundancia).
    - ci95_low/high: IC bootstrap remuestreando genes (la variacion por submuestreo de lecturas
      se estima en la Fase 4).
    """
    cols = [
        "sample", "gene_category", "total_genes", "mobile_genes", "mobile_fraction",
        "ci95_low", "ci95_high", "mobile_genes_strict", "mobile_fraction_strict",
        "mobile_fraction_depth", "plasmid_genes", "viral_genes", "integron_genes",
        "n_mobile_contigs_with_gene",
    ]
    if master_df.empty:
        return pd.DataFrame(columns=cols)
    rng = np.random.default_rng(seed)
    sub = master_df[master_df["gene_category"].isin(["ARG", "MRG"])]
    rows: List[Dict[str, object]] = []
    for (sample, cat), grp in sub.groupby(["sample", "gene_category"]):
        total = len(grp)
        flags = grp["is_mobile"].astype(bool).to_numpy().astype(float)
        mobile = int(flags.sum())
        strict = int(grp["is_mobile_strict"].astype(bool).sum()) if "is_mobile_strict" in grp else mobile
        depth = pd.to_numeric(grp.get("contig_coverage"), errors="coerce") if "contig_coverage" in grp else None
        if depth is not None and depth.notna().any() and depth.sum() > 0:
            d = depth.fillna(0)
            frac_depth = round(float(d[grp["is_mobile"].astype(bool)].sum() / d.sum()), 4)
        else:
            frac_depth = np.nan
        lo, hi = _bootstrap_ci(flags, n_boot, rng)
        rows.append(
            {
                "sample": sample,
                "gene_category": cat,
                "total_genes": total,
                "mobile_genes": mobile,
                "mobile_fraction": round(mobile / total, 4) if total else 0.0,
                "ci95_low": lo,
                "ci95_high": hi,
                "mobile_genes_strict": strict,
                "mobile_fraction_strict": round(strict / total, 4) if total else 0.0,
                "mobile_fraction_depth": frac_depth,
                "plasmid_genes": int((grp["context"] == "plasmid").sum()),
                "viral_genes": int(grp["context"].isin(["virus", "provirus"]).sum()),
                "integron_genes": int(grp["in_integron"].astype(bool).sum()) if "in_integron" in grp else 0,
                "n_mobile_contigs_with_gene": int(grp.loc[grp["is_mobile"].astype(bool), "contig"].nunique()),
            }
        )
    return pd.DataFrame(rows, columns=cols).sort_values(["sample", "gene_category"]).reset_index(drop=True)


def compute_context_summary(master_df: pd.DataFrame) -> pd.DataFrame:
    """Genes ARG/MRG por muestra y contexto (plasmido, virus, provirus, integron, cromosoma)."""
    cols = ["sample", "gene_category", "context_label", "n_genes", "fraction"]
    if master_df.empty:
        return pd.DataFrame(columns=cols)
    sub = master_df[master_df["gene_category"].isin(["ARG", "MRG"])]
    counts = sub.groupby(["sample", "gene_category", "context_label"]).size().rename("n_genes").reset_index()
    counts["fraction"] = (counts["n_genes"] / counts.groupby(["sample", "gene_category"])["n_genes"].transform("sum")).round(4)
    counts["context_label"] = pd.Categorical(counts["context_label"], CONTEXT_ORDER, ordered=True)
    return counts.sort_values(["sample", "gene_category", "context_label"]).reset_index(drop=True)[cols]


def find_arg_mrg_colocalizations(master_df: pd.DataFrame, max_distance_bp: int = 10_000) -> pd.DataFrame:
    """Pares ARG-MRG en el mismo contig a distancia <= max_distance_bp (sin contar la misma proteina)."""
    cols = [
        "sample", "contig", "context", "is_mobile_contig", "in_integron_contig", "mob_predicted_mobility",
        "contig_length", "contig_coverage", "arg_gene", "arg_class", "arg_key", "mrg_gene", "mrg_class",
        "mrg_key", "distance_bp", "distance_kb",
    ]
    if master_df.empty:
        return pd.DataFrame(columns=cols)
    m = master_df.copy()
    for c in ["gene_key", "mob_predicted_mobility", "contig_length", "contig_coverage", "in_integron_contig"]:
        if c not in m.columns:
            m[c] = pd.NA if c != "gene_key" else m.get("protein_id", m.index.astype(str))
    # Los genes duales (ARG por AMRFinderPlus y MRG por BacMet, p. ej. bombas de eflujo como
    # oqxA/oqxB) no cuentan: un operon de eflujo no es una co-localizacion ARG-MRG
    not_dual = ~m["dual_arg_mrg"].fillna(False).astype(bool) if "dual_arg_mrg" in m.columns else True
    args_df = m[(m["gene_category"] == "ARG") & not_dual]
    mrgs_df = m[(m["gene_category"] == "MRG") & not_dual]
    if args_df.empty or mrgs_df.empty:
        return pd.DataFrame(columns=cols)

    merged = args_df.merge(mrgs_df, on=["sample", "contig"], suffixes=("_arg", "_mrg"))
    merged = merged[merged["gene_key_arg"] != merged["gene_key_mrg"]]
    if merged.empty:
        return pd.DataFrame(columns=cols)

    def _dist(row: pd.Series) -> float:
        s1, e1, s2, e2 = row["start_arg"], row["end_arg"], row["start_mrg"], row["end_mrg"]
        if pd.isna(s1) or pd.isna(e1) or pd.isna(s2) or pd.isna(e2):
            return np.nan
        lo1, hi1, lo2, hi2 = min(s1, e1), max(s1, e1), min(s2, e2), max(s2, e2)
        if hi1 < lo2:
            return float(lo2 - hi1)
        if hi2 < lo1:
            return float(lo1 - hi2)
        return 0.0

    merged["distance_bp"] = merged.apply(_dist, axis=1)
    valid = merged[merged["distance_bp"].notna() & (merged["distance_bp"] <= max_distance_bp)].copy()
    if valid.empty:
        return pd.DataFrame(columns=cols)
    mob_arg = valid["is_mobile_arg"].astype(bool) if "is_mobile_arg" in valid else False
    mob_mrg = valid["is_mobile_mrg"].astype(bool) if "is_mobile_mrg" in valid else False
    valid["is_mobile_contig"] = valid["context_arg"].isin(MOBILE_CONTEXTS) | mob_arg | mob_mrg
    valid["distance_kb"] = (valid["distance_bp"] / 1000.0).round(3)
    out = valid.rename(
        columns={
            "context_arg": "context",
            "in_integron_contig_arg": "in_integron_contig",
            "mob_predicted_mobility_arg": "mob_predicted_mobility",
            "contig_length_arg": "contig_length",
            "contig_coverage_arg": "contig_coverage",
            "gene_arg": "arg_gene",
            "drug_or_metal_class_arg": "arg_class",
            "gene_key_arg": "arg_key",
            "gene_mrg": "mrg_gene",
            "drug_or_metal_class_mrg": "mrg_class",
            "gene_key_mrg": "mrg_key",
        }
    )[cols]
    return out.sort_values(["sample", "contig", "distance_bp"]).reset_index(drop=True)


def _log2fc(a: float, b: float) -> float:
    """log2(b / a); NaN si alguno es 0 o falta (se reporta 'solo en ...')."""
    if pd.isna(a) or pd.isna(b) or a <= 0 or b <= 0:
        return np.nan
    return round(float(np.log2(b / a)), 3)


def compute_pair_comparison(master_df: pd.DataFrame, samples_df: pd.DataFrame) -> pd.DataFrame:
    """Comparacion descriptiva dentro de cada par (sample_2 vs sample_1; orden de samples.csv).

    Niveles: 'category' (ARG / MRG total) y 'class' (clase de farmaco o metal). Abundancia =
    suma de la profundidad del contig por millon de pares de lecturas de los genes del grupo.
    """
    cols = [
        "pair", "level", "gene_category", "class", "sample_1", "sample_2", "label_1", "label_2",
        "n_genes_1", "n_genes_2", "abund_1", "abund_2", "log2fc_abund", "log2fc_n_genes",
        "n_mobile_1", "n_mobile_2", "mobile_fraction_1", "mobile_fraction_2", "note",
    ]
    if master_df.empty or samples_df.empty:
        return pd.DataFrame(columns=cols)
    sub = master_df[master_df["gene_category"].isin(["ARG", "MRG"])].copy()
    sub["class"] = sub["drug_or_metal_class"].fillna("NA").astype(str)
    if "depth_per_million_pairs" not in sub.columns:
        sub["depth_per_million_pairs"] = np.nan

    def stats(df: pd.DataFrame) -> Dict[str, float]:
        ab = pd.to_numeric(df["depth_per_million_pairs"], errors="coerce")
        n = len(df)
        nm = int(df["is_mobile"].astype(bool).sum())
        return {
            "n": n,
            "abund": round(float(ab.sum()), 4) if ab.notna().any() else np.nan,
            "n_mobile": nm,
            "mf": round(nm / n, 4) if n else np.nan,
        }

    rows: List[Dict[str, object]] = []
    for pair, grp in samples_df.groupby("pair", sort=True):
        if len(grp) != 2:
            continue
        (s1, l1), (s2, l2) = list(zip(grp["run_accession"], grp["site_name"]))
        d1, d2 = sub[sub["sample"] == s1], sub[sub["sample"] == s2]
        groups = [("category", cat, "ALL") for cat in ["ARG", "MRG"]]
        both = pd.concat([d1, d2])
        groups += [("class", cat, cl) for (cat, cl) in both[["gene_category", "class"]].drop_duplicates().itertuples(index=False)]
        for level, cat, cl in groups:
            g1 = d1[d1["gene_category"] == cat]
            g2 = d2[d2["gene_category"] == cat]
            if level == "class":
                g1, g2 = g1[g1["class"] == cl], g2[g2["class"] == cl]
            a, b = stats(g1), stats(g2)
            note = ""
            if a["n"] == 0 and b["n"] > 0:
                note = f"solo en {l2}"
            elif b["n"] == 0 and a["n"] > 0:
                note = f"solo en {l1}"
            rows.append(
                {
                    "pair": pair, "level": level, "gene_category": cat, "class": cl,
                    "sample_1": s1, "sample_2": s2, "label_1": l1, "label_2": l2,
                    "n_genes_1": a["n"], "n_genes_2": b["n"],
                    "abund_1": a["abund"], "abund_2": b["abund"],
                    "log2fc_abund": _log2fc(a["abund"], b["abund"]),
                    "log2fc_n_genes": _log2fc(a["n"], b["n"]),
                    "n_mobile_1": a["n_mobile"], "n_mobile_2": b["n_mobile"],
                    "mobile_fraction_1": a["mf"], "mobile_fraction_2": b["mf"],
                    "note": note,
                }
            )
    out = pd.DataFrame(rows, columns=cols)
    out["_lvl"] = (out["level"] != "category").astype(int)
    return out.sort_values(["pair", "_lvl", "gene_category", "class"]).drop(columns="_lvl").reset_index(drop=True)


def gene_element_edges(master_df: pd.DataFrame) -> pd.DataFrame:
    """Aristas gen - elemento movil - muestra (solo genes moviles), para la red o Cytoscape."""
    cols = ["sample", "gene", "gene_category", "element", "n_genes"]
    if master_df.empty:
        return pd.DataFrame(columns=cols)
    mob = master_df[master_df["gene_category"].isin(["ARG", "MRG"]) & master_df["is_mobile"].astype(bool)].copy()
    if mob.empty:
        return pd.DataFrame(columns=cols)
    recs = []
    for _, r in mob.iterrows():
        if r["context"] in MOBILE_CONTEXTS:
            el = r["context"]
            if r["context"] == "plasmid" and pd.notna(r.get("mob_predicted_mobility")):
                el = f"plasmid ({r['mob_predicted_mobility']})"
            recs.append((r["sample"], r["gene"], r["gene_category"], el))
        if bool(r.get("in_integron", False)):
            recs.append((r["sample"], r["gene"], r["gene_category"], "integron"))
    edges = pd.DataFrame(recs, columns=cols[:-1])
    return edges.groupby(cols[:-1]).size().rename("n_genes").reset_index().sort_values(cols[:-1]).reset_index(drop=True)


# --------------------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------------------
def _read_pairs_from_qc(qc_csv: Optional[Path]) -> Dict[str, int]:
    if qc_csv is None or not Path(qc_csv).exists():
        return {}
    qc = pd.read_csv(qc_csv)
    if "read_pairs_after" not in qc.columns:
        return {}
    return dict(zip(qc["run_accession"].astype(str), qc["read_pairs_after"].astype(int)))


def main() -> None:
    parser = argparse.ArgumentParser(description="Construir tabla maestra del mobiloma y resistoma (Fase 3).")
    parser.add_argument("--annotation-dir", type=Path, required=True, help="amrfinder_*.tsv, bacmet_*.tsv y <SRR>.gff")
    parser.add_argument("--mobilome-dir", type=Path, required=True, help="genomad_*, checkv_*, mobtyper_*, integrons_*, coverage_*")
    parser.add_argument("--runs", nargs="+", default=DEFAULT_RUNS)
    parser.add_argument("--out-dir", type=Path, default=Path("results"))
    parser.add_argument("--qc-csv", type=Path, default=Path("results/qc_fastp_resumen.csv"), help="pares de lecturas tras QC (normalizacion)")
    parser.add_argument("--samples", type=Path, default=Path("config/samples.csv"), help="pares A/B y nombres de sitio")
    parser.add_argument("--bacmet-mapping", type=Path, default=None, help="BacMet2_EXP.*.mapping.txt (compuestos)")
    parser.add_argument("--bacmet-min-id", type=float, default=50.0)
    parser.add_argument("--bacmet-min-qcov", type=float, default=80.0)
    parser.add_argument("--max-coloc-bp", type=int, default=10_000)
    parser.add_argument("--bootstrap", type=int, default=1000)
    args = parser.parse_args()

    read_pairs = _read_pairs_from_qc(args.qc_csv)
    mapping = load_bacmet_mapping(args.bacmet_mapping)
    frames = []
    for s in args.runs:
        df = build_sample_master_table(
            s, args.annotation_dir, args.mobilome_dir, args.bacmet_min_id, args.bacmet_min_qcov,
            bacmet_mapping=mapping, read_pairs=read_pairs.get(s),
        )
        print(f"{s}: {len(df)} genes anotados" + ("" if read_pairs.get(s) else " (sin pares de lecturas: sin normalizar)"))
        if not df.empty:
            frames.append(df)
    master = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    samples = pd.read_csv(args.samples) if args.samples and args.samples.exists() else pd.DataFrame()
    if not samples.empty:
        samples = samples[samples["run_accession"].isin(args.runs)]

    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    tables = {
        "master_table.csv": master,
        "mobile_fraction_summary.csv": compute_mobile_fraction(master, n_boot=args.bootstrap),
        "context_summary.csv": compute_context_summary(master),
        "colocalization_arg_mrg.csv": find_arg_mrg_colocalizations(master, args.max_coloc_bp),
        "pair_comparison.csv": compute_pair_comparison(master, samples),
        "gene_element_edges.csv": gene_element_edges(master),
    }
    for name, df in tables.items():
        df.to_csv(out / name, index=False)
        print(f"  {name}: {len(df)} filas")


if __name__ == "__main__":
    main()
