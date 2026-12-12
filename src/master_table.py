"""Construccion de la tabla maestra del mobiloma y resistoma (Fase 3).

Integra por muestra:
  - AMRFinderPlus (--plus): ARGs + genes de estres/metales/biocidas
  - DIAMOND blastp vs BacMet2 (EXP): MRGs/biocidas
  - Prodigal (.gff): coordenadas genomicas exactas de cada proteina en el contig
  - geNomad: clasificacion plasmid / virus / provirus / chromosome-unclassified
  - CheckV: calidad y completitud de contigs virales
  - MOB-suite (mob_typer): movilidad predicha (conjugative / mobilizable / non-mobilizable), MOB, Inc
  - IntegronFinder: contigs con integrones (complete / CALIN / In0) y sus elementos
  - Opcional: taxonomia de contigs y cobertura media de contigs

Genera:
  1. results/master_table.csv
  2. results/mobile_fraction_summary.csv
  3. results/colocalization_arg_mrg.csv  (pares ARG-MRG en el mismo contig a <= 10 kb)
"""

from __future__ import annotations

import argparse
import glob
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd

DEFAULT_RUNS = ["SRR41376980", "SRR41376979", "SRR41599513", "SRR41599514"]
MOBILE_CONTEXTS = {"plasmid", "virus", "provirus"}


def contig_of(protein_id: str) -> str:
    """Extrae el nombre del contig desde un ID de Prodigal (<contig>_<n>)."""
    text = str(protein_id).strip()
    if "_" in text:
        return text.rsplit("_", 1)[0]
    return text


def parse_prodigal_gff(gff_path: Path) -> pd.DataFrame:
    """Extrae protein_id, contig, start, end y strand desde un GFF de Prodigal."""
    rows: List[Dict[str, object]] = []
    if not gff_path.exists():
        return pd.DataFrame(columns=["protein_id", "contig", "start", "end", "strand"])

    with gff_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            contig = parts[0]
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            attrs = parts[8]
            m = re.search(r"ID=([^;]+)", attrs)
            if not m:
                continue
            raw_id = m.group(1)
            # Prodigal GFF usa ID=<contig_idx>_<orf_idx>, mientras .faa usa <contig>_<orf_idx>
            orf_idx = raw_id.rsplit("_", 1)[-1]
            protein_id = f"{contig}_{orf_idx}"
            rows.append(
                {
                    "protein_id": protein_id,
                    "contig": contig,
                    "start": start,
                    "end": end,
                    "strand": strand,
                }
            )
    return pd.DataFrame(rows)


def _find_first(patterns: List[str]) -> Optional[Path]:
    for pat in patterns:
        matches = sorted(glob.glob(pat))
        if matches:
            return Path(matches[0])
    return None


def load_genomad_context(sample: str, mobilome_dir: Path) -> pd.DataFrame:
    """Carga resumenes de plasmidos y virus/provirus de geNomad."""
    plas_file = _find_first(
        [
            str(mobilome_dir / f"genomad_{sample}" / "*_summary" / "*_plasmid_summary.tsv"),
            str(mobilome_dir / f"genomad_{sample}" / "*_plasmid_summary.tsv"),
        ]
    )
    vir_file = _find_first(
        [
            str(mobilome_dir / f"genomad_{sample}" / "*_summary" / "*_virus_summary.tsv"),
            str(mobilome_dir / f"genomad_{sample}" / "*_virus_summary.tsv"),
        ]
    )

    frames: List[pd.DataFrame] = []
    if plas_file and plas_file.exists():
        plas = pd.read_csv(plas_file, sep="\t")
        if not plas.empty and "seq_name" in plas.columns:
            plas_out = pd.DataFrame(
                {
                    "contig": plas["seq_name"].astype(str),
                    "context": "plasmid",
                    "genomad_score": plas["plasmid_score"] if "plasmid_score" in plas.columns else pd.NA,
                    "genomad_seq_name": plas["seq_name"].astype(str),
                }
            )
            frames.append(plas_out)

    if vir_file and vir_file.exists():
        vir = pd.read_csv(vir_file, sep="\t")
        if not vir.empty and "seq_name" in vir.columns:
            seq_names = vir["seq_name"].astype(str)
            vir_out = pd.DataFrame(
                {
                    "contig": seq_names.str.split("|").str[0],
                    "context": seq_names.str.contains(r"\|provirus", regex=True).map(
                        {True: "provirus", False: "virus"}
                    ),
                    "genomad_score": vir["virus_score"] if "virus_score" in vir.columns else pd.NA,
                    "genomad_seq_name": seq_names,
                }
            )
            frames.append(vir_out)

    if not frames:
        return pd.DataFrame(columns=["contig", "context", "genomad_score", "genomad_seq_name"])

    combined = pd.concat(frames, ignore_index=True)
    # Priorizar plasmid > provirus > virus si hubiera doble clasificacion en el mismo contig
    priority = {"plasmid": 0, "provirus": 1, "virus": 2}
    combined["_prio"] = combined["context"].map(priority).fillna(9)
    combined = (
        combined.sort_values(["contig", "_prio"])
        .drop_duplicates("contig", keep="first")
        .drop(columns=["_prio"])
    )
    return combined


def load_checkv(sample: str, mobilome_dir: Path) -> pd.DataFrame:
    """Carga calidad y completitud viral desde CheckV (quality_summary.tsv)."""
    cv_file = _find_first(
        [
            str(mobilome_dir / f"checkv_{sample}" / "quality_summary.tsv"),
            str(mobilome_dir / f"checkv_{sample}_quality_summary.tsv"),
        ]
    )
    if not cv_file or not cv_file.exists():
        return pd.DataFrame(columns=["contig", "checkv_quality", "checkv_completeness"])

    cv = pd.read_csv(cv_file, sep="\t")
    if cv.empty or "contig_id" not in cv.columns:
        return pd.DataFrame(columns=["contig", "checkv_quality", "checkv_completeness"])

    out = pd.DataFrame(
        {
            "contig": cv["contig_id"].astype(str).str.split("|").str[0],
            "checkv_quality": cv["checkv_quality"] if "checkv_quality" in cv.columns else pd.NA,
            "checkv_completeness": cv["completeness"] if "completeness" in cv.columns else pd.NA,
        }
    )
    return out.drop_duplicates("contig", keep="first")


def load_mob_typer(sample: str, mobilome_dir: Path) -> pd.DataFrame:
    """Carga movilidad, relaxasa (MOB) y replicon (Inc) desde MOB-suite mob_typer."""
    mob_file = _find_first(
        [
            str(mobilome_dir / f"mobtyper_{sample}.tsv"),
            str(mobilome_dir / f"mob_{sample}" / "mobtyper_results.txt"),
        ]
    )
    cols = ["contig", "mob_predicted_mobility", "mob_relaxase_type", "mob_rep_type"]
    if not mob_file or not mob_file.exists():
        return pd.DataFrame(columns=cols)

    mob = pd.read_csv(mob_file, sep="\t")
    if mob.empty or "sample_id" not in mob.columns:
        return pd.DataFrame(columns=cols)

    out = pd.DataFrame(
        {
            "contig": mob["sample_id"].astype(str).str.split().str[0],
            "mob_predicted_mobility": mob["predicted_mobility"] if "predicted_mobility" in mob.columns else pd.NA,
            "mob_relaxase_type": mob["relaxase_type(s)"] if "relaxase_type(s)" in mob.columns else pd.NA,
            "mob_rep_type": mob["rep_type(s)"] if "rep_type(s)" in mob.columns else pd.NA,
        }
    )
    return out.drop_duplicates("contig", keep="first")


def load_integrons(sample: str, mobilome_dir: Path) -> pd.DataFrame:
    """Carga contigs con integrones y tipo de integron desde IntegronFinder."""
    files = sorted(glob.glob(str(mobilome_dir / f"integrons_{sample}" / "**" / "*.integrons"), recursive=True))
    cols = ["contig", "in_integron_contig", "integron_types"]
    if not files:
        return pd.DataFrame(columns=cols)

    frames: List[pd.DataFrame] = []
    for fpath in files:
        df = pd.read_csv(fpath, sep="\t", comment="#")
        if not df.empty and "ID_replicon" in df.columns:
            type_col = "type" if "type" in df.columns else None
            sub = pd.DataFrame(
                {
                    "contig": df["ID_replicon"].astype(str),
                    "integron_type": df[type_col].astype(str) if type_col else "integron",
                }
            )
            frames.append(sub)

    if not frames:
        return pd.DataFrame(columns=cols)

    all_int = pd.concat(frames, ignore_index=True)
    grouped = (
        all_int.groupby("contig")["integron_type"]
        .apply(lambda s: ";".join(sorted(set(s))))
        .reset_index()
        .rename(columns={"integron_type": "integron_types"})
    )
    grouped["in_integron_contig"] = True
    return grouped[["contig", "in_integron_contig", "integron_types"]]


def load_optional_contig_table(path: Optional[Path], rename_map: Dict[str, str]) -> pd.DataFrame:
    if path is None or not path.exists():
        return pd.DataFrame(columns=["contig"] + list(rename_map.values()))
    df = pd.read_csv(path, sep="\t" if path.suffix in {".tsv", ".txt"} else ",")
    df = df.rename(columns=rename_map)
    keep = [c for c in ["contig"] + list(rename_map.values()) if c in df.columns]
    return df[keep].drop_duplicates("contig", keep="first")


def load_amrfinder(sample: str, annotation_dir: Path) -> pd.DataFrame:
    """Carga salida de AMRFinderPlus (--plus) normalizando nombres de columna entre versiones."""
    amr_file = annotation_dir / f"amrfinder_{sample}.tsv"
    cols = [
        "protein_id",
        "contig",
        "gene",
        "gene_category",
        "drug_or_metal_class",
        "subclass",
        "pident",
        "qcov",
        "start",
        "end",
        "source",
    ]
    if not amr_file.exists():
        return pd.DataFrame(columns=cols)

    amr = pd.read_csv(amr_file, sep="\t")
    if amr.empty:
        return pd.DataFrame(columns=cols)

    pid_col = next((c for c in ["Protein id", "Protein identifier"] if c in amr.columns), None)
    contig_col = next((c for c in ["Contig id", "Contig identifier"] if c in amr.columns), None)
    sym_col = next((c for c in ["Element symbol", "Gene symbol"] if c in amr.columns), None)
    type_col = next((c for c in ["Type", "Element type"] if c in amr.columns), None)
    subtype_col = next((c for c in ["Subtype", "Element subtype"] if c in amr.columns), None)
    class_col = "Class" if "Class" in amr.columns else None
    subclass_col = "Subclass" if "Subclass" in amr.columns else None
    id_col = next((c for c in ["% Identity to reference", "% Identity to reference sequence"] if c in amr.columns), None)
    cov_col = next((c for c in ["% Coverage of reference", "% Coverage of reference sequence"] if c in amr.columns), None)

    if sym_col is None:
        raise ValueError(f"Columnas inesperadas en {amr_file}: {list(amr.columns)}")

    proteins = amr[pid_col].astype(str) if pid_col else pd.Series([""] * len(amr))
    if contig_col and amr[contig_col].notna().any():
        contigs = amr[contig_col].astype(str)
    else:
        contigs = proteins.map(contig_of)

    def _classify_row(row_type: str, row_subtype: str) -> str:
        t = str(row_type).upper()
        st = str(row_subtype).upper()
        if t == "AMR":
            return "ARG"
        if t == "STRESS" and ("METAL" in st or "BIOCIDE" in st):
            return "MRG"
        if t == "STRESS":
            return "STRESS"
        return t or "ARG"

    raw_types = amr[type_col].fillna("AMR") if type_col else pd.Series(["AMR"] * len(amr))
    raw_subtypes = amr[subtype_col].fillna("") if subtype_col else pd.Series([""] * len(amr))
    categories = [_classify_row(t, st) for t, st in zip(raw_types, raw_subtypes)]

    return pd.DataFrame(
        {
            "protein_id": proteins,
            "contig": contigs,
            "gene": amr[sym_col].astype(str),
            "gene_category": categories,
            "drug_or_metal_class": amr[class_col].astype(str) if class_col else pd.NA,
            "subclass": amr[subclass_col].astype(str) if subclass_col else pd.NA,
            "pident": pd.to_numeric(amr[id_col], errors="coerce") if id_col else pd.NA,
            "qcov": pd.to_numeric(amr[cov_col], errors="coerce") if cov_col else pd.NA,
            "start": pd.to_numeric(amr["Start"], errors="coerce") if "Start" in amr.columns else pd.NA,
            "end": pd.to_numeric(amr["Stop"], errors="coerce") if "Stop" in amr.columns else pd.NA,
            "source": "AMRFinderPlus",
        }
    )


def load_bacmet(sample: str, annotation_dir: Path, min_pident: float = 50.0, min_qcov: float = 80.0) -> pd.DataFrame:
    """Carga salida tabular de DIAMOND blastp contra BacMet2 EXP."""
    bac_file = annotation_dir / f"bacmet_{sample}.tsv"
    cols = [
        "protein_id",
        "contig",
        "gene",
        "gene_category",
        "drug_or_metal_class",
        "subclass",
        "pident",
        "qcov",
        "start",
        "end",
        "source",
    ]
    if not bac_file.exists():
        return pd.DataFrame(columns=cols)

    bac = pd.read_csv(
        bac_file,
        sep="\t",
        names=["protein_id", "hit", "pident", "length", "qcov", "evalue"],
    )
    if bac.empty:
        return pd.DataFrame(columns=cols)

    bac = bac[(bac["pident"] >= min_pident) & (bac["qcov"] >= min_qcov)].copy()
    if bac.empty:
        return pd.DataFrame(columns=cols)

    # Formato tipico BacMet FASTA: BAC0001|copA|... o gene directo
    split_hit = bac["hit"].astype(str).str.split("|")
    genes = split_hit.map(lambda parts: parts[1] if len(parts) > 1 else parts[0])
    metal_class = split_hit.map(lambda parts: parts[2] if len(parts) > 2 else "metal/biocide")

    return pd.DataFrame(
        {
            "protein_id": bac["protein_id"].astype(str),
            "contig": bac["protein_id"].astype(str).map(contig_of),
            "gene": genes,
            "gene_category": "MRG",
            "drug_or_metal_class": metal_class,
            "subclass": pd.NA,
            "pident": pd.to_numeric(bac["pident"], errors="coerce"),
            "qcov": pd.to_numeric(bac["qcov"], errors="coerce"),
            "start": pd.NA,
            "end": pd.NA,
            "source": "BacMet",
        }
    )


def build_sample_master_table(
    sample: str,
    annotation_dir: Path,
    mobilome_dir: Path,
    min_bacmet_id: float = 50.0,
    min_bacmet_cov: float = 80.0,
) -> pd.DataFrame:
    """Construye la tabla maestra integrada para una muestra."""
    amr = load_amrfinder(sample, annotation_dir)
    bac = load_bacmet(sample, annotation_dir, min_pident=min_bacmet_id, min_qcov=min_bacmet_cov)
    genes = pd.concat([amr, bac], ignore_index=True)
    if genes.empty:
        return genes

    # Completar coordenadas faltantes desde Prodigal GFF (especialmente para BacMet)
    gff_path = annotation_dir / f"{sample}.gff"
    coords = parse_prodigal_gff(gff_path)
    if not coords.empty:
        genes = genes.merge(
            coords[["protein_id", "start", "end", "strand"]].rename(
                columns={"start": "_gff_start", "end": "_gff_end"}
            ),
            on="protein_id",
            how="left",
        )
        genes["start"] = pd.to_numeric(genes["start"], errors="coerce").fillna(
            pd.to_numeric(genes["_gff_start"], errors="coerce")
        )
        genes["end"] = pd.to_numeric(genes["end"], errors="coerce").fillna(
            pd.to_numeric(genes["_gff_end"], errors="coerce")
        )
        genes = genes.drop(columns=["_gff_start", "_gff_end"])
    else:
        genes["strand"] = pd.NA

    ctx = load_genomad_context(sample, mobilome_dir)
    checkv = load_checkv(sample, mobilome_dir)
    mob = load_mob_typer(sample, mobilome_dir)
    integ = load_integrons(sample, mobilome_dir)

    out = genes.merge(ctx, on="contig", how="left")
    out["context"] = out["context"].fillna("chromosome/unclassified")
    out = out.merge(checkv, on="contig", how="left")
    out = out.merge(mob, on="contig", how="left")
    out = out.merge(integ, on="contig", how="left")
    out["in_integron_contig"] = out["in_integron_contig"].map(lambda v: bool(v) if pd.notna(v) else False)
    out["is_mobile"] = out["context"].isin(MOBILE_CONTEXTS) | out["in_integron_contig"]

    # Cobertura y taxonomia opcionales de contigs si existen
    cov_path = _find_first([str(mobilome_dir / f"coverage_{sample}.tsv"), str(annotation_dir / f"coverage_{sample}.tsv")])
    if cov_path:
        cov_df = load_optional_contig_table(cov_path, {"contig_id": "contig", "meandepth": "contig_coverage", "coverage": "contig_coverage"})
        if "contig_coverage" in cov_df.columns:
            out = out.merge(cov_df[["contig", "contig_coverage"]], on="contig", how="left")
    if "contig_coverage" not in out.columns:
        out["contig_coverage"] = pd.NA

    tax_path = _find_first([str(mobilome_dir / f"taxonomy_{sample}.tsv"), str(annotation_dir / f"taxonomy_{sample}.tsv")])
    if tax_path:
        tax_df = load_optional_contig_table(tax_path, {"contig_id": "contig", "taxon": "contig_taxonomy", "taxonomy": "contig_taxonomy"})
        if "contig_taxonomy" in tax_df.columns:
            out = out.merge(tax_df[["contig", "contig_taxonomy"]], on="contig", how="left")
    if "contig_taxonomy" not in out.columns:
        out["contig_taxonomy"] = pd.NA

    out["sample"] = sample
    return out


def compute_mobile_fraction(master_df: pd.DataFrame) -> pd.DataFrame:
    """Calcula la fraccion movil de ARGs y MRGs por muestra."""
    if master_df.empty:
        return pd.DataFrame(
            columns=["sample", "gene_category", "total_genes", "mobile_genes", "mobile_fraction", "plasmid_genes", "viral_genes", "integron_contig_genes"]
        )

    sub = master_df[master_df["gene_category"].isin(["ARG", "MRG"])].copy()
    rows: List[Dict[str, object]] = []
    for (sample, cat), grp in sub.groupby(["sample", "gene_category"]):
        total = len(grp)
        mobile = int(grp["is_mobile"].sum())
        rows.append(
            {
                "sample": sample,
                "gene_category": cat,
                "total_genes": total,
                "mobile_genes": mobile,
                "mobile_fraction": round(mobile / total, 4) if total else 0.0,
                "plasmid_genes": int((grp["context"] == "plasmid").sum()),
                "viral_genes": int(grp["context"].isin(["virus", "provirus"]).sum()),
                "integron_contig_genes": int(grp["in_integron_contig"].sum()),
            }
        )
    return pd.DataFrame(rows).sort_values(["sample", "gene_category"]).reset_index(drop=True)


def find_arg_mrg_colocalizations(master_df: pd.DataFrame, max_distance_bp: int = 10_000) -> pd.DataFrame:
    """Detecta pares ARG-MRG en el mismo contig a distancia <= max_distance_bp."""
    cols = [
        "sample",
        "contig",
        "context",
        "in_integron_contig",
        "arg_gene",
        "arg_class",
        "mrg_gene",
        "mrg_class",
        "distance_bp",
        "distance_kb",
    ]
    if master_df.empty:
        return pd.DataFrame(columns=cols)

    args_df = master_df[master_df["gene_category"] == "ARG"]
    mrgs_df = master_df[master_df["gene_category"] == "MRG"]
    if args_df.empty or mrgs_df.empty:
        return pd.DataFrame(columns=cols)

    merged = args_df.merge(
        mrgs_df,
        on=["sample", "contig", "context", "in_integron_contig"],
        suffixes=("_arg", "_mrg"),
    )
    if merged.empty:
        return pd.DataFrame(columns=cols)

    def _interval_distance(row: pd.Series) -> Optional[float]:
        s1, e1 = row["start_arg"], row["end_arg"]
        s2, e2 = row["start_mrg"], row["end_mrg"]
        if pd.isna(s1) or pd.isna(e1) or pd.isna(s2) or pd.isna(e2):
            return None
        if e1 < s2:
            return float(s2 - e1)
        if e2 < s1:
            return float(s1 - e2)
        return 0.0

    merged["distance_bp"] = merged.apply(_interval_distance, axis=1)
    # Conservar pares con distancia <= max_distance_bp (o sin coordenadas reportados aparte si faltan)
    valid = merged[merged["distance_bp"].notna() & (merged["distance_bp"] <= max_distance_bp)].copy()
    if valid.empty:
        return pd.DataFrame(columns=cols)

    valid["distance_kb"] = (valid["distance_bp"] / 1000.0).round(3)
    out = valid.rename(
        columns={
            "gene_arg": "arg_gene",
            "drug_or_metal_class_arg": "arg_class",
            "gene_mrg": "mrg_gene",
            "drug_or_metal_class_mrg": "mrg_class",
        }
    )[cols]
    return out.sort_values(["sample", "contig", "distance_bp"]).reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Construir tabla maestra del mobiloma y resistoma (Fase 3).")
    parser.add_argument("--annotation-dir", type=Path, required=True, help="Carpeta con amrfinder_*.tsv, bacmet_*.tsv y *.gff")
    parser.add_argument("--mobilome-dir", type=Path, required=True, help="Carpeta con genomad_*, checkv_*, mobtyper_*, integrons_*")
    parser.add_argument("--runs", nargs="+", default=DEFAULT_RUNS)
    parser.add_argument("--out-dir", type=Path, default=Path("results"))
    parser.add_argument("--max-coloc-bp", type=int, default=10_000)
    args = parser.parse_args()

    frames = [
        build_sample_master_table(s, args.annotation_dir, args.mobilome_dir)
        for s in args.runs
    ]
    non_empty = [df for df in frames if not df.empty]
    master = pd.concat(non_empty, ignore_index=True) if non_empty else pd.DataFrame()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    master_path = args.out_dir / "master_table.csv"
    frac_path = args.out_dir / "mobile_fraction_summary.csv"
    coloc_path = args.out_dir / "colocalization_arg_mrg.csv"

    master.to_csv(master_path, index=False)
    compute_mobile_fraction(master).to_csv(frac_path, index=False)
    find_arg_mrg_colocalizations(master, max_distance_bp=args.max_coloc_bp).to_csv(coloc_path, index=False)

    print(f"Tabla maestra: {master_path} ({len(master)} filas)")
    print(f"Fraccion movil: {frac_path}")
    print(f"Co-localizaciones <= {args.max_coloc_bp} bp: {coloc_path}")


if __name__ == "__main__":
    main()
