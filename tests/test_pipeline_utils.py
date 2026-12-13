"""Pruebas unitarias para verificar la infraestructura y scripts locales de MobiRes-Puno."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import nbformat
import pandas as pd

from src.compare_tools import (
    audit_ucsm_reported,
    normalize_drug_class,
    summarize_ucsm_audit,
    paired_descriptive_fold_change,
    pairwise_jaccard,
    upset_membership_table,
    validate_ucsm_reproduction,
)
from src.esm_extractor import token_batches
from src.master_table import (
    build_sample_master_table,
    compute_mobile_fraction,
    find_arg_mrg_colocalizations,
)
from src.verify_ena_fastqs import (
    audit_fastq_batches,
    load_manifest,
    parse_illumina_batch_from_header,
)

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_config_files_integrity() -> None:
    samples = pd.read_csv(REPO_ROOT / "config" / "samples.csv")
    assert len(samples) == 4
    assert set(samples["run_accession"]) == {
        "SRR41376980",
        "SRR41376979",
        "SRR41599513",
        "SRR41599514",
    }
    assert set(samples["pair"]) == {"A", "B"}

    manifest = load_manifest(REPO_ROOT / "config" / "urls_md5.tsv")
    assert len(manifest) == 8
    for name, url, md5 in manifest:
        assert name.endswith(".fastq.gz")
        assert "ftp.sra.ebi.ac.uk" in url
        assert len(md5) == 32


def test_illumina_batch_parsing_and_fastq_audit(tmp_path: Path) -> None:
    assert (
        parse_illumina_batch_from_header("@SRR41376980.1 A00126:45:HLGGLDSX3:2:1101:1000:2000 1:N:0:ACGT")
        == "A00126:HLGGLDSX3:2"
    )
    assert (
        parse_illumina_batch_from_header("@A01940:12:HT3V3DSX3:3:2101:500:600 1:N:0:TTTT")
        == "A01940:HT3V3DSX3:3"
    )

    fq = tmp_path / "SRR41376980_1.fastq.gz"
    with gzip.open(fq, "wt", encoding="utf-8") as fh:
        fh.write("@SRR41376980.1 A00126:45:HLGGLDSX3:2:1101:1:2\nACGT\n+\nIIII\n")
        fh.write("@SRR41376980.2 A00126:45:HLGGLDSX3:2:1101:3:4\nACGT\n+\nIIII\n")
        fh.write("@SRR41376980.3 A00126:45:HLGGLDSX3:3:1101:5:6\nACGT\n+\nIIII\n")

    counts = audit_fastq_batches(fq)
    assert counts["A00126:HLGGLDSX3:2"] == 2
    assert counts["A00126:HLGGLDSX3:3"] == 1


def test_master_table_mobile_fraction_and_colocalization(tmp_path: Path) -> None:
    sample = "SRR41376980"
    ann = tmp_path / "04_annotation"
    mob = tmp_path / "03_mobilome"
    ann.mkdir()
    (mob / f"genomad_{sample}" / "summary_summary").mkdir(parents=True)
    (mob / f"checkv_{sample}").mkdir(parents=True)
    (mob / f"integrons_{sample}").mkdir(parents=True)

    # Prodigal GFF con 3 ORFs en 2 contigs
    (ann / f"{sample}.gff").write_text(
        "\n".join(
            [
                "##gff-version 3",
                "k141_1\tProdigal\tCDS\t100\t1000\t100.0\t+\t0\tID=1_1;",
                "k141_1\tProdigal\tCDS\t3500\t4500\t100.0\t+\t0\tID=1_2;",
                "k141_2\tProdigal\tCDS\t200\t1100\t100.0\t-\t0\tID=2_1;",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    # AMRFinderPlus: 1 ARG en k141_1 (plasmid + integron), 1 ARG en k141_2 (cromosoma)
    pd.DataFrame(
        [
            {
                "Protein id": "k141_1_1",
                "Contig id": "k141_1",
                "Start": 100,
                "Stop": 1000,
                "Element symbol": "blaTEM-1",
                "Type": "AMR",
                "Subtype": "AMR",
                "Class": "BETA-LACTAM",
                "Subclass": "BETA-LACTAM",
                "% Coverage of reference": 100.0,
                "% Identity to reference": 99.5,
            },
            {
                "Protein id": "k141_2_1",
                "Contig id": "k141_2",
                "Start": 200,
                "Stop": 1100,
                "Element symbol": "tet(A)",
                "Type": "AMR",
                "Subtype": "AMR",
                "Class": "TETRACYCLINE",
                "Subclass": "TETRACYCLINE",
                "% Coverage of reference": 95.0,
                "% Identity to reference": 98.0,
            },
        ]
    ).to_csv(ann / f"amrfinder_{sample}.tsv", sep="\t", index=False)

    # BacMet: 1 MRG en k141_1_2 (a 2.5 kb de blaTEM-1 -> co-localizado <= 10 kb)
    (ann / f"bacmet_{sample}.tsv").write_text(
        "k141_1_2\tBAC0001|copA|Cu\t88.5\t320\t92.0\t1e-50\n",
        encoding="utf-8",
    )

    # geNomad: k141_1 es plasmido
    pd.DataFrame([{"seq_name": "k141_1", "plasmid_score": 0.94}]).to_csv(
        mob / f"genomad_{sample}" / "summary_summary" / "contigs_plasmid_summary.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(columns=["seq_name", "virus_score"]).to_csv(
        mob / f"genomad_{sample}" / "summary_summary" / "contigs_virus_summary.tsv",
        sep="\t",
        index=False,
    )

    # MOB-suite: k141_1 conjugativo
    pd.DataFrame(
        [
            {
                "sample_id": "k141_1",
                "predicted_mobility": "conjugative",
                "relaxase_type(s)": "MOBF",
                "rep_type(s)": "IncFII",
            }
        ]
    ).to_csv(mob / f"mobtyper_{sample}.tsv", sep="\t", index=False)

    # IntegronFinder: k141_1 tiene integron completo
    pd.DataFrame([{"ID_replicon": "k141_1", "type": "complete"}]).to_csv(
        mob / f"integrons_{sample}" / "res.integrons", sep="\t", index=False
    )

    master = build_sample_master_table(sample, ann, mob)
    assert len(master) == 3
    row_plas = master[master["gene"] == "blaTEM-1"].iloc[0]
    assert row_plas["context"] == "plasmid"
    assert bool(row_plas["in_integron_contig"]) is True
    assert row_plas["mob_predicted_mobility"] == "conjugative"

    frac = compute_mobile_fraction(master)
    arg_frac = frac[frac["gene_category"] == "ARG"].iloc[0]
    assert arg_frac["total_genes"] == 2
    assert arg_frac["mobile_genes"] == 1
    assert arg_frac["mobile_fraction"] == 0.5

    coloc = find_arg_mrg_colocalizations(master, max_distance_bp=10_000)
    assert len(coloc) == 1
    assert coloc.iloc[0]["arg_gene"] == "blaTEM-1"
    assert coloc.iloc[0]["mrg_gene"] == "copA"
    assert coloc.iloc[0]["distance_bp"] == 2500.0


def test_compare_tools_and_ucsm_validation() -> None:
    jacc = pairwise_jaccard(
        {
            "RGI": ["sul1", "tetA", "blaTEM"],
            "AMRFinderPlus": ["sul1", "tetA"],
            "ARGs-OAP": ["sul1", "ermB"],
        }
    )
    row = jacc[(jacc["tool_a"] == "AMRFinderPlus") & (jacc["tool_b"] == "RGI")].iloc[0]
    assert row["jaccard"] == round(2 / 3, 4)

    upset = upset_membership_table({"RGI": ["sul1", "tetA"], "AMRFinderPlus": ["sul1"]})
    assert len(upset) == 2
    assert normalize_drug_class("cephalosporin") == "beta-lactam"

    ucsm = pd.DataFrame(
        [
            {"site": "Bahia Interior", "run_accession": "SRR41599513", "gene": "sul1", "contig_coverage_breadth": 95.0, "contig_percent_id": 99.0},
            {"site": "Bahia Interior", "run_accession": "SRR41599513", "gene": "blaOXA-1", "contig_coverage_breadth": 2.8, "contig_percent_id": 96.0},
        ]
    )
    rgi = pd.DataFrame(
        [
            {"run_accession": "SRR41599513", "Best_Hit_ARO": "sul1", "Cut_Off": "Strict", "Percentage Length of Reference Sequence": 96.0, "Best_Identities": 99.1},
            {"run_accession": "SRR41599513", "Best_Hit_ARO": "blaOXA-1", "Cut_Off": "Loose", "Percentage Length of Reference Sequence": 3.0, "Best_Identities": 95.0},
        ]
    )
    val = validate_ucsm_reproduction(ucsm, rgi)
    assert val["reproduced_any"].tolist() == [True, True]
    assert val["reproduced_strict"].tolist() == [True, False]

    abund = pd.DataFrame(
        [
            {"run_accession": "SRR41376980", "drug_class": "sulfonamide", "copies_per_16s": 0.10},
            {"run_accession": "SRR41376979", "drug_class": "sulfonamide", "copies_per_16s": 0.05},
            {"run_accession": "SRR41599513", "drug_class": "sulfonamide", "copies_per_16s": 0.02},
            {"run_accession": "SRR41599514", "drug_class": "sulfonamide", "copies_per_16s": 0.01},
        ]
    )
    fc = paired_descriptive_fold_change(abund, value_col="copies_per_16s")
    assert round(fc.iloc[0]["pairA_log2fc_sec_vs_prim"], 2) == -1.0
    assert round(fc.iloc[0]["pairB_log2fc_chimu_vs_bahia"], 2) == -1.0


def test_ucsm_annex_preaudit() -> None:
    ucsm = pd.read_csv(REPO_ROOT / "config" / "ucsm_args_anexos.csv")
    counts = ucsm.groupby("site").size().to_dict()
    assert counts == {"bahia_interior": 32, "captacion_chimu": 39}

    audited = audit_ucsm_reported(ucsm)
    summary = summarize_ucsm_audit(audited).set_index("site")
    # Conteos de la tesis: 28 ARGs con valores en Bahia y 35 en Chimu
    assert summary.loc["bahia_interior", "n_con_metricas"] == 28
    assert summary.loc["captacion_chimu", "n_con_metricas"] == 35
    assert summary.loc["total", "n_args_anexo"] == 71
    # Ningun ARG reportado alcanza amplitud >= 80%
    assert summary.loc["total", "n_cumple_estricto"] == 0
    assert set(audited.loc[~audited["has_metrics"], "breadth_bin"]) == {"sin_metricas"}


def test_esm_token_batches_and_notebooks_valid() -> None:
    recs = [("p1", "A" * 100), ("p2", "A" * 100), ("p3", "A" * 150)]
    batches = list(token_batches(recs, max_tokens=250))
    assert len(batches) == 2

    nb_files = sorted((REPO_ROOT / "notebooks").glob("*.ipynb"))
    assert len(nb_files) == 7
    for nb_path in nb_files:
        nb = nbformat.reads(nb_path.read_text(encoding="utf-8"), as_version=4)
        nbformat.validate(nb)
        assert len(nb.cells) >= 2
