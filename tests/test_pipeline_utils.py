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
from src.reads_resistome import fastp_summary, summarize_diamond_hits
from src.mobilome_summary import assembly_stats, mobilome_counts, parse_flagstat
from src.master_table import (
    build_sample_master_table,
    compute_context_summary,
    compute_mobile_fraction,
    compute_pair_comparison,
    find_arg_mrg_colocalizations,
    gene_element_edges,
    load_bacmet,
    load_bacmet_mapping,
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


def test_reads_resistome_summaries(tmp_path: Path) -> None:
    fp = tmp_path / "SRR41599513_fastp.json"
    fp.write_text(
        json.dumps(
            {
                "summary": {
                    "before_filtering": {"total_reads": 1000, "q30_rate": 0.9, "gc_content": 0.5},
                    "after_filtering": {"total_reads": 900, "q30_rate": 0.95, "gc_content": 0.51, "read1_mean_length": 140},
                },
                "duplication": {"rate": 0.1},
                "insert_size": {"peak": 180},
            }
        ),
        encoding="utf-8",
    )
    s = fastp_summary(fp, "SRR41599513")
    assert s["read_pairs_after"] == 450
    assert s["pct_retained"] == 90.0
    assert s["q30_after_pct"] == 95.0

    tsv = tmp_path / "bacmet.tsv"
    tsv.write_text(
        "\n".join(
            [
                "r1\tBAC0001|abeM|tr|Q5FAM9|X\t95\t40\t1e-10\t80",
                "r1\tBAC0002|copA|sp|P1|Y\t90\t40\t1e-9\t70",  # mismo fragmento: solo cuenta el mejor hit
                "r2\tBAC0002|copA|sp|P1|Y\t85\t30\t1e-8\t60",
                "r3\tBAC0002|copA|sp|P1|Y\t70\t40\t1e-8\t60",  # identidad < 80
                "r4\tBAC0002|copA|sp|P1|Y\t99\t20\t1e-5\t40",  # alineamiento < 25 aa
                "r5\tsp|Q79JW0|INTI1_ECOLX\t100\t45\t1e-20\t90",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    table = summarize_diamond_hits(tsv, "SRR41599513", read_pairs=1_000_000).set_index("gene")
    assert table.loc["abeM", "reads"] == 1
    assert table.loc["copA", "reads"] == 1
    assert table.loc["Q79JW0", "reads_per_million_pairs"] == 1.0


def test_mobilome_phase2_summaries(tmp_path: Path) -> None:
    def tsv(path: Path, rows: list) -> None:
        path.write_text("\n".join("\t".join(r) for r in rows) + "\n", encoding="utf-8")

    fasta = tmp_path / "contigs_S1.fna"
    fasta.write_text(
        "\n".join([">k141_1 len=600", "A" * 600, ">k141_2", "C" * 700, "C" * 800, ">k141_3", "T" * 12000]) + "\n",
        encoding="utf-8",
    )
    stats = assembly_stats(fasta, "S1")
    assert stats["n_contigs"] == 3 and stats["total_bp"] == 14100
    assert stats["n50"] == 12000 and stats["n_contigs_ge_1kb"] == 2 and stats["n_contigs_ge_10kb"] == 1

    flag = tmp_path / "S1.flagstat.txt"
    flag.write_text(
        "\n".join(["200 + 0 in total", "150 + 0 mapped (75.00% : N/A)", "140 + 0 primary mapped (73.68% : N/A)"]),
        encoding="utf-8",
    )
    assert parse_flagstat(flag) == 73.68

    mob = tmp_path / "mob"
    summ = mob / "genomad_S1" / "contigs_S1_summary"
    summ.mkdir(parents=True)
    tsv(summ / "contigs_S1_plasmid_summary.tsv", [["seq_name", "plasmid_score"], ["k141_1", "0.9"], ["k141_2", "0.8"]])
    tsv(summ / "contigs_S1_virus_summary.tsv", [["seq_name", "virus_score"], ["k141_3", "0.9"], ["k141_4|provirus_10_900", "0.8"]])
    (mob / "checkv_S1").mkdir()
    tsv(mob / "checkv_S1" / "quality_summary.tsv", [["contig_id", "checkv_quality"], ["k141_3", "Medium-quality"], ["k141_4", "Low-quality"]])
    tsv(mob / "mobtyper_S1.tsv", [["sample_id", "predicted_mobility"], ["k141_1", "mobilizable"], ["k141_2", "non-mobilizable"]])
    idir = mob / "integrons_S1" / "chunk_1" / "Results_Integron_Finder_part_1"
    idir.mkdir(parents=True)
    tsv(
        idir / "part_1.integrons",
        [
            ["# comentario"],
            ["ID_integron", "ID_replicon", "element", "type"],
            ["integron_01", "k141_2", "intI", "complete"],
            ["integron_01", "k141_2", "attC_1", "complete"],
            ["integron_01", "k141_5", "attC_1", "CALIN"],
        ],
    )
    row = mobilome_counts("S1", mob)
    assert row["n_plasmid_contigs"] == 2 and row["n_virus_contigs"] == 1 and row["n_provirus"] == 1
    assert row["n_checkv_medium_or_better"] == 1
    assert row["n_mob_mobilizable"] == 1 and row["n_mob_conjugative"] == 0
    assert row["n_integron_complete"] == 1 and row["n_integron_CALIN"] == 1
    assert row["n_contigs_with_integron"] == 2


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


def _phase3_fixture(root: Path, sample: str, plasmid_arg: str = "blaTEM-1") -> None:
    """Muestra sintetica: contig 1 plasmido con integron; contig 2 con provirus en 5-9 kb."""
    ann, mob = root / "04_annotation", root / "03_mobilome"
    (mob / f"genomad_{sample}" / "c_summary").mkdir(parents=True, exist_ok=True)
    (mob / f"checkv_{sample}").mkdir(parents=True, exist_ok=True)
    (mob / f"integrons_{sample}").mkdir(parents=True, exist_ok=True)
    ann.mkdir(parents=True, exist_ok=True)
    c1, c2 = f"{sample}_k141_1", f"{sample}_k141_2"
    (ann / f"{sample}.gff").write_text(
        "##gff-version  3\n"
        f'# Sequence Data: seqnum=1;seqlen=12000;seqhdr="{c1}"\n'
        f"{c1}\tProdigal\tCDS\t100\t1000\t.\t+\t0\tID=1_1;\n"
        f"{c1}\tProdigal\tCDS\t3500\t4500\t.\t-\t0\tID=1_2;\n"
        f"{c1}\tProdigal\tCDS\t9000\t9900\t.\t+\t0\tID=1_3;\n"
        f'# Sequence Data: seqnum=1;seqlen=15000;seqhdr="{c2}"\n'
        f"{c2}\tProdigal\tCDS\t200\t1100\t.\t+\t0\tID=1_1;\n"
        f"{c2}\tProdigal\tCDS\t6000\t7000\t.\t+\t0\tID=1_2;\n",
        encoding="utf-8",
    )
    amr_rows = [
        (f"{c1}_1", c1, 100, 1000, plasmid_arg, "AMR", "AMR", "BETA-LACTAM"),
        (f"{c1}_3", c1, 9000, 9900, "qacEdelta1", "STRESS", "BIOCIDE", "QUATERNARY AMMONIUM"),
        (f"{c2}_1", c2, 200, 1100, "tet(A)", "AMR", "AMR", "TETRACYCLINE"),
        (f"{c2}_2", c2, 6000, 7000, "sul1", "AMR", "AMR", "SULFONAMIDE"),
        ("NA", c2, 13000, 13600, "aph(3'')-Ib", "AMR", "AMR", "AMINOGLYCOSIDE"),
    ]
    pd.DataFrame(
        [
            {"Protein id": p, "Contig id": c, "Start": s, "Stop": e, "Element symbol": g, "Type": t,
             "Subtype": st, "Class": cl, "Subclass": cl, "Method": "EXACTP",
             "% Coverage of reference": 100.0, "% Identity to reference": 99.0}
            for p, c, s, e, g, t, st, cl in amr_rows
        ]
    ).to_csv(ann / f"amrfinder_{sample}.tsv", sep="\t", index=False)
    # BacMet (8 columnas): copA en c1_2; qacEdelta1 duplicado de AMRFinder (c1_3); emrE sobre tet(A) (dual)
    (ann / f"bacmet_{sample}.tsv").write_text(
        f"{c1}_2\tBAC0001|copA|tr|Q1|x\t88.5\t320\t92.0\t90.0\t1e-50\t300\n"
        f"{c1}_3\tBAC0002|qacEdelta1|tr|Q2|x\t99.0\t110\t100.0\t100.0\t1e-40\t200\n"
        f"{c2}_1\tBAC0003|emrE|tr|Q3|x\t60.0\t300\t85.0\t80.0\t1e-30\t150\n"
        f"{c2}_2\tBAC0004|weak|tr|Q4|x\t40.0\t300\t85.0\t80.0\t1e-5\t50\n",
        encoding="utf-8",
    )
    summ = mob / f"genomad_{sample}" / "c_summary"
    pd.DataFrame([{"seq_name": c1, "plasmid_score": 0.95}]).to_csv(summ / "c_plasmid_summary.tsv", sep="\t", index=False)
    pd.DataFrame([{"seq_name": f"{c2}|provirus_5000_9000", "virus_score": 0.9}]).to_csv(summ / "c_virus_summary.tsv", sep="\t", index=False)
    pd.DataFrame([{"contig_id": f"{c2}|provirus_5000_9000", "checkv_quality": "Medium-quality", "completeness": 60.0}]).to_csv(
        mob / f"checkv_{sample}" / "quality_summary.tsv", sep="\t", index=False)
    pd.DataFrame([{"sample_id": c1, "predicted_mobility": "conjugative", "relaxase_type(s)": "MOBF", "rep_type(s)": "IncFII"}]).to_csv(
        mob / f"mobtyper_{sample}.tsv", sep="\t", index=False)
    # integron en c1 entre 8.5 y 10 kb (abarca qacEdelta1, no blaTEM-1)
    pd.DataFrame(
        [
            {"ID_integron": "integron_01", "ID_replicon": c1, "element": "intI", "pos_beg": 8500, "pos_end": 8900, "type": "complete"},
            {"ID_integron": "integron_01", "ID_replicon": c1, "element": "attC", "pos_beg": 9950, "pos_end": 10000, "type": "complete"},
        ]
    ).to_csv(mob / f"integrons_{sample}" / "part1.integrons", sep="\t", index=False)
    (mob / f"integrons_{sample}" / "part2.integrons").write_text("# No Integron found\n", encoding="utf-8")
    pd.DataFrame({"contig_id": [c1, c2], "meandepth": [20.0, 5.0], "breadth_pct": [100, 100], "numreads": [10, 5]}).to_csv(
        mob / f"coverage_{sample}.tsv", sep="\t", index=False)


def test_master_table_phase3_contexts_dedup_and_pairs(tmp_path: Path) -> None:
    s1, s2 = "SRR41599513", "SRR41599514"
    _phase3_fixture(tmp_path, s1)
    _phase3_fixture(tmp_path, s2, plasmid_arg="blaOXA-1")
    ann, mob = tmp_path / "04_annotation", tmp_path / "03_mobilome"

    m1 = build_sample_master_table(s1, ann, mob, read_pairs=2_000_000)
    g = m1.set_index("gene")
    # qacEdelta1 de AMRFinder y de BacMet es una sola fila; el BacMet debil (40 %) se descarta
    assert (m1["gene"] == "qacEdelta1").sum() == 1
    assert g.loc["qacEdelta1", "annotation_sources"] == "AMRFinderPlus;BacMet"
    assert "weak" not in set(m1["gene"])
    # contextos a nivel de gen
    assert g.loc["blaTEM-1", "context"] == "plasmid" and not g.loc["blaTEM-1", "in_integron"]
    assert g.loc["qacEdelta1", "in_integron"] and g.loc["qacEdelta1", "integron_type"] == "complete"
    assert g.loc["sul1", "context"] == "provirus" and g.loc["sul1", "checkv_quality"] == "Medium-quality"
    assert g.loc["tet(A)", "context"] == "chromosome/unclassified"  # mismo contig, fuera del provirus
    assert g.loc["aph(3'')-Ib", "gene_key"].endswith(":13000-13600")
    # dual ARG/MRG (emrE sobre tet(A)) se conserva en ambas categorias
    assert bool(g.loc["emrE", "dual_arg_mrg"]) and bool(g.loc["tet(A)", "dual_arg_mrg"])
    # longitud, profundidad y normalizacion
    assert g.loc["copA", "contig_length"] == 12000 and g.loc["copA", "strand"] == "-"
    assert g.loc["blaTEM-1", "depth_per_million_pairs"] == 10.0
    assert g.loc["blaTEM-1", "mob_predicted_mobility"] == "conjugative"

    frac = compute_mobile_fraction(m1, n_boot=200).set_index("gene_category")
    # ARGs: blaTEM-1 (plasmido), sul1 (provirus) moviles; tet(A) y aph no -> 2/4
    assert frac.loc["ARG", "total_genes"] == 4 and frac.loc["ARG", "mobile_genes"] == 2
    assert frac.loc["ARG", "ci95_low"] <= 0.5 <= frac.loc["ARG", "ci95_high"]
    assert frac.loc["ARG", "mobile_fraction_depth"] == round(25 / 35, 4)
    assert frac.loc["MRG", "mobile_genes"] == 2  # copA (plasmido) y qacEdelta1 (plasmido+integron)

    ctx = compute_context_summary(m1)
    assert abs(ctx.groupby(["sample", "gene_category"])["fraction"].sum() - 1).max() < 1e-3

    coloc = find_arg_mrg_colocalizations(m1)
    pairs = set(zip(coloc["arg_gene"], coloc["mrg_gene"]))
    assert ("blaTEM-1", "copA") in pairs and ("blaTEM-1", "qacEdelta1") in pairs
    assert ("tet(A)", "emrE") not in pairs  # misma proteina: no es co-localizacion
    # un gen dual no forma pares con ningun otro gen (p. ej. oqxA/oqxB de un mismo operon)
    assert not ({"tet(A)"} & set(coloc["arg_gene"])) and not ({"emrE"} & set(coloc["mrg_gene"]))
    assert coloc.set_index(["arg_gene", "mrg_gene"]).loc[("blaTEM-1", "copA"), "distance_bp"] == 2500.0

    m2 = build_sample_master_table(s2, ann, mob, read_pairs=4_000_000)
    master = pd.concat([m1, m2], ignore_index=True)
    samples = pd.read_csv(REPO_ROOT / "config" / "samples.csv")
    cmp_ = compute_pair_comparison(master, samples[samples["pair"] == "B"])
    arg = cmp_[(cmp_["level"] == "category") & (cmp_["gene_category"] == "ARG")].iloc[0]
    assert arg["sample_1"] == s1 and arg["sample_2"] == s2
    assert arg["log2fc_abund"] == -1.0  # misma profundidad, el doble de lecturas en s2
    bl = cmp_[cmp_["class"] == "BETA-LACTAM"].iloc[0]
    assert bl["n_genes_1"] == 1 and bl["n_genes_2"] == 1

    edges = gene_element_edges(master)
    assert {"plasmid (conjugative)", "integron", "provirus"} <= set(edges["element"])


def test_bacmet_mapping_and_context_figures(tmp_path: Path) -> None:
    mp = tmp_path / "BacMet2_EXP.753.mapping.txt"
    mp.write_text("BacMet_ID\tGene_name\tAccession\tOrganism\tLocation\tCompound\nBAC0001\tcopA\tQ1\tE. coli\tChromosome\tCopper (Cu)\n", encoding="utf-8")
    assert load_bacmet_mapping(mp) == {"BAC0001": "Copper (Cu)"}

    from src import context_figures as cf

    s1, s2 = "SRR41599513", "SRR41599514"
    _phase3_fixture(tmp_path, s1)
    _phase3_fixture(tmp_path, s2)
    ann, mob = tmp_path / "04_annotation", tmp_path / "03_mobilome"
    master = pd.concat([build_sample_master_table(s, ann, mob, read_pairs=10**6) for s in (s1, s2)], ignore_index=True)
    samples = pd.read_csv(REPO_ROOT / "config" / "samples.csv")
    samples = samples[samples["pair"] == "B"]
    coloc = find_arg_mrg_colocalizations(master)
    out = tmp_path / "fig"
    out.mkdir()
    assert cf.plot_context_bars(compute_context_summary(master), samples, out / "a.png").exists()
    sel = cf.select_contigs_for_maps(master, coloc)
    assert len(sel) >= 2
    assert cf.plot_contig_maps(master, sel, ann, mob, out / "b.png").exists()
    assert cf.plot_pair_comparison(compute_pair_comparison(master, samples), out / "c.png").exists()
    assert cf.plot_gene_element_network(gene_element_edges(master), samples, out / "d.png").exists()


def test_bacmet_unnamed_entries_use_bacmet_id(tmp_path: Path) -> None:
    # BacMet sin nombre de gen: BAC0750|tr|Q7X4G1|... -> el gen es BAC0750, no "tr"
    (tmp_path / "bacmet_S1.tsv").write_text(
        "S1_k141_1_1\tBAC0750|tr|Q7X4G1|Q7X4G1_XANEU\t83.0\t241\t100\t51.3\t1e-50\t444\n"
        "S1_k141_2_1\tBAC0001|abeM|tr|Q5FAM9|x\t90.0\t300\t95\t90.0\t1e-60\t500\n",
        encoding="utf-8",
    )
    bac = load_bacmet("S1", tmp_path).set_index("protein_id")
    assert bac.loc["S1_k141_1_1", "gene"] == "BAC0750"
    assert bac.loc["S1_k141_2_1", "gene"] == "abeM"


def test_phase4_class_harmonization_and_depth_curves(tmp_path) -> None:
    from src.compare_tools import canonical_classes, gene_key, load_args_oap
    from src.depth_curves import parse_name, recommend, summarize

    assert canonical_classes("macrolide antibiotic; streptogramin antibiotic") == ["mls"]
    assert canonical_classes("AMINOGLYCOSIDE/QUINOLONE") == ["aminoglycoside", "quinolone"]
    assert canonical_classes("fluoroquinolone antibiotic; tetracycline antibiotic; penam") == ["multidrug"]
    assert gene_key("blaOXA-1") == gene_key("OXA-1") == "oxa1"
    assert parse_name("SRR1_p25_s11") == {"run": "SRR1", "pct": 25, "seed": 11}
    assert parse_name("SRR1") == {"run": "SRR1", "pct": 100, "seed": 0}

    tab = tmp_path / "sub.txt"
    tab.write_text("subtype\tSRR1\tSRR1_p10_s11\nbeta-lactam__TEM-1\t3\t0\ntetracycline__tetA\t1\t1\n", encoding="utf-8")
    long_df = load_args_oap(tab)
    assert set(long_df.loc[long_df["sample"] == "SRR1", "gene"]) == {"TEM-1", "tetA"}
    assert set(long_df.loc[long_df["sample"] == "SRR1_p10_s11", "gene"]) == {"tetA"}

    rich = pd.DataFrame(
        [{"run": "SRR1", "tool": "T", "pct": p, "seed": s, "n_genes": n}
         for p, s, n in [(10, 11, 5), (10, 22, 6), (50, 11, 9), (50, 22, 9), (100, 0, 10)]]
    )
    summ = summarize(rich, {"SRR1": 1_000_000})
    assert summ.loc[summ["pct"] == 50, "frac_of_full"].iloc[0] == 0.9
    rec = recommend(rich, summ, {"SRR1": 1_000_000})
    assert rec.iloc[0]["min_pct_90"] == 50
