"""Pruebas de la Fase 5 (proteinas desconocidas del mobiloma) con datos sinteticos."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from src.unknown_proteins import (
    ARG_MRG_LABEL,
    calibrate_threshold,
    candidate_proteins,
    classify_description,
    contig_of,
    contigs_from_genomad_fasta,
    group_holdout,
    hmmer_hits,
    knn_predict,
    passes_plddt,
    pfam_descriptions,
    read_mmseqs_clusters,
    reference_labels,
    representatives,
    select_fold_candidates,
    select_unknown,
    shuffle_sequence,
)


def test_contig_of_and_candidate_filter(tmp_path: Path) -> None:
    assert contig_of("SRR41376980_k141_12_7") == "SRR41376980_k141_12"

    plasmid = tmp_path / "plasmid.fna"
    plasmid.write_text(">SRR_k141_1 plasmid\nACGT\n>SRR_k141_2|provirus_9\nACGT\n", encoding="utf-8")
    contigs = contigs_from_genomad_fasta([plasmid, tmp_path / "no_existe.fna"])
    assert contigs == {"SRR_k141_1", "SRR_k141_2"}

    proteins = {
        "SRR_k141_1_1": "M" * 79 + "*",   # 79 aa tras quitar '*': fuera
        "SRR_k141_1_2": "M" * 80 + "*",   # 80 aa: dentro, sin '*'
        "SRR_k141_9_1": "M" * 200,        # contig no movil: fuera
    }
    out = candidate_proteins(proteins, contigs)
    assert set(out) == {"SRR_k141_1_2"}
    assert out["SRR_k141_1_2"] == "M" * 80


def test_pfam_hits_descriptions_and_labels(tmp_path: Path) -> None:
    tbl = tmp_path / "hmm.tblout"
    tbl.write_text(
        "# target name  accession query name  accession E-value score\n"
        "p1 - Phage_integrase PF00589 1e-30 100.0 0.0 description\n"
        "p2 - Relaxase PF03432 1e-3 20.0 0.0 description\n"
        "p3 - Toxin PF00001 1e-8 50.0 0.0 description\n",
        encoding="utf-8",
    )
    hits = hmmer_hits(tbl)  # umbral 1e-5
    assert set(hits["protein_id"]) == {"p1", "p3"}

    hmm = tmp_path / "Pfam-A.hmm"
    hmm.write_text(
        "HMMER3/f [3.3]\nNAME  Phage_integrase\nDESC  Phage integrase family\n//\n"
        "NAME  Relaxase\nDESC  Relaxase/Mobilisation nuclease domain\n//\n"
        "NAME  Toxin\nDESC  Toxin of something\n//\n",
        encoding="utf-8",
    )
    desc = pfam_descriptions(hmm)
    assert desc["Phage_integrase"] == "Phage integrase family"

    assert classify_description("Relaxase/Mobilisation nuclease domain") == "relaxasa"
    assert classify_description("Phage integrase family") == "integrasa"  # integrasa antes que fago
    assert classify_description("Phage portal protein") == "fago"
    assert classify_description("Toxin of something") is None


def test_reference_labels_priority_and_known_sets(tmp_path: Path) -> None:
    hits = pd.DataFrame(
        {"protein_id": ["p1", "p1", "p2"], "hmm_name": ["Relaxase", "Phage_integrase", "Toxin"], "evalue": [1e-20, 1e-30, 1e-10]}
    )
    desc = {"Relaxase": "Relaxase domain", "Phage_integrase": "Phage integrase", "Toxin": "Toxin"}
    ref = reference_labels(hits, desc, arg_mrg_ids=["p2"])
    labels = dict(zip(ref["protein_id"], ref["label"]))
    # p1: el hit de menor E-value (integrasa) gana; p2 es ARG/MRG y tiene prioridad sobre Pfam
    assert labels == {"p1": "integrasa", "p2": ARG_MRG_LABEL}

    proteins = {"p1": "AAA", "p2": "CCC", "p3": "GGG", "p4": "TTT"}
    unk = select_unknown(proteins, pfam_hit_ids={"p1"}, known_ids={"p2"})
    assert set(unk) == {"p3", "p4"}


def test_mmseqs_clusters_and_representatives(tmp_path: Path) -> None:
    tsv = tmp_path / "clusters.tsv"
    tsv.write_text("repA\trepA\nrepA\tmemB\nrepC\trepC\n", encoding="utf-8")
    cl = read_mmseqs_clusters(tsv)
    assert representatives(cl) == {"repA", "repC"}
    assert len(cl) == 3


def test_group_holdout_is_reproducible_and_group_complete() -> None:
    groups = ["g1"] * 5 + ["g2"] * 3 + ["g3"] * 1 + ["g4"] * 1 + ["g5"] * 10
    a = group_holdout(groups, frac=0.10, seed=11)
    b = group_holdout(groups, frac=0.10, seed=11)
    assert a == b
    held_items = sum(1 for g in groups if g in a)
    assert held_items >= 0.10 * len(groups)
    # Los clusteres se reservan completos: la reserva es un conjunto de etiquetas, no de proteinas
    assert a <= set(groups)


def test_knn_predict_recovers_separated_classes() -> None:
    rng = np.random.default_rng(0)
    centers = np.eye(3, 16, dtype=np.float32)
    train_x = np.vstack([centers[i] + 0.05 * rng.standard_normal((20, 16)) for i in range(3)]).astype(np.float32)
    train_y = ["relaxasa"] * 20 + ["integrasa"] * 20 + ["fago"] * 20
    test_x = centers + 0.05 * rng.standard_normal((3, 16)).astype(np.float32)
    pred = knn_predict(train_x, train_y, test_x, k=5)
    assert list(pred["label"]) == ["relaxasa", "integrasa", "fago"]
    assert (pred["sim_mean"] > 0.9).all()


def test_calibrate_threshold_and_shuffle_control() -> None:
    sim = [0.95, 0.90, 0.85, 0.80, 0.60, 0.50]
    correct = [True, True, True, False, False, False]
    # precision acumulada: 1, 1, 1, .75, .6, .5 -> el menor corte con precision >= 0.9 es 0.85
    assert calibrate_threshold(sim, correct, min_precision=0.9) == 0.85
    assert np.isnan(calibrate_threshold([0.9, 0.8], [False, False], min_precision=0.9))

    seq = "ACDEFGHIKLMNPQRSTVWY" * 4
    sh = shuffle_sequence(seq, seed=3)
    assert sorted(sh) == sorted(seq)
    assert shuffle_sequence(seq, seed=3) == sh


def test_fold_candidates_and_plddt_filter() -> None:
    pred = pd.DataFrame(
        {
            "protein_id": ["a", "b", "c", "d"],
            "sim_mean": [0.9, 0.95, 0.5, 0.99],
            "accepted": [True, True, True, False],
        }
    )
    top = select_fold_candidates(pred, n=2)
    assert list(top["protein_id"]) == ["b", "a"]

    folded = pd.DataFrame({"protein_id": ["a", "b"], "plddt_mean": [72.0, 55.0]})
    marked = passes_plddt(folded, min_plddt=70)
    assert list(marked["plddt_ok"]) == [True, False]
