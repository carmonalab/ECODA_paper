#!/usr/bin/env python3
"""Unit tests for Kidney KPMP Option A Symmetric GTF-Harmonization Filter."""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = (
    REPO_ROOT
    / "src"
    / "2_dataset_specific_preprocessing"
    / "1.8.1_filter_kidney_kpmp_gtf.py"
)


def _load_module():
    spec = importlib.util.spec_from_file_location("kidney_gtf_filter", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _build_synthetic_kidney_h5ad(
    path: Path, *, condition_values: list[str]
) -> ad.AnnData:
    """Create a synthetic Kidney KPMP AnnData with both X and raw.X.

    Specimens:
      - 2 cell_A specimens (10 cells each, MT-RNR2 == 0)
      - 2 cell_B specimens (10 cells each, MT-RNR2 > 0)
      - 2 nucleus specimens (10 cells each, MT-RNR2 == 0, region.l1 == Cortex)
      - 1 Papilla nucleus specimen (10 cells, excluded by region.l1 == Papilla)
      - 1 low-cellcount cell specimen (3 cells, excluded by min_cells=5)
    """
    specs = [
        ("cellA_1", "cell", np.nan, 10, condition_values[0]),
        ("cellA_2", "cell", np.nan, 10, condition_values[1]),
        ("cellB_1", "cell", np.nan, 10, condition_values[2]),
        ("cellB_2", "cell", np.nan, 10, condition_values[3]),
        ("nuc_1", "nucleus", "Cortex", 10, condition_values[4]),
        ("nuc_2", "nucleus", "Medulla", 10, condition_values[5]),
        ("papilla_1", "nucleus", "Papilla", 10, "Ref"),
        ("tiny_1", "cell", np.nan, 3, "AKI"),
    ]
    obs_rows = []
    for spec_id, susp, region, n_cells, cond in specs:
        for i in range(n_cells):
            obs_rows.append(
                {
                    "specimen": spec_id,
                    "suspension_type": susp,
                    "region.l1": region,
                    "condition.l1": cond,
                }
            )
    obs = pd.DataFrame(obs_rows)
    obs.index = [f"cell_{i}" for i in range(len(obs))]

    genes = [
        # (ensembl_id, symbol, biotype, group_counts: (A, B, N, Papilla, Tiny))
        ("ENSG00000210082", "MT-RNR2", "Mt_rRNA", (0, 50, 0, 0, 0)),
        ("ENSG00000211459", "MT-RNR1", "Mt_rRNA", (0, 20, 0, 0, 0)),
        ("ENSG00000175061", "SNHG29", "lncRNA", (0, 10, 0, 0, 0)),
        ("ENSG00000248527", "MTATP6P1", "unprocessed_pseudogene", (0, 8, 0, 0, 0)),
        ("ENSG00000233276", "GPX1", "protein_coding", (0, 12, 0, 0, 0)),
        ("ENSG00000250506", "CDK3", "protein_coding", (4, 0, 6, 0, 0)),
        ("ENSG00000254615", "RBAK-RBAKDN", "protein_coding", (3, 0, 7, 0, 0)),
        # Shared controls (must be retained)
        ("ENSG00000198804", "MT-CO1", "protein_coding", (30, 25, 0, 0, 5)),
        ("ENSG00000198886", "MT-ND4", "protein_coding", (25, 22, 0, 0, 4)),
        ("ENSG00000198727", "MT-CYB", "protein_coding", (20, 18, 0, 0, 3)),
        ("ENSG00000251562", "MALAT1", "lncRNA", (40, 35, 80, 60, 10)),
        ("ENSG00000075624", "ACTB", "protein_coding", (15, 14, 12, 10, 5)),
        # Nucleus-only gene (must be retained: sum_A=0, sum_B=0, sum_N>0)
        ("ENSG00000999001", "NUC_ONLY_1", "lncRNA", (0, 0, 9, 5, 0)),
        # cell_A-only gene (must be retained: sum_A>0, sum_B=0, sum_N=0)
        ("ENSG00000999002", "CELLA_ONLY_1", "protein_coding", (5, 0, 0, 0, 0)),
        # cell_B + nucleus gene (must be retained: sum_A=0, sum_B>0, sum_N>0)
        ("ENSG00000999003", "CELLB_NUC_1", "protein_coding", (0, 6, 6, 0, 0)),
    ]

    raw_counts = np.zeros((len(obs), len(genes)), dtype=np.float32)
    for g_idx, (_, _, _, (c_a, c_b, c_n, c_p, c_t)) in enumerate(genes):
        for r_idx, row in enumerate(obs_rows):
            s = row["specimen"]
            if s.startswith("cellA_"):
                raw_counts[r_idx, g_idx] = c_a
            elif s.startswith("cellB_"):
                raw_counts[r_idx, g_idx] = c_b
            elif s.startswith("nuc_"):
                raw_counts[r_idx, g_idx] = c_n
            elif s.startswith("papilla_"):
                raw_counts[r_idx, g_idx] = c_p
            elif s.startswith("tiny_"):
                raw_counts[r_idx, g_idx] = c_t

    var = pd.DataFrame(
        {
            "feature_is_filtered": [False] * len(genes),
            "feature_name": [g[1] for g in genes],
            "feature_reference": ["NCBITaxon:9606"] * len(genes),
            "feature_biotype": ["gene"] * len(genes),
            "feature_length": [1000] * len(genes),
            "feature_type": [g[2] for g in genes],
        },
        index=[g[0] for g in genes],
    )

    # Normalized X (distinct from integer raw.X, mirroring CELLxGENE)
    norm_x = np.log1p(raw_counts)
    adata = ad.AnnData(X=sp.csr_matrix(norm_x), obs=obs, var=var.copy())
    raw_adata = ad.AnnData(
        X=sp.csr_matrix(raw_counts),
        obs=obs[[]].copy(),
        var=var.drop(columns=["feature_is_filtered"]).copy(),
    )
    adata.raw = raw_adata
    adata.write_h5ad(str(path))
    return adata


def test_option_a_symmetric_filter_and_zero_label_leakage() -> None:
    mod = _load_module()
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        in1 = tmp / "input_run1.h5ad"
        out1 = tmp / "out_run1.h5ad"
        csv1 = tmp / "removed_run1.csv"
        json1 = tmp / "summary_run1.json"

        in2 = tmp / "input_run2.h5ad"
        out2 = tmp / "out_run2.h5ad"
        csv2 = tmp / "removed_run2.csv"
        json2 = tmp / "summary_run2.json"

        _build_synthetic_kidney_h5ad(
            in1, condition_values=["AKI", "CKD", "Ref", "AKI", "CKD", "Ref"]
        )
        # Scramble biological labels completely for run 2 to prove zero label leakage.
        _build_synthetic_kidney_h5ad(
            in2, condition_values=["Ref", "Ref", "CKD", "CKD", "AKI", "AKI"]
        )

        summary1 = mod.filter_kidney_kpmp_gtf(
            input_h5ad=in1,
            output_h5ad=out1,
            removed_genes_csv=csv1,
            summary_json=json1,
            min_cells_per_specimen=5,
            expected_total_specimens=6,
            expected_nucleus_specimens=2,
            expected_cell_specimens=4,
            expected_cell_a_specimens=2,
            expected_cell_b_specimens=2,
            check_control_genes=True,
        )
        summary2 = mod.filter_kidney_kpmp_gtf(
            input_h5ad=in2,
            output_h5ad=out2,
            removed_genes_csv=csv2,
            summary_json=json2,
            min_cells_per_specimen=5,
            expected_total_specimens=6,
            expected_nucleus_specimens=2,
            expected_cell_specimens=4,
            expected_cell_a_specimens=2,
            expected_cell_b_specimens=2,
            check_control_genes=True,
        )

        # Verify exact Option A counts: 5 cell_B_only + 2 cell_B_absent = 7 removed, 8 retained.
        assert summary1["n_genes_input"] == 15
        assert summary1["n_genes_retained"] == 8
        assert summary1["n_genes_removed_total"] == 7
        assert summary1["n_genes_removed_cell_B_only"] == 5
        assert summary1["n_genes_removed_cell_B_absent"] == 2
        assert summary1["biological_labels_accessed"] is False

        # Verify BOTH adata.X and adata.raw were filtered identically!
        f1 = ad.read_h5ad(str(out1))
        assert f1.shape == (73, 8), f"Unexpected filtered shape: {f1.shape}"
        assert f1.raw is not None
        assert f1.raw.shape == (73, 8), f"Unexpected filtered raw shape: {f1.raw.shape}"
        assert f1.raw.var.index.equals(f1.var.index)
        retained_syms = set(f1.var["feature_name"].astype(str))
        assert retained_syms == {
            "MT-CO1",
            "MT-ND4",
            "MT-CYB",
            "MALAT1",
            "ACTB",
            "NUC_ONLY_1",
            "CELLA_ONLY_1",
            "CELLB_NUC_1",
        }
        # Confirm raw.X preserved integer counts while X preserved log1p values
        raw_vals = f1.raw.X.toarray()
        assert np.allclose(raw_vals, np.round(raw_vals))
        assert not np.allclose(f1.X.toarray(), raw_vals)

        # Verify MD5 sidecar matches canonical output path and exact MD5/size
        sidecar = Path(f"{out1}.md5")
        assert sidecar.is_file()
        fields = dict(
            line.split("=", 1) for line in sidecar.read_text().splitlines() if "=" in line
        )
        actual_md5 = hashlib.md5(out1.read_bytes()).hexdigest()
        assert fields["MD5"] == actual_md5 == summary1["output_md5"]
        assert fields["SIZE"] == str(out1.stat().st_size)
        assert fields["PATH"] == str(out1.resolve(strict=True))

        # Verify removed_genes_csv contents and zero label leakage (identical CSV across runs!)
        assert csv1.read_text() == csv2.read_text()
        with csv1.open("r", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        assert len(rows) == 7
        reasons = {r["gene_symbol"]: r["removal_reason"] for r in rows}
        assert reasons == {
            "MT-RNR2": "cell_B_only",
            "MT-RNR1": "cell_B_only",
            "SNHG29": "cell_B_only",
            "MTATP6P1": "cell_B_only",
            "GPX1": "cell_B_only",
            "CDK3": "cell_B_absent",
            "RBAK-RBAKDN": "cell_B_absent",
        }

        # Verify CLI invocation works end-to-end
        out3 = tmp / "out_cli.h5ad"
        csv3 = tmp / "removed_cli.csv"
        json3 = tmp / "summary_cli.json"
        res = subprocess.run(
            [
                sys.executable,
                str(SCRIPT_PATH),
                "--input-h5ad",
                str(in1),
                "--output-h5ad",
                str(out3),
                "--removed-genes-csv",
                str(csv3),
                "--summary-json",
                str(json3),
                "--min-cells-per-specimen",
                "5",
                "--skip-cohort-assertions",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        assert "KIDNEY_KPMP_GTF_FILTER_OK=1" in res.stdout
        assert json.loads(json3.read_text())["n_genes_removed_total"] == 7

        # Verify raw input overwrite guard fails closed
        try:
            mod.filter_kidney_kpmp_gtf(
                input_h5ad=in1,
                output_h5ad=in1,
                removed_genes_csv=csv1,
                summary_json=json1,
                min_cells_per_specimen=5,
                expected_total_specimens=None,
                expected_nucleus_specimens=None,
                expected_cell_specimens=None,
                expected_cell_a_specimens=None,
                expected_cell_b_specimens=None,
            )
            raise AssertionError("Expected ValueError when output == input")
        except ValueError as exc:
            assert "Refusing to overwrite" in str(exc)

    print("PASS: test_option_a_symmetric_filter_and_zero_label_leakage")


def test_stage2_step_config_registration() -> None:
    res = subprocess.run(
        [
            "bash",
            str(
                REPO_ROOT
                / "src"
                / "2_dataset_specific_preprocessing"
                / "1_submit_hpc.sh"
            ),
            "--step-config",
            "kidney_kpmp_gtf_filter",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    line = res.stdout.strip()
    parts = line.split("|")
    assert len(parts) == 9, f"Expected 9 pipe-delimited fields, got: {line}"
    assert parts[0] == "kidney_kpmp_gtf_filter"
    assert parts[2] == "01:00:00"
    assert parts[3] == "4"
    assert parts[4] == "64G"
    assert parts[5] == "python"
    assert parts[6] == "1.8.1_filter_kidney_kpmp_gtf.py"
    assert parts[7].endswith("/Kidney_KPMP_full/derived/gtf_harmonized_20261207_v1/Kidney_KPMP_full.h5ad")
    assert parts[8] == "-"
    print("PASS: test_stage2_step_config_registration")


if __name__ == "__main__":
    test_option_a_symmetric_filter_and_zero_label_leakage()
    test_stage2_step_config_registration()
    print("ALL KIDNEY KPMP GTF FILTER TESTS PASSED")
