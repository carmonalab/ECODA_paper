#!/usr/bin/env python3
"""Focused standalone tests for Zenodo Step 1 H5AD compression and Results .zip bundling."""

from __future__ import annotations

import hashlib
import json
import pathlib
import subprocess
import sys
import tempfile
import zipfile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src/utils/py"))

import zenodo_bundle_results as zbundle  # noqa: E402
import zenodo_compress_h5ad as zcomp  # noqa: E402


def md5_bytes(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


def test_h5ad_compress_and_validate() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        td = pathlib.Path(tmp)
        rng = np.random.default_rng(42)
        counts = sparse.random(400, 120, density=0.15, format="csr", random_state=42, dtype=np.float64)
        counts.data = np.round(counts.data * 20.0)
        x = counts.copy()
        x.data = np.log1p(x.data)
        obs = pd.DataFrame(
            {"Sample": [f"S{i % 5}" for i in range(400)], "label": ["A" if i % 2 == 0 else "B" for i in range(400)]},
            index=[f"cell_{i}" for i in range(400)],
        )
        var = pd.DataFrame({"gene": [f"G{j}" for j in range(120)]}, index=[f"G{j}" for j in range(120)])
        adata = ad.AnnData(X=x, obs=obs, var=var, layers={"counts": counts})
        adata.obsm["X_pca"] = rng.normal(size=(400, 10)).astype(np.float32)
        adata.uns["note"] = "synthetic_test"

        src = td / "Kfoury_2021_34719426_benchmark_analysis_ECODAprocessed.h5ad"
        adata.write_h5ad(src)  # uncompressed
        raw_bytes = src.stat().st_size

        control = {
            "schema": zcomp.SCHEMA,
            "rows": [
                {
                    "row": 1,
                    "group": "benchmark",
                    "dataset": "Kfoury",
                    "filename": src.name,
                    "source_path": str(src),
                    "expected_bytes": raw_bytes,
                    "initial_mem_gb": 64,
                }
            ],
        }
        control_path = td / "control.json"
        control_path.write_text(json.dumps(control), encoding="utf-8")
        control_sha = zcomp.sha256_file(control_path)

        out_dir = td / "out"
        assert zcomp.main(["--control", str(control_path), "--control-sha256", control_sha, "--check-control"]) == 0
        assert (
            zcomp.main(
                [
                    "--control",
                    str(control_path),
                    "--control-sha256",
                    control_sha,
                    "--row",
                    "1",
                    "--output",
                    str(out_dir),
                    "--run-id",
                    "test_run",
                ]
            )
            == 0
        )
        assert (
            zcomp.main(
                [
                    "--control",
                    str(control_path),
                    "--control-sha256",
                    control_sha,
                    "--row",
                    "1",
                    "--output",
                    str(out_dir),
                    "--run-id",
                    "test_run",
                    "--validate-output",
                ]
            )
            == 0
        )

        stats = json.loads((out_dir / "stats.json").read_text(encoding="utf-8"))
        assert stats["raw_bytes"] == raw_bytes
        assert 0 < stats["gzip1_bytes"] < raw_bytes

        # Perturb X/data in the compressed copy and confirm validation fails closed
        comp_h5ad = out_dir / src.name
        with h5py.File(comp_h5ad, "r+") as f:
            f["X/data"][0] = f["X/data"][0] + 1.0
        # Update stats.json & files.tsv MD5 so we specifically exercise the HDF5 content hash check
        new_md5 = zcomp.md5_file(comp_h5ad)
        stats["md5_gzip1"] = new_md5
        stats["gzip1_bytes"] = comp_h5ad.stat().st_size
        (out_dir / "stats.json").write_text(json.dumps(stats), encoding="utf-8")
        (out_dir / "files.tsv").write_text(
            f"{comp_h5ad}\t{new_md5}\n{out_dir / 'stats.json'}\t{zcomp.md5_file(out_dir / 'stats.json')}\n",
            encoding="utf-8",
        )
        failed = False
        try:
            zcomp.main(
                [
                    "--control",
                    str(control_path),
                    "--control-sha256",
                    control_sha,
                    "--row",
                    "1",
                    "--output",
                    str(out_dir),
                    "--run-id",
                    "test_run",
                    "--validate-output",
                ]
            )
        except SystemExit:
            failed = True
        assert failed, "Expected validate-output to fail closed on perturbed X/data"


def test_results_zip_bundler() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        td = pathlib.Path(tmp)
        inputs_lines: list[str] = []

        def touch(rel: str, content: bytes = b"payload") -> pathlib.Path:
            p = td / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(content)
            return p

        # Benchmark inputs for all 11 cohorts + excluded clutter
        for ds in zbundle.BENCHMARK_COHORTS:
            p_rds = touch(f"benchmark/results/{ds}_ECODA_authors_HR.rds", f"rds:{ds}".encode())
            p_fth = touch(f"benchmark/embeddings/{ds}_hvg2000_mrvi_dists.feather", f"fth:{ds}".encode())
            inputs_lines.append(f"{p_rds}\t{md5_bytes(p_rds.read_bytes())}")
            inputs_lines.append(f"{p_fth}\t{md5_bytes(p_fth.read_bytes())}")
            touch(f"benchmark/pseudobulks/{ds}_pseudobulk_hvg2000.rds", b"old_pb")
            touch(f"override_pb/{ds}_pseudobulk_hvg2000.rds", b"new_pb")
            touch(f"benchmark/gloscope_dists/{ds}_gloscope_hvg2000_pcadims30_dists.rds", b"gs")

        # Excluded benchmark clutter (must never enter zip)
        p_combo = touch("benchmark/results/Adams_ECODA_PB_combo_legacy.rds", b"bad")
        p_supp = touch("benchmark/results/Gongsharma_cmv_old_males_ECODA_authors_HR.rds", b"bad")
        inputs_lines.append(f"{p_combo}\t{md5_bytes(p_combo.read_bytes())}")
        inputs_lines.append(f"{p_supp}\t{md5_bytes(p_supp.read_bytes())}")
        touch("benchmark/pseudobulks/.DS_Store", b"junk")
        touch("benchmark/pseudobulks/Adams_pseudobulk_hvg2000.rds.md5", b"junk")

        # Batch base 4 cohorts via inputs.tsv + excluded Alzheimer
        for view in ("uncorrected_final", "corrected_final"):
            for ds in ("Breast_cancer", "Covid19_PBMC", "Joanito", "Stephenson", "Alzheimer"):
                p_r = touch(f"runs/batch_effect/{view}/results/{ds}_batch_effect_{view}_composition.rds", b"br")
                p_e = touch(f"runs/batch_effect/{view}/embeddings/{ds}_batch_effect_{view}_mrvi.feather", b"be")
                p_m = touch(f"runs/batch_effect/{view}/metadata/{ds}_sample_metadata.feather", b"bm")
                inputs_lines.append(f"{p_r}\t{md5_bytes(p_r.read_bytes())}")
                inputs_lines.append(f"{p_e}\t{md5_bytes(p_e.read_bytes())}")
                inputs_lines.append(f"{p_m}\t{md5_bytes(p_m.read_bytes())}")
            # Override Lupus and Kidney
            for ds in ("Lupus_PBMC", "Kidney_KPMP_full"):
                touch(f"override_{ds}_{view}/results/{ds}_batch_effect_{view}_composition.rds", b"ovr_r")
                touch(f"override_{ds}_{view}/metadata/{ds}_sample_metadata.feather", b"ovr_m")
                touch(f"override_{ds}_{view}/results/{ds}_batch_effect_{view}_composition.rds.md5", b"junk")

        inputs_tsv = td / "inputs.tsv"
        inputs_tsv.write_text("\n".join(inputs_lines) + "\n", encoding="utf-8")

        touch("summary_bench/core_scores.csv", b"a,b\n1,2\n")
        touch("summary_bench/core_scores.csv.md5", b"junk")
        touch("summary_batch/batch_6cohort_scores_combined.csv", b"a,b\n1,2\n")
        touch("yan/ecoda_data.rds", b"yan")
        touch("yan/provenance.json", b"{}")
        lung_rds = touch("lung/Lung_batch_effect_uncorrected_final_composition.rds", b"lung_r")
        lung_meta = touch("lung/Lung_sample_metadata.feather", b"lung_m")
        lung_csv = touch("lung/lung_ctdrop_scores.csv", b"a,b\n1,2\n")

        cfg = {
            "benchmark_inputs_tsvs": [str(inputs_tsv)],
            "benchmark_pseudobulk_dirs_ordered": [str(td / "benchmark/pseudobulks"), str(td / "override_pb")],
            "benchmark_gloscope_dirs_ordered": [str(td / "benchmark/gloscope_dists")],
            "benchmark_summary_csv_dir": str(td / "summary_bench"),
            "batch_inputs_tsvs": [str(inputs_tsv)],
            "batch_unc_override_roots": {
                "Lupus_PBMC": str(td / "override_Lupus_PBMC_uncorrected_final"),
                "Kidney_KPMP_full": str(td / "override_Kidney_KPMP_full_uncorrected_final"),
            },
            "batch_cor_override_roots": {
                "Lupus_PBMC": str(td / "override_Lupus_PBMC_corrected_final"),
                "Kidney_KPMP_full": str(td / "override_Kidney_KPMP_full_corrected_final"),
            },
            "batch_summary_csv_dir": str(td / "summary_batch"),
            "yan_dir": str(td / "yan"),
            "lung_files": {
                "results/Lung_batch_effect_uncorrected_final_composition.rds": str(lung_rds),
                "metadata/Lung_sample_metadata.feather": str(lung_meta),
                "summary_tables/lung_ctdrop_scores.csv": str(lung_csv),
            },
        }
        out_dir = td / "zips"
        summary = zbundle.build_all(cfg, out_dir, verify_inputs_md5=True)
        assert len(summary["zips"]) == 5

        with zipfile.ZipFile(out_dir / "benchmark_results.zip", "r") as zf:
            names = zf.namelist()
            assert zf.testzip() is None
            assert not any(n.endswith(".md5") or ".DS_Store" in n for n in names)
            assert not any("ECODA_PB_combo_" in n or "old_males" in n for n in names)
            assert zf.read("pseudobulks/Adams_pseudobulk_hvg2000.rds") == b"new_pb"
            assert "summary_tables/core_scores.csv" in names

        for zname in ("batch_effect_uncorrected_results.zip", "batch_effect_corrected_results.zip"):
            with zipfile.ZipFile(out_dir / zname, "r") as zf:
                names = zf.namelist()
                assert zf.testzip() is None
                assert not any("Alzheimer" in n or n.endswith(".md5") for n in names)
                assert any("Lupus_PBMC" in n for n in names)
                assert any("Kidney_KPMP_full" in n for n in names)


def test_shell_syntax() -> None:
    script = REPO_ROOT / "src/utils/bash/zenodo_compress_h5ad_bulk.sh"
    res = subprocess.run(["bash", "-n", str(script)], capture_output=True, text=True, check=False)
    assert res.returncode == 0, f"bash -n failed: {res.stderr}"


if __name__ == "__main__":
    test_h5ad_compress_and_validate()
    test_results_zip_bundler()
    test_shell_syntax()
    print("ALL ZENODO STAGE TESTS PASSED")
