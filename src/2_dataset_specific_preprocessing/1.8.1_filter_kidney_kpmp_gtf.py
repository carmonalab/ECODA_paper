#!/usr/bin/env python3
"""Symmetric GTF-harmonization filter for Kidney KPMP (Pipeline 2).

Removes upstream GTF reference-mismatch genes baked into the downloaded
CZ CELLxGENE Kidney KPMP H5AD (`Kidney_KPMP_full.h5ad`, Lake et al., Nature
2023), where 17 single-cell specimens (`cell_B`) were re-quantified with an
unfiltered GTF while 28 single-cell (`cell_A`) and 35 single-nucleus
(`nucleus`) specimens share the standard Cell Ranger filtered GTF.

Scientific invariants:
- ZERO LABEL LEAKAGE: Only technical columns (`specimen`, `region.l1`,
  `suspension_type`) and raw counts are read. Biological labels (`condition.l1`,
  `disease`, etc.) are never inspected.
- Option A Symmetric GTF-only gene filter:
    (a) `cell_B_only`:   sum_A == 0 and sum_N == 0 and sum_B > 0
    (b) `cell_B_absent`: sum_A > 0  and sum_N > 0  and sum_B == 0
- Both `adata.X` and `adata.raw` are filtered identically so Stage 3
  (`src/3_scrnaseq_preprocessing/1.1.1_preprocess.py`) populates
  `layers["counts"]` exclusively with retained shared-GTF genes.
- Raw CELLxGENE source H5AD is never modified or overwritten.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

TECHNICAL_OBS_COLUMNS = ("specimen", "region.l1", "suspension_type")
MT_RNR2_ENSEMBL = "ENSG00000210082"
MT_RNR2_SYMBOL = "MT-RNR2"

DEFAULT_EXPECTED_RETAINED_SYMBOLS = (
    "MT-CO1",
    "MT-ND4",
    "MT-CYB",
    "MALAT1",
    "ACTB",
)
DEFAULT_EXPECTED_REMOVED_SYMBOLS = (
    "MT-RNR2",
    "MT-RNR1",
    "SNHG29",
    "MTATP6P1",
    "GPX1",
    "CDK3",
    "RBAK-RBAKDN",
)


def _md5_file(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_text_atomic(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    try:
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()


def _write_md5_sidecar(path: Path) -> tuple[str, int]:
    canonical = path.resolve(strict=True)
    digest = _md5_file(canonical)
    size = canonical.stat().st_size
    sidecar = Path(f"{path}.md5")
    content = f"MD5={digest}\nSIZE={size}\nPATH={canonical}\n"
    _write_text_atomic(sidecar, content)
    return digest, size


def _resolve_default_paths() -> tuple[Path, Path, Path, Path]:
    scratch_root = os.environ.get("ECODA_SCRATCH_ROOT") or os.environ.get(
        "HPC_SCRATCH_DIR"
    )
    if not scratch_root:
        raise RuntimeError(
            "Either pass explicit CLI paths or set ECODA_SCRATCH_ROOT / HPC_SCRATCH_DIR."
        )
    scratch = Path(scratch_root)
    input_h5ad = scratch / "Kidney_KPMP_full" / "data" / "Kidney_KPMP_full.h5ad"
    out_dir = (
        scratch
        / "Kidney_KPMP_full"
        / "derived"
        / "gtf_harmonized_20261207_v1"
    )
    output_h5ad = out_dir / "Kidney_KPMP_full.h5ad"
    removed_csv = out_dir / "kidney_kpmp_gtf_removed_genes.csv"
    summary_json = out_dir / "kidney_kpmp_gtf_summary.json"
    return input_h5ad, output_h5ad, removed_csv, summary_json


def _get_gene_symbols(var_df: pd.DataFrame) -> np.ndarray:
    if "feature_name" in var_df.columns:
        return var_df["feature_name"].astype(str).to_numpy()
    return var_df.index.astype(str).to_numpy()


def _get_gene_biotypes(var_df: pd.DataFrame) -> np.ndarray:
    if "feature_type" in var_df.columns:
        return var_df["feature_type"].astype(str).to_numpy()
    if "feature_biotype" in var_df.columns:
        return var_df["feature_biotype"].astype(str).to_numpy()
    return np.full(len(var_df), "unknown", dtype=object)


def _locate_mt_rnr2_index(var_df: pd.DataFrame) -> int:
    index_str = var_df.index.astype(str)
    matches = np.flatnonzero(index_str == MT_RNR2_ENSEMBL)
    if len(matches) == 1:
        return int(matches[0])
    if "feature_name" in var_df.columns:
        sym_matches = np.flatnonzero(
            var_df["feature_name"].astype(str).to_numpy() == MT_RNR2_SYMBOL
        )
        if len(sym_matches) == 1:
            return int(sym_matches[0])
    raise ValueError(
        f"Could not uniquely locate {MT_RNR2_SYMBOL} ({MT_RNR2_ENSEMBL}) in var."
    )


def _to_csr(matrix: Any) -> sp.csr_matrix:
    if sp.issparse(matrix):
        return matrix.tocsr()
    return sp.csr_matrix(np.asarray(matrix))


def filter_kidney_kpmp_gtf(
    input_h5ad: Path,
    output_h5ad: Path,
    removed_genes_csv: Path,
    summary_json: Path,
    *,
    min_cells_per_specimen: int = 500,
    expected_total_specimens: int | None = 80,
    expected_nucleus_specimens: int | None = 35,
    expected_cell_specimens: int | None = 45,
    expected_cell_a_specimens: int | None = 28,
    expected_cell_b_specimens: int | None = 17,
    check_control_genes: bool = True,
) -> dict[str, Any]:
    input_path = Path(input_h5ad)
    output_path = Path(output_h5ad)
    if not input_path.is_file():
        raise FileNotFoundError(f"Input H5AD does not exist: {input_path}")

    input_resolved = input_path.resolve(strict=True)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_resolved = (output_path.parent.resolve(strict=True) / output_path.name)
    if output_resolved == input_resolved:
        raise ValueError(
            f"Refusing to overwrite raw source H5AD: {output_resolved}"
        )

    adata = ad.read_h5ad(str(input_path))
    n_cells_input, n_genes_input = adata.shape

    # Extract ONLY technical obs columns — never read any biological label.
    missing_cols = [c for c in TECHNICAL_OBS_COLUMNS if c not in adata.obs.columns]
    if missing_cols:
        raise KeyError(
            f"Required technical obs columns missing from {input_path}: {missing_cols}"
        )
    tech_obs = adata.obs.loc[:, list(TECHNICAL_OBS_COLUMNS)].copy()

    # Select raw count matrix consistently with Stage 3 (_load_h5ad_input).
    has_raw = adata.raw is not None
    if has_raw:
        if adata.raw.shape != adata.shape:
            raise ValueError(
                f"adata.raw.shape {adata.raw.shape} != adata.shape {adata.shape}"
            )
        if not adata.raw.var.index.equals(adata.var.index):
            raise ValueError("adata.raw.var.index does not match adata.var.index")
        counts_csr = _to_csr(adata.raw.X)
        var_meta = adata.raw.var
    else:
        counts_csr = _to_csr(adata.X)
        var_meta = adata.var

    # Technical subsetting matching Stage 3 (datasets.json):
    # region.l1 != "Papilla" (retaining NA/NaN values) and >= min_cells_per_specimen.
    region_col = tech_obs["region.l1"]
    non_papilla_mask = ~(
        region_col.notna() & (region_col.astype(str) == "Papilla")
    )
    non_papilla_mask = non_papilla_mask.to_numpy(dtype=bool)

    specimens_all = tech_obs["specimen"].astype(str).to_numpy()
    suspension_all = tech_obs["suspension_type"].astype(str).to_numpy()

    np_specimens = specimens_all[non_papilla_mask]
    spec_counts = pd.Series(np_specimens).value_counts()
    retained_specimens = sorted(
        spec_counts[spec_counts >= min_cells_per_specimen].index.tolist()
    )
    retained_set = set(retained_specimens)
    retained_cell_mask = non_papilla_mask & np.isin(specimens_all, retained_specimens)

    # Validate each retained specimen has a single suspension_type.
    retained_df = pd.DataFrame(
        {
            "specimen": specimens_all[retained_cell_mask],
            "suspension_type": suspension_all[retained_cell_mask],
        }
    )
    spec_susp = retained_df.groupby("specimen")["suspension_type"].nunique()
    if (spec_susp != 1).any():
        bad = spec_susp[spec_susp != 1].index.tolist()
        raise ValueError(
            f"Retained specimens have mixed suspension_type values: {bad}"
        )
    spec_to_susp = (
        retained_df.drop_duplicates("specimen")
        .set_index("specimen")["suspension_type"]
        .to_dict()
    )

    nucleus_specs = sorted(
        s for s, st in spec_to_susp.items() if st == "nucleus"
    )
    cell_specs = sorted(s for s, st in spec_to_susp.items() if st == "cell")
    other_specs = sorted(
        s for s, st in spec_to_susp.items() if st not in {"nucleus", "cell"}
    )
    if other_specs:
        raise ValueError(
            f"Unexpected suspension_type values in retained specimens: {other_specs}"
        )

    if (
        expected_total_specimens is not None
        and len(retained_specimens) != expected_total_specimens
    ):
        raise AssertionError(
            f"Expected {expected_total_specimens} retained specimens, got {len(retained_specimens)}"
        )
    if (
        expected_nucleus_specimens is not None
        and len(nucleus_specs) != expected_nucleus_specimens
    ):
        raise AssertionError(
            f"Expected {expected_nucleus_specimens} nucleus specimens, got {len(nucleus_specs)}"
        )
    if (
        expected_cell_specimens is not None
        and len(cell_specs) != expected_cell_specimens
    ):
        raise AssertionError(
            f"Expected {expected_cell_specimens} cell specimens, got {len(cell_specs)}"
        )

    # Split suspension_type == "cell" into cell_B (MT-RNR2 > 0) vs cell_A (MT-RNR2 == 0).
    mt_rnr2_idx = _locate_mt_rnr2_index(var_meta)
    mt_rnr2_col = np.asarray(counts_csr[retained_cell_mask, mt_rnr2_idx].todense()).ravel()
    ret_specs_per_cell = specimens_all[retained_cell_mask]

    mt_rnr2_by_spec = (
        pd.Series(mt_rnr2_col).groupby(ret_specs_per_cell).sum().to_dict()
    )
    cell_b_specs = sorted(
        s for s in cell_specs if float(mt_rnr2_by_spec.get(s, 0.0)) > 0.0
    )
    cell_a_specs = sorted(
        s for s in cell_specs if float(mt_rnr2_by_spec.get(s, 0.0)) == 0.0
    )

    if (
        expected_cell_a_specimens is not None
        and len(cell_a_specs) != expected_cell_a_specimens
    ):
        raise AssertionError(
            f"Expected {expected_cell_a_specimens} cell_A specimens, got {len(cell_a_specs)}"
        )
    if (
        expected_cell_b_specimens is not None
        and len(cell_b_specs) != expected_cell_b_specimens
    ):
        raise AssertionError(
            f"Expected {expected_cell_b_specimens} cell_B specimens, got {len(cell_b_specs)}"
        )

    # Compute per-specimen gene sums for retained cells via sparse matrix multiply.
    spec_to_row = {s: idx for idx, s in enumerate(retained_specimens)}
    cell_rows = np.fromiter(
        (spec_to_row[s] for s in ret_specs_per_cell),
        dtype=np.int32,
        count=len(ret_specs_per_cell),
    )
    indicator = sp.csr_matrix(
        (
            np.ones(len(cell_rows), dtype=np.float64),
            (cell_rows, np.arange(len(cell_rows), dtype=np.int32)),
        ),
        shape=(len(retained_specimens), len(cell_rows)),
    )
    counts_retained = counts_csr[retained_cell_mask, :]
    pb_counts = (indicator @ counts_retained).tocsr()  # (n_specimens, n_genes)

    idx_a = np.array([spec_to_row[s] for s in cell_a_specs], dtype=np.int32)
    idx_b = np.array([spec_to_row[s] for s in cell_b_specs], dtype=np.int32)
    idx_n = np.array([spec_to_row[s] for s in nucleus_specs], dtype=np.int32)

    pb_a = pb_counts[idx_a, :]
    pb_b = pb_counts[idx_b, :]
    pb_n = pb_counts[idx_n, :]

    sum_a = np.asarray(pb_a.sum(axis=0)).ravel()
    sum_b = np.asarray(pb_b.sum(axis=0)).ravel()
    sum_n = np.asarray(pb_n.sum(axis=0)).ravel()

    det_a = np.asarray((pb_a > 0).sum(axis=0)).ravel().astype(int)
    det_b = np.asarray((pb_b > 0).sum(axis=0)).ravel().astype(int)
    det_n = np.asarray((pb_n > 0).sum(axis=0)).ravel().astype(int)

    # Option A Symmetric GTF-only gene filter:
    cell_b_only_mask = (sum_a == 0) & (sum_n == 0) & (sum_b > 0)
    cell_b_absent_mask = (sum_a > 0) & (sum_n > 0) & (sum_b == 0)
    drop_mask = cell_b_only_mask | cell_b_absent_mask
    keep_mask = ~drop_mask

    ensembl_ids = var_meta.index.astype(str).to_numpy()
    gene_symbols = _get_gene_symbols(var_meta)
    gene_biotypes = _get_gene_biotypes(var_meta)

    if check_control_genes:
        retained_symbol_set = set(gene_symbols[keep_mask])
        removed_symbol_set = set(gene_symbols[drop_mask])
        missing_retained = [
            g for g in DEFAULT_EXPECTED_RETAINED_SYMBOLS if g not in retained_symbol_set
        ]
        if missing_retained:
            raise AssertionError(
                f"Expected shared control genes were not retained: {missing_retained}"
            )
        missing_removed = [
            g for g in DEFAULT_EXPECTED_REMOVED_SYMBOLS if g not in removed_symbol_set
        ]
        if missing_removed:
            raise AssertionError(
                f"Expected GTF-mismatch genes were not removed: {missing_removed}"
            )

    # Build filtered AnnData: filter BOTH adata.X and adata.raw consistently.
    filtered = adata[:, keep_mask].copy()
    if has_raw:
        raw_filtered = ad.AnnData(
            X=adata.raw.X[:, keep_mask].copy(),
            var=adata.raw.var.loc[keep_mask].copy(),
            obs=filtered.obs[[]].copy(),
        )
        filtered.raw = raw_filtered
        if filtered.raw.shape != filtered.shape:
            raise RuntimeError(
                f"Filtered raw shape {filtered.raw.shape} != filtered shape {filtered.shape}"
            )
        if not filtered.raw.var.index.equals(filtered.var.index):
            raise RuntimeError(
                "Filtered raw.var.index does not match filtered.var.index"
            )

    # Write filtered H5AD atomically + .md5 sidecar.
    tmp_h5ad = output_path.with_name(f".{output_path.name}.tmp.{os.getpid()}")
    try:
        filtered.write_h5ad(str(tmp_h5ad))
        if not tmp_h5ad.is_file() or tmp_h5ad.stat().st_size == 0:
            raise RuntimeError(f"Filtered H5AD write produced empty file: {tmp_h5ad}")
        os.replace(tmp_h5ad, output_path)
    finally:
        if tmp_h5ad.exists():
            tmp_h5ad.unlink()

    output_md5, output_size = _write_md5_sidecar(output_path)

    # Write removed_genes_csv atomically.
    removed_indices = np.flatnonzero(drop_mask)
    removed_csv_path = Path(removed_genes_csv)
    removed_csv_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_csv = removed_csv_path.with_name(
        f".{removed_csv_path.name}.tmp.{os.getpid()}"
    )
    biotype_counts_by_reason: dict[str, Counter[str]] = {
        "cell_B_only": Counter(),
        "cell_B_absent": Counter(),
    }
    try:
        with tmp_csv.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(
                [
                    "ensembl_id",
                    "gene_symbol",
                    "biotype",
                    "removal_reason",
                    "sum_A",
                    "sum_B",
                    "sum_N",
                    "det_A",
                    "det_B",
                    "det_N",
                ]
            )
            for idx in removed_indices:
                reason = (
                    "cell_B_only" if bool(cell_b_only_mask[idx]) else "cell_B_absent"
                )
                bt = str(gene_biotypes[idx])
                biotype_counts_by_reason[reason][bt] += 1
                writer.writerow(
                    [
                        str(ensembl_ids[idx]),
                        str(gene_symbols[idx]),
                        bt,
                        reason,
                        int(round(float(sum_a[idx]))),
                        int(round(float(sum_b[idx]))),
                        int(round(float(sum_n[idx]))),
                        int(det_a[idx]),
                        int(det_b[idx]),
                        int(det_n[idx]),
                    ]
                )
        os.replace(tmp_csv, removed_csv_path)
    finally:
        if tmp_csv.exists():
            tmp_csv.unlink()

    summary = {
        "filter_mode": "option_a_symmetric_gtf",
        "technical_obs_columns_used": list(TECHNICAL_OBS_COLUMNS),
        "biological_labels_accessed": False,
        "input_h5ad": str(input_resolved),
        "output_h5ad": str(output_path.resolve(strict=True)),
        "output_md5": output_md5,
        "output_size_bytes": output_size,
        "removed_genes_csv": str(removed_csv_path.resolve(strict=True)),
        "has_raw_filtered": bool(has_raw),
        "n_cells_total": int(n_cells_input),
        "n_cells_retained_for_filter": int(retained_cell_mask.sum()),
        "n_genes_input": int(n_genes_input),
        "n_genes_retained": int(keep_mask.sum()),
        "n_genes_removed_total": int(drop_mask.sum()),
        "n_genes_removed_cell_B_only": int(cell_b_only_mask.sum()),
        "n_genes_removed_cell_B_absent": int(cell_b_absent_mask.sum()),
        "n_specimens_retained": int(len(retained_specimens)),
        "n_specimens_nucleus": int(len(nucleus_specs)),
        "n_specimens_cell": int(len(cell_specs)),
        "n_specimens_cell_A": int(len(cell_a_specs)),
        "n_specimens_cell_B": int(len(cell_b_specs)),
        "cell_A_specimens": cell_a_specs,
        "cell_B_specimens": cell_b_specs,
        "nucleus_specimens": nucleus_specs,
        "biotype_breakdown": {
            reason: dict(counts.most_common())
            for reason, counts in biotype_counts_by_reason.items()
        },
        "control_genes_checked": bool(check_control_genes),
    }

    summary_path = Path(summary_json)
    _write_text_atomic(summary_path, json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Kidney KPMP Option A Symmetric GTF-Harmonization Filter (Pipeline 2)"
    )
    parser.add_argument("--input-h5ad", default=None, help="Path to raw Kidney KPMP H5AD")
    parser.add_argument("--output-h5ad", default=None, help="Path to output filtered H5AD")
    parser.add_argument(
        "--removed-genes-csv", default=None, help="Path to removed genes CSV"
    )
    parser.add_argument("--summary-json", default=None, help="Path to summary JSON")
    parser.add_argument(
        "--min-cells-per-specimen",
        type=int,
        default=500,
        help="Minimum cells per specimen (default: 500)",
    )
    parser.add_argument(
        "--skip-cohort-assertions",
        action="store_true",
        help="Skip fixed 80/35/45/28/17 cohort size assertions (for synthetic tests)",
    )
    args = parser.parse_args(argv)

    if any(
        val is None
        for val in (
            args.input_h5ad,
            args.output_h5ad,
            args.removed_genes_csv,
            args.summary_json,
        )
    ):
        def_in, def_out, def_csv, def_json = _resolve_default_paths()
        input_h5ad = Path(args.input_h5ad) if args.input_h5ad else def_in
        output_h5ad = Path(args.output_h5ad) if args.output_h5ad else def_out
        removed_csv = (
            Path(args.removed_genes_csv) if args.removed_genes_csv else def_csv
        )
        summary_json = Path(args.summary_json) if args.summary_json else def_json
    else:
        input_h5ad = Path(args.input_h5ad)
        output_h5ad = Path(args.output_h5ad)
        removed_csv = Path(args.removed_genes_csv)
        summary_json = Path(args.summary_json)

    kwargs: dict[str, Any] = {
        "min_cells_per_specimen": args.min_cells_per_specimen,
    }
    if args.skip_cohort_assertions:
        kwargs.update(
            expected_total_specimens=None,
            expected_nucleus_specimens=None,
            expected_cell_specimens=None,
            expected_cell_a_specimens=None,
            expected_cell_b_specimens=None,
        )

    summary = filter_kidney_kpmp_gtf(
        input_h5ad=input_h5ad,
        output_h5ad=output_h5ad,
        removed_genes_csv=removed_csv,
        summary_json=summary_json,
        **kwargs,
    )
    print(
        f"KIDNEY_KPMP_GTF_FILTER_OK=1 "
        f"input_genes={summary['n_genes_input']} "
        f"retained_genes={summary['n_genes_retained']} "
        f"removed_total={summary['n_genes_removed_total']} "
        f"cell_B_only={summary['n_genes_removed_cell_B_only']} "
        f"cell_B_absent={summary['n_genes_removed_cell_B_absent']} "
        f"md5={summary['output_md5']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
