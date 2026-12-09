#!/usr/bin/env python3
"""Lossless gzip-1 H5AD compressor and bit-for-bit HDF5 read-back validator for Zenodo staging."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import sys
from typing import Any

import anndata as ad
import h5py
import numpy as np

SCHEMA = "ecoda_zenodo_h5ad_gzip1_v1"
REQUIRED_ROW_FIELDS = (
    "row",
    "group",
    "dataset",
    "filename",
    "source_path",
    "expected_bytes",
    "initial_mem_gb",
)
CHUNK_ELEMS = 8 * 1024 * 1024


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(8 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def md5_file(path: pathlib.Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(8 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def load_and_check_control(control_path: pathlib.Path, expected_sha256: str) -> dict[str, Any]:
    if not control_path.is_file() or control_path.is_symlink():
        raise SystemExit(f"Control file must be a regular non-symlink file: {control_path}")
    actual_sha = sha256_file(control_path)
    if actual_sha != expected_sha256:
        raise SystemExit(f"Control SHA-256 mismatch: expected {expected_sha256}, got {actual_sha}")
    data = json.loads(control_path.read_text(encoding="utf-8"))
    if data.get("schema") != SCHEMA:
        raise SystemExit(f"Unexpected control schema: {data.get('schema')!r}")
    rows = data.get("rows")
    if not isinstance(rows, list) or not rows:
        raise SystemExit("Control rows must be a non-empty list")

    seen_rows: set[int] = set()
    seen_keys: set[tuple[str, str]] = set()
    seen_filenames: set[tuple[str, str]] = set()
    for idx, row in enumerate(rows, start=1):
        for field in REQUIRED_ROW_FIELDS:
            if field not in row:
                raise SystemExit(f"Row {idx} missing field {field!r}")
        rnum = int(row["row"])
        if rnum != idx or rnum in seen_rows:
            raise SystemExit(f"Rows must be numbered 1..N sequentially; got {rnum} at index {idx}")
        seen_rows.add(rnum)
        group = str(row["group"])
        dataset = str(row["dataset"])
        filename = str(row["filename"])
        if group not in ("benchmark", "batch_unc", "batch_cor"):
            raise SystemExit(f"Invalid group {group!r} in row {rnum}")
        if "/" in filename or "\\" in filename or not filename.endswith(".h5ad"):
            raise SystemExit(f"Invalid filename {filename!r} in row {rnum}")
        if (group, dataset) in seen_keys:
            raise SystemExit(f"Duplicate (group, dataset): {(group, dataset)}")
        seen_keys.add((group, dataset))
        if (group, filename) in seen_filenames:
            raise SystemExit(f"Duplicate (group, filename): {(group, filename)}")
        seen_filenames.add((group, filename))
        mem = int(row["initial_mem_gb"])
        if mem not in (64, 128):
            raise SystemExit(f"initial_mem_gb must be 64 or 128; got {mem} in row {rnum}")
        src = pathlib.Path(str(row["source_path"]))
        if not src.is_absolute() or not src.is_file() or src.is_symlink():
            raise SystemExit(f"Source path must be an absolute non-symlink regular file: {src}")
        actual_size = src.stat().st_size
        expected_size = int(row["expected_bytes"])
        if actual_size != expected_size:
            raise SystemExit(
                f"Source size mismatch for row {rnum} ({dataset}): expected {expected_size}, got {actual_size}"
            )
    return data


def get_row(control: dict[str, Any], row_num: int) -> dict[str, Any]:
    for row in control["rows"]:
        if int(row["row"]) == row_num:
            return row
    raise SystemExit(f"Row {row_num} not found in control")


def _hash_h5_dataset(ds: h5py.Dataset) -> tuple[tuple[int, ...], str, str]:
    h = hashlib.sha256()
    shape = tuple(ds.shape)
    dtype_str = str(ds.dtype)
    if ds.size == 0:
        return shape, dtype_str, h.hexdigest()
    if ds.ndim == 1:
        n = shape[0]
        for start in range(0, n, CHUNK_ELEMS):
            arr = np.ascontiguousarray(ds[start : min(start + CHUNK_ELEMS, n)])
            h.update(arr.tobytes())
    else:
        row_elems = max(1, int(np.prod(shape[1:])))
        step = max(1, CHUNK_ELEMS // row_elems)
        for start in range(0, shape[0], step):
            arr = np.ascontiguousarray(ds[start : min(start + step, shape[0])])
            h.update(arr.tobytes())
    return shape, dtype_str, h.hexdigest()


def _hash_matrix_node(h5f: h5py.File, key: str) -> dict[str, Any]:
    if key not in h5f:
        return {"present": False}
    node = h5f[key]
    if isinstance(node, h5py.Dataset):
        shape, dtype_str, digest = _hash_h5_dataset(node)
        return {
            "present": True,
            "kind": "dense",
            "compression": node.compression,
            "compression_opts": node.compression_opts,
            "shape": shape,
            "dtype": dtype_str,
            "sha256": digest,
        }
    if isinstance(node, h5py.Group):
        parts: dict[str, Any] = {}
        for sub in ("data", "indices", "indptr"):
            if sub not in node or not isinstance(node[sub], h5py.Dataset):
                raise SystemExit(f"Sparse matrix group {key!r} missing dataset {sub!r}")
            ds = node[sub]
            shape, dtype_str, digest = _hash_h5_dataset(ds)
            parts[sub] = {
                "compression": ds.compression,
                "compression_opts": ds.compression_opts,
                "shape": shape,
                "dtype": dtype_str,
                "sha256": digest,
            }
        return {
            "present": True,
            "kind": "sparse",
            "encoding_type": str(node.attrs.get("encoding-type", "")),
            "parts": parts,
        }
    raise SystemExit(f"Unsupported HDF5 node type for {key!r}: {type(node)}")


def _assert_gzip1_compressed(info: dict[str, Any], label: str) -> None:
    if not info.get("present"):
        return
    if info["kind"] == "dense":
        if info["compression"] != "gzip" or info["compression_opts"] != 1:
            raise SystemExit(
                f"{label} not gzip-1 compressed: compression={info['compression']!r}, opts={info['compression_opts']!r}"
            )
    else:
        data_part = info["parts"]["data"]
        if data_part["shape"] != (0,) and (
            data_part["compression"] != "gzip" or data_part["compression_opts"] != 1
        ):
            raise SystemExit(
                f"{label}/data not gzip-1 compressed: compression={data_part['compression']!r}, "
                f"opts={data_part['compression_opts']!r}"
            )


def _assert_matrix_equal(orig: dict[str, Any], comp: dict[str, Any], label: str) -> None:
    if orig.get("present") != comp.get("present"):
        raise SystemExit(f"{label} presence mismatch: orig={orig.get('present')} comp={comp.get('present')}")
    if not orig.get("present"):
        return
    if orig["kind"] != comp["kind"]:
        raise SystemExit(f"{label} kind mismatch: orig={orig['kind']} comp={comp['kind']}")
    if orig["kind"] == "dense":
        for field in ("shape", "dtype", "sha256"):
            if orig[field] != comp[field]:
                raise SystemExit(f"{label} {field} mismatch: orig={orig[field]} comp={comp[field]}")
    else:
        if orig["encoding_type"] != comp["encoding_type"]:
            raise SystemExit(
                f"{label} encoding-type mismatch: orig={orig['encoding_type']!r} comp={comp['encoding_type']!r}"
            )
        for sub in ("data", "indices", "indptr"):
            for field in ("shape", "dtype", "sha256"):
                if orig["parts"][sub][field] != comp["parts"][sub][field]:
                    raise SystemExit(
                        f"{label}/{sub} {field} mismatch: orig={orig['parts'][sub][field]} "
                        f"comp={comp['parts'][sub][field]}"
                    )


def compress_row(row: dict[str, Any], output_dir: pathlib.Path, run_id: str) -> None:
    src = pathlib.Path(row["source_path"])
    out_h5ad = output_dir / row["filename"]
    tmp_h5ad = output_dir / f".{row['filename']}.tmp.{os.getpid()}"
    output_dir.mkdir(parents=True, exist_ok=True)
    if out_h5ad.exists() or out_h5ad.is_symlink():
        raise SystemExit(f"Output already exists: {out_h5ad}")

    adata = ad.read_h5ad(src)
    n_obs, n_vars = int(adata.n_obs), int(adata.n_vars)
    try:
        adata.write_h5ad(tmp_h5ad, compression="gzip", compression_opts=1)
        os.replace(tmp_h5ad, out_h5ad)
    except Exception:
        if tmp_h5ad.exists():
            tmp_h5ad.unlink()
        raise
    finally:
        del adata

    raw_bytes = int(row["expected_bytes"])
    gzip1_bytes = out_h5ad.stat().st_size
    md5_h5ad = md5_file(out_h5ad)
    stats = {
        "schema": SCHEMA,
        "run_id": run_id,
        "row": int(row["row"]),
        "group": row["group"],
        "dataset": row["dataset"],
        "filename": row["filename"],
        "source_path": str(src),
        "output_path": str(out_h5ad),
        "raw_bytes": raw_bytes,
        "gzip1_bytes": gzip1_bytes,
        "compression_ratio": round(raw_bytes / gzip1_bytes, 4) if gzip1_bytes > 0 else None,
        "reduction_pct": round((1.0 - gzip1_bytes / raw_bytes) * 100.0, 2) if raw_bytes > 0 else None,
        "md5_gzip1": md5_h5ad,
        "n_obs": n_obs,
        "n_vars": n_vars,
    }
    stats_path = output_dir / "stats.json"
    tmp_stats = output_dir / f".stats.json.tmp.{os.getpid()}"
    tmp_stats.write_text(json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp_stats, stats_path)
    md5_stats = md5_file(stats_path)

    files_tsv = output_dir / "files.tsv"
    tmp_tsv = output_dir / f".files.tsv.tmp.{os.getpid()}"
    tmp_tsv.write_text(f"{out_h5ad}\t{md5_h5ad}\n{stats_path}\t{md5_stats}\n", encoding="utf-8")
    os.replace(tmp_tsv, files_tsv)


def validate_row(row: dict[str, Any], output_dir: pathlib.Path, run_id: str) -> None:
    src = pathlib.Path(row["source_path"])
    out_h5ad = output_dir / row["filename"]
    stats_path = output_dir / "stats.json"
    files_tsv = output_dir / "files.tsv"
    for p in (out_h5ad, stats_path, files_tsv):
        if not p.is_file() or p.is_symlink():
            raise SystemExit(f"Missing expected output file: {p}")

    stats = json.loads(stats_path.read_text(encoding="utf-8"))
    if stats.get("run_id") != run_id or int(stats.get("row", -1)) != int(row["row"]):
        raise SystemExit(f"stats.json identity mismatch: {stats_path}")
    actual_size = out_h5ad.stat().st_size
    if actual_size <= 0 or actual_size != int(stats["gzip1_bytes"]):
        raise SystemExit(f"gzip1 size mismatch: disk={actual_size} stats={stats['gzip1_bytes']}")
    actual_md5 = md5_file(out_h5ad)
    if actual_md5 != stats["md5_gzip1"]:
        raise SystemExit(f"gzip1 MD5 mismatch: disk={actual_md5} stats={stats['md5_gzip1']}")

    expected_tsv = f"{out_h5ad}\t{actual_md5}\n{stats_path}\t{md5_file(stats_path)}\n"
    if files_tsv.read_text(encoding="utf-8") != expected_tsv:
        raise SystemExit(f"files.tsv mismatch for {output_dir}")

    orig_ad = ad.read_h5ad(src, backed="r")
    comp_ad = ad.read_h5ad(out_h5ad, backed="r")
    try:
        if orig_ad.shape != comp_ad.shape:
            raise SystemExit(f"Shape mismatch: orig={orig_ad.shape} comp={comp_ad.shape}")
        if not orig_ad.obs_names.equals(comp_ad.obs_names):
            raise SystemExit("obs_names mismatch")
        if not orig_ad.var_names.equals(comp_ad.var_names):
            raise SystemExit("var_names mismatch")
        if list(orig_ad.obs.columns) != list(comp_ad.obs.columns):
            raise SystemExit("obs columns mismatch")
        if list(orig_ad.var.columns) != list(comp_ad.var.columns):
            raise SystemExit("var columns mismatch")
        for attr in ("layers", "obsm", "varm", "obsp", "varp", "uns"):
            orig_keys = sorted(getattr(orig_ad, attr).keys())
            comp_keys = sorted(getattr(comp_ad, attr).keys())
            if orig_keys != comp_keys:
                raise SystemExit(f"{attr} keys mismatch: orig={orig_keys} comp={comp_keys}")
    finally:
        orig_ad.file.close()
        comp_ad.file.close()

    with h5py.File(src, "r") as f_orig, h5py.File(out_h5ad, "r") as f_comp:
        orig_x = _hash_matrix_node(f_orig, "X")
        comp_x = _hash_matrix_node(f_comp, "X")
        _assert_gzip1_compressed(comp_x, "X")
        _assert_matrix_equal(orig_x, comp_x, "X")

        orig_counts = _hash_matrix_node(f_orig, "layers/counts")
        comp_counts = _hash_matrix_node(f_comp, "layers/counts")
        _assert_gzip1_compressed(comp_counts, "layers/counts")
        _assert_matrix_equal(orig_counts, comp_counts, "layers/counts")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--control", required=True, type=pathlib.Path)
    parser.add_argument("--control-sha256", required=True)
    parser.add_argument("--check-control", action="store_true")
    parser.add_argument("--validate-output", action="store_true")
    parser.add_argument("--row", type=int)
    parser.add_argument("--output", type=pathlib.Path)
    parser.add_argument("--run-id")
    args = parser.parse_args(argv)

    control = load_and_check_control(args.control, args.control_sha256)
    if args.check_control:
        return 0
    if args.row is None or args.output is None or not args.run_id:
        raise SystemExit("--row, --output, and --run-id are required unless --check-control is set")
    row = get_row(control, args.row)
    if args.validate_output:
        validate_row(row, args.output, args.run_id)
    else:
        compress_row(row, args.output, args.run_id)
    return 0


if __name__ == "__main__":
    sys.exit(main())
