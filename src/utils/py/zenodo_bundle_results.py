#!/usr/bin/env python3
"""Deterministic, fail-closed Results .zip packager for ECODA Zenodo staging."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import sys
import zipfile
from typing import Any

BENCHMARK_COHORTS = (
    "Adams",
    "Bassez",
    "Gongsharma_cmv_young_males",
    "Kfoury",
    "Kim",
    "Lee",
    "Pelka",
    "Smillie",
    "Stephenson",
    "Wu",
    "Zhang",
)

BATCH_COHORTS = (
    "Breast_cancer",
    "Covid19_PBMC",
    "Joanito",
    "Kidney_KPMP_full",
    "Lupus_PBMC",
    "Stephenson",
)

EXCLUDED_TOKENS = (
    "ECODA_PB_combo_",
    "Alzheimer",
    "Diabetes",
    "Myocardial_infarction",
    "CombinedPBMC",
    "_debug",
    "Gongsharma_cmv_old_males",
    "Gongsharma_cmv_young_females",
    "Gongsharma_cmv_old_females",
)


def md5_file(path: pathlib.Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(4 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def is_junk_file(name: str) -> bool:
    if name in (".DS_Store", "Thumbs.db") or name.startswith("._"):
        return True
    if name.endswith(".md5") or name.endswith(".runtime.json") or name.endswith(".tmp"):
        return True
    if name.endswith(".sha256") or name.endswith(".receipt") or name.endswith(".evidence"):
        return True
    return False


def has_excluded_token(name: str, allow_lung: bool = False) -> bool:
    for tok in EXCLUDED_TOKENS:
        if tok in name:
            return True
    if not allow_lung and (name.startswith("Lung_") or "/Lung_" in name):
        return True
    return False


def matches_cohort_prefix(filename: str, cohorts: tuple[str, ...]) -> str | None:
    for ds in sorted(cohorts, key=len, reverse=True):
        if filename.startswith(f"{ds}_"):
            return ds
    return None


def parse_inputs_tsv(path: pathlib.Path, verify_md5: bool = True) -> list[tuple[pathlib.Path, str]]:
    if not path.is_file():
        raise SystemExit(f"Missing inputs.tsv: {path}")
    entries: list[tuple[pathlib.Path, str]] = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) < 2:
            raise SystemExit(f"Malformed inputs.tsv line in {path}: {raw_line!r}")
        p = pathlib.Path(parts[0])
        expected_md5 = parts[1].strip().lower()
        if not p.is_file():
            raise SystemExit(f"Referenced input missing on disk: {p}")
        if verify_md5:
            actual_md5 = md5_file(p)
            if actual_md5 != expected_md5:
                raise SystemExit(f"MD5 mismatch for {p}: expected {expected_md5}, got {actual_md5}")
        entries.append((p, expected_md5))
    return entries


def classify_benchmark_member(src: pathlib.Path) -> str | None:
    s = str(src)
    name = src.name
    if is_junk_file(name) or has_excluded_token(name):
        return None
    if not (name.endswith(".rds") or name.endswith(".feather")):
        return None
    if "/receipts/" in s or "/sealed.v1/" in s or "/batch_effect/" in s:
        return None
    if matches_cohort_prefix(name, BENCHMARK_COHORTS) is None:
        return None
    if "/zeroimp_count_screen/" in s:
        return f"zeroimp_count_screen/{name}"
    if "/saved_labels/harmony/" in s:
        return f"saved_labels/harmony/{name}"
    if "/saved_labels/res50/" in s:
        return f"saved_labels/res50/{name}"
    if "/benchmark/embeddings/" in s:
        return f"embeddings/{name}"
    if "/benchmark/results/" in s:
        return f"results/{name}"
    return None


def classify_batch_member(src: pathlib.Path, view_subdir: str, cohorts: tuple[str, ...]) -> str | None:
    s = str(src)
    name = src.name
    if is_junk_file(name) or has_excluded_token(name):
        return None
    if not (name.endswith(".rds") or name.endswith(".feather")):
        return None
    if f"/batch_effect/{view_subdir}/" not in s:
        return None
    if "/timing_sources/" in s:
        return None
    if matches_cohort_prefix(name, cohorts) is None:
        return None
    for folder in ("results", "embeddings", "metadata", "pseudobulks", "gloscope_dists"):
        if f"/batch_effect/{view_subdir}/{folder}/" in s:
            return f"{folder}/{name}"
    return None


def add_dir_files(
    members: dict[str, pathlib.Path],
    directory: pathlib.Path,
    dest_prefix: str,
    cohorts: tuple[str, ...] | None,
    extensions: tuple[str, ...],
    overwrite: bool = False,
    allow_lung: bool = False,
) -> None:
    if not directory.is_dir():
        return
    for p in sorted(directory.iterdir()):
        if not p.is_file() or p.is_symlink():
            continue
        name = p.name
        if is_junk_file(name) or has_excluded_token(name, allow_lung=allow_lung):
            continue
        if not any(name.endswith(ext) for ext in extensions):
            continue
        if cohorts is not None and matches_cohort_prefix(name, cohorts) is None:
            continue
        arcname = f"{dest_prefix}/{name}" if dest_prefix else name
        if overwrite or arcname not in members:
            members[arcname] = p


def write_and_verify_zip(
    zip_path: pathlib.Path,
    members: dict[str, pathlib.Path],
    expected_cohorts: tuple[str, ...] | None = None,
    allow_lung: bool = False,
) -> dict[str, Any]:
    if not members:
        raise SystemExit(f"Refusing to create empty zip: {zip_path}")
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_zip = zip_path.parent / f".{zip_path.name}.tmp.{os.getpid()}"
    seen: set[str] = set()
    try:
        with zipfile.ZipFile(tmp_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
            for arcname in sorted(members.keys()):
                if arcname in seen:
                    raise SystemExit(f"Duplicate zip member: {arcname}")
                if "__MACOSX" in arcname or is_junk_file(pathlib.Path(arcname).name):
                    raise SystemExit(f"Disallowed junk member: {arcname}")
                if has_excluded_token(arcname, allow_lung=allow_lung):
                    raise SystemExit(f"Excluded cohort/method leaked into {zip_path.name}: {arcname}")
                seen.add(arcname)
                zf.write(members[arcname], arcname=arcname)
        with zipfile.ZipFile(tmp_zip, "r") as zf:
            bad = zf.testzip()
            if bad is not None:
                raise SystemExit(f"Corrupt zip member {bad!r} in {tmp_zip}")
            names = zf.namelist()
            if len(names) != len(set(names)):
                raise SystemExit(f"Duplicate entries detected in {tmp_zip}")
        os.replace(tmp_zip, zip_path)
    except Exception:
        if tmp_zip.exists():
            tmp_zip.unlink()
        raise

    found_cohorts: list[str] = []
    if expected_cohorts is not None:
        present = set()
        for arcname in members:
            ds = matches_cohort_prefix(pathlib.Path(arcname).name, expected_cohorts)
            if ds is not None:
                present.add(ds)
        missing = [c for c in expected_cohorts if c not in present]
        if missing:
            raise SystemExit(f"Zip {zip_path.name} missing expected cohorts: {missing}")
        found_cohorts = sorted(present)

    size_bytes = zip_path.stat().st_size
    return {
        "filename": zip_path.name,
        "path": str(zip_path),
        "bytes": size_bytes,
        "mb": round(size_bytes / 1e6, 3),
        "member_count": len(members),
        "cohorts": found_cohorts,
        "md5": md5_file(zip_path),
    }


def build_all(config: dict[str, Any], output_dir: pathlib.Path, verify_inputs_md5: bool = True) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=True)
    summary: dict[str, Any] = {"output_dir": str(output_dir), "zips": {}}

    # 1. Benchmark results zip (11 cohorts)
    bench_members: dict[str, pathlib.Path] = {}
    for tsv_str in config["benchmark_inputs_tsvs"]:
        for src, _ in parse_inputs_tsv(pathlib.Path(tsv_str), verify_md5=verify_inputs_md5):
            arc = classify_benchmark_member(src)
            if arc is not None:
                bench_members[arc] = src
    for d_str in config.get("benchmark_pseudobulk_dirs_ordered", []):
        add_dir_files(bench_members, pathlib.Path(d_str), "pseudobulks", BENCHMARK_COHORTS, (".rds",), overwrite=True)
    for d_str in config.get("benchmark_gloscope_dirs_ordered", []):
        add_dir_files(
            bench_members, pathlib.Path(d_str), "gloscope_dists", BENCHMARK_COHORTS, (".rds",), overwrite=True
        )
    if config.get("benchmark_summary_csv_dir"):
        add_dir_files(
            bench_members, pathlib.Path(config["benchmark_summary_csv_dir"]), "summary_tables", None, (".csv",), overwrite=True
        )
    summary["zips"]["benchmark_results.zip"] = write_and_verify_zip(
        output_dir / "benchmark_results.zip", bench_members, expected_cohorts=BENCHMARK_COHORTS
    )

    # 2. Batch uncorrected results zip (6 cohorts: 4 from inputs.tsv + Lupus Nov 21 + Kidney Dec 7)
    base_batch_cohorts = ("Breast_cancer", "Covid19_PBMC", "Joanito", "Stephenson")
    unc_members: dict[str, pathlib.Path] = {}
    for tsv_str in config["batch_inputs_tsvs"]:
        for src, _ in parse_inputs_tsv(pathlib.Path(tsv_str), verify_md5=verify_inputs_md5):
            arc = classify_batch_member(src, "uncorrected_final", base_batch_cohorts)
            if arc is not None:
                unc_members[arc] = src
    for d_str in config.get("batch_unc_extra_dirs", []):
        base = pathlib.Path(d_str)
        for folder in ("results", "embeddings", "metadata", "pseudobulks", "gloscope_dists"):
            add_dir_files(unc_members, base / folder, folder, base_batch_cohorts, (".rds", ".feather"), overwrite=False)
    for cohort, root_str in config["batch_unc_override_roots"].items():
        base = pathlib.Path(root_str)
        for folder in ("results", "embeddings", "metadata", "pseudobulks", "gloscope_dists"):
            add_dir_files(unc_members, base / folder, folder, (cohort,), (".rds", ".feather"), overwrite=True)
    if config.get("batch_summary_csv_dir"):
        add_dir_files(
            unc_members, pathlib.Path(config["batch_summary_csv_dir"]), "summary_tables", None, (".csv",), overwrite=True
        )
    summary["zips"]["batch_effect_uncorrected_results.zip"] = write_and_verify_zip(
        output_dir / "batch_effect_uncorrected_results.zip", unc_members, expected_cohorts=BATCH_COHORTS
    )

    # 3. Batch corrected results zip (6 cohorts: 4 from inputs.tsv + Lupus Nov 21 + Kidney Dec 8 Harmony)
    cor_members: dict[str, pathlib.Path] = {}
    for tsv_str in config["batch_inputs_tsvs"]:
        for src, _ in parse_inputs_tsv(pathlib.Path(tsv_str), verify_md5=verify_inputs_md5):
            arc = classify_batch_member(src, "corrected_final", base_batch_cohorts)
            if arc is not None:
                cor_members[arc] = src
    for d_str in config.get("batch_cor_extra_dirs", []):
        base = pathlib.Path(d_str)
        for folder in ("results", "embeddings", "metadata", "pseudobulks", "gloscope_dists"):
            add_dir_files(cor_members, base / folder, folder, base_batch_cohorts, (".rds", ".feather"), overwrite=False)
    for cohort, root_str in config["batch_cor_override_roots"].items():
        base = pathlib.Path(root_str)
        for folder in ("results", "embeddings", "metadata", "pseudobulks", "gloscope_dists"):
            add_dir_files(cor_members, base / folder, folder, (cohort,), (".rds", ".feather"), overwrite=True)
    if config.get("batch_summary_csv_dir"):
        add_dir_files(
            cor_members, pathlib.Path(config["batch_summary_csv_dir"]), "summary_tables", None, (".csv",), overwrite=True
        )
    summary["zips"]["batch_effect_corrected_results.zip"] = write_and_verify_zip(
        output_dir / "batch_effect_corrected_results.zip", cor_members, expected_cohorts=BATCH_COHORTS
    )

    # 4. Yan application results zip
    yan_members: dict[str, pathlib.Path] = {}
    yan_dir = pathlib.Path(config["yan_dir"])
    for fname in ("ecoda_data.rds", "provenance.json"):
        p = yan_dir / fname
        if not p.is_file():
            raise SystemExit(f"Missing Yan file: {p}")
        yan_members[f"Yan/{fname}"] = p
    summary["zips"]["yan_application_results.zip"] = write_and_verify_zip(
        output_dir / "yan_application_results.zip", yan_members
    )

    # 5. Lung SF36 results zip
    lung_members: dict[str, pathlib.Path] = {}
    for arcname, src_str in config["lung_files"].items():
        p = pathlib.Path(src_str)
        if not p.is_file():
            raise SystemExit(f"Missing Lung SF36 file: {p}")
        lung_members[arcname] = p
    summary["zips"]["lung_sf36_results.zip"] = write_and_verify_zip(
        output_dir / "lung_sf36_results.zip", lung_members, allow_lung=True
    )

    summary["total_bytes"] = sum(z["bytes"] for z in summary["zips"].values())
    summary["total_mb"] = round(summary["total_bytes"] / 1e6, 3)

    summary_path = output_dir / "results_zips_summary.json"
    tmp_sum = output_dir / f".results_zips_summary.json.tmp.{os.getpid()}"
    tmp_sum.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp_sum, summary_path)
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True, type=pathlib.Path)
    parser.add_argument("--output-dir", required=True, type=pathlib.Path)
    parser.add_argument("--skip-inputs-md5", action="store_true")
    args = parser.parse_args(argv)
    config = json.loads(args.config.read_text(encoding="utf-8"))
    build_all(config, args.output_dir, verify_inputs_md5=not args.skip_inputs_md5)
    return 0


if __name__ == "__main__":
    sys.exit(main())
