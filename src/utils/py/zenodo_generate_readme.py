#!/usr/bin/env python3
"""Generate publication-grade Zenodo README.md and single-record upload_manifest.json."""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys
from typing import Any

COHORT_PROVENANCE: list[dict[str, str]] = [
    {
        "cohort": "Adams",
        "use": "Benchmark",
        "study": "Adams et al., Sci Adv 2020 (PMID: 32832599)",
        "accession": "GEO GSE136831",
        "notes": "Idiopathic pulmonary fibrosis / COPD / Control lung atlas",
    },
    {
        "cohort": "Bassez",
        "use": "Benchmark",
        "study": "Bassez et al., Nat Med 2021 (PMID: 33958794)",
        "accession": "Lambrechts Lab portal / EGA EGAS00001004809 (de-identified counts only)",
        "notes": "Breast tumor anti-PD-1 pre-treatment cohort (non-commercial research terms)",
    },
    {
        "cohort": "Gongsharma_cmv_young_males",
        "use": "Benchmark",
        "study": "Gong et al., Nature 2025 (Allen Institute Sound Life / Human Immune Health Atlas)",
        "accession": "Allen Institute HISE / CZ CELLxGENE",
        "notes": "Healthy young adult male CMV+/- PBMC cohort (Allen Institute non-commercial terms)",
    },
    {
        "cohort": "Kfoury",
        "use": "Benchmark",
        "study": "Kfoury et al., Cancer Cell 2021 (PMID: 34719426)",
        "accession": "GEO GSE143791",
        "notes": "Prostate cancer bone metastasis",
    },
    {
        "cohort": "Kim",
        "use": "Benchmark",
        "study": "Kim et al., Nat Commun 2020 (PMID: 32385277)",
        "accession": "GEO GSE131907",
        "notes": "Metastatic lung adenocarcinoma",
    },
    {
        "cohort": "Lee",
        "use": "Benchmark",
        "study": "Lee et al., Nat Commun 2021 (PMID: 34836966)",
        "accession": "GEO GSE154795",
        "notes": "Recurrent glioblastoma (ICB vs naive)",
    },
    {
        "cohort": "Pelka",
        "use": "Benchmark",
        "study": "Pelka et al., Cell 2021 (PMID: 34450029)",
        "accession": "Broad Single Cell Portal / GEO GSE178341",
        "notes": "Colorectal cancer vs normal colon",
    },
    {
        "cohort": "Smillie",
        "use": "Benchmark",
        "study": "Smillie et al., Cell 2019 (PMID: 31348891)",
        "accession": "Broad Single Cell Portal (SCP259)",
        "notes": "Ulcerative colitis lamina propria immune cells",
    },
    {
        "cohort": "Stephenson",
        "use": "Benchmark + Batch (unc/cor)",
        "study": "Stephenson et al., Nat Med 2021 (PMID: 33879890)",
        "accession": "ArrayExpress E-MTAB-10026 / COVID-19 Cell Atlas (CC-BY-4.0)",
        "notes": "COVID-19 PBMC multi-site cohort (53-sample Ncl benchmark; multi-site batch)",
    },
    {
        "cohort": "Wu",
        "use": "Benchmark",
        "study": "Wu et al., Nat Genet 2021 (PMID: 34493872)",
        "accession": "GEO GSE176078",
        "notes": "Breast cancer molecular subtypes",
    },
    {
        "cohort": "Zhang",
        "use": "Benchmark",
        "study": "Zhang et al., Cancer Cell 2021 (PMID: 34653365)",
        "accession": "GEO GSE169246",
        "notes": "Triple-negative breast cancer (pre-treatment blood vs tumor)",
    },
    {
        "cohort": "Breast_cancer",
        "use": "Batch (unc/cor)",
        "study": "Kumar et al., Nature 2023 (PMID: 37380767)",
        "accession": "CZ CELLxGENE (CC-BY-4.0) / GEO GSE195665 / Zenodo 14615923",
        "notes": "Human Breast Cell Atlas (dissociation time batch: 15 min vs 12 h)",
    },
    {
        "cohort": "Covid19_PBMC",
        "use": "Batch (unc/cor)",
        "study": "Ren et al., Cell 2021 (PMID: 33539776)",
        "accession": "GEO GSE158055 / Zenodo 8370081",
        "notes": "Multi-study COVID-19 PBMC severity cohort",
    },
    {
        "cohort": "Kidney_KPMP_full",
        "use": "Batch (unc/cor)",
        "study": "Lake et al., Nature 2023 (PMID: 37468583)",
        "accession": "CZ CELLxGENE (CC-BY-4.0) / GEO GSE183279",
        "notes": "KPMP kidney scRNA-seq vs snRNA-seq (GTF-harmonized, Harmony theta=4, lambda=0.5)",
    },
    {
        "cohort": "Lupus_PBMC",
        "use": "Batch (unc/cor)",
        "study": "Perez et al., Science 2022 (PMID: 35389781)",
        "accession": "GEO GSE174188 / Zenodo 8370081",
        "notes": "SLE PBMC multiplexed pools (strict majority_only sample filtering)",
    },
    {
        "cohort": "Joanito",
        "use": "Batch results only (H5ADs omitted)",
        "study": "Joanito et al., Nat Genet 2022 (PMID: 35773407)",
        "accession": "Synapse syn26844071 (access-gated; obtain from Synapse or authors)",
        "notes": "Colorectal cancer 3' vs 5' chemistry; H5ADs omitted due to Synapse redistribution terms; Stage 5 results included",
    },
    {
        "cohort": "Yan",
        "use": "Exploratory cancer clustering results",
        "study": "Yan et al., 2026",
        "accession": "See manuscript Methods / Data availability",
        "notes": "Derived HiTME compositional table (ecoda_data.rds) only",
    },
    {
        "cohort": "Lung",
        "use": "Excluded batch cohort (SF36 results only)",
        "study": "Sikkema et al., Nat Med 2023 (PMID: 37291214)",
        "accession": "CZ CELLxGENE / Zenodo 7957118",
        "notes": "HLCA; excluded by ANOSIM > 0.15 criterion; compact SF36 composition RDS included",
    },
]

CREATORS: list[dict[str, str]] = [
    {
        "name": "Halter, Christian",
        "affiliation": "Department of Pathology and Immunology, Faculty of Medicine, University of Geneva; Swiss Institute of Bioinformatics (SIB)",
        "orcid": "0009-0009-5479-2246",
    },
    {
        "name": "Andreatta, Massimo",
        "affiliation": "Department of Pathology and Immunology, Faculty of Medicine, University of Geneva; Swiss Institute of Bioinformatics (SIB)",
        "orcid": "0000-0002-8036-2647",
    },
    {
        "name": "Carmona, Santiago J.",
        "affiliation": "Department of Pathology and Immunology, Faculty of Medicine, University of Geneva; Translational Research Centre in Onco-Hematology (CRTOH); Swiss Institute of Bioinformatics (SIB)",
        "orcid": "0000-0002-2495-0671",
    },
]


def md5_bytes(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


def build_readme(report: dict[str, Any]) -> str:
    rows = report["h5ad_rows"]
    zips = report["results_zips"]["zips"]
    by_group: dict[str, list[dict[str, Any]]] = {"benchmark": [], "batch_unc": [], "batch_cor": []}
    for r in rows:
        by_group[r["group"]].append(r)

    total_h5_gb = sum(r["gzip1_bytes"] for r in rows) / 1e9
    total_zip_mb = report["results_zips"]["total_mb"]
    grand_gb = (sum(r["gzip1_bytes"] for r in rows) + report["results_zips"]["total_bytes"]) / 1e9

    lines: list[str] = [
        "# ECODA Processed Single-Cell Cohorts (`gzip-1` H5AD) and Benchmark / Batch-Effect Results",
        "",
        "Companion dataset deposition for:",
        "> **Cell type composition enables effective patient stratification in single-cell RNA-seq cohorts**  ",
        "> Christian Halter, Massimo Andreatta, and Santiago J. Carmona  ",
        "> University of Geneva / Translational Research Centre in Onco-Hematology (CRTOH) / Swiss Institute of Bioinformatics (SIB)",
        "",
        "- **Analysis & benchmark repository:** https://github.com/carmonalab/ECODA_paper",
        "- **R/Bioconductor package (`scECODA`):** https://github.com/carmonalab/scECODA and https://bioconductor.org/packages/scECODA/",
        f"- **Deposit contents:** 21 lossless `gzip` level-1 compressed AnnData (`.h5ad`) files (`{total_h5_gb:.3f} GB`), 5 deduplicated Stage 5 results `.zip` archives (`{total_zip_mb:.1f} MB`), and this `README.md` (`{grand_gb:.3f} GB` total across 27 files).",
        "",
        "## Overview & Format",
        "",
        "- **Processed H5AD files (21 files):** Exact filenames from `datasets.json` in `ECODA_paper` so downloaded files drop directly into the pipeline without renaming. Every file was compressed losslessly with `anndata.write_h5ad(..., compression='gzip', compression_opts=1)` and verified bit-for-bit against the uncompressed HPC originals (`X`, `layers['counts']`, `obs`, `var`, `obsm`, `uns`).",
        "  - **Benchmark (`benchmark_analysis`, 11 cohorts):** Canonical Scanpy preprocessing + dual automated cell-type annotation (HiTME layers 1-3 and scATOMIC layers 1-6) alongside original author annotations.",
        "  - **Batch-effect uncorrected (`batch_effect_uncorrected`, 5 cohorts) & corrected (`batch_effect_corrected`, 5 cohorts):** Multi-batch cohorts retaining configured author cell-type annotations, with Harmony batch correction in the corrected views.",
        "- **Results archives (5 `.zip` files):** Deduplicated, final publication Stage 5 outputs (`.rds` bundles, `.feather` sample embeddings/distances/metadata, `pseudobulks/`, `gloscope_dists/`, and pre-aggregated publication summary CSVs in `summary_tables/`) ready for direct figure reproduction.",
        "",
        "## Important Note on the Joanito Colorectal Cancer Cohort",
        "",
        "The two processed `.h5ad` files for the **Joanito et al. (Nat Genet 2022, PMID: 35773407)** colorectal cancer multi-batch cohort (`batch_effect_uncorrected` and `batch_effect_corrected`) are **intentionally omitted** from this Zenodo record because the upstream count matrices are hosted under **Synapse (`syn26844071`)** controlled/registered-user access and non-redistribution terms. Researchers wishing to re-run single-cell preprocessing on Joanito must obtain the source data directly from Synapse (`https://www.synapse.org/#!Synapse:syn26844071`) or the original authors and run the preprocessing scripts in `carmonalab/ECODA_paper`. Derived sample-level Stage 5 method results and scores for Joanito **are** included in `batch_effect_uncorrected_results.zip` and `batch_effect_corrected_results.zip`.",
        "",
        "## File Inventory",
        "",
        "### 1. Benchmark Processed H5ADs (11 files)",
        "",
        "| Cohort | Filename | Cells x Genes | Size (GB) |",
        "|---|---|---|---:|",
    ]
    for r in by_group["benchmark"]:
        lines.append(
            f"| `{r['dataset']}` | `{r['filename']}` | `{r['n_obs']:,} x {r['n_vars']:,}` | `{r['gzip1_bytes'] / 1e9:.3f}` |"
        )

    lines.extend(
        [
            "",
            "### 2. Batch-Effect Uncorrected Processed H5ADs (5 files; Joanito omitted)",
            "",
            "| Cohort | Filename | Cells x Genes | Size (GB) |",
            "|---|---|---|---:|",
        ]
    )
    for r in by_group["batch_unc"]:
        lines.append(
            f"| `{r['dataset']}` | `{r['filename']}` | `{r['n_obs']:,} x {r['n_vars']:,}` | `{r['gzip1_bytes'] / 1e9:.3f}` |"
        )

    lines.extend(
        [
            "",
            "### 3. Batch-Effect Corrected Processed H5ADs (5 files; Joanito omitted)",
            "",
            "| Cohort | Filename | Cells x Genes | Size (GB) |",
            "|---|---|---|---:|",
        ]
    )
    for r in by_group["batch_cor"]:
        lines.append(
            f"| `{r['dataset']}` | `{r['filename']}` | `{r['n_obs']:,} x {r['n_vars']:,}` | `{r['gzip1_bytes'] / 1e9:.3f}` |"
        )

    lines.extend(
        [
            "",
            "### 4. Deduplicated Stage 5 Results Archives (5 `.zip` files)",
            "",
            "| Archive | Files Inside | Size (MB) | Contents |",
            "|---|---:|---:|---|",
            f"| `benchmark_results.zip` | {zips['benchmark_results.zip']['member_count']} | {zips['benchmark_results.zip']['mb']:.3f} | 11 benchmark cohorts: `.rds`, `.feather`, `pseudobulks/`, `gloscope_dists/`, `zeroimp_count_screen/`, `saved_labels/`, `summary_tables/` |",
            f"| `batch_effect_uncorrected_results.zip` | {zips['batch_effect_uncorrected_results.zip']['member_count']} | {zips['batch_effect_uncorrected_results.zip']['mb']:.3f} | All 6 retained batch cohorts (incl. Joanito): uncorrected `.rds`, `.feather`, `metadata/`, `pseudobulks/`, `gloscope_dists/`, `summary_tables/` |",
            f"| `batch_effect_corrected_results.zip` | {zips['batch_effect_corrected_results.zip']['member_count']} | {zips['batch_effect_corrected_results.zip']['mb']:.3f} | All 6 retained batch cohorts (incl. Joanito): corrected `.rds`, `.feather`, `metadata/`, `pseudobulks/`, `gloscope_dists/`, `summary_tables/` |",
            f"| `yan_application_results.zip` | {zips['yan_application_results.zip']['member_count']} | {zips['yan_application_results.zip']['mb']:.3f} | Exploratory cancer clustering cohort (`Yan/ecoda_data.rds` + `provenance.json`) |",
            f"| `lung_sf36_results.zip` | {zips['lung_sf36_results.zip']['member_count']} | {zips['lung_sf36_results.zip']['mb']:.3f} | Excluded Lung cohort (`SF36`): composition RDS, sample metadata, CT-drop scores CSV |",
            "",
            "## Source Cohort Attribution & License (`CC-BY-NC-4.0`)",
            "",
            "This Zenodo deposit is released under **Creative Commons Attribution-NonCommercial 4.0 International (`CC-BY-NC-4.0`)** to respect upstream non-commercial academic terms of contributing institutional resources (such as the Allen Institute Sound Life / Human Immune Health Atlas and the VIB-KU Leuven Lambrechts Lab breast cancer dataset). Users reusing any cohort must cite the corresponding primary study and adhere to its original ethical and data-governance terms (including no attempt at patient re-identification).",
            "",
            "| Cohort | Role in ECODA | Primary Study | Original Source / Accession | Notes |",
            "|---|---|---|---|---|",
        ]
    )
    for item in COHORT_PROVENANCE:
        lines.append(
            f"| `{item['cohort']}` | {item['use']} | {item['study']} | {item['accession']} | {item['notes']} |"
        )
    lines.append("")
    return "\n".join(lines)


def build_manifest(report: dict[str, Any], readme_remote_path: str, readme_bytes: bytes) -> dict[str, Any]:
    files: list[dict[str, Any]] = [
        {
            "filename": "README.md",
            "local_path": readme_remote_path,
            "bytes": len(readme_bytes),
            "md5": md5_bytes(readme_bytes),
            "category": "documentation",
        }
    ]

    for zip_name in (
        "benchmark_results.zip",
        "batch_effect_uncorrected_results.zip",
        "batch_effect_corrected_results.zip",
        "yan_application_results.zip",
        "lung_sf36_results.zip",
    ):
        z = report["results_zips"]["zips"][zip_name]
        files.append(
            {
                "filename": z["filename"],
                "local_path": z["path"],
                "bytes": int(z["bytes"]),
                "md5": z["md5"],
                "category": "results_zip",
            }
        )

    for r in sorted(report["h5ad_rows"], key=lambda x: int(x["row"])):
        files.append(
            {
                "filename": r["filename"],
                "local_path": r["output_path"],
                "bytes": int(r["gzip1_bytes"]),
                "md5": r["md5_gzip1"],
                "category": r["group"],
                "dataset": r["dataset"],
            }
        )

    total_bytes = sum(f["bytes"] for f in files)
    description_html = (
        "<p>Processed single-cell RNA-seq cohorts (lossless <code>gzip-1</code> AnnData <code>.h5ad</code> files) "
        "and deduplicated Stage 5 benchmark and batch-effect results accompanying "
        "<em>Cell type composition enables effective patient stratification in single-cell RNA-seq cohorts</em> "
        "(Halter, Andreatta, and Carmona, University of Geneva / SIB).</p>"
        "<p>Contains 21 processed <code>.h5ad</code> files (11 benchmark, 5 batch-effect uncorrected, 5 batch-effect "
        "corrected), 5 deduplicated Stage 5 results <code>.zip</code> archives (all 11 benchmark cohorts, all 6 "
        "retained batch-effect cohorts including Joanito, Yan exploratory cohort, and Lung SF36), and "
        "<code>README.md</code> with full per-cohort provenance and citations.</p>"
        "<p><strong>Note on Joanito (PMID: 35773407):</strong> The two Joanito processed <code>.h5ad</code> files "
        "are omitted due to Synapse (<code>syn26844071</code>) access/non-redistribution terms; please obtain source "
        "data directly from Synapse or the authors. Sample-level Stage 5 results for Joanito are included in the "
        "batch-effect results archives.</p>"
        "<p>Code to reproduce all analyses and figures: "
        "<a href=\"https://github.com/carmonalab/ECODA_paper\">https://github.com/carmonalab/ECODA_paper</a> | "
        "R/Bioconductor package: <a href=\"https://github.com/carmonalab/scECODA\">https://github.com/carmonalab/scECODA</a>.</p>"
    )

    return {
        "schema": "ecoda_zenodo_upload_manifest_v1",
        "file_count": len(files),
        "total_bytes": total_bytes,
        "total_gb": round(total_bytes / 1e9, 3),
        "metadata": {
            "title": "ECODA Processed Single-Cell Cohorts (gzip-1 H5AD) and Benchmark / Batch-Effect Results",
            "upload_type": "dataset",
            "description": description_html,
            "access_right": "open",
            "license": "cc-by-nc-4.0",
            "prereserve_doi": True,
            "creators": CREATORS,
            "keywords": [
                "scRNA-seq",
                "single-cell RNA-seq",
                "compositional data analysis",
                "ECODA",
                "centered log-ratio",
                "patient stratification",
                "batch effect",
                "AnnData",
                "H5AD",
            ],
            "related_identifiers": [
                {
                    "identifier": "https://github.com/carmonalab/ECODA_paper",
                    "relation": "isSupplementTo",
                    "resource_type": "software",
                },
                {
                    "identifier": "https://github.com/carmonalab/scECODA",
                    "relation": "isSupplementTo",
                    "resource_type": "software",
                },
            ],
        },
        "files": files,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size-report", required=True, type=pathlib.Path)
    parser.add_argument("--output-dir", required=True, type=pathlib.Path)
    parser.add_argument("--remote-readme-path", required=True)
    args = parser.parse_args(argv)

    report = json.loads(args.size_report.read_text(encoding="utf-8"))
    args.output_dir.mkdir(parents=True, exist_ok=True)

    readme_text = build_readme(report)
    readme_bytes = readme_text.encode("utf-8")
    (args.output_dir / "README.md").write_bytes(readme_bytes)

    manifest = build_manifest(report, args.remote_readme_path, readme_bytes)
    (args.output_dir / "upload_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=False) + "\n", encoding="utf-8"
    )
    print(f"Wrote README.md ({len(readme_bytes)} B) and upload_manifest.json ({manifest['file_count']} files, {manifest['total_gb']} GB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
