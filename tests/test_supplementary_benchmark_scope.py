#!/usr/bin/env python3
"""Focused contract tests for supplementary benchmark cohorts and 4-col mofa/scitd scope."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.utils.py.datasets_io import read_datasets_json
from src.utils.py.derivative_artifacts import configured_files
from src.utils.py.benchmark_request_scope import (
    normalized_rows,
    preparation,
    read_request,
    selected_files,
)

SUPPLEMENTARY = (
    "Gongsharma_cmv_old_males",
    "Gongsharma_cmv_young_females",
    "Gongsharma_cmv_old_females",
)


class SupplementaryBenchmarkScopeTest(unittest.TestCase):
    def setUp(self):
        self.raw_config = json.loads((ROOT / "datasets.json").read_text())
        self.datasets = read_datasets_json(ROOT / "datasets.json")

    def test_production_11_cohorts_unchanged_and_supplementary_registered(self):
        prod_benchmark = [
            key
            for key, entry in self.datasets.items()
            if entry["use_for_benchmark"] and not key.startswith("_")
        ]
        self.assertEqual(len(prod_benchmark), 11)
        for ds in SUPPLEMENTARY:
            self.assertNotIn(ds, prod_benchmark)
            self.assertIn(ds, self.raw_config)
            self.assertIs(self.raw_config[ds]["use_for_benchmark"], False)
            self.assertIs(self.raw_config[ds]["use_for_supplementary_benchmark"], True)
            self.assertIs(self.raw_config[ds]["use_for_batch_effect"], False)
            self.assertEqual(
                configured_files(self.raw_config, ds, "benchmark_analysis", "stage3"),
                self.raw_config[ds]["views"]["benchmark_analysis"]["input_file_name"],
            )
            self.assertEqual(
                configured_files(self.raw_config, ds, "benchmark_analysis", "stage4"),
                [self.raw_config[ds]["views"]["benchmark_analysis"]["output_file_name"]],
            )
            self.assertEqual(
                configured_files(self.raw_config, ds, "benchmark_analysis", "stage5"),
                [self.raw_config[ds]["views"]["benchmark_analysis"]["output_file_name"]],
            )

    def test_4col_12_methods_single_wave_without_pseudobulk_overlap(self):
        rows = []
        for ds in SUPPLEMENTARY:
            rows.extend(
                [
                    f"{ds}\tbenchmark_analysis\tcomposition\tECODA_authors_HR",
                    f"{ds}\tbenchmark_analysis\tcomposition\tECODA_authors_HR_NULL",
                    f"{ds}\tbenchmark_analysis\tcomposition\tGloProp",
                    f"{ds}\tbenchmark_analysis\tpseudobulk\thvg2000",
                    f"{ds}\tbenchmark_analysis\tmofa\thvg2000_factors15",
                    f"{ds}\tbenchmark_analysis\tscitd\thvg2000_factors5",
                    f"{ds}\tbenchmark_analysis\tgloscope\thvg2000_pcadims30",
                    f"{ds}\tbenchmark_analysis\tmrvi\thvg2000",
                    f"{ds}\tbenchmark_analysis\tscpoli\thvg2000_highres_dims15",
                    f"{ds}\tbenchmark_analysis\tpilot\thvg2000_highres",
                    f"{ds}\tbenchmark_analysis\tqot\thvg2000_highres",
                    f"{ds}\tbenchmark_analysis\tpilotgm\thvg2000_highres",
                ]
            )
        with tempfile.TemporaryDirectory() as tmp:
            req = Path(tmp) / "requested_selection.tsv"
            req.write_text("\n".join(rows) + "\n")
            scope = read_request(req, self.raw_config)
        for ds in SUPPLEMENTARY:
            self.assertEqual(preparation(scope, ds, "benchmark_analysis"), ())
            self.assertEqual(
                selected_files(ds, "mofa", ("hvg2000_factors15",)),
                [f"results/{ds}_MOFA_hvg2000_factors15.rds"],
            )
            self.assertEqual(
                selected_files(ds, "scitd", ("hvg2000_factors5",)),
                [f"results/{ds}_scITD_hvg2000_factors5.rds"],
            )
        norm = normalized_rows(scope)
        # 10 distinct families per dataset (composition combines 3 tokens into 1 family row)
        self.assertEqual(len(norm), 30)
        self.assertFalse(any(m == "prepare_pseudobulk" for _, _, m in norm))


if __name__ == "__main__":
    unittest.main()
