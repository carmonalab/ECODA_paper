#!/usr/bin/env python3
"""Focused unit tests for dataset/view-specific Harmony parameter overrides."""

import importlib.util
import sys
import types
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[1]
PREPROCESS_PATH = REPO_ROOT / "src/3_scrnaseq_preprocessing/1.1.1_preprocess.py"


def _load_preprocess_module():
    spec = importlib.util.spec_from_file_location("ecoda_preprocess_111", PREPROCESS_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_kidney_override_constants_and_no_label_leakage():
    mod = _load_preprocess_module()
    expected = {
        "theta": 4.0,
        "sigma": 0.1,
        "lamb": 0.5,
        "nclust": 100,
        "epsilon_harmony": 1e-4,
        "max_iter_harmony": 15,
        "random_state": 0,
    }
    key = ("Kidney_KPMP_full", "batch_effect_corrected")
    assert key in mod.HARMONY_PARAM_OVERRIDES, f"Missing override key {key}"
    actual = mod.HARMONY_PARAM_OVERRIDES[key]
    assert actual == expected, f"Expected {expected}, got {actual}"

    # Verify zero biological label columns appear anywhere in keys or values
    forbidden_tokens = {
        "condition.l1",
        "Status",
        "sample.origin",
        "cond",
        "Disease_Identity",
        "disease",
        "label",
    }
    for k, v in actual.items():
        assert str(k) not in forbidden_tokens, f"Forbidden biological key: {k}"
        assert str(v) not in forbidden_tokens, f"Forbidden biological value: {v}"

    # Uncorrected view must not have an override
    assert ("Kidney_KPMP_full", "batch_effect_uncorrected") not in mod.HARMONY_PARAM_OVERRIDES


def test_compute_harmony_and_store_kwargs_forwarding():
    mod = _load_preprocess_module()

    recorded_calls = []

    class _FakeHarmonyOut:
        def __init__(self, z):
            self.Z_corr = z

    def _fake_run_harmony(x, obs, batch_key, **kwargs):
        recorded_calls.append({
            "shape": x.shape,
            "batch_key": batch_key,
            "kwargs": dict(kwargs),
        })
        return _FakeHarmonyOut(np.asarray(x, dtype=np.float64) + 1.0)

    fake_harmonypy = types.ModuleType("harmonypy")
    fake_harmonypy.run_harmony = _fake_run_harmony

    orig_harmonypy = sys.modules.get("harmonypy")
    sys.modules["harmonypy"] = fake_harmonypy
    try:
        n_obs, n_pcs = 12, 4
        obs = pd.DataFrame(
            {"assay": ["sc"] * 6 + ["sn"] * 6},
            index=[f"cell_{i}" for i in range(n_obs)],
        )
        adata = ad.AnnData(X=np.zeros((n_obs, 3), dtype=np.float32), obs=obs.copy())
        sub = ad.AnnData(X=np.zeros((n_obs, 3), dtype=np.float32), obs=obs.copy())
        sub.obsm["X_pca"] = np.arange(n_obs * n_pcs, dtype=np.float32).reshape(n_obs, n_pcs)

        # Case 1: harmony_kwargs=None -> zero extra kwargs
        mod.compute_harmony_and_store(
            adata, sub, "assay", "default_hvg2000", harmony_kwargs=None
        )
        assert len(recorded_calls) == 1
        assert recorded_calls[0]["batch_key"] == "assay"
        assert recorded_calls[0]["kwargs"] == {}
        assert adata.obsm["X_pca_harmony_default_hvg2000"].shape == (n_obs, n_pcs)

        # Case 2: explicit Kidney override kwargs forwarded verbatim
        override = mod.HARMONY_PARAM_OVERRIDES[("Kidney_KPMP_full", "batch_effect_corrected")]
        mod.compute_harmony_and_store(
            adata, sub, "assay", "kidney_hvg2000", harmony_kwargs=override
        )
        assert len(recorded_calls) == 2
        assert recorded_calls[1]["batch_key"] == "assay"
        assert recorded_calls[1]["kwargs"] == override
        assert adata.obsm["X_pca_harmony_kidney_hvg2000"].shape == (n_obs, n_pcs)
    finally:
        if orig_harmonypy is None:
            sys.modules.pop("harmonypy", None)
        else:
            sys.modules["harmonypy"] = orig_harmonypy


if __name__ == "__main__":
    test_kidney_override_constants_and_no_label_leakage()
    test_compute_harmony_and_store_kwargs_forwarding()
    print("OK: test_harmony_param_overrides.py passed")
