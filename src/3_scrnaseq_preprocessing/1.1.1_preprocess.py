import hashlib
import json
import os
import sys
import numpy as np
import anndata as ad
import scanpy as sc
import scipy.sparse as sp
from pathlib import Path
import pandas as pd
import re
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from src.utils.py.gene_utils import standardize_gene_symbols
from src.utils.py.datasets_io import read_datasets_json
from src.utils.py.benchmark_h5ad_contract import (
    validate_benchmark_h5ad_contract,
    validate_benchmark_h5ad_path,
)
from src.utils.py.batch_contract import (
    RESERVED_OBS_NAME,
    build_batch_contract_identity,
    normalize_batch_keys,
)
from src.utils.py.preprocess_utils import (
    load_input,
    remove_low_cellcount_samples,
)
from src.utils.py.cohort_selection import (
    cohort_configuration, cohort_record, input_file_identities,
    resolve_cohort_selection, validate_cohort_h5ad_path,
)


def _checksum(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _write_checksum(path):
    path = Path(path)
    sidecar = Path(f"{path}.md5")
    tmp = sidecar.with_name(f".{sidecar.name}.tmp.{os.getpid()}")
    tmp.write_text(
        f"MD5={_checksum(path)}\nSIZE={path.stat().st_size}\nPATH={path}\n"
    )
    try:
        os.link(tmp, sidecar)
    finally:
        tmp.unlink(missing_ok=True)


def _validate_recorded_checksum(path):
    path = Path(path)
    sidecar = Path(f"{path}.md5")
    if (path.is_symlink() or sidecar.is_symlink() or not path.is_file()
            or path.stat().st_size == 0 or not sidecar.is_file()):
        return False
    records = {}
    for line in sidecar.read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            records[key] = value
    return (
        records.get("PATH") == str(path)
        and records.get("MD5") == _checksum(path)
        and records.get("SIZE") == str(path.stat().st_size)
    )


def _build_ephemeral_batch_composite(obs, batch_keys):
    """Encode one deterministic per-cell token for multi-key HVG selection."""
    columns = list(batch_keys) if not isinstance(batch_keys, str) else [batch_keys]
    if len(columns) < 2:
        raise ValueError("ephemeral batch composite requires at least two columns")
    missing = [column for column in columns if column not in obs.columns]
    if missing:
        raise KeyError(f"corrected batch columns are missing from obs: {missing}")

    values_by_column = [obs[column] for column in columns]
    tokens = []
    for row in zip(*values_by_column):
        fields = []
        for value in row:
            missing_value = value is None or value is pd.NA or value is pd.NaT
            if not missing_value:
                try:
                    missing_marker = pd.isna(value)
                except (TypeError, ValueError):
                    missing_marker = False
                missing_value = (
                    isinstance(missing_marker, (bool, np.bool_))
                    and bool(missing_marker)
                )
            text = "<NA>" if missing_value else repr(value)
            type_name = f"{type(value).__module__}.{type(value).__qualname__}"
            text_bytes = text.encode("utf-8")
            fields.append(
                f"{len(type_name)}:{type_name}:"
                f"{len(text_bytes)}:{text_bytes.hex()}"
            )
        tokens.append("ecoda_hvg_batch_v1|" + "|".join(fields))
    return pd.Series(
        tokens,
        index=obs.index,
        name=RESERVED_OBS_NAME,
        dtype=object,
    )



def _write_h5ad_atomic(adata, path, view_name, corrected_identity=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    sidecar = Path(f"{path}.md5")
    if path.exists() or path.is_symlink() or sidecar.exists() or sidecar.is_symlink():
        raise FileExistsError(f"Existing artifact is preserved; select a new derivative destination: {path}")
    installed = False
    checksum_installed = False

    validator_kwargs = {}
    if view_name == "batch_effect_corrected":
        if RESERVED_OBS_NAME in adata.obs.columns:
            raise ValueError(
                f"temporary corrected batch column {RESERVED_OBS_NAME!r} "
                "must be absent before validation or writing"
            )
        validator_kwargs = {
            "expected_batch_contract": corrected_identity,
            "batch_contract": adata.uns.get("batch_contract"),
            "allow_missing_corrected_summary": True,
        }

    validate_benchmark_h5ad_contract(
        adata, view_name, "preprocessing", **validator_kwargs
    )
    try:
        adata.write_h5ad(str(tmp))
        if not tmp.is_file() or tmp.stat().st_size == 0:
            raise RuntimeError(f"preprocessing produced an empty h5ad: {tmp}")
        validate_benchmark_h5ad_path(
            str(tmp), view_name, "preprocessing", **validator_kwargs
        )

        # Hard-link publication fails atomically if another writer claimed the
        # destination. Never replace a prior scientific artifact.
        os.link(tmp, path)
        installed = True
        validate_benchmark_h5ad_path(
            str(path), view_name, "preprocessing", **validator_kwargs
        )
        _write_checksum(path)
        checksum_installed = True
    except Exception:
        if installed and path.exists():
            path.unlink()
        if checksum_installed and sidecar.exists():
            sidecar.unlink()
        raise
    finally:
        if tmp.exists():
            tmp.unlink()


# ---------------------------------------------------------------------------
# HVG selection
# ---------------------------------------------------------------------------
def select_hvgs_ranked(adata, n_top_genes, batch_key=None, flavor="seurat_v3_paper"):
    """
    Runs HVG selection once (optionally batch-aware) and stores per-gene ranks,
    so multiple n_top_genes subsets can later be sliced out correctly via
    top_n_hvg_genes(). Use this only when several HVG sizes are needed
    from the same regime (n_top_genes should be the largest size planned).

    batch_key: batch column for batch-aware HVG selection (benchmark views:
    the standardized sample column; batch-effect views: the dataset's batch_col).
    """
    try:
        hvg_df = sc.pp.highly_variable_genes(
            adata,
            layer="counts",
            n_top_genes=n_top_genes,
            flavor=flavor,
            batch_key=batch_key,
            inplace=False,
            check_values=True,
        )
    except ValueError as e:
        # seurat_v3_paper fits a loess of log10(var) on log10(mean) per batch;
        # integer counts in small batches quantize log-means into tied
        # x-values -> singular design matrix -> skmisc loess ValueError.
        # Retry once on a deterministic jittered copy of the counts layer.
        print(
            f"seurat_v3 loess fit failed ({e}); retried with deterministic "
            "jittered counts (seed 42)"
        )
        rng = np.random.RandomState(42)
        cnt = adata.layers["counts"].copy()
        cnt.data = (
            cnt.data + rng.random_sample(cnt.data.shape).astype(np.float32) * 1e-6
        )
        adata.layers["counts_jittered"] = cnt
        try:
            hvg_df = sc.pp.highly_variable_genes(
                adata,
                layer="counts_jittered",
                n_top_genes=n_top_genes,
                flavor=flavor,
                batch_key=batch_key,
                inplace=False,
                check_values=False,
            )
        except ValueError:
            raise e
        finally:
            if "counts_jittered" in adata.layers:
                del adata.layers["counts_jittered"]
    adata.var["hvg_rank"] = hvg_df["highly_variable_rank"].values
    return adata


def top_n_hvg_genes(adata, n):
    """Recover the true top-n genes by sorting on the stored rank."""
    ranks = adata.var["hvg_rank"].dropna().sort_values()
    if len(ranks) < n:
        raise ValueError(
            f"Only {len(ranks)} genes have a stored rank, but {n} were "
            f"requested. Re-run select_hvgs_ranked with a larger n_top_genes."
        )
    return ranks.index[:n]


# ---------------------------------------------------------------------------
# PCA -> Harmony -> neighbors -> Leiden, for one gene set
# ---------------------------------------------------------------------------
_SPARSE_SCALE_CHUNK_SIZE = 1 << 20

def _scale_sparse_for_pca(matrix, max_value=10, *, copy=True):
    """Scale sparse data without materializing its centered dense form.

    ``sc.pp.pca`` centers each feature before decomposition.  For sparse
    input, retain only the difference from the scaled value of an implicit
    zero; the feature-wise constant that was removed is therefore immaterial
    to PCA while the matrix remains sparse.

    ``copy`` controls whether floating-point input is copied before scaling.
    Nonfloating input is converted to ``float64`` as required.
    """
    matrix_dtype = (
        matrix.dtype if sp.issparse(matrix) else np.asarray(matrix).dtype
    )
    if np.issubdtype(matrix_dtype, np.floating):
        matrix = sp.csr_matrix(matrix, copy=copy)
    else:
        matrix = sp.csr_matrix(matrix, dtype=np.float64, copy=copy)
    matrix.sum_duplicates()

    n_obs, n_vars = matrix.shape
    values = matrix.data
    columns = matrix.indices
    stats_dtype = np.result_type(values.dtype, np.float64)
    column_sum = np.bincount(
        columns,
        weights=values,
        minlength=n_vars,
    )
    if column_sum.dtype != stats_dtype:
        column_sum = column_sum.astype(stats_dtype, copy=False)
    column_sum_sq = np.zeros(n_vars, dtype=stats_dtype)
    chunk_size = _SPARSE_SCALE_CHUNK_SIZE
    square_buffer = np.empty(
        min(chunk_size, values.size),
        dtype=stats_dtype,
    )
    for start in range(0, values.size, chunk_size):
        stop = min(start + chunk_size, values.size)
        chunk_columns = columns[start:stop]
        np.multiply(
            values[start:stop],
            values[start:stop],
            out=square_buffer[: stop - start],
            casting="unsafe",
        )
        np.add(
            column_sum_sq,
            np.bincount(
                chunk_columns,
                weights=square_buffer[: stop - start],
                minlength=n_vars,
            ),
            out=column_sum_sq,
            casting="unsafe",
        )

    mean = column_sum / n_obs
    if n_obs > 1:
        variance = column_sum_sq
        np.multiply(column_sum, mean, out=column_sum)
        np.subtract(variance, column_sum, out=variance)
        variance /= n_obs - 1
        np.maximum(variance, 0, out=variance)
    else:
        variance = np.zeros(n_vars, dtype=stats_dtype)
    std = np.sqrt(variance, out=variance)
    std[std == 0] = 1

    baseline = np.empty_like(mean)
    np.negative(mean, out=baseline)
    np.divide(baseline, std, out=baseline)
    if max_value is not None:
        np.clip(baseline, -max_value, max_value, out=baseline)

    for start in range(0, values.size, chunk_size):
        stop = min(start + chunk_size, values.size)
        chunk = values[start:stop]
        chunk_columns = columns[start:stop]
        np.subtract(
            chunk,
            mean[chunk_columns],
            out=chunk,
            casting="unsafe",
        )
        np.divide(
            chunk,
            std[chunk_columns],
            out=chunk,
            casting="unsafe",
        )
        if max_value is not None:
            np.clip(chunk, -max_value, max_value, out=chunk)
        np.subtract(
            chunk,
            baseline[chunk_columns],
            out=chunk,
            casting="unsafe",
        )
    matrix.eliminate_zeros()
    return matrix


def compute_pca_and_store(adata, genes, key_suffix, n_pcs=50):
    """
    Subset to the gene set, scale, run PCA and store the embedding as
    adata.obsm[f"X_pca_{key_suffix}"]. Runs for every HVG size.
    Returns the subsetted object (used by compute_harmony_and_store).
    """
    gene_mask = adata.var_names.isin(genes)
    selected_x = adata.X[:, gene_mask]
    if not sp.issparse(selected_x):
        selected_x = np.array(selected_x, copy=True)
    sub = ad.AnnData(
        X=selected_x,
        obs=adata.obs.copy(),
        var=adata.var.loc[gene_mask].copy(),
    )

    if sp.issparse(sub.X):
        sub.X = _scale_sparse_for_pca(sub.X, max_value=10, copy=False)
    else:
        sc.pp.scale(sub, max_value=10)
    n_comps = min(n_pcs, sub.n_vars - 1, sub.n_obs - 1)
    sc.pp.pca(sub, n_comps=n_comps, svd_solver="arpack")

    adata.obsm[f"X_pca_{key_suffix}"] = sub.obsm["X_pca"]
    return sub


def compute_harmony_and_store(adata, sub, batch_key, key_suffix, harmony_kwargs=None):
    """
    Harmony-integrate the PCA embedding of `sub` (in place) and store the
    corrected embedding as adata.obsm[f"X_pca_harmony_{key_suffix}"].
    """
    if batch_key is None:
        raise ValueError("Harmony integration requires a batch_key.")
    import harmonypy

    x = sub.obsm["X_pca"].astype(np.float64)
    kwargs = dict(harmony_kwargs) if harmony_kwargs else {}
    if kwargs:
        print(f"Harmony parameter override ({key_suffix}): {kwargs}")
    harmony_out = harmonypy.run_harmony(x, sub.obs, batch_key, **kwargs)
    z_corr = np.asarray(harmony_out.Z_corr)
    # harmonypy <2 returns Z_corr as (d, N) [PCs x cells]; harmonypy >=2 returns
    # (N, d) [cells x PCs]. scanpy's wrapper assumes the former and applies .T,
    # which breaks with 2.x — call harmonypy directly and normalize here.
    if z_corr.shape[0] != sub.n_obs:
        z_corr = z_corr.T
    sub.obsm["X_pca_harmony"] = z_corr
    adata.obsm[f"X_pca_harmony_{key_suffix}"] = z_corr


def run_clustering(adata, rep_key, key_suffix, resolutions):
    """
    Neighbors graph + Leiden clustering at the given resolutions, stored with
    keys neighbors_{key_suffix} and leiden_res_{r}_{key_suffix}.
    """
    neighbors_key = f"neighbors_{key_suffix}"
    sc.pp.neighbors(
        adata, n_pcs=adata.obsm[rep_key].shape[1], use_rep=rep_key, key_added=neighbors_key
    )

    for r in resolutions:
        sc.tl.leiden(
            adata, resolution=r, key_added=f"leiden_res_{r}_{key_suffix}",
            neighbors_key=neighbors_key,
            flavor="igraph", n_iterations=2, directed=False,
        )


# ---------------------------------------------------------------------------
# Shared setup: gene standardization + counts vaulting + normalize/log
# ---------------------------------------------------------------------------
def base_preprocessing(adata):
    """
    Uses raw integer counts as the temporary filter matrix, standardizes gene
    symbols, filters cells and genes on raw counts, vaults one filtered counts
    copy in layers["counts"], and computes log-normalized expression in X.
    Integer raw inputs transfer matrix ownership to X by reference; after
    filtering, one counts copy is vaulted before X is normalized and raw is
    cleared.
    """
    counts_layer_present = "counts" in adata.layers
    if counts_layer_present:
        # Use the existing raw layer as the temporary filter matrix. The copy
        # needed for normalization is deferred until after cell/gene filters,
        # avoiding two full-cohort sparse duplicates for large inputs.
        adata.X = adata.layers["counts"]
    elif adata.raw is not None and adata.raw.X is not None:
        raw_container = adata.raw
        raw_mat = raw_container.X
        sample_raw = (
            raw_mat.data[:1000]
            if sp.issparse(raw_mat)
            else raw_mat.ravel()[:1000]
        )
        sample_raw_pos = sample_raw[sample_raw > 1e-6]
        is_raw_int = bool(
            sample_raw_pos.size > 0
            and np.all(np.abs(sample_raw_pos - np.round(sample_raw_pos)) < 1e-3)
        )
        # Drop sample views before releasing the source AnnData so they cannot
        # keep a full dense raw matrix alive through the remaining pipeline.
        del sample_raw, sample_raw_pos
        if is_raw_int:
            raw_shape = getattr(raw_mat, "shape", None)
            adata_shape = adata.shape
            raw_var = getattr(raw_container, "var", None)
            raw_obs_names = getattr(raw_container, "obs_names", None)
            raw_var_names = getattr(raw_container, "var_names", None)
            if (
                raw_shape is None
                or len(raw_shape) != 2
                or raw_shape[0] != adata_shape[0]
            ):
                raise ValueError(
                    f"Raw matrix shape {raw_shape} does not match adata "
                    f"observation shape {adata_shape[0]}; cannot adopt raw counts."
                )
            if (
                raw_var is None
                or len(raw_var) != raw_shape[1]
                or raw_var_names is None
                or len(raw_var_names) != raw_shape[1]
                or not raw_var.index.equals(raw_var_names)
            ):
                raise ValueError(
                    "Raw variable metadata does not align with the raw matrix; "
                    "cannot adopt raw counts."
                )
            if (
                raw_obs_names is None
                or len(raw_obs_names) != raw_shape[0]
                or not raw_obs_names.equals(adata.obs_names)
            ):
                raise ValueError(
                    "Raw observations do not align with adata observations; "
                    "cannot adopt raw counts."
                )

            if raw_shape[1] != adata_shape[1]:
                # Capture only the metadata needed by the replacement object,
                # then release the old normalized-X/raw AnnData ownership
                # before adopting raw.X by reference.
                raw_obs = adata.obs.copy()
                raw_var_copy = raw_var.copy()
                existing_obsm = adata.obsm.copy()
                adata.raw = None
                adata.X = None
                del raw_container, adata
                adata = ad.AnnData(
                    X=raw_mat,
                    obs=raw_obs,
                    var=raw_var_copy,
                    obsm=existing_obsm,
                )
                del raw_obs, raw_var_copy, existing_obsm, raw_var, raw_mat
            else:
                adata.var = raw_var.copy()
                # Transfer matrix ownership to X and clear Raw before making
                # the single filtered counts vault copy below.
                adata.X = raw_mat
                adata.raw = None
                del raw_container, raw_mat
        elif adata.X is None:
            raise ValueError(
                "Input has raw matrix with non-integer values and X is None; cannot preprocess."
            )
    elif adata.X is None:
        raise ValueError(
            "Input has neither X, nor a counts layer, nor raw counts; cannot preprocess."
        )

    # 2. Ensure CSR format on counts
    adata.X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)

    # 3. Filter cells and genes on raw counts
    sc.pp.filter_cells(adata, min_genes=100)
    sc.pp.filter_genes(adata, min_cells=3)

    # 4. Standardize gene symbols on filtered counts
    standardize_gene_symbols(adata)
    adata.var_names_make_unique()

    if counts_layer_present:
        # Keep layers["counts"] raw and detach X only after filtering.
        adata.X = adata.X.copy()
    else:
        # Raw counts came from X/raw.X; vault one filtered copy before
        # normalizing X.
        adata.layers["counts"] = adata.X.copy()
    # 6. Normalize and log-transform X for PCA/Harmony
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    return adata


# ---------------------------------------------------------------------------
# Orchestration for a single view
# ---------------------------------------------------------------------------
# Both view types get the same treatment; only the HVG batch_key differs
# (benchmark: standardized sample column; batch-effect: the dataset's batch_col).
# X_pca is stored for every HVG size; Harmony integration and unsupervised
# clustering (neighbors + Leiden) run ONLY at the CLUSTER_N_HVG pass, on both
# the uncorrected and the harmony-corrected embeddings.
CLUSTER_N_HVG = 2000
BATCH_VIEW_N_HVG = 2000          # single HVG size used for batch-effect views
BENCHMARK_VIEW_N_HVG_SIZES = (3000, 2000, 1000)
RESOLUTIONS = (0.1, 0.4, 2, 5, 20, 50)

HARMONY_PARAM_OVERRIDES = {
    ("Kidney_KPMP_full", "batch_effect_corrected"): {
        "theta": 4.0,
        "sigma": 0.1,
        "lamb": 0.5,
        "nclust": 100,
        "epsilon_harmony": 1e-4,
        "max_iter_harmony": 15,
        "random_state": 0,
    },
}


def process_view(
    adata,
    view_name,
    batch_key,
    n_hvg_sizes,
    resolutions,
    flavor="seurat_v3_paper",
    compute_harmony=True,
    *,
    hvg_batch_key=None,
    harmony_batch_keys=None,
    harmony_kwargs=None,
    # Retained as compatibility slots; corrected preprocessing no longer
    # validates or reduces metadata at the Sample level.
    corrected_batch_keys=None,
    corrected_biological_column=None,
):
    """Run one explicit analysis view with pass-qualified output keys."""
    if hvg_batch_key is None:
        hvg_batch_key = batch_key
    if harmony_batch_keys is None:
        harmony_batch_keys = batch_key

    adata = base_preprocessing(adata)
    temporary_adata = None
    try:
        if hvg_batch_key == RESERVED_OBS_NAME:
            if RESERVED_OBS_NAME in adata.obs.columns:
                raise ValueError(
                    f"metadata already contains reserved temporary column "
                    f"{RESERVED_OBS_NAME!r}"
                )
            temporary_adata = adata
            composite = _build_ephemeral_batch_composite(
                adata.obs,
                harmony_batch_keys,
            )
            adata.obs[RESERVED_OBS_NAME] = composite.to_numpy()
            del composite

        adata = select_hvgs_ranked(
            adata,
            n_top_genes=max(n_hvg_sizes),
            batch_key=hvg_batch_key,
            flavor=flavor,
        )
    finally:
        for temporary in (temporary_adata, adata):
            if (
                temporary is not None
                and RESERVED_OBS_NAME in temporary.obs.columns
            ):
                del temporary.obs[RESERVED_OBS_NAME]

    for n in n_hvg_sizes:
        genes = top_n_hvg_genes(adata, n=n)
        key_suffix = f"{view_name}_hvg{n}"
        sub = compute_pca_and_store(adata, genes, key_suffix)

        if n == CLUSTER_N_HVG:
            run_clustering(adata, f"X_pca_{key_suffix}", key_suffix, resolutions)
            if compute_harmony:
                compute_harmony_and_store(
                    adata,
                    sub,
                    harmony_batch_keys,
                    key_suffix,
                    harmony_kwargs=harmony_kwargs,
                )
                run_clustering(
                    adata,
                    f"X_pca_harmony_{key_suffix}",
                    f"{key_suffix}_harmony",
                    resolutions,
                )
        del sub

    return adata


def main(config_path, input_dir, output_dir, ds_name=None, force=False, view=None):
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    os.makedirs(output_dir, exist_ok=True)

    allowed_views = {
        "benchmark_analysis",
        "batch_effect_uncorrected",
        "batch_effect_corrected",
    }
    if view is not None and view not in allowed_views:
        raise ValueError(f"Unknown preprocessing view: {view}")
    config = read_datasets_json(config_path, view=view)
    raw_config = json.loads(Path(config_path).read_text())
    if view is not None and not any(entry.get("views") for entry in config.values()):
        raise ValueError(f"No dataset declares preprocessing view: {view}")

    for current_ds, entry in config.items():
        if ds_name is not None and current_ds != ds_name:
            continue

        use_for_batch_effect = bool(entry.get("use_for_batch_effect"))
        views = entry.get("views") or {}
        if not views:
            print(f"Skipping {current_ds}: No views defined.")
            continue

        for view_name, view_info in views.items():
            if view_name not in allowed_views:
                raise ValueError(
                    f"Unknown preprocessing view {view_name!r} for dataset {current_ds}"
                )
            sample_col = entry["sample_col"]
            label_col = entry["label_col"]
            batch_col = entry["batch_col"]
            is_uncorrected = view_name == "batch_effect_uncorrected"
            is_corrected = view_name == "batch_effect_corrected"
            is_batch_view = is_uncorrected or is_corrected
            if is_batch_view and not use_for_batch_effect:
                raise ValueError(
                    f"Dataset {current_ds} declares {view_name} but "
                    "use_for_batch_effect is false"
                )
            supplementary_benchmark_ok = (
                ds_name == current_ds
                and bool(raw_config.get(current_ds, {}).get("use_for_supplementary_benchmark"))
            )
            if view_name == "benchmark_analysis" and not (
                entry.get("use_for_benchmark") or supplementary_benchmark_ok
            ):
                raise ValueError(f"Dataset {current_ds} is not enabled for benchmark processing")

            input_file_name = view_info.get("input_file")
            if not input_file_name:
                print(f"Skipping {current_ds} / {view_name}: No input_file_name.")
                continue
            output_file_name = view_info.get("output_file")
            if not output_file_name:
                print(f"Skipping {current_ds} / {view_name}: No output_file_name.")
                continue
            processed_file_path = output_dir / output_file_name
            subset_vars = view_info.get("subset_vars", {})
            selection_configuration = cohort_configuration(
                dataset=current_ds, view=view_name, sample_column=sample_col,
                label_column=label_col, batch_keys=batch_col,
                subset_vars=subset_vars,
                batch_metadata_policy=entry.get("batch_metadata_policy"),
                evaluation_labels=entry.get("evaluation_labels"),
            )
            source_identities = input_file_identities(input_file_name, input_dir)
            expected_batch_contract = None
            if is_corrected:
                corrected_sample_column = "Sample"
                batch_keys = normalize_batch_keys(
                    batch_col,
                    sample_column=corrected_sample_column,
                    biological_column=label_col,
                )
                expected_batch_contract = build_batch_contract_identity(
                    batch_keys,
                    sample_column=corrected_sample_column,
                    method_id="preprocess",
                    model_id="hvg_composite_v1",
                )

            path_validator_kwargs = (
                {
                    "expected_batch_contract": expected_batch_contract,
                    "allow_missing_corrected_summary": True,
                }
                if is_corrected
                else {}
            )

            sidecar_path = Path(f"{processed_file_path}.md5")
            if (processed_file_path.exists() or processed_file_path.is_symlink()
                    or sidecar_path.exists() or sidecar_path.is_symlink()):
                if force:
                    raise FileExistsError(
                        f"--force cannot replace preserved artifacts: {processed_file_path}; "
                        "select a new derivative destination"
                    )
                try:
                    validate_benchmark_h5ad_path(
                        str(processed_file_path),
                        view_name,
                        "preprocessing",
                        **path_validator_kwargs,
                    )
                    if not _validate_recorded_checksum(processed_file_path):
                        raise ValueError("missing or mismatched recorded checksum")
                    validate_cohort_h5ad_path(
                        processed_file_path, selection_configuration, source_identities
                    )
                except (OSError, ValueError, KeyError) as exc:
                    raise ValueError(
                        f"Existing artifact preserved for {current_ds} / {view_name}; "
                        f"select a new derivative destination ({exc})"
                    ) from exc
                print(f"Already processed and validated: {current_ds} / {view_name}")
                continue

            print(f"Loading {current_ds} / {view_name} ...")
            input_names = input_file_name if isinstance(input_file_name, list) else [input_file_name]
            if any(str(name).endswith(".rds") for name in input_names):
                # Legacy raw caches are not bound to their RDS source checksum
                # and their loader may repair/delete them. Convert into an
                # attempt-owned temporary directory; old caches stay immutable
                # and parallel views cannot race over the same conversion.
                with tempfile.TemporaryDirectory(prefix=f".{current_ds}_{view_name}_source_", dir=output_dir) as cache:
                    adata_full = load_input(input_file_name, input_dir, cache)
            else:
                adata_full = load_input(input_file_name, input_dir, output_dir)

            # Evaluate and audit against ORIGINAL sample/label values before
            # slicing.  Standardizing the sample column first could hide a
            # split sample (and can alter '-' or leading digits).
            subset_mask, _, subset_audit = resolve_cohort_selection(
                adata_full.obs, selection_configuration
            )
            adata_view = adata_full[subset_mask].copy()
            # Drop the parent binding so copied subsets do not retain the
            # full-cohort matrix during downstream preprocessing.
            del adata_full
            if adata_view.n_obs == 0:
                raise ValueError(
                    f"Subset for {current_ds} / {view_name} is empty after "
                    f"evaluate_subset_mask. Check subset_vars: {subset_vars}"
                )

            if sample_col in adata_view.obs.columns:
                sample_col_out = "Sample" if is_batch_view else os.environ.get("SAMPLE_COLNAME", "Sample")
                adata_view.obs[sample_col_out] = [
                    f"g{s}" if re.match(r"^\d", str(s)) else str(s).replace("-", "_")
                    for s in adata_view.obs[sample_col]
                ]
            else:
                raise ValueError(f"Cannot find {sample_col} in obs for {current_ds} / {view_name}")

            adata_view, removed_samples = remove_low_cellcount_samples(
                adata_view, sample_col=sample_col_out, min_cells_per_sample=500
            )
            removed_summary = (
                ", ".join(
                    f"{sample}={count}" for sample, count in removed_samples.items()
                )
                if removed_samples
                else "none"
            )
            print(
                f"Sample-count filter ({current_ds} / {view_name}): "
                f"threshold=500, removed={len(removed_samples)} [{removed_summary}]"
            )
            if is_uncorrected:
                batch_key = "Sample"
                n_hvg_sizes = (BATCH_VIEW_N_HVG,)
                compute_harmony = False
            elif is_corrected:
                batch_key = batch_col
                n_hvg_sizes = (BATCH_VIEW_N_HVG,)
                compute_harmony = True
                hvg_batch_key = (
                    batch_keys[0]
                    if len(batch_keys) == 1
                    else RESERVED_OBS_NAME
                )
                harmony_batch_keys = (
                    batch_keys[0]
                    if len(batch_keys) == 1
                    else list(batch_keys)
                )
            else:
                batch_key = os.environ.get("SAMPLE_COLNAME", "Sample")
                n_hvg_sizes = BENCHMARK_VIEW_N_HVG_SIZES
                compute_harmony = True

            harmony_kwargs = HARMONY_PARAM_OVERRIDES.get((current_ds, view_name))
            print(f"Processing {current_ds} / {view_name} (batch_key={batch_key})...")
            if is_corrected:
                adata_view = process_view(
                    adata_view,
                    view_name=view_name,
                    batch_key=batch_key,
                    n_hvg_sizes=n_hvg_sizes,
                    resolutions=RESOLUTIONS,
                    compute_harmony=compute_harmony,
                    hvg_batch_key=hvg_batch_key,
                    harmony_batch_keys=harmony_batch_keys,
                    harmony_kwargs=harmony_kwargs,
                )
            else:
                adata_view = process_view(
                    adata_view,
                    view_name=view_name,
                    batch_key=batch_key,
                    n_hvg_sizes=n_hvg_sizes,
                    resolutions=RESOLUTIONS,
                    compute_harmony=compute_harmony,
                    harmony_kwargs=harmony_kwargs,
                )
            if harmony_kwargs:
                adata_view.uns["harmony_params"] = dict(harmony_kwargs)
            if is_corrected:
                if RESERVED_OBS_NAME in adata_view.obs.columns:
                    raise ValueError(
                        f"temporary corrected batch column {RESERVED_OBS_NAME!r} "
                        "must be absent before writing the H5AD"
                    )
                # Persist only the configuration identity.  Cell-level batch
                # values and any sample-level reduction remain out of the
                # corrected H5AD provenance contract.
                adata_view.uns["batch_contract"] = dict(expected_batch_contract)
            adata_view.uns["cohort_selection"] = cohort_record(
                subset_audit, source_identities, adata_view.obs, sample_col_out
            )
            if is_corrected:
                _write_h5ad_atomic(
                    adata_view,
                    processed_file_path,
                    view_name,
                    corrected_identity=expected_batch_contract,
                )
            else:
                _write_h5ad_atomic(adata_view, processed_file_path, view_name)
            print(f"  -> Saved: {processed_file_path}\n")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Standardized scRNA-seq preprocessing")
    parser.add_argument("--config_path", required=True,
                        help="Path to datasets.json")
    parser.add_argument("--input_dir", required=True,
                        help="Directory with raw input files")
    parser.add_argument("--output_dir", required=True,
                        help="Output directory for processed .h5ad files")
    parser.add_argument("--ds_name", default=None,
                        help="Only process this dataset (skip all others; default: all datasets)")
    parser.add_argument("--view", default=None,
                        help="Process exactly one declared view (default: all declared views)")
    parser.add_argument("--force", action="store_true", default=False,
                        help="Explicit recomputation requires a new derivative destination; "
                             "existing artifacts are never replaced")
    args = parser.parse_args()
    main(config_path=args.config_path, input_dir=args.input_dir,
         output_dir=args.output_dir, ds_name=args.ds_name, force=args.force,
         view=args.view)
