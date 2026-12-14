from __future__ import annotations

import argparse
import importlib.metadata as metadata
import logging
import os
import platform
import time
import warnings
from pathlib import Path

for thread_variable in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[thread_variable] = "1"

import anndata as ad
import numpy as np
import pandas as pd
import pertpy as pt
import scanpy as sc
import yaml
from scipy import sparse


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
PLAN_ROOT = PROJECT_ROOT / "计算分析计划_严格模板复现版"
RESULT_ROOT = PROJECT_ROOT / "计算分析结果_严格模板复现版"
P00_DIR = RESULT_ROOT / "P00_data_contract"
P01_DIR = RESULT_ROOT / "P01_mouse_qc_annotation"
P03_DIR = RESULT_ROOT / "P03_pseudobulk_factorial"
RAW_ROOT = PROJECT_ROOT / "原始数据" / "mouse_scrna_10x_matrices"

FORMULA = "~ ENPP1_inhibition + PD1_blockade + ENPP1_inhibition:PD1_blockade"
CONTRAST_ORDER = ["C1", "C2", "C3", "C4", "C5", "INT"]
EXPECTED_CONTRASTS = {
    "C1": np.array([0.0, 1.0, 0.0, 0.0]),
    "C2": np.array([0.0, 0.0, 1.0, 0.0]),
    "C3": np.array([0.0, 1.0, 1.0, 1.0]),
    "C4": np.array([0.0, 0.0, 1.0, 1.0]),
    "C5": np.array([0.0, 1.0, 0.0, 1.0]),
    "INT": np.array([0.0, 0.0, 0.0, 1.0]),
}
DESIGN_FIELDS = [
    "library_id",
    "treatment_label",
    "ENPP1_inhibition",
    "PD1_blockade",
    "interaction_ENPP1xPD1",
    "statistical_unit",
    "pooled_before_capture",
    "inference_boundary",
]


def setup_logging(mode: str) -> logging.Logger:
    P03_DIR.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("P03")
    logger.handlers.clear()
    logger.setLevel(logging.INFO)
    formatter = logging.Formatter("%(asctime)s\t%(levelname)s\t%(message)s")
    file_handler = logging.FileHandler(P03_DIR / f"{mode}.log", encoding="utf-8")
    stream_handler = logging.StreamHandler()
    file_handler.setFormatter(formatter)
    stream_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    logger.addHandler(stream_handler)
    return logger


def write_yaml(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(payload, handle, allow_unicode=True, sort_keys=False)


def version_table() -> pd.DataFrame:
    distributions = [
        "pertpy",
        "scanpy",
        "anndata",
        "pydeseq2",
        "formulaic",
        "formulaic-contrasts",
        "flax",
        "orbax-checkpoint",
    ]
    rows = [{"package": "Python", "version": platform.python_version()}]
    rows.extend(
        {"package": distribution, "version": metadata.version(distribution)}
        for distribution in distributions
    )
    return pd.DataFrame(rows)


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    metadata_df = pd.read_csv(P01_DIR / "cell_metadata.tsv.gz", sep="\t", dtype={"cell_id": str})
    feature_ledger = pd.read_csv(P01_DIR / "feature_ledger.tsv.gz", sep="\t", dtype=str)
    feature_ledger["cells_detected_raw"] = feature_ledger["cells_detected_raw"].astype(int)
    design = pd.read_csv(P00_DIR / "mouse_design_frozen.tsv", sep="\t")
    design = design.loc[design["include_in_main_inference"].astype(str).str.lower() == "true"].copy()
    design["ENPP1_inhibition"] = design["ENPP1_inhibition"].astype(int)
    design["PD1_blockade"] = design["PD1_blockade"].astype(int)
    design["interaction_ENPP1xPD1"] = design["interaction_ENPP1xPD1"].astype(int)
    return metadata_df, feature_ledger, design


def assert_frozen_inputs(
    metadata_df: pd.DataFrame,
    feature_ledger: pd.DataFrame,
    design: pd.DataFrame,
) -> None:
    if metadata_df.shape[0] != 46976:
        raise RuntimeError(f"P01 retained-cell count drifted: {metadata_df.shape[0]} != 46976")
    if feature_ledger.shape[0] != 24439:
        raise RuntimeError(f"P01 retained-gene count drifted: {feature_ledger.shape[0]} != 24439")
    if metadata_df["cell_id"].duplicated().any():
        raise RuntimeError("P01 cell_id is not unique")
    if feature_ledger["feature_id"].duplicated().any():
        raise RuntimeError("P01 feature_id is not unique")
    if feature_ledger["seurat_feature"].duplicated().any():
        raise RuntimeError("P01 seurat_feature is not unique")
    sample_order = design["library_id"].tolist()
    if set(metadata_df["sample_id"]) != set(sample_order) or len(sample_order) != 8:
        raise RuntimeError("P01 samples do not match the frozen P00 eight-library design")
    expected_arms = {(0, 0): 2, (1, 0): 2, (0, 1): 2, (1, 1): 2}
    observed_arms = (
        design.groupby(["ENPP1_inhibition", "PD1_blockade"], observed=True)
        .size()
        .to_dict()
    )
    if observed_arms != expected_arms:
        raise RuntimeError(f"Frozen 2x2 design drifted: {observed_arms}")


def reconstruct_retained_raw_adata(
    metadata_df: pd.DataFrame,
    feature_ledger: pd.DataFrame,
    design: pd.DataFrame,
    logger: logging.Logger,
) -> tuple[ad.AnnData, pd.DataFrame]:
    sample_order = design["library_id"].tolist()
    feature_ids = feature_ledger["feature_id"].tolist()
    seurat_features = feature_ledger["seurat_feature"].tolist()
    obs_columns = [
        "sample_id",
        "parent_cell_type",
        "nCount_RNA",
        "ENPP1_inhibition",
        "PD1_blockade",
        "interaction_ENPP1xPD1",
        "treatment_label",
        "statistical_unit",
        "pooled_before_capture",
        "inference_boundary",
    ]
    metadata_indexed = metadata_df.set_index("cell_id", drop=False)
    sample_objects: list[ad.AnnData] = []
    check_rows: list[dict[str, object]] = []

    for sample_id in sample_order:
        logger.info("reading_raw_10x sample=%s", sample_id)
        sample_folder = RAW_ROOT / sample_id
        sample_adata = sc.read_10x_mtx(
            sample_folder,
            var_names="gene_ids",
            make_unique=False,
            cache=False,
        )
        raw_cell_count = int(sample_adata.n_obs)
        if sample_adata.var_names.duplicated().any():
            raise RuntimeError(f"Duplicate raw feature IDs in {sample_id}")
        missing_features = pd.Index(feature_ids).difference(sample_adata.var_names)
        if not missing_features.empty:
            raise RuntimeError(
                f"{sample_id} is missing {len(missing_features)} P01 retained feature IDs"
            )

        sample_meta = metadata_df.loc[metadata_df["sample_id"] == sample_id].copy()
        expected_barcodes = sample_meta["cell_id"].str.removeprefix(f"{sample_id}__")
        missing_barcodes = pd.Index(expected_barcodes).difference(sample_adata.obs_names)
        if not missing_barcodes.empty:
            raise RuntimeError(
                f"{sample_id} is missing {len(missing_barcodes)} P01 retained barcodes"
            )

        sample_adata = sample_adata[expected_barcodes.tolist(), feature_ids].copy()
        sample_adata.var_names = seurat_features
        sample_adata.var = feature_ledger.set_index("seurat_feature").copy()
        sample_adata.obs_names = sample_meta["cell_id"].tolist()
        sample_adata.obs = metadata_indexed.loc[sample_adata.obs_names, obs_columns].copy()
        sample_adata.X = sparse.csr_matrix(sample_adata.X, dtype=np.int64)

        observed_sums = np.asarray(sample_adata.X.sum(axis=1)).ravel().astype(np.int64)
        expected_sums = sample_adata.obs["nCount_RNA"].to_numpy(dtype=np.int64)
        max_abs_difference = int(np.max(np.abs(observed_sums - expected_sums)))
        check_rows.append(
            {
                "sample_id": sample_id,
                "raw_cells": raw_cell_count,
                "retained_cells": int(sample_adata.n_obs),
                "retained_genes": int(sample_adata.n_vars),
                "missing_retained_barcodes": int(len(missing_barcodes)),
                "missing_retained_features": int(len(missing_features)),
                "max_abs_nCount_difference": max_abs_difference,
                "check": "PASS" if max_abs_difference == 0 else "FAIL",
            }
        )
        if max_abs_difference != 0:
            raise RuntimeError(f"Raw reconstruction count mismatch in {sample_id}")
        sample_objects.append(sample_adata)
        logger.info(
            "raw_reconstruction_pass sample=%s cells=%d genes=%d",
            sample_id,
            sample_adata.n_obs,
            sample_adata.n_vars,
        )

    if any(not item.var_names.equals(sample_objects[0].var_names) for item in sample_objects[1:]):
        raise RuntimeError("Retained feature order differs across frozen libraries")
    retained = ad.concat(
        sample_objects,
        axis=0,
        join="inner",
        merge="same",
        index_unique=None,
    )
    retained.var = feature_ledger.set_index("seurat_feature").copy()
    retained.X = sparse.csr_matrix(retained.X, dtype=np.int64)
    if retained.shape != (46976, 24439):
        raise RuntimeError(f"Reconstructed P01 raw matrix has unexpected shape {retained.shape}")
    if set(retained.obs_names) != set(metadata_df["cell_id"]):
        raise RuntimeError("Reconstructed P01 cell keys differ from P01 metadata")
    return retained, pd.DataFrame(check_rows)


def aggregate_full_grid(
    retained: ad.AnnData,
    metadata_df: pd.DataFrame,
    feature_ledger: pd.DataFrame,
    design: pd.DataFrame,
    logger: logging.Logger,
) -> ad.AnnData:
    logger.info("scanpy_get_aggregate_start cells=%d genes=%d", retained.n_obs, retained.n_vars)
    aggregated = sc.get.aggregate(
        retained,
        by=["sample_id", "parent_cell_type"],
        func="sum",
    )
    aggregate_sum = sparse.csr_matrix(aggregated.layers["sum"], dtype=np.int64)
    observed_keys = list(
        zip(
            aggregated.obs["sample_id"].astype(str),
            aggregated.obs["parent_cell_type"].astype(str),
            strict=True,
        )
    )
    if len(observed_keys) != len(set(observed_keys)):
        raise RuntimeError("scanpy.get.aggregate emitted duplicate sample × cell-type keys")
    key_to_row = {key: row_i for row_i, key in enumerate(observed_keys)}

    sample_order = design["library_id"].tolist()
    cell_type_order = sorted(metadata_df["parent_cell_type"].astype(str).unique())
    full_keys = [(sample, cell_type) for sample in sample_order for cell_type in cell_type_order]
    zero_row = sparse.csr_matrix((1, retained.n_vars), dtype=np.int64)
    full_sum = sparse.vstack(
        [
            aggregate_sum.getrow(key_to_row[key]) if key in key_to_row else zero_row
            for key in full_keys
        ],
        format="csr",
        dtype=np.int64,
    )

    cell_counts = (
        metadata_df.groupby(["sample_id", "parent_cell_type"], observed=True)
        .size()
        .reindex(pd.MultiIndex.from_tuples(full_keys), fill_value=0)
        .to_numpy(dtype=int)
    )
    obs = pd.DataFrame(full_keys, columns=["sample_id", "parent_cell_type"])
    obs["pseudobulk_id"] = obs["sample_id"] + "__" + obs["parent_cell_type"]
    obs["cell_count"] = cell_counts
    obs["cell_type_present"] = obs["cell_count"] > 0
    obs["total_umi"] = np.asarray(full_sum.sum(axis=1)).ravel().astype(np.int64)
    design_for_join = design[DESIGN_FIELDS].rename(columns={"library_id": "sample_id"})
    obs = obs.merge(design_for_join, on="sample_id", how="left", validate="many_to_one")
    obs = obs.set_index("pseudobulk_id", drop=False)

    pseudobulk = ad.AnnData(
        X=full_sum,
        obs=obs,
        var=feature_ledger.set_index("seurat_feature").copy(),
    )
    pseudobulk.layers["sum"] = full_sum.copy()
    pseudobulk.uns["aggregation_function"] = "scanpy.get.aggregate"
    pseudobulk.uns["aggregation_func"] = "sum"
    pseudobulk.uns["aggregation_by"] = ["sample_id", "parent_cell_type"]
    pseudobulk.uns["structural_zero_policy"] = (
        "missing sample x parent_cell_type combinations retained as exact zero rows; no pseudocount"
    )
    if pseudobulk.shape != (8 * len(cell_type_order), 24439):
        raise RuntimeError(f"Unexpected full pseudobulk shape: {pseudobulk.shape}")
    if int(pseudobulk.obs["cell_count"].sum()) != 46976:
        raise RuntimeError("Pseudobulk cell counts do not conserve P01 retained cells")
    if ((pseudobulk.obs["cell_count"] == 0) != (pseudobulk.obs["total_umi"] == 0)).any():
        raise RuntimeError("Structural zero cell counts and zero UMI rows disagree")
    logger.info(
        "scanpy_get_aggregate_pass observed_groups=%d full_grid=%d structural_zero_rows=%d",
        aggregated.n_obs,
        pseudobulk.n_obs,
        int((pseudobulk.obs["cell_count"] == 0).sum()),
    )
    return pseudobulk


def prepare(logger: logging.Logger) -> None:
    started = pd.Timestamp.now(tz="Pacific/Honolulu").isoformat()
    write_yaml(
        P03_DIR / "phase_status.yaml",
        {
            "phase_id": "P03",
            "name": "pseudobulk_factorial",
            "status": "RUNNING",
            "current_stage": "prepare_pseudobulk",
            "started_at": started,
            "depends_on": {"P00": "PASS", "P01": "PASS"},
        },
    )
    metadata_df, feature_ledger, design = load_inputs()
    assert_frozen_inputs(metadata_df, feature_ledger, design)
    retained, reconstruction_checks = reconstruct_retained_raw_adata(
        metadata_df, feature_ledger, design, logger
    )
    pseudobulk = aggregate_full_grid(retained, metadata_df, feature_ledger, design, logger)

    reconstruction_checks.to_csv(P03_DIR / "raw_reconstruction_checks.tsv", sep="\t", index=False)
    design[DESIGN_FIELDS].to_csv(P03_DIR / "sample_design.tsv", sep="\t", index=False)
    version_table().to_csv(P03_DIR / "package_versions.tsv", sep="\t", index=False)
    pseudobulk.obs.reset_index(drop=True).to_csv(
        P03_DIR / "pseudobulk_library_ledger.tsv", sep="\t", index=False
    )
    cell_count_table = pseudobulk.obs.pivot(
        index="sample_id", columns="parent_cell_type", values="cell_count"
    ).loc[design["library_id"].tolist()]
    cell_count_table.to_csv(P03_DIR / "pseudobulk_cell_counts.tsv", sep="\t")

    pseudobulk.write_h5ad(P03_DIR / "pseudobulk_counts.h5ad", compression="gzip")
    wide_counts = pd.DataFrame(
        sparse.csr_matrix(pseudobulk.X).toarray(),
        index=pseudobulk.obs_names,
        columns=pseudobulk.var_names,
    )
    wide_counts.index.name = "pseudobulk_id"
    wide_counts.to_csv(P03_DIR / "pseudobulk_counts.tsv.gz", sep="\t", compression="gzip")

    parameters = pd.DataFrame(
        [
            ("aggregation_function", "scanpy.get.aggregate"),
            ("aggregation_by", "sample_id × parent_cell_type"),
            ("aggregation_func", "sum"),
            ("count_source", "P01-retained cells reconstructed from raw 10x matrices"),
            ("feature_source", "P01 feature_ledger.tsv.gz"),
            ("formula", FORMULA),
            ("fit_n_cpus", "1"),
            ("contrast_n_cpus", "1"),
            ("blas_threads", "1"),
            ("gene_model_filter", "within-lineage total raw count > 0 only"),
            ("coverage_gate", "all 8 frozen libraries contain at least one cell"),
            ("pseudocount", "none"),
            ("LOSO", "not_run_out_of_scope"),
            ("figures", "none"),
        ],
        columns=["parameter", "value"],
    )
    parameters.to_csv(P03_DIR / "p03_frozen_parameters.tsv", sep="\t", index=False)
    write_yaml(
        P03_DIR / "prepare_status.yaml",
        {
            "status": "PASS",
            "retained_cells": int(retained.n_obs),
            "retained_genes": int(retained.n_vars),
            "pseudobulk_rows": int(pseudobulk.n_obs),
            "parent_cell_types": int(pseudobulk.obs["parent_cell_type"].nunique()),
            "structural_zero_rows": int((pseudobulk.obs["cell_count"] == 0).sum()),
            "raw_count_reconstruction": "PASS",
            "scanpy_get_aggregate": "PASS",
            "figures": "none",
        },
    )
    logger.info("prepare_complete pseudobulks=%d genes=%d", pseudobulk.n_obs, pseudobulk.n_vars)


def build_contrasts(model: pt.tl.PyDESeq2) -> dict[str, np.ndarray]:
    c1 = np.asarray(model.contrast("ENPP1_inhibition", 0, 1), dtype=float)
    c2 = np.asarray(model.contrast("PD1_blockade", 0, 1), dtype=float)
    cond = model.formulaic_contrasts.cond
    v00 = np.asarray(cond(ENPP1_inhibition=0, PD1_blockade=0), dtype=float)
    v10 = np.asarray(cond(ENPP1_inhibition=1, PD1_blockade=0), dtype=float)
    v01 = np.asarray(cond(ENPP1_inhibition=0, PD1_blockade=1), dtype=float)
    v11 = np.asarray(cond(ENPP1_inhibition=1, PD1_blockade=1), dtype=float)
    contrasts = {
        "C1": c1,
        "C2": c2,
        "C3": v11 - v00,
        "C4": v11 - v10,
        "C5": v11 - v01,
        "INT": v11 - v10 - v01 + v00,
    }
    for name, vector in contrasts.items():
        if not np.array_equal(vector, EXPECTED_CONTRASTS[name]):
            raise RuntimeError(f"Formulaic contrast drift for {name}: {vector}")
    return contrasts


def fit_lineage(
    pseudobulk: ad.AnnData,
    cell_type: str,
    output_dir: Path,
    logger: logging.Logger,
    gene_limit: int | None = None,
) -> dict[str, object]:
    started = time.perf_counter()
    sample_order = (
        pseudobulk.obs[["sample_id", "ENPP1_inhibition", "PD1_blockade"]]
        .drop_duplicates("sample_id")["sample_id"]
        .tolist()
    )
    lineage_mask = pseudobulk.obs["parent_cell_type"].astype(str).eq(cell_type).to_numpy()
    lineage = pseudobulk[lineage_mask].copy()
    order_lookup = {sample: i for i, sample in enumerate(sample_order)}
    order = np.argsort(lineage.obs["sample_id"].map(order_lookup).to_numpy())
    lineage = lineage[order].copy()
    if lineage.obs["sample_id"].tolist() != sample_order:
        raise RuntimeError(f"Sample order mismatch for {cell_type}")
    if (lineage.obs["cell_count"].to_numpy(dtype=int) <= 0).any():
        raise RuntimeError(f"fit_lineage called on incomplete-coverage cell type {cell_type}")

    counts = sparse.csr_matrix(lineage.X, dtype=np.int64).toarray()
    nonzero_gene_mask = counts.sum(axis=0) > 0
    nonzero_indices = np.flatnonzero(nonzero_gene_mask)
    if gene_limit is not None:
        nonzero_indices = nonzero_indices[:gene_limit]
    counts = counts[:, nonzero_indices].astype(np.int64, copy=False)
    model_var = lineage.var.iloc[nonzero_indices].copy()
    model_var.index = lineage.var_names[nonzero_indices]
    model_obs = lineage.obs[
        [
            "sample_id",
            "treatment_label",
            "ENPP1_inhibition",
            "PD1_blockade",
            "interaction_ENPP1xPD1",
            "statistical_unit",
            "pooled_before_capture",
            "cell_count",
            "total_umi",
        ]
    ].copy()
    model_obs.index = model_obs["sample_id"].astype(str)
    model_adata = ad.AnnData(X=counts, obs=model_obs, var=model_var)

    model = pt.tl.PyDESeq2(model_adata, design=FORMULA)
    design_matrix = pd.DataFrame(model.design).copy()
    design_matrix.index = model_obs.index
    design_rank = int(np.linalg.matrix_rank(design_matrix.to_numpy(dtype=float)))
    if design_matrix.shape != (8, 4) or design_rank != 4:
        raise RuntimeError(
            f"Non-full-rank design for {cell_type}: shape={design_matrix.shape}, rank={design_rank}"
        )
    contrasts = build_contrasts(model)

    output_dir.mkdir(parents=True, exist_ok=True)
    model_obs.reset_index(drop=True).to_csv(
        output_dir / "model_sample_ledger.tsv", sep="\t", index=False
    )
    input_counts = pd.DataFrame(counts, index=sample_order, columns=model_adata.var_names)
    input_counts.index.name = "sample_id"
    input_counts.to_csv(output_dir / "model_input_counts.tsv.gz", sep="\t", compression="gzip")
    design_matrix.reset_index(names="sample_id").to_csv(
        output_dir / "design_matrix.tsv", sep="\t", index=False
    )
    contrast_frame = pd.DataFrame.from_dict(
        contrasts, orient="index", columns=design_matrix.columns
    )
    contrast_frame.index.name = "contrast"
    contrast_frame.to_csv(output_dir / "contrast_matrix.tsv", sep="\t")

    logger.info(
        "fit_start cell_type=%s samples=8 genes=%d n_cpus=1",
        cell_type,
        model_adata.n_vars,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.fit(n_cpus=1, quiet=True)
        results = model.test_contrasts(contrasts, quiet=True, n_cpus=1)
    warning_rows = [
        {
            "category": item.category.__name__,
            "message": str(item.message),
            "filename": str(item.filename),
            "lineno": int(item.lineno),
        }
        for item in caught
    ]
    pd.DataFrame(
        warning_rows,
        columns=["category", "message", "filename", "lineno"],
    ).to_csv(output_dir / "warnings.tsv", sep="\t", index=False)

    feature_lookup = model_var[["feature_id", "feature_symbol", "feature_type"]].copy()
    feature_lookup.index.name = "variable"
    results = results.merge(
        feature_lookup.reset_index(), on="variable", how="left", validate="many_to_one"
    )
    results.insert(0, "parent_cell_type", cell_type)
    results["contrast"] = pd.Categorical(
        results["contrast"], categories=CONTRAST_ORDER, ordered=True
    )
    results = results.sort_values(["contrast", "p_value", "variable"], na_position="last")
    results["contrast"] = results["contrast"].astype(str)
    results.to_csv(output_dir / "contrast_results.tsv.gz", sep="\t", index=False, compression="gzip")

    coefficient_object = model.dds.varm["LFC"]
    if isinstance(coefficient_object, pd.DataFrame):
        coefficients = coefficient_object.copy()
    else:
        coefficients = pd.DataFrame(
            np.asarray(coefficient_object),
            index=model.dds.var_names,
            columns=design_matrix.columns,
        )
    coefficients = coefficients.loc[model_adata.var_names, design_matrix.columns] / np.log(2.0)
    coefficients.index.name = "variable"
    coefficient_output = coefficients.join(feature_lookup, how="left").reset_index()
    coefficient_output.insert(0, "parent_cell_type", cell_type)
    coefficient_output.to_csv(
        output_dir / "model_coefficients_log2.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    recalculated_parts: list[pd.DataFrame] = []
    for contrast_name in CONTRAST_ORDER:
        recalculated_parts.append(
            pd.DataFrame(
                {
                    "variable": coefficients.index,
                    "contrast": contrast_name,
                    "effect_log2_from_coefficients": coefficients.to_numpy(dtype=float)
                    @ contrasts[contrast_name],
                }
            )
        )
    recalculated = pd.concat(recalculated_parts, ignore_index=True)
    tested_effects = results[["variable", "contrast", "log_fc"]].rename(
        columns={"log_fc": "effect_log2_from_test_contrasts"}
    )
    recalculated = recalculated.merge(
        tested_effects, on=["variable", "contrast"], how="left", validate="one_to_one"
    )
    recalculated["absolute_difference"] = np.abs(
        recalculated["effect_log2_from_coefficients"]
        - recalculated["effect_log2_from_test_contrasts"]
    )
    recalculated.insert(0, "parent_cell_type", cell_type)
    recalculated.to_csv(
        output_dir / "effect_recalculation.tsv.gz", sep="\t", index=False, compression="gzip"
    )
    finite_differences = recalculated["absolute_difference"].dropna()
    max_difference = float(finite_differences.max()) if not finite_differences.empty else np.nan
    if np.isfinite(max_difference) and max_difference > 1e-8:
        raise RuntimeError(
            f"Coefficient-based effect recalculation mismatch for {cell_type}: {max_difference}"
        )

    elapsed = time.perf_counter() - started
    run_metadata = {
        "parent_cell_type": cell_type,
        "status": "PASS",
        "samples": 8,
        "genes_nonzero_modeled": int(model_adata.n_vars),
        "design_formula": FORMULA,
        "design_columns": design_matrix.columns.tolist(),
        "design_rank": design_rank,
        "residual_degrees_of_freedom": 4,
        "contrasts": CONTRAST_ORDER,
        "fit_n_cpus": 1,
        "contrast_n_cpus": 1,
        "warning_count": len(warning_rows),
        "max_abs_effect_recalculation_difference": max_difference,
        "elapsed_seconds": round(elapsed, 3),
        "gene_limit": gene_limit if gene_limit is not None else "none_formal_all_nonzero",
    }
    write_yaml(output_dir / "run_metadata.yaml", run_metadata)
    logger.info(
        "fit_pass cell_type=%s genes=%d result_rows=%d warnings=%d elapsed_seconds=%.1f",
        cell_type,
        model_adata.n_vars,
        len(results),
        len(warning_rows),
        elapsed,
    )
    return run_metadata


def compute_estimability(pseudobulk: ad.AnnData) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for cell_type, frame in pseudobulk.obs.groupby("parent_cell_type", observed=True):
        libraries_with_cells = int((frame["cell_count"].to_numpy(dtype=int) > 0).sum())
        libraries_with_umi = int((frame["total_umi"].to_numpy(dtype=np.int64) > 0).sum())
        estimable = libraries_with_cells == 8 and libraries_with_umi == 8
        missing_libraries = ",".join(frame.loc[frame["cell_count"] == 0, "sample_id"].astype(str))
        rows.append(
            {
                "parent_cell_type": str(cell_type),
                "total_cells": int(frame["cell_count"].sum()),
                "libraries_total": 8,
                "libraries_with_cells": libraries_with_cells,
                "libraries_with_nonzero_umi": libraries_with_umi,
                "missing_libraries": missing_libraries,
                "design_rank_if_fit": 4 if estimable else np.nan,
                "residual_degrees_of_freedom_if_fit": 4 if estimable else np.nan,
                "estimable": estimable,
                "reason": (
                    "all_8_frozen_libraries_present"
                    if estimable
                    else "structural_zero_pseudobulk_in_one_or_more_frozen_libraries"
                ),
            }
        )
    return pd.DataFrame(rows).sort_values("parent_cell_type")


def smoke(logger: logging.Logger) -> None:
    pseudobulk = ad.read_h5ad(P03_DIR / "pseudobulk_counts.h5ad")
    smoke_root = P03_DIR / "_smoke"
    summaries = []
    for cell_type in ["CAF_fibroblast", "Epithelial_malignant"]:
        summaries.append(
            fit_lineage(
                pseudobulk,
                cell_type,
                smoke_root / "models" / cell_type,
                logger,
                gene_limit=300,
            )
        )
    pd.DataFrame(summaries).to_csv(smoke_root / "model_run_summary.tsv", sep="\t", index=False)
    write_yaml(
        smoke_root / "smoke_status.yaml",
        {
            "status": "PASS",
            "cell_types": ["CAF_fibroblast", "Epithelial_malignant"],
            "genes_per_model": 300,
            "contrasts_per_model": 6,
            "fit_n_cpus": 1,
            "contrast_n_cpus": 1,
            "figures": "none",
        },
    )
    logger.info("smoke_complete models=%d", len(summaries))


def formal(logger: logging.Logger) -> None:
    pseudobulk = ad.read_h5ad(P03_DIR / "pseudobulk_counts.h5ad")
    estimability = compute_estimability(pseudobulk)
    estimability.to_csv(P03_DIR / "cell_type_estimability.tsv", sep="\t", index=False)
    eligible = estimability.loc[estimability["estimable"], "parent_cell_type"].tolist()
    logger.info("formal_start eligible_cell_types=%d total_cell_types=%d", len(eligible), len(estimability))
    write_yaml(
        P03_DIR / "phase_status.yaml",
        {
            "phase_id": "P03",
            "name": "pseudobulk_factorial",
            "status": "RUNNING",
            "current_stage": "formal_models",
            "depends_on": {"P00": "PASS", "P01": "PASS"},
            "eligible_parent_cell_types": len(eligible),
            "nonestimable_parent_cell_types": int(len(estimability) - len(eligible)),
        },
    )

    summaries: list[dict[str, object]] = []
    for model_i, cell_type in enumerate(eligible, start=1):
        logger.info("formal_progress model=%d/%d cell_type=%s", model_i, len(eligible), cell_type)
        summaries.append(
            fit_lineage(
                pseudobulk,
                cell_type,
                P03_DIR / "models" / cell_type,
                logger,
            )
        )
        pd.DataFrame(summaries).to_csv(
            P03_DIR / "model_run_summary.partial.tsv", sep="\t", index=False
        )

    summary_frame = pd.DataFrame(summaries)
    summary_frame.to_csv(P03_DIR / "model_run_summary.tsv", sep="\t", index=False)
    if (P03_DIR / "model_run_summary.partial.tsv").exists():
        (P03_DIR / "model_run_summary.partial.tsv").unlink()

    first_model_dir = P03_DIR / "models" / eligible[0]
    pd.read_csv(first_model_dir / "design_matrix.tsv", sep="\t").to_csv(
        P03_DIR / "design_matrix.tsv", sep="\t", index=False
    )
    pd.read_csv(first_model_dir / "contrast_matrix.tsv", sep="\t").to_csv(
        P03_DIR / "contrast_matrix.tsv", sep="\t", index=False
    )
    model_manifest = pd.DataFrame(
        {
            "parent_cell_type": eligible,
            "model_directory": [str((P03_DIR / "models" / value).resolve()) for value in eligible],
            "contrast_results": [
                str((P03_DIR / "models" / value / "contrast_results.tsv.gz").resolve())
                for value in eligible
            ],
            "coefficients": [
                str((P03_DIR / "models" / value / "model_coefficients_log2.tsv.gz").resolve())
                for value in eligible
            ],
        }
    )
    model_manifest.to_csv(P03_DIR / "model_output_manifest.tsv", sep="\t", index=False)
    write_yaml(
        P03_DIR / "main_run_status.yaml",
        {
            "status": "COMPUTATION_COMPLETE_PENDING_INDEPENDENT_VERIFICATION",
            "models_fit": len(eligible),
            "models_not_estimable": int(len(estimability) - len(eligible)),
            "contrasts_per_model": 6,
            "formula": FORMULA,
            "fit_n_cpus": 1,
            "contrast_n_cpus": 1,
            "figures": "none",
            "inference_boundary": (
                "n=2 per arm; library/pool-level nonadditivity only; combination effects are not synergy "
                "unless INT itself is supported"
            ),
        },
    )
    logger.info("formal_complete models=%d", len(eligible))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="P03 pseudobulk factorial execution")
    parser.add_argument("mode", choices=["prepare", "smoke", "formal"])
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    logger = setup_logging(args.mode)
    logger.info("P03 mode=%s start", args.mode)
    if args.mode == "prepare":
        prepare(logger)
    elif args.mode == "smoke":
        smoke(logger)
    else:
        formal(logger)
    logger.info("P03 mode=%s end", args.mode)


if __name__ == "__main__":
    main()
