from __future__ import print_function

import argparse
import importlib.metadata as metadata
import logging
import os
import platform
import time
import warnings
from pathlib import Path

for variable in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(variable, "8")

import anndata as ad
import igraph
import numpy as np
import pandas as pd
import scanpy as sc
import scipy
import sklearn
import yaml
from scipy import sparse
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
PLAN_ROOT = PROJECT_ROOT / "计算分析计划_严格模板复现版"
RESULT_ROOT = PROJECT_ROOT / "计算分析结果_严格模板复现版"
P00_DIR = RESULT_ROOT / "P00_data_contract"
P01_DIR = RESULT_ROOT / "P01_mouse_qc_annotation"
P03_DIR = RESULT_ROOT / "P03_pseudobulk_factorial"
P05_DIR = RESULT_ROOT / "P05_nmf_states"
RAW_ROOT = PROJECT_ROOT / "原始数据" / "mouse_scrna_10x_matrices"
PREFLIGHT_STATUS = P05_DIR / "_preflight" / "preflight_status.yaml"

K_VALUES = [5, 6, 7, 8, 9]
MAX_ITER = 1500
TOP_GENES = 50
PRELIMINARY_TOP_GENES = 100
LOW_WEIGHT_SUM = 10.0
HIGH_WEIGHT_SUM = 150.0
MIN_MODULE_CLUSTER = 150
N_PCS = 50
N_NEIGHBORS = 50
PRE_FILTER_RESOLUTION = 1.5
FINAL_RESOLUTION = 0.5
SOUP_SCORE_MARGIN = 0.2
TARGET_SUM = 10000.0

CONTRASTS = {
    "C1": ("PC-1/ENPP1 inhibitor", "Control"),
    "C2": ("anti-PD-1", "Control"),
    "C3": ("Combination", "Control"),
    "C4": ("Combination", "PC-1/ENPP1 inhibitor"),
    "C5": ("Combination", "anti-PD-1"),
}


def setup_logger(mode):
    P05_DIR.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("P05")
    logger.handlers.clear()
    logger.setLevel(logging.INFO)
    formatter = logging.Formatter("%(asctime)s\t%(levelname)s\t%(message)s")
    file_handler = logging.FileHandler(P05_DIR / (mode + ".log"), encoding="utf-8")
    stream_handler = logging.StreamHandler()
    file_handler.setFormatter(formatter)
    stream_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    logger.addHandler(stream_handler)
    return logger


def write_yaml(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(payload, handle, allow_unicode=True, sort_keys=False)


def read_yaml(path):
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def write_table(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    compression = "gzip" if str(path).endswith(".gz") else None
    frame.to_csv(path, sep="\t", index=False, compression=compression)


def package_versions():
    rows = [
        ("Python", platform.python_version()),
        ("numpy", np.__version__),
        ("scipy", scipy.__version__),
        ("pandas", pd.__version__),
        ("scikit-learn", sklearn.__version__),
        ("anndata", ad.__version__),
        ("scanpy", sc.__version__),
        ("python-igraph", igraph.__version__),
        ("leidenalg", metadata.version("leidenalg")),
    ]
    return pd.DataFrame(rows, columns=["package", "version"])


def assert_dependencies():
    if read_yaml(PREFLIGHT_STATUS).get("status") != "PASS":
        raise RuntimeError("P05 environment preflight has not passed")
    p00 = read_yaml(P00_DIR / "phase_status.yaml")
    p01 = read_yaml(P01_DIR / "phase_status.yaml")
    if p00.get("status") != "PASS" or p01.get("status") != "PASS":
        raise RuntimeError("P00/P01 dependencies have not passed")
    if sklearn.__version__ != "1.0.2" or sc.__version__ != "1.8.2":
        raise RuntimeError("P05 template package versions drifted")


def load_contracts():
    metadata_df = pd.read_csv(P01_DIR / "cell_metadata.tsv.gz", sep="\t", dtype={"cell_id": str})
    feature_ledger = pd.read_csv(P01_DIR / "feature_ledger.tsv.gz", sep="\t", dtype=str)
    design = pd.read_csv(P00_DIR / "mouse_design_frozen.tsv", sep="\t")
    design = design.loc[
        design["include_in_main_inference"].astype(str).str.lower().eq("true")
    ].copy()
    if metadata_df.shape[0] != 46976 or feature_ledger.shape[0] != 24439:
        raise RuntimeError("P01 input dimensions drifted")
    if metadata_df["cell_id"].duplicated().any():
        raise RuntimeError("P01 cell IDs are not unique")
    if feature_ledger["feature_id"].duplicated().any():
        raise RuntimeError("P01 feature IDs are not unique")
    if feature_ledger["seurat_feature"].duplicated().any():
        raise RuntimeError("P01 Seurat features are not unique")
    if set(metadata_df["sample_id"]) != set(design["library_id"]):
        raise RuntimeError("P00/P01 library contract drifted")
    return metadata_df, feature_ledger, design


def reconstruct_log_normalized(metadata_df, feature_ledger, design, logger):
    feature_ids = feature_ledger["feature_id"].tolist()
    feature_names = feature_ledger["seurat_feature"].tolist()
    obs_columns = [
        "sample_id",
        "parent_cell_type",
        "nested_state",
        "nCount_RNA",
        "nFeature_RNA",
        "treatment_label",
        "ENPP1_inhibition",
        "PD1_blockade",
        "interaction_ENPP1xPD1",
        "statistical_unit",
        "pooled_before_capture",
        "inference_boundary",
    ]
    metadata_indexed = metadata_df.set_index("cell_id", drop=False)
    objects = []
    checks = []
    for sample_id in design["library_id"].tolist():
        logger.info("prepare_read_raw sample=%s", sample_id)
        raw = sc.read_10x_mtx(
            str(RAW_ROOT / sample_id),
            var_names="gene_ids",
            make_unique=False,
            cache=False,
        )
        raw_cell_count = int(raw.n_obs)
        sample_meta = metadata_df.loc[metadata_df["sample_id"].eq(sample_id)].copy()
        barcodes = sample_meta["cell_id"].str.replace(sample_id + "__", "", regex=False)
        missing_barcodes = pd.Index(barcodes).difference(raw.obs_names)
        missing_features = pd.Index(feature_ids).difference(raw.var_names)
        if len(missing_barcodes) or len(missing_features):
            raise RuntimeError("Raw reconstruction keys failed for {}".format(sample_id))
        raw = raw[barcodes.tolist(), feature_ids].copy()
        raw.var_names = feature_names
        raw.obs_names = sample_meta["cell_id"].tolist()
        raw.obs = metadata_indexed.loc[raw.obs_names, obs_columns].copy()
        raw.X = sparse.csr_matrix(raw.X, dtype=np.int64)
        observed_umi = np.asarray(raw.X.sum(axis=1)).ravel().astype(np.int64)
        expected_umi = raw.obs["nCount_RNA"].to_numpy(dtype=np.int64)
        difference = int(np.max(np.abs(observed_umi - expected_umi)))
        checks.append(
            {
                "sample_id": sample_id,
                "raw_cells": raw_cell_count,
                "retained_cells": int(raw.n_obs),
                "retained_genes": int(raw.n_vars),
                "max_abs_nCount_difference": difference,
                "check": "PASS" if difference == 0 else "FAIL",
            }
        )
        if difference != 0:
            raise RuntimeError("Raw UMI totals drifted for {}".format(sample_id))
        objects.append(raw)

    combined = ad.concat(objects, axis=0, join="inner", merge="same", index_unique=None)
    combined.var = feature_ledger.set_index("seurat_feature").copy()
    combined.X = sparse.csr_matrix(combined.X, dtype=np.float32)
    if combined.shape != (46976, 24439):
        raise RuntimeError("Reconstructed matrix shape drifted: {}".format(combined.shape))
    if set(combined.obs_names) != set(metadata_df["cell_id"]):
        raise RuntimeError("Reconstructed cell keys differ from P01")
    sc.pp.normalize_total(combined, target_sum=TARGET_SUM)
    sc.pp.log1p(combined)
    combined.X = sparse.csr_matrix(combined.X, dtype=np.float32)
    return combined, pd.DataFrame(checks)


def prepare(logger):
    assert_dependencies()
    versions = package_versions()
    metadata_df, feature_ledger, design = load_contracts()
    normalized, checks = reconstruct_log_normalized(metadata_df, feature_ledger, design, logger)
    normalized_dir = P05_DIR / "normalized"
    normalized_dir.mkdir(parents=True, exist_ok=True)
    checks.to_csv(P05_DIR / "raw_reconstruction_checks.tsv", sep="\t", index=False)
    design.to_csv(P05_DIR / "sample_design.tsv", sep="\t", index=False)
    versions.to_csv(P05_DIR / "package_versions.tsv", sep="\t", index=False)
    normalized.write_h5ad(normalized_dir / "p01_log_normalized.h5ad", compression="gzip")
    parameters = pd.DataFrame(
        [
            ("template", "03 NatCommun 2024 author Step1/Step2 code"),
            ("input", "P01-retained raw 10x counts reconstructed by feature_id and cell_id"),
            ("normalization", "normalize_total target_sum=10000 then log1p"),
            ("centering", "scanpy.pp.scale max_value=10 within parent lineage"),
            ("negative_values", "set to exact zero after scaling"),
            ("nmf_package", "scikit-learn 1.0.2"),
            ("nmf_k", "5;6;7;8;9"),
            ("nmf_max_iter", "1500"),
            ("nmf_other_parameters", "sklearn.decomposition.NMF defaults"),
            ("module_top_genes", "50"),
            ("module_max_normalization", "each NMF component divided by its maximum"),
            ("low_quality_module_sum", "<10 or >150 after default HVG selection"),
            ("neighbors", "50"),
            ("pca", "50"),
            ("small_module_cluster", "<150 removed"),
            ("pre_filter_leiden_resolution", "1.5"),
            ("final_leiden_resolution", "0.5"),
            ("mitochondrial_ribosomal", ">=2 of top50 genes"),
            ("single_source", "single independent library in this one-study dataset"),
            ("soup_doublet", "other parent cell type score exceeds target by >0.2"),
            ("state_genes", "top50 weighted average then author-code orthogonal assignment"),
            ("state_score", "scanpy.tl.score_genes then mean within library"),
            ("treatment_statistics", "descriptive C1-C5 library-score differences only"),
            ("figures", "none"),
        ],
        columns=["parameter", "value"],
    )
    parameters.to_csv(P05_DIR / "p05_frozen_parameters.tsv", sep="\t", index=False)
    write_yaml(
        P05_DIR / "prepare_status.yaml",
        {
            "status": "PASS",
            "retained_cells": int(normalized.n_obs),
            "retained_genes": int(normalized.n_vars),
            "libraries": int(normalized.obs["sample_id"].nunique()),
            "parent_lineages": int(normalized.obs["parent_cell_type"].nunique()),
            "raw_reconstruction": "PASS",
            "normalization": "PASS",
            "figures": "none",
        },
    )
    logger.info("prepare_complete cells=%d genes=%d", normalized.n_obs, normalized.n_vars)


def sorted_labels(values):
    def key(value):
        text = str(value)
        try:
            return (0, int(text))
        except ValueError:
            return (1, text)

    return sorted([str(value) for value in values], key=key)


def top_gene_rows(weights, gene_names, ids, top_n, id_column):
    rows = []
    for row_index, identifier in enumerate(ids):
        order = np.argsort(-weights[row_index], kind="mergesort")[:top_n]
        for rank, gene_index in enumerate(order, start=1):
            rows.append(
                {
                    id_column: identifier,
                    "rank": rank,
                    "gene": str(gene_names[gene_index]),
                    "weight": float(weights[row_index, gene_index]),
                }
            )
    return pd.DataFrame(rows)


def score_soup_cluster(all_log, lineage, top_genes, score_name):
    existing = [gene for gene in top_genes if gene in all_log.var_names]
    if len(existing) == 0:
        return {
            "target_score": np.nan,
            "top_other_cell_type": "NA",
            "top_other_score": np.nan,
            "score_margin": np.nan,
            "epithelial_mesenchymal_exception": False,
            "soup_doublet": True,
        }
    sc.tl.score_genes(all_log, existing, score_name=score_name, random_state=0)
    means = all_log.obs.groupby("parent_cell_type", observed=True)[score_name].mean()
    target_score = float(means.get(lineage, np.nan))
    others = means.drop(index=lineage, errors="ignore")
    if others.shape[0] == 0:
        return {
            "target_score": target_score,
            "top_other_cell_type": "NA",
            "top_other_score": np.nan,
            "score_margin": np.nan,
            "epithelial_mesenchymal_exception": False,
            "soup_doublet": False,
        }
    top_other = str(others.idxmax())
    other_score = float(others.max())
    margin = other_score - target_score
    exception = (
        lineage == "Epithelial_malignant"
        and top_other in {"CAF_fibroblast", "Perivascular"}
        and margin > SOUP_SCORE_MARGIN
    )
    return {
        "target_score": target_score,
        "top_other_cell_type": top_other,
        "top_other_score": other_score,
        "score_margin": float(margin),
        "epithelial_mesenchymal_exception": bool(exception),
        "soup_doublet": bool(margin > SOUP_SCORE_MARGIN and not exception),
    }


def make_graph(module_adata, key_added, resolution=None, with_umap=True):
    if module_adata.n_obs <= N_PCS or module_adata.n_vars <= N_PCS:
        raise RuntimeError("Exact 50-PC graph is not estimable")
    sc.pp.pca(module_adata, n_comps=N_PCS)
    sc.pp.neighbors(module_adata, n_neighbors=N_NEIGHBORS)
    if with_umap:
        sc.tl.umap(module_adata)
    kwargs = {"key_added": key_added}
    if resolution is not None:
        kwargs["resolution"] = resolution
    sc.tl.leiden(module_adata, **kwargs)


def orthogonalize_state_genes(state_order, marker_frames):
    marker = {state: marker_frames[state].copy() for state in state_order}
    orthogonal = {}
    for index, state in enumerate(state_order):
        a = marker[state].copy()
        for later in state_order[index + 1 :]:
            b = marker[later].copy()
            overlap = sorted(set(a.index).intersection(b.index))
            for gene in overlap:
                a_value = float(a.loc[gene, "weight"])
                b_value = float(b.loc[gene, "weight"])
                if a_value > b_value:
                    b = b.drop(index=gene)
                elif a_value < b_value:
                    a = a.drop(index=gene)
                else:
                    a = a.drop(index=gene)
                    b = b.drop(index=gene)
            marker[later] = b
        orthogonal[state] = a
    return orthogonal


def descriptive_contrasts(score_frame):
    rows = []
    for (lineage, state_id), subset in score_frame.groupby(
        ["parent_cell_type", "state_id"], observed=True
    ):
        for contrast, pair in CONTRASTS.items():
            target, reference = pair
            target_values = subset.loc[subset["treatment_label"].eq(target), "mean_state_score"]
            reference_values = subset.loc[
                subset["treatment_label"].eq(reference), "mean_state_score"
            ]
            rows.append(
                {
                    "parent_cell_type": lineage,
                    "state_id": state_id,
                    "contrast": contrast,
                    "target": target,
                    "reference": reference,
                    "target_libraries": int(target_values.shape[0]),
                    "reference_libraries": int(reference_values.shape[0]),
                    "target_mean_score": float(target_values.mean()),
                    "reference_mean_score": float(reference_values.mean()),
                    "score_difference": float(target_values.mean() - reference_values.mean()),
                    "inference": "descriptive_library_or_pool_level_no_new_test",
                }
            )
    return pd.DataFrame(rows)


def p03_alignment(state_gene_frame, contrast_frame):
    rows = []
    if state_gene_frame.empty or contrast_frame.empty:
        return pd.DataFrame(rows)
    for (lineage, state_id), genes_df in state_gene_frame.groupby(
        ["parent_cell_type", "state_id"], observed=True
    ):
        path = P03_DIR / "models" / str(lineage) / "contrast_results.tsv.gz"
        for contrast in CONTRASTS:
            score_hit = contrast_frame.loc[
                contrast_frame["parent_cell_type"].eq(lineage)
                & contrast_frame["state_id"].eq(state_id)
                & contrast_frame["contrast"].eq(contrast)
            ]
            score_difference = (
                float(score_hit["score_difference"].iloc[0]) if score_hit.shape[0] else np.nan
            )
            if not path.exists():
                rows.append(
                    {
                        "parent_cell_type": lineage,
                        "state_id": state_id,
                        "contrast": contrast,
                        "orthogonal_genes": int(genes_df.shape[0]),
                        "p03_genes_matched": 0,
                        "p03_median_log_fc": np.nan,
                        "p03_mean_log_fc": np.nan,
                        "p03_fraction_positive": np.nan,
                        "state_score_difference": score_difference,
                        "direction_alignment": "P03_not_estimable",
                    }
                )
                continue
            p03 = pd.read_csv(path, sep="\t")
            matched = p03.loc[
                p03["contrast"].eq(contrast) & p03["variable"].isin(genes_df["gene"])
            ]
            median = float(matched["log_fc"].median()) if matched.shape[0] else np.nan
            mean = float(matched["log_fc"].mean()) if matched.shape[0] else np.nan
            fraction = float((matched["log_fc"] > 0).mean()) if matched.shape[0] else np.nan
            if not np.isfinite(score_difference) or not np.isfinite(median):
                alignment = "not_estimable"
            elif score_difference == 0 or median == 0:
                alignment = "flat"
            elif np.sign(score_difference) == np.sign(median):
                alignment = "concordant"
            else:
                alignment = "discordant"
            rows.append(
                {
                    "parent_cell_type": lineage,
                    "state_id": state_id,
                    "contrast": contrast,
                    "orthogonal_genes": int(genes_df.shape[0]),
                    "p03_genes_matched": int(matched.shape[0]),
                    "p03_median_log_fc": median,
                    "p03_mean_log_fc": mean,
                    "p03_fraction_positive": fraction,
                    "state_score_difference": score_difference,
                    "direction_alignment": alignment,
                }
            )
    return pd.DataFrame(rows)


def run_lineage(
    all_log,
    design,
    lineage,
    output_dir,
    logger,
    gene_limit=None,
    cell_limit=None,
    run_alignment=True,
):
    started = time.perf_counter()
    output_dir.mkdir(parents=True, exist_ok=True)
    lineage_mask = all_log.obs["parent_cell_type"].astype(str).eq(lineage).to_numpy()
    lineage_log = all_log[lineage_mask].copy()
    if gene_limit is not None:
        lineage_log = lineage_log[:, :gene_limit].copy()
    counts_by_sample = lineage_log.obs["sample_id"].value_counts().to_dict()
    eligibility_rows = []
    eligible_samples = []
    for sample_id in design["library_id"].tolist():
        cells = int(counts_by_sample.get(sample_id, 0))
        eligible = cells >= max(K_VALUES)
        if eligible:
            eligible_samples.append(sample_id)
        eligibility_rows.append(
            {
                "parent_cell_type": lineage,
                "sample_id": sample_id,
                "cells": cells,
                "minimum_cells_for_K9": max(K_VALUES),
                "eligible": eligible,
                "reason": "eligible" if eligible else "cells_less_than_K9",
            }
        )
    eligibility = pd.DataFrame(eligibility_rows)
    write_table(eligibility, output_dir / "library_eligibility.tsv")

    if len(eligible_samples) == 0:
        status = {
            "parent_cell_type": lineage,
            "status": "PASS_NO_ESTIMABLE_LIBRARY",
            "result_class": "no_library_with_at_least_K9_cells",
            "cells": int(lineage_log.n_obs),
            "genes": int(lineage_log.n_vars),
            "eligible_libraries": 0,
            "nmf_fits": 0,
            "modules": 0,
            "convergence_warnings": 0,
            "accepted_states": 0,
            "sample_score_rows": 0,
            "elapsed_seconds": float(time.perf_counter() - started),
            "figures": 0,
        }
        write_yaml(output_dir / "lineage_status.yaml", status)
        return status

    logger.info(
        "lineage_scale_start lineage=%s cells=%d genes=%d eligible_libraries=%d",
        lineage,
        lineage_log.n_obs,
        lineage_log.n_vars,
        len(eligible_samples),
    )
    scaled = lineage_log.copy()
    sc.pp.scale(scaled, max_value=10)
    scaled_matrix = np.asarray(scaled.X, dtype=np.float32)
    scaled_matrix[scaled_matrix < 0] = 0
    if not np.isfinite(scaled_matrix).all() or float(scaled_matrix.min()) < 0:
        raise RuntimeError("Scaled nonnegative matrix contract failed for {}".format(lineage))

    raw_components = []
    normalized_components = []
    module_rows = []
    fit_rows = []
    gene_names = lineage_log.var_names.to_numpy(dtype=str)
    for sample_id in eligible_samples:
        sample_indices = np.flatnonzero(
            lineage_log.obs["sample_id"].astype(str).eq(sample_id).to_numpy()
        )
        if cell_limit is not None and sample_indices.size > cell_limit:
            sample_indices = sample_indices[:cell_limit]
        matrix = np.ascontiguousarray(scaled_matrix[sample_indices, :], dtype=np.float64)
        logger.info(
            "nmf_library_start lineage=%s sample=%s cells=%d genes=%d",
            lineage,
            sample_id,
            matrix.shape[0],
            matrix.shape[1],
        )
        for k in K_VALUES:
            model_started = time.perf_counter()
            model = NMF(n_components=k, max_iter=MAX_ITER)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                model.fit_transform(matrix)
            h = np.asarray(model.components_, dtype=np.float32)
            max_weights = h.max(axis=1)
            if (max_weights <= 0).any() or not np.isfinite(h).all() or float(h.min()) < 0:
                raise RuntimeError("NMF component contract failed for {} {} K{}".format(lineage, sample_id, k))
            normalized_h = h / max_weights[:, None]
            raw_components.append(h)
            normalized_components.append(normalized_h.astype(np.float32))
            convergence_warnings = sum(
                issubclass(item.category, ConvergenceWarning) for item in caught
            )
            fit_rows.append(
                {
                    "parent_cell_type": lineage,
                    "sample_id": sample_id,
                    "cells_used": int(matrix.shape[0]),
                    "genes_used": int(matrix.shape[1]),
                    "k": k,
                    "modules": k,
                    "n_iter": int(model.n_iter_),
                    "reconstruction_error": float(model.reconstruction_err_),
                    "convergence_warnings": convergence_warnings,
                    "elapsed_seconds": float(time.perf_counter() - model_started),
                }
            )
            for module_index in range(k):
                module_rows.append(
                    {
                        "module_id": "{}__{}__K{}__M{}".format(
                            lineage, sample_id, k, module_index + 1
                        ),
                        "parent_cell_type": lineage,
                        "sample_id": sample_id,
                        "k": k,
                        "component": module_index + 1,
                        "cells_used": int(matrix.shape[0]),
                        "max_raw_weight": float(max_weights[module_index]),
                    }
                )
        logger.info("nmf_library_complete lineage=%s sample=%s", lineage, sample_id)

    raw_weights = np.vstack(raw_components).astype(np.float32)
    normalized_weights = np.vstack(normalized_components).astype(np.float32)
    module_meta = pd.DataFrame(module_rows).set_index("module_id", drop=False)
    # AnnData 0.7.8 cannot serialize an obs index whose name duplicates a column name.
    module_meta.index.name = "module_index"
    fit_frame = pd.DataFrame(fit_rows)
    fit_frame.to_csv(output_dir / "nmf_fit_diagnostics.tsv", sep="\t", index=False)
    module_weight_adata = ad.AnnData(
        X=normalized_weights,
        obs=module_meta.copy(),
        var=lineage_log.var.copy(),
    )
    module_weight_adata.layers["raw_nmf_weight"] = raw_weights
    module_weight_adata.uns["weight_contract"] = (
        "X=component/max(component); layer raw_nmf_weight=sklearn NMF H"
    )
    module_weight_adata.write_h5ad(output_dir / "nmf_module_weights.h5ad", compression="gzip")
    module_top50 = top_gene_rows(
        normalized_weights,
        gene_names,
        module_meta["module_id"].tolist(),
        TOP_GENES,
        "module_id",
    )
    module_top50.insert(1, "parent_cell_type", lineage)
    write_table(module_top50, output_dir / "module_top50_genes.tsv.gz")

    mapping = module_meta.reset_index(drop=True).copy()
    mapping["hvg_weight_sum"] = np.nan
    mapping["low_quality_module"] = False
    mapping["default_cluster_stage1"] = "NA"
    mapping["pre_filter_cluster"] = "NA"
    mapping["default_cluster_stage2"] = "NA"
    mapping["state_id"] = "NA"
    filter_rows = []
    state_diag_rows = []
    state_gene_rows = []
    score_rows = []

    graph = ad.AnnData(
        X=normalized_weights.copy(),
        obs=module_meta.copy(),
        var=lineage_log.var.copy(),
    )
    graph.raw = graph.copy()
    sc.pp.highly_variable_genes(graph, subset=True)
    if graph.n_vars <= N_PCS or graph.n_obs <= N_PCS:
        final_reason = "insufficient_modules_or_hvgs_for_exact_50_pc_stage1"
    else:
        weight_sums = np.asarray(graph.X.sum(axis=1)).ravel()
        low_quality = (weight_sums < LOW_WEIGHT_SUM) | (weight_sums > HIGH_WEIGHT_SUM)
        mapping.loc[:, "hvg_weight_sum"] = weight_sums
        mapping.loc[:, "low_quality_module"] = low_quality
        keep_quality = ~low_quality
        if int(keep_quality.sum()) <= N_PCS:
            final_reason = "insufficient_modules_after_low_quality_filter"
        else:
            stage1 = graph[keep_quality].copy()
            make_graph(stage1, "default_cluster_stage1")
            mapping_index = mapping.set_index("module_id")
            mapping_index.loc[stage1.obs_names, "default_cluster_stage1"] = stage1.obs[
                "default_cluster_stage1"
            ].astype(str).to_numpy()
            mapping = mapping_index.reset_index(drop=True)
            cluster_sizes = stage1.obs["default_cluster_stage1"].astype(str).value_counts()
            recurrent_clusters = cluster_sizes[cluster_sizes >= MIN_MODULE_CLUSTER].index.tolist()
            keep_recurrent = stage1.obs["default_cluster_stage1"].astype(str).isin(recurrent_clusters)
            if int(keep_recurrent.sum()) <= N_PCS:
                final_reason = "no_stage1_cluster_with_at_least_150_modules"
            else:
                recurrent = stage1[keep_recurrent].copy()
                sc.tl.leiden(
                    recurrent,
                    resolution=PRE_FILTER_RESOLUTION,
                    key_added="pre_filter_cluster",
                )
                mapping_index = mapping.set_index("module_id")
                mapping_index.loc[recurrent.obs_names, "pre_filter_cluster"] = recurrent.obs[
                    "pre_filter_cluster"
                ].astype(str).to_numpy()
                mapping = mapping_index.reset_index(drop=True)
                recurrent_positions = module_meta.index.get_indexer(recurrent.obs_names)
                pre_labels = recurrent.obs["pre_filter_cluster"].astype(str)
                accepted_pre_clusters = []
                for cluster in sorted_labels(pre_labels.unique()):
                    local_mask = pre_labels.eq(cluster).to_numpy()
                    positions = recurrent_positions[local_mask]
                    average_weights = normalized_weights[positions].sum(axis=0)
                    order = np.argsort(-average_weights, kind="mergesort")
                    top100 = gene_names[order[:PRELIMINARY_TOP_GENES]].tolist()
                    top50 = top100[:TOP_GENES]
                    mitochondrial_count = sum(gene.upper().startswith("MT-") for gene in top50)
                    ribosomal_count = sum(gene.upper().startswith("RP") for gene in top50)
                    cluster_modules = module_meta.iloc[positions]
                    library_count = int(cluster_modules["sample_id"].nunique())
                    single_library = library_count == 1
                    score_info = score_soup_cluster(
                        all_log,
                        lineage,
                        top50,
                        "soup_{}_{}".format(lineage, cluster),
                    )
                    mito_ribo = mitochondrial_count >= 2 or ribosomal_count >= 2
                    remove = bool(mito_ribo or single_library or score_info["soup_doublet"])
                    reasons = []
                    if mito_ribo:
                        reasons.append("mitochondrial_or_ribosomal")
                    if single_library:
                        reasons.append("single_library")
                    if score_info["soup_doublet"]:
                        reasons.append("soup_or_doublet")
                    if not reasons:
                        reasons.append("retained")
                    filter_rows.append(
                        {
                            "parent_cell_type": lineage,
                            "pre_filter_cluster": cluster,
                            "modules": int(local_mask.sum()),
                            "libraries": library_count,
                            "mitochondrial_top50": mitochondrial_count,
                            "ribosomal_top50": ribosomal_count,
                            "single_library": single_library,
                            "target_score": score_info["target_score"],
                            "top_other_cell_type": score_info["top_other_cell_type"],
                            "top_other_score": score_info["top_other_score"],
                            "score_margin": score_info["score_margin"],
                            "epithelial_mesenchymal_exception": score_info[
                                "epithelial_mesenchymal_exception"
                            ],
                            "soup_doublet": score_info["soup_doublet"],
                            "remove": remove,
                            "reason": ";".join(reasons),
                            "top50_genes": ";".join(top50),
                        }
                    )
                    if not remove:
                        accepted_pre_clusters.append(cluster)

                keep_after_specificity = pre_labels.isin(accepted_pre_clusters).to_numpy()
                retained_positions = recurrent_positions[keep_after_specificity]
                if retained_positions.size <= N_PCS:
                    final_reason = "insufficient_modules_after_specificity_filters"
                else:
                    stage2 = ad.AnnData(
                        X=normalized_weights[retained_positions].copy(),
                        obs=module_meta.iloc[retained_positions].copy(),
                        var=lineage_log.var.copy(),
                    )
                    stage2.raw = stage2.copy()
                    sc.pp.highly_variable_genes(stage2, subset=True)
                    if stage2.n_vars <= N_PCS or stage2.n_obs <= N_PCS:
                        final_reason = "insufficient_modules_or_hvgs_for_exact_50_pc_stage2"
                    else:
                        make_graph(stage2, "default_cluster_stage2")
                        mapping_index = mapping.set_index("module_id")
                        mapping_index.loc[stage2.obs_names, "default_cluster_stage2"] = stage2.obs[
                            "default_cluster_stage2"
                        ].astype(str).to_numpy()
                        mapping = mapping_index.reset_index(drop=True)
                        second_sizes = stage2.obs["default_cluster_stage2"].astype(str).value_counts()
                        second_recurrent = second_sizes[
                            second_sizes >= MIN_MODULE_CLUSTER
                        ].index.tolist()
                        keep_second = stage2.obs["default_cluster_stage2"].astype(str).isin(
                            second_recurrent
                        )
                        if int(keep_second.sum()) <= N_PCS:
                            final_reason = "no_stage2_cluster_with_at_least_150_modules"
                        else:
                            final = stage2[keep_second].copy()
                            sc.tl.leiden(
                                final,
                                resolution=FINAL_RESOLUTION,
                                key_added="final_cluster",
                            )
                            final_positions = module_meta.index.get_indexer(final.obs_names)
                            cluster_order = sorted_labels(final.obs["final_cluster"].unique())
                            cluster_to_state = {
                                cluster: "{}__S{:02d}".format(lineage, index + 1)
                                for index, cluster in enumerate(cluster_order)
                            }
                            final.obs["state_id"] = (
                                final.obs["final_cluster"].astype(str).map(cluster_to_state)
                            )
                            mapping_index = mapping.set_index("module_id")
                            mapping_index.loc[final.obs_names, "state_id"] = final.obs[
                                "state_id"
                            ].astype(str).to_numpy()
                            mapping = mapping_index.reset_index(drop=True)
                            accepted_states = []
                            marker_frames = {}
                            for state_id in sorted(final.obs["state_id"].astype(str).unique()):
                                state_mask = final.obs["state_id"].astype(str).eq(state_id).to_numpy()
                                positions = final_positions[state_mask]
                                state_modules = module_meta.iloc[positions]
                                libraries = sorted(state_modules["sample_id"].astype(str).unique())
                                library_counts = state_modules["sample_id"].astype(str).value_counts()
                                accepted = len(libraries) >= 2
                                state_diag_rows.append(
                                    {
                                        "parent_cell_type": lineage,
                                        "state_id": state_id,
                                        "modules": int(positions.size),
                                        "libraries": len(libraries),
                                        "library_ids": ";".join(libraries),
                                        "maximum_modules_from_one_library": int(library_counts.max()),
                                        "maximum_library_module_fraction": float(
                                            library_counts.max() / positions.size
                                        ),
                                        "accepted_cross_library_state": accepted,
                                        "reason": "accepted" if accepted else "single_library_final_state",
                                    }
                                )
                                if not accepted:
                                    continue
                                accepted_states.append(state_id)
                                average = normalized_weights[positions].mean(axis=0)
                                order = np.argsort(-average, kind="mergesort")[:TOP_GENES]
                                marker_frames[state_id] = pd.DataFrame(
                                    {"weight": average[order]}, index=gene_names[order]
                                )
                            if len(accepted_states) == 0:
                                final_reason = "no_cross_library_final_state"
                            else:
                                orthogonal = orthogonalize_state_genes(
                                    sorted(accepted_states), marker_frames
                                )
                                for state_id in sorted(accepted_states):
                                    raw_marker = marker_frames[state_id]
                                    orth_marker = orthogonal[state_id]
                                    for rank, (gene, row) in enumerate(
                                        raw_marker.sort_values("weight", ascending=False).iterrows(),
                                        start=1,
                                    ):
                                        state_gene_rows.append(
                                            {
                                                "parent_cell_type": lineage,
                                                "state_id": state_id,
                                                "gene": gene,
                                                "weight": float(row["weight"]),
                                                "raw_top50_rank": rank,
                                                "orthogonal": gene in orth_marker.index,
                                                "orthogonal_rank": (
                                                    list(
                                                        orth_marker.sort_values(
                                                            "weight", ascending=False
                                                        ).index
                                                    ).index(gene)
                                                    + 1
                                                    if gene in orth_marker.index
                                                    else np.nan
                                                ),
                                            }
                                        )
                                    genes = orth_marker.sort_values(
                                        "weight", ascending=False
                                    ).index.tolist()
                                    if len(genes) == 0:
                                        continue
                                    score_name = "score_{}".format(state_id)
                                    sc.tl.score_genes(
                                        lineage_log,
                                        genes,
                                        score_name=score_name,
                                        random_state=0,
                                    )
                                    score_series = lineage_log.obs.groupby(
                                        "sample_id", observed=True
                                    )[score_name].mean()
                                    for sample_id in design["library_id"].tolist():
                                        design_row = design.loc[
                                            design["library_id"].eq(sample_id)
                                        ].iloc[0]
                                        score_rows.append(
                                            {
                                                "parent_cell_type": lineage,
                                                "state_id": state_id,
                                                "sample_id": sample_id,
                                                "treatment_label": design_row["treatment_label"],
                                                "lineage_cells": int(
                                                    counts_by_sample.get(sample_id, 0)
                                                ),
                                                "mean_state_score": float(
                                                    score_series.get(sample_id, np.nan)
                                                ),
                                                "score_method": "scanpy.tl.score_genes_mean_within_library",
                                            }
                                        )
                                final_full = ad.AnnData(
                                    X=normalized_weights[final_positions].copy(),
                                    obs=final.obs.copy(),
                                    var=lineage_log.var.copy(),
                                )
                                final_full.write_h5ad(
                                    output_dir / "accepted_state_modules.h5ad",
                                    compression="gzip",
                                )
                                final_reason = "accepted_states"

    write_table(mapping, output_dir / "module_to_state_mapping.tsv.gz")
    filter_frame = pd.DataFrame(filter_rows)
    state_diag = pd.DataFrame(state_diag_rows)
    state_genes = pd.DataFrame(state_gene_rows)
    scores = pd.DataFrame(score_rows)
    write_table(filter_frame, output_dir / "module_cluster_filter_log.tsv")
    write_table(state_diag, output_dir / "state_recurrence_diagnostics.tsv")
    write_table(state_genes, output_dir / "state_genes_top50_orthogonal.tsv")
    write_table(scores, output_dir / "sample_state_scores.tsv")
    contrasts = descriptive_contrasts(scores) if not scores.empty else pd.DataFrame()
    write_table(contrasts, output_dir / "state_score_contrasts_descriptive.tsv")
    alignment = (
        p03_alignment(state_genes.loc[state_genes["orthogonal"].eq(True)], contrasts)
        if run_alignment and not state_genes.empty and not contrasts.empty
        else pd.DataFrame()
    )
    write_table(alignment, output_dir / "state_p03_direction_alignment.tsv")
    accepted_state_count = (
        int(state_diag["accepted_cross_library_state"].sum()) if not state_diag.empty else 0
    )
    status = {
        "parent_cell_type": lineage,
        "status": "PASS",
        "result_class": final_reason,
        "cells": int(lineage_log.n_obs),
        "genes": int(lineage_log.n_vars),
        "eligible_libraries": len(eligible_samples),
        "nmf_fits": int(fit_frame.shape[0]),
        "modules": int(module_meta.shape[0]),
        "convergence_warnings": int(fit_frame["convergence_warnings"].sum()),
        "accepted_states": accepted_state_count,
        "sample_score_rows": int(scores.shape[0]),
        "elapsed_seconds": float(time.perf_counter() - started),
        "figures": 0,
    }
    write_yaml(output_dir / "lineage_status.yaml", status)
    logger.info(
        "lineage_complete lineage=%s modules=%d states=%d result=%s elapsed=%.1f",
        lineage,
        module_meta.shape[0],
        accepted_state_count,
        final_reason,
        status["elapsed_seconds"],
    )
    return status


def smoke(logger):
    assert_dependencies()
    normalized = ad.read_h5ad(P05_DIR / "normalized" / "p01_log_normalized.h5ad")
    _, _, design = load_contracts()
    smoke_root = P05_DIR / "_smoke"
    statuses = []
    for lineage in ["CAF_fibroblast", "Epithelial_malignant"]:
        statuses.append(
            run_lineage(
                normalized,
                design,
                lineage,
                smoke_root / lineage,
                logger,
                gene_limit=800,
                cell_limit=120,
                run_alignment=False,
            )
        )
    status_frame = pd.DataFrame(statuses)
    write_table(status_frame, smoke_root / "lineage_run_summary.tsv")
    write_yaml(
        smoke_root / "smoke_status.yaml",
        {
            "status": "PASS",
            "lineages": status_frame["parent_cell_type"].tolist(),
            "genes": 800,
            "maximum_cells_per_library_lineage": 120,
            "k": K_VALUES,
            "max_iter": MAX_ITER,
            "exact_filter_thresholds": True,
            "figures": 0,
        },
    )


def formal(logger):
    assert_dependencies()
    normalized = ad.read_h5ad(P05_DIR / "normalized" / "p01_log_normalized.h5ad")
    _, _, design = load_contracts()
    lineage_order = sorted(normalized.obs["parent_cell_type"].astype(str).unique())
    write_yaml(
        P05_DIR / "phase_status.yaml",
        {
            "phase_id": "P05",
            "name": "per_library_nmf_states",
            "status": "RUNNING",
            "current_stage": "formal_lineages",
            "depends_on": {"P00": "PASS", "P01": "PASS"},
            "lineages_planned": len(lineage_order),
        },
    )
    statuses = []
    for index, lineage in enumerate(lineage_order, start=1):
        logger.info("formal_progress lineage=%d/%d name=%s", index, len(lineage_order), lineage)
        status = run_lineage(
            normalized,
            design,
            lineage,
            P05_DIR / "lineages" / lineage,
            logger,
        )
        statuses.append(status)
        write_table(pd.DataFrame(statuses), P05_DIR / "lineage_run_summary.partial.tsv")

    status_frame = pd.DataFrame(statuses)
    write_table(status_frame, P05_DIR / "lineage_run_summary.tsv")
    partial = P05_DIR / "lineage_run_summary.partial.tsv"
    if partial.exists():
        partial.unlink()

    def combine(filename):
        frames = []
        for lineage in lineage_order:
            path = P05_DIR / "lineages" / lineage / filename
            if path.exists() and path.stat().st_size > 0:
                try:
                    frame = pd.read_csv(path, sep="\t")
                except pd.errors.EmptyDataError:
                    continue
                if not frame.empty:
                    frames.append(frame)
        return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    combined_files = {
        "module_to_state_mapping.tsv.gz": "module_to_state_mapping.tsv.gz",
        "module_top50_genes.tsv.gz": "module_top50_genes.tsv.gz",
        "module_cluster_filter_log.tsv": "module_cluster_filter_log.tsv",
        "state_recurrence_diagnostics.tsv": "state_recurrence_diagnostics.tsv",
        "state_genes_top50_orthogonal.tsv": "state_genes_top50_orthogonal.tsv",
        "sample_state_scores.tsv": "sample_state_scores.tsv",
        "state_score_contrasts_descriptive.tsv": "state_score_contrasts_descriptive.tsv",
        "state_p03_direction_alignment.tsv": "state_p03_direction_alignment.tsv",
    }
    consolidated = {}
    for source_name, target_name in combined_files.items():
        frame = combine(source_name)
        consolidated[target_name] = frame
        write_table(frame, P05_DIR / target_name)

    accepted_states = int(status_frame["accepted_states"].sum())
    total_fits = int(status_frame["nmf_fits"].sum())
    total_modules = int(status_frame["modules"].sum())
    total_warnings = int(status_frame["convergence_warnings"].fillna(0).sum())
    no_figures = not any(
        path.suffix.lower() in {".png", ".pdf", ".svg", ".jpg", ".jpeg"}
        for path in P05_DIR.rglob("*")
        if path.is_file()
    )
    write_yaml(
        P05_DIR / "main_run_status.yaml",
        {
            "status": "COMPUTATION_COMPLETE_PENDING_INDEPENDENT_VERIFICATION",
            "lineages_attempted": len(lineage_order),
            "lineages_with_nmf": int((status_frame["nmf_fits"] > 0).sum()),
            "lineages_with_accepted_states": int((status_frame["accepted_states"] > 0).sum()),
            "nmf_fits": total_fits,
            "nmf_modules": total_modules,
            "accepted_states": accepted_states,
            "convergence_warnings": total_warnings,
            "k": K_VALUES,
            "max_iter": MAX_ITER,
            "top_genes": TOP_GENES,
            "minimum_module_cluster": MIN_MODULE_CLUSTER,
            "figures": 0 if no_figures else "FAIL",
        },
    )


def main():
    parser = argparse.ArgumentParser(description="P05 strict Template-03 NMF state workflow")
    parser.add_argument("mode", choices=["prepare", "smoke", "formal"])
    args = parser.parse_args()
    logger = setup_logger(args.mode)
    logger.info("P05 mode=%s start", args.mode)
    if args.mode == "prepare":
        prepare(logger)
    elif args.mode == "smoke":
        smoke(logger)
    else:
        formal(logger)
    logger.info("P05 mode=%s end", args.mode)


if __name__ == "__main__":
    main()
