#!/usr/bin/env python
"""Independent recomputation and contract audit for P05.

This verifier intentionally reads persisted P05 products and recomputes the
normalization, NMF-weight, top-gene and template-filter invariants without
calling the P05 runner.
"""

from pathlib import Path
import gzip
import re

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
import yaml
from sklearn.decomposition import NMF


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "计算分析结果_严格模板复现版"
P05 = RESULT / "P05_nmf_states"
LINEAGES = P05 / "lineages"
NORMALIZED = P05 / "normalized" / "p01_log_normalized.h5ad"
RAW_ROOT = ROOT / "原始数据" / "mouse_scrna_10x_matrices"
OUT = P05 / "verification"
OUT.mkdir(parents=True, exist_ok=True)

KS = [5, 6, 7, 8, 9]
TOP_N = 50
LOW_SUM = 10.0
HIGH_SUM = 150.0
MIN_CLUSTER = 150
N_PCS = 50


def record(rows, check_id, scope, passed, observed, expected, note=""):
    rows.append(
        {
            "check_id": check_id,
            "scope": scope,
            "status": "PASS" if passed else "FAIL",
            "observed": str(observed),
            "expected": str(expected),
            "note": note,
        }
    )


def read_tsv(path):
    try:
        return pd.read_csv(path, sep="\t")
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def as_dense(x):
    return x.toarray() if sp.issparse(x) else np.asarray(x)


def raw_normalization_spot_checks(norm, rows):
    """Read every raw 10x matrix independently and verify one cell x 20 genes."""
    cache_path = OUT / "raw_normalization_spot_check.yaml"
    if cache_path.exists():
        cached = yaml.safe_load(cache_path.read_text(encoding="utf-8"))
        match = re.search(r"max_abs_diff=([0-9.eE+-]+)", cached["observed"])
        cached_diff = float(match.group(1)) if match else np.inf
        cached_pass = cached_diff < 1e-4
        record(
            rows, "V01", "normalization", cached_pass,
            cached["observed"], "160 independently read raw values; max_abs_diff<1e-4",
            "10x counts -> per-cell 10,000 scaling -> log1p; float32-compatible tolerance",
        )
        return
    max_abs = 0.0
    checked = 0
    for sample_id in sorted(norm.obs["sample_id"].astype(str).unique()):
        sample_dir = RAW_ROOT / sample_id
        with gzip.open(sample_dir / "barcodes.tsv.gz", "rt") as handle:
            barcodes = [line.rstrip("\n").split("\t")[0] for line in handle]
        features = pd.read_csv(
            sample_dir / "features.tsv.gz", sep="\t", header=None,
            names=["feature_id", "feature_symbol", "feature_type"]
        )
        matrix = scipy.io.mmread(sample_dir / "matrix.mtx.gz").tocsc()
        sample_cells = norm.obs_names[norm.obs["sample_id"].astype(str).eq(sample_id)]
        cell_id = str(sample_cells[0])
        barcode = cell_id.split("__", 1)[1]
        col = barcodes.index(barcode)
        feature_lookup = pd.Series(np.arange(len(features)), index=features["feature_id"].astype(str))
        retained_ids = norm.var["feature_id"].astype(str)
        chosen = np.linspace(0, norm.n_vars - 1, 20, dtype=int)
        raw_rows = feature_lookup.loc[retained_ids.iloc[chosen]].to_numpy(dtype=int)
        raw_values = np.asarray(matrix[raw_rows, col].toarray()).ravel().astype(float)
        total = float(matrix[:, col].sum())
        expected = np.log1p(raw_values * 10000.0 / total)
        observed = as_dense(norm[cell_id, chosen].X).ravel().astype(float)
        max_abs = max(max_abs, float(np.max(np.abs(expected - observed))))
        checked += len(chosen)
    payload = {
        "status": "PASS" if max_abs < 1e-4 else "FAIL",
        "observed": "{} values; max_abs_diff={:.3g}".format(checked, max_abs),
        "expected": "160 independently read raw values; max_abs_diff<1e-4",
        "note": "10x counts -> per-cell 10,000 scaling -> log1p; float32-compatible tolerance",
    }
    cache_path.write_text(
        yaml.safe_dump(payload, allow_unicode=True, sort_keys=False), encoding="utf-8"
    )
    record(rows, "V01", "normalization", payload["status"] == "PASS", payload["observed"], payload["expected"], payload["note"])


def verify_lineage(lineage, summary_row, rows):
    scope = lineage
    folder = LINEAGES / lineage
    eligibility = read_tsv(folder / "library_eligibility.tsv")
    status = yaml.safe_load((folder / "lineage_status.yaml").read_text(encoding="utf-8"))

    eligible = eligibility.loc[eligibility["eligible"].astype(str).str.lower().eq("true")]
    expected_fits = len(eligible) * len(KS)
    expected_modules = len(eligible) * sum(KS)
    record(rows, "V10", scope, int(status["genes"]) == 24439, status["genes"], 24439)

    if expected_modules == 0:
        fit_exists = (folder / "nmf_fit_diagnostics.tsv").exists()
        mapping_exists = (folder / "module_to_state_mapping.tsv.gz").exists()
        record(rows, "V11", scope, not fit_exists, fit_exists, False, "no fit file is expected when no library is eligible")
        record(rows, "V12", scope, not mapping_exists, mapping_exists, False, "no module mapping is expected when no library is eligible")
        record(rows, "V13", scope, status["result_class"] == "no_library_with_at_least_K9_cells", status["result_class"], "no_library_with_at_least_K9_cells")
        return

    fit = read_tsv(folder / "nmf_fit_diagnostics.tsv")
    mapping = read_tsv(folder / "module_to_state_mapping.tsv.gz")
    top = read_tsv(folder / "module_top50_genes.tsv.gz")
    record(rows, "V11", scope, len(fit) == expected_fits, len(fit), expected_fits)
    record(rows, "V12", scope, len(mapping) == expected_modules, len(mapping), expected_modules)

    weight = ad.read_h5ad(folder / "nmf_module_weights.h5ad")
    x = as_dense(weight.X).astype(float)
    raw = as_dense(weight.layers["raw_nmf_weight"]).astype(float)
    max_raw = raw.max(axis=1)
    reconstructed = raw / max_raw[:, None]
    max_ratio_diff = float(np.max(np.abs(x - reconstructed)))
    record(rows, "V14", scope, weight.shape == (expected_modules, 24439), weight.shape, (expected_modules, 24439))
    record(rows, "V15", scope, float(x.min()) >= 0 and float(raw.min()) >= 0, "min_X={:.3g};min_raw={:.3g}".format(x.min(), raw.min()), "both >=0")
    record(rows, "V16", scope, np.allclose(x.max(axis=1), 1.0, atol=2e-6), "row_max_range={:.7g}..{:.7g}".format(x.max(axis=1).min(), x.max(axis=1).max()), "all 1")
    record(rows, "V17", scope, max_ratio_diff < 2e-6, "max_abs_diff={:.3g}".format(max_ratio_diff), "<2e-6")
    record(rows, "V18", scope, len(top) == expected_modules * TOP_N, len(top), expected_modules * TOP_N)

    # Independently recompute each stored top-50 list from X.
    # The runner uses AnnData/Seurat-safe unique var_names so duplicated mouse
    # symbols remain distinguishable (for example Fam220a and Fam220a.1).
    gene_names = weight.var_names.astype(str).to_numpy()
    expected_pairs = []
    for i, module_id in enumerate(weight.obs["module_id"].astype(str)):
        order = np.argsort(-x[i], kind="mergesort")[:TOP_N]
        expected_pairs.extend((module_id, rank, gene_names[j]) for rank, j in enumerate(order, 1))
    expected_top = pd.DataFrame(expected_pairs, columns=["module_id", "rank", "gene"])
    observed_top = top[["module_id", "rank", "gene"]].copy()
    observed_top["rank"] = observed_top["rank"].astype(int)
    top_equal = (
        observed_top["module_id"].astype(str).to_numpy().tolist()
        == expected_top["module_id"].astype(str).to_numpy().tolist()
        and observed_top["rank"].astype(int).to_numpy().tolist()
        == expected_top["rank"].astype(int).to_numpy().tolist()
        and observed_top["gene"].astype(str).to_numpy().tolist()
        == expected_top["gene"].astype(str).to_numpy().tolist()
    )
    record(rows, "V19", scope, top_equal, top_equal, True, "stable descending sort")

    # Independently reproduce default-HVG selection and the 10/150 weight-sum gate.
    graph = ad.AnnData(X=x.astype(np.float32), obs=weight.obs.copy(), var=weight.var.copy())
    sc.pp.highly_variable_genes(graph, subset=True)
    sums = np.asarray(graph.X.sum(axis=1)).ravel()
    observed_sums = pd.to_numeric(mapping["hvg_weight_sum"], errors="coerce").to_numpy()
    sum_diff = float(np.nanmax(np.abs(sums - observed_sums)))
    recomputed_low = (sums < LOW_SUM) | (sums > HIGH_SUM)
    observed_low = mapping["low_quality_module"].astype(str).str.lower().eq("true").to_numpy()
    record(rows, "V20", scope, sum_diff < 2e-4, "max_abs_diff={:.3g}".format(sum_diff), "<2e-4")
    record(rows, "V21", scope, np.array_equal(recomputed_low, observed_low), "kept={}".format(int((~recomputed_low).sum())), "exact Boolean match")

    result_class = str(status["result_class"])
    if result_class == "insufficient_modules_after_low_quality_filter":
        invariant = int((~recomputed_low).sum()) <= N_PCS
        detail = "quality_modules={}".format(int((~recomputed_low).sum()))
    elif result_class == "no_stage1_cluster_with_at_least_150_modules":
        labels = mapping.loc[~observed_low, "default_cluster_stage1"].astype(str)
        max_cluster = int(labels.value_counts().max()) if len(labels) else 0
        invariant = max_cluster < MIN_CLUSTER
        detail = "max_stage1_cluster={}".format(max_cluster)
    else:
        invariant = True
        detail = result_class
    record(rows, "V22", scope, invariant, detail, "matches exact template stopping rule")
    record(rows, "V23", scope, int(fit["convergence_warnings"].sum()) == 0, int(fit["convergence_warnings"].sum()), 0)
    record(rows, "V24", scope, int(status["figures"]) == 0, status["figures"], 0)


def representative_nmf_rerun(norm, rows):
    """Re-fit the main epithelial M10 K=5 program from normalized cells."""
    lineage = "Epithelial_malignant"
    sample_id = "M10"
    folder = LINEAGES / lineage
    mask = norm.obs["parent_cell_type"].astype(str).eq(lineage).to_numpy()
    # AnnData 0.7.8 raises on to_memory() when the parent is already in memory.
    lineage_data = norm[mask].copy()
    sc.pp.scale(lineage_data, max_value=10)
    values = as_dense(lineage_data.X).astype(np.float64, copy=False)
    values[values < 0] = 0
    sample_mask = lineage_data.obs["sample_id"].astype(str).eq(sample_id).to_numpy()
    model = NMF(n_components=5, max_iter=1500)
    model.fit(values[sample_mask])
    persisted = ad.read_h5ad(folder / "nmf_module_weights.h5ad")
    keep = persisted.obs["sample_id"].astype(str).eq(sample_id) & persisted.obs["k"].astype(int).eq(5)
    stored = as_dense(persisted[keep].layers["raw_nmf_weight"]).astype(float)
    diff = float(np.max(np.abs(model.components_ - stored)))
    record(rows, "V30", "Epithelial_malignant/M10/K5", diff < 2e-4, "max_abs_diff={:.3g}".format(diff), "<2e-4", "independent sklearn.NMF refit")


def main():
    rows = []
    norm = ad.read_h5ad(NORMALIZED)
    record(rows, "V00", "normalized_input", norm.shape == (46976, 24439), norm.shape, (46976, 24439))
    record(rows, "V02", "normalized_input", norm.obs["sample_id"].nunique() == 8, norm.obs["sample_id"].nunique(), 8)
    raw_normalization_spot_checks(norm, rows)

    summary = read_tsv(P05 / "lineage_run_summary.tsv")
    record(rows, "V03", "formal_summary", len(summary) == 13, len(summary), 13)
    record(rows, "V04", "formal_summary", int(summary["accepted_states"].sum()) == 0, int(summary["accepted_states"].sum()), 0, "strict Template-03 result, not absence of biological heterogeneity")
    for _, summary_row in summary.iterrows():
        verify_lineage(str(summary_row["parent_cell_type"]), summary_row, rows)
    representative_nmf_rerun(norm, rows)

    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "independent_verification.tsv", sep="\t", index=False)
    failures = audit.loc[audit["status"].eq("FAIL")]
    payload = {
        "phase_id": "P05",
        "status": "PASS" if failures.empty else "FAIL",
        "checks": int(len(audit)),
        "passed": int(audit["status"].eq("PASS").sum()),
        "failed": int(len(failures)),
        "lineages": int(len(summary)),
        "nmf_fits": int(summary["nmf_fits"].sum()),
        "modules": int(summary["modules"].sum()),
        "accepted_states": int(summary["accepted_states"].sum()),
        "interpretation_boundary": "No state met exact Template-03 recurrence/filter gates; this is not evidence of no biological treatment effect.",
    }
    (OUT / "independent_verification_summary.yaml").write_text(
        yaml.safe_dump(payload, allow_unicode=True, sort_keys=False), encoding="utf-8"
    )
    print(yaml.safe_dump(payload, allow_unicode=True, sort_keys=False))
    if not failures.empty:
        print(failures.to_string(index=False))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
