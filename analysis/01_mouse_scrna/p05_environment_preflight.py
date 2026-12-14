from __future__ import print_function

import hashlib
import importlib.metadata as metadata
import json
import os
import platform
import subprocess
import sys
import tarfile
import warnings
from pathlib import Path

for variable in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[variable] = "1"

import anndata as ad
import igraph
import leidenalg
import numpy as np
import pandas as pd
import scanpy as sc
import scipy
import sklearn
import yaml
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
PLAN_ROOT = PROJECT_ROOT / "计算分析计划_严格模板复现版"
RESULT_ROOT = PROJECT_ROOT / "计算分析结果_严格模板复现版"
P01_DIR = RESULT_ROOT / "P01_mouse_qc_annotation"
RAW_ROOT = PROJECT_ROOT / "原始数据" / "mouse_scrna_10x_matrices"
PUBLIC_ARCHIVE = PROJECT_ROOT / "公共数据" / "02_ecosystem_Zenodo10651059" / "analysis_codes.tar"
OUT_DIR = RESULT_ROOT / "P05_nmf_states" / "_preflight"

EXPECTED = {
    "Python": "3.8",
    "numpy": "1.21.6",
    "scipy": "1.7.3",
    "pandas": "1.3.5",
    "scikit-learn": "1.0.2",
    "anndata": "0.7.8",
    "scanpy": "1.8.2",
    "python-igraph": "0.9.11",
    "leidenalg": "0.8.10",
}

ARCHIVE_SHA256 = "A3FA44C0ECA5B672EC756C362D253A2523FDAFEECD99800E1874340C272AF8D2"
MEMBER_SHA256 = {
    "analysis_codes/Step1.NMF_processing.py": "E124732CC010E3E1B5A2400ECDBFF62E0448645F0CF4156D1F01116A42A7D702",
    "analysis_codes/Step2.NMF_module_visualization.ipynb": "347DDFEEA9BD7546198F2A9848E1C7379D7F23D2DAAB39ED8D4322C6BD3A291C",
}


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def package_versions():
    values = {
        "Python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "pandas": pd.__version__,
        "scikit-learn": sklearn.__version__,
        "anndata": ad.__version__,
        "scanpy": sc.__version__,
        "python-igraph": igraph.__version__,
        "leidenalg": metadata.version("leidenalg"),
    }
    return values


def verify_author_code():
    if not PUBLIC_ARCHIVE.exists():
        raise RuntimeError("Template 03 author-code archive is missing")
    observed_archive = sha256_file(PUBLIC_ARCHIVE)
    if observed_archive != ARCHIVE_SHA256:
        raise RuntimeError("Template author-code archive SHA256 drifted")
    rows = []
    with tarfile.open(str(PUBLIC_ARCHIVE), "r") as archive:
        for member, expected_hash in MEMBER_SHA256.items():
            handle = archive.extractfile(member)
            if handle is None:
                raise RuntimeError("Author-code member missing: {}".format(member))
            payload = handle.read()
            observed_hash = hashlib.sha256(payload).hexdigest().upper()
            if observed_hash != expected_hash:
                raise RuntimeError("Author-code member SHA256 drifted: {}".format(member))
            rows.append(
                {
                    "archive": str(PUBLIC_ARCHIVE),
                    "archive_sha256": observed_archive,
                    "member": member,
                    "member_bytes": len(payload),
                    "member_sha256": observed_hash,
                    "check": "PASS",
                }
            )
    return pd.DataFrame(rows)


def real_data_micro_call():
    metadata_df = pd.read_csv(P01_DIR / "cell_metadata.tsv.gz", sep="\t")
    feature_ledger = pd.read_csv(P01_DIR / "feature_ledger.tsv.gz", sep="\t", dtype=str)
    sample_id = "M10"
    lineage = "Epithelial_malignant"
    selected = metadata_df.loc[
        (metadata_df["sample_id"] == sample_id)
        & (metadata_df["parent_cell_type"] == lineage),
        "cell_id",
    ].head(240)
    if selected.shape[0] != 240:
        raise RuntimeError("Real-data preflight did not obtain 240 target cells")
    raw = sc.read_10x_mtx(
        str(RAW_ROOT / sample_id),
        var_names="gene_ids",
        make_unique=False,
        cache=False,
    )
    barcodes = selected.str.replace(sample_id + "__", "", regex=False)
    genes = feature_ledger["feature_id"].head(600).tolist()
    raw = raw[barcodes.tolist(), genes].copy()
    raw.var_names = feature_ledger["seurat_feature"].head(600).tolist()
    raw.obs_names = selected.tolist()
    sc.pp.normalize_total(raw, target_sum=10000)
    sc.pp.log1p(raw)
    scaled = raw.copy()
    sc.pp.scale(scaled, max_value=10)
    matrix = np.asarray(scaled.X, dtype=np.float64)
    matrix[matrix < 0] = 0
    if matrix.shape != (240, 600) or float(matrix.min()) < 0:
        raise RuntimeError("Real-data scaled matrix contract failed")

    fit_rows = []
    component_rows = []
    for k in range(5, 10):
        model = NMF(n_components=k, max_iter=1500)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            w = model.fit_transform(matrix)
        h = model.components_
        if w.shape != (240, k) or h.shape != (k, 600):
            raise RuntimeError("NMF shape contract failed for K={}".format(k))
        if not np.isfinite(w).all() or not np.isfinite(h).all() or min(w.min(), h.min()) < 0:
            raise RuntimeError("NMF nonnegative finite contract failed for K={}".format(k))
        max_values = h.max(axis=1)
        if (max_values <= 0).any():
            raise RuntimeError("NMF emitted an all-zero component for K={}".format(k))
        normalized = h / max_values[:, None]
        component_rows.append(normalized)
        fit_rows.append(
            {
                "sample_id": sample_id,
                "parent_cell_type": lineage,
                "k": k,
                "cells": matrix.shape[0],
                "genes": matrix.shape[1],
                "n_iter": int(model.n_iter_),
                "reconstruction_error": float(model.reconstruction_err_),
                "convergence_warnings": sum(
                    issubclass(item.category, ConvergenceWarning) for item in caught
                ),
                "check": "PASS",
            }
        )

    modules = np.vstack(component_rows).astype(np.float32)
    # Exercise the author-code module graph on a large enough synthetic recurrence set.
    replicated = np.vstack(
        [np.maximum(modules + (replicate * 1e-5), 0) for replicate in range(7)]
    )
    module_adata = ad.AnnData(
        X=replicated,
        obs=pd.DataFrame(index=["module_{}".format(i) for i in range(replicated.shape[0])]),
        var=pd.DataFrame(index=raw.var_names.copy()),
    )
    module_adata.raw = module_adata.copy()
    sc.pp.highly_variable_genes(module_adata, subset=True)
    if module_adata.n_vars <= 50:
        raise RuntimeError("HVG selection returned too few genes for the 50-PC graph")
    sc.pp.pca(module_adata, n_comps=50)
    sc.pp.neighbors(module_adata, n_neighbors=50)
    sc.tl.umap(module_adata)
    sc.tl.leiden(module_adata, key_added="leiden_default")
    sc.tl.leiden(module_adata, resolution=0.5, key_added="leiden_final")

    score_adata = raw.copy()
    state_genes = raw.var_names[:50].tolist()
    sc.tl.score_genes(score_adata, state_genes, score_name="state_score", random_state=0)
    if not np.isfinite(score_adata.obs["state_score"].to_numpy()).all():
        raise RuntimeError("scanpy.tl.score_genes returned non-finite values")

    return pd.DataFrame(fit_rows), {
        "real_cells": int(raw.n_obs),
        "real_genes": int(raw.n_vars),
        "nmf_fits": len(fit_rows),
        "nmf_modules": int(modules.shape[0]),
        "graph_modules": int(module_adata.n_obs),
        "graph_hvgs": int(module_adata.n_vars),
        "default_leiden_clusters": int(module_adata.obs["leiden_default"].nunique()),
        "final_leiden_clusters": int(module_adata.obs["leiden_final"].nunique()),
        "score_genes_cells": int(score_adata.obs["state_score"].notna().sum()),
    }


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    versions = package_versions()
    version_rows = []
    for package, expected in EXPECTED.items():
        observed = versions[package]
        passed = observed == expected if package != "Python" else observed.startswith(expected + ".")
        version_rows.append(
            {
                "package": package,
                "expected": expected,
                "observed": observed,
                "check": "PASS" if passed else "FAIL",
            }
        )
    version_frame = pd.DataFrame(version_rows)
    if (version_frame["check"] != "PASS").any():
        raise RuntimeError("Package version gate failed")

    pip_check = subprocess.run(
        [sys.executable, "-m", "pip", "check"],
        check=False,
        capture_output=True,
        text=True,
    )
    if pip_check.returncode != 0:
        raise RuntimeError("pip check failed: {}".format(pip_check.stdout + pip_check.stderr))

    source_frame = verify_author_code()
    fit_frame, micro = real_data_micro_call()
    version_frame.to_csv(OUT_DIR / "package_version_checks.tsv", sep="\t", index=False)
    source_frame.to_csv(OUT_DIR / "template_source_checks.tsv", sep="\t", index=False)
    fit_frame.to_csv(OUT_DIR / "real_data_nmf_calls.tsv", sep="\t", index=False)
    (OUT_DIR / "pip_check.txt").write_text(
        (pip_check.stdout + pip_check.stderr).strip() + "\n", encoding="utf-8"
    )
    payload = {
        "phase_id": "P05",
        "environment": "py_scanpy_atlas",
        "status": "PASS",
        "package_checks": "{}/{}".format(
            int((version_frame["check"] == "PASS").sum()), version_frame.shape[0]
        ),
        "pip_check": "PASS",
        "template_archive_sha256": ARCHIVE_SHA256,
        "template_members": int(source_frame.shape[0]),
        "real_method_micro_call": "PASS",
        "micro_call": micro,
        "figures_written": 0,
    }
    with (OUT_DIR / "preflight_status.yaml").open("w", encoding="utf-8") as handle:
        yaml.safe_dump(payload, handle, allow_unicode=True, sort_keys=False)
    print(json.dumps(payload, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
