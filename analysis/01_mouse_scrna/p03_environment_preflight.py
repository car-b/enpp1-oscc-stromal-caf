from __future__ import annotations

import importlib.metadata as metadata
import os
import platform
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
from scipy import sparse


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
REPORT_PATH = (
    PROJECT_ROOT
    / "计算分析计划_严格模板复现版"
    / "environment"
    / "p03_pertpy010_preflight.md"
)


def package_version(distribution: str) -> str:
    return metadata.version(distribution)


def main() -> None:
    rng = np.random.default_rng(20260809)
    samples = ["C1", "C2", "E1", "E2", "P1", "P2", "B1", "B2"]
    design = pd.DataFrame(
        {
            "sample_id": samples,
            "ENPP1_inhibition": [0, 0, 1, 1, 0, 0, 1, 1],
            "PD1_blockade": [0, 0, 0, 0, 1, 1, 1, 1],
        }
    ).set_index("sample_id")

    n_genes = 30
    obs_rows: list[dict[str, object]] = []
    cell_counts: list[np.ndarray] = []
    baseline = np.linspace(35.0, 120.0, n_genes)
    for sample_id, row in design.iterrows():
        for cell_i in range(2):
            interaction = int(row["ENPP1_inhibition"] * row["PD1_blockade"])
            multiplier = (
                1.0
                + 0.12 * int(row["ENPP1_inhibition"])
                + 0.09 * int(row["PD1_blockade"])
                + 0.06 * interaction
            )
            cell_counts.append(rng.poisson(baseline * multiplier).astype(np.int64))
            obs_rows.append(
                {
                    "cell_id": f"{sample_id}__cell{cell_i + 1}",
                    "sample_id": sample_id,
                    "parent_cell_type": "technical_smoke",
                    "ENPP1_inhibition": int(row["ENPP1_inhibition"]),
                    "PD1_blockade": int(row["PD1_blockade"]),
                }
            )

    obs = pd.DataFrame(obs_rows).set_index("cell_id")
    var = pd.DataFrame(index=[f"gene_{i + 1:02d}" for i in range(n_genes)])
    adata = ad.AnnData(X=np.vstack(cell_counts), obs=obs, var=var)
    pseudobulk = sc.get.aggregate(
        adata,
        by=["sample_id", "parent_cell_type"],
        func="sum",
    )
    pseudobulk.obs = pseudobulk.obs.join(design, on="sample_id", validate="many_to_one")
    aggregate_sum = pseudobulk.layers["sum"]
    pseudobulk.X = (
        aggregate_sum.toarray() if sparse.issparse(aggregate_sum) else np.asarray(aggregate_sum)
    ).astype(np.int64, copy=False)

    formula = "~ ENPP1_inhibition + PD1_blockade + ENPP1_inhibition:PD1_blockade"
    model = pt.tl.PyDESeq2(pseudobulk, design=formula)
    matrix = np.asarray(model.design, dtype=float)
    rank = int(np.linalg.matrix_rank(matrix))
    if matrix.shape != (8, 4) or rank != 4:
        raise RuntimeError(f"Unexpected design shape/rank: {matrix.shape}, rank={rank}")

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
    expected = {
        "C1": np.array([0.0, 1.0, 0.0, 0.0]),
        "C2": np.array([0.0, 0.0, 1.0, 0.0]),
        "C3": np.array([0.0, 1.0, 1.0, 1.0]),
        "C4": np.array([0.0, 0.0, 1.0, 1.0]),
        "C5": np.array([0.0, 1.0, 0.0, 1.0]),
        "INT": np.array([0.0, 0.0, 0.0, 1.0]),
    }
    for name, vector in contrasts.items():
        if not np.array_equal(vector, expected[name]):
            raise RuntimeError(f"Contrast {name} mismatch: {vector} != {expected[name]}")

    model.fit(n_cpus=1, quiet=True)
    results = model.test_contrasts(contrasts, quiet=True, n_cpus=1)
    required_columns = {
        "variable",
        "baseMean",
        "log_fc",
        "lfcSE",
        "stat",
        "p_value",
        "adj_p_value",
        "contrast",
    }
    missing = required_columns.difference(results.columns)
    if missing:
        raise RuntimeError(f"PyDESeq2 result columns missing: {sorted(missing)}")
    if len(results) != n_genes * len(contrasts):
        raise RuntimeError(f"Unexpected result row count: {len(results)}")

    versions = {
        "Python": platform.python_version(),
        "pertpy": package_version("pertpy"),
        "scanpy": package_version("scanpy"),
        "anndata": package_version("anndata"),
        "pydeseq2": package_version("pydeseq2"),
        "formulaic": package_version("formulaic"),
        "formulaic-contrasts": package_version("formulaic-contrasts"),
        "flax": package_version("flax"),
        "orbax-checkpoint": package_version("orbax-checkpoint"),
    }
    expected_versions = {
        "pertpy": "0.10.0",
        "pydeseq2": "0.5.4",
        "formulaic": "1.2.2",
        "formulaic-contrasts": "1.0.0",
        "flax": "0.12.8",
        "orbax-checkpoint": "0.11.28",
    }
    for package, expected_version in expected_versions.items():
        if versions[package] != expected_version:
            raise RuntimeError(
                f"Version mismatch for {package}: {versions[package]} != {expected_version}"
            )

    REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    report = [
        "# P03 独立环境与真实函数 preflight",
        "",
        "- 状态：PASS",
        "- 环境：`enpp1_pertpy010`（复用既有隔离环境；本轮未安装、未升级任何包）",
        "- 受控 worker：`n_cpus=1`",
        f"- `scanpy.get.aggregate`：PASS（{adata.n_obs} cells → {pseudobulk.n_obs} pseudobulks × {pseudobulk.n_vars} genes）",
        f"- Formulaic 设计：PASS（shape={matrix.shape}，rank={rank}）",
        "- `PyDESeq2.fit`：PASS",
        f"- `PyDESeq2.test_contrasts`：PASS（{len(results)} rows；C1–C5/INT）",
        "- 独立对比向量核对：PASS",
        "",
        "## 冻结版本",
        "",
        "| package | version |",
        "|---|---:|",
    ]
    report.extend(f"| {package} | {version} |" for package, version in versions.items())
    report.extend(
        [
            "",
            "## 冻结设计列与对比",
            "",
            f"设计列：`{list(model.design.columns)}`",
            "",
            "| contrast | vector |",
            "|---|---|",
        ]
    )
    report.extend(
        f"| {name} | `{np.asarray(vector, dtype=float).tolist()}` |"
        for name, vector in contrasts.items()
    )
    REPORT_PATH.write_text("\n".join(report) + "\n", encoding="utf-8")

    print("P03_ENVIRONMENT_PREFLIGHT_PASS")
    print(f"report={REPORT_PATH}")
    print(f"design_shape={matrix.shape}; rank={rank}")
    print(f"result_rows={len(results)}")


if __name__ == "__main__":
    main()
