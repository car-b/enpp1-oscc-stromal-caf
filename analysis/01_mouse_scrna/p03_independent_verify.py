from __future__ import annotations

import os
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
import yaml
from scipy import sparse


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
RESULT_ROOT = PROJECT_ROOT / "计算分析结果_严格模板复现版"
P00_DIR = RESULT_ROOT / "P00_data_contract"
P01_DIR = RESULT_ROOT / "P01_mouse_qc_annotation"
P03_DIR = RESULT_ROOT / "P03_pseudobulk_factorial"

CONTRAST_ORDER = ["C1", "C2", "C3", "C4", "C5", "INT"]
DESIGN_COLUMNS = [
    "Intercept",
    "ENPP1_inhibition",
    "PD1_blockade",
    "ENPP1_inhibition:PD1_blockade",
]
EXPECTED_CONTRASTS = pd.DataFrame(
    {
        "Intercept": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        "ENPP1_inhibition": [1.0, 0.0, 1.0, 0.0, 1.0, 0.0],
        "PD1_blockade": [0.0, 1.0, 1.0, 1.0, 0.0, 0.0],
        "ENPP1_inhibition:PD1_blockade": [0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    },
    index=CONTRAST_ORDER,
)


def read_yaml(path: Path) -> dict[str, object]:
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def write_yaml(path: Path, payload: dict[str, object]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(payload, handle, allow_unicode=True, sort_keys=False)


def main() -> None:
    checks: list[dict[str, object]] = []

    def record(
        check_id: str,
        passed: bool,
        observed: object,
        expected: object,
        detail: str = "",
    ) -> None:
        checks.append(
            {
                "check_id": check_id,
                "status": "PASS" if bool(passed) else "FAIL",
                "observed": str(observed),
                "expected": str(expected),
                "detail": detail,
            }
        )

    p00_status = read_yaml(P00_DIR / "phase_status.yaml")
    p01_status = read_yaml(P01_DIR / "phase_status.yaml")
    record("upstream_P00_PASS", p00_status.get("status") == "PASS", p00_status.get("status"), "PASS")
    record("upstream_P01_PASS", p01_status.get("status") == "PASS", p01_status.get("status"), "PASS")

    p00_design = pd.read_csv(P00_DIR / "mouse_design_frozen.tsv", sep="\t")
    p00_design = p00_design.loc[
        p00_design["include_in_main_inference"].astype(str).str.lower() == "true"
    ].copy()
    p00_design["ENPP1_inhibition"] = p00_design["ENPP1_inhibition"].astype(int)
    p00_design["PD1_blockade"] = p00_design["PD1_blockade"].astype(int)
    p00_design["interaction_ENPP1xPD1"] = p00_design["interaction_ENPP1xPD1"].astype(int)
    sample_order = p00_design["library_id"].tolist()
    expected_design = pd.DataFrame(
        {
            "sample_id": sample_order,
            "Intercept": 1.0,
            "ENPP1_inhibition": p00_design["ENPP1_inhibition"].to_numpy(dtype=float),
            "PD1_blockade": p00_design["PD1_blockade"].to_numpy(dtype=float),
            "ENPP1_inhibition:PD1_blockade": p00_design[
                "interaction_ENPP1xPD1"
            ].to_numpy(dtype=float),
        }
    ).set_index("sample_id")
    record("frozen_sample_count", len(sample_order) == 8, len(sample_order), 8)
    record(
        "frozen_2x2_balance",
        p00_design.groupby(["ENPP1_inhibition", "PD1_blockade"], observed=True)
        .size()
        .tolist()
        == [2, 2, 2, 2],
        p00_design.groupby(["ENPP1_inhibition", "PD1_blockade"], observed=True)
        .size()
        .to_dict(),
        "2 libraries per arm",
    )

    metadata_df = pd.read_csv(P01_DIR / "cell_metadata.tsv.gz", sep="\t")
    feature_ledger = pd.read_csv(P01_DIR / "feature_ledger.tsv.gz", sep="\t")
    pseudobulk = ad.read_h5ad(P03_DIR / "pseudobulk_counts.h5ad")
    record("pseudobulk_shape", pseudobulk.shape == (104, 24439), pseudobulk.shape, (104, 24439))
    record("pseudobulk_sample_count", pseudobulk.obs["sample_id"].nunique() == 8, pseudobulk.obs["sample_id"].nunique(), 8)
    record(
        "pseudobulk_cell_type_count",
        pseudobulk.obs["parent_cell_type"].nunique() == 13,
        pseudobulk.obs["parent_cell_type"].nunique(),
        13,
    )
    record(
        "pseudobulk_key_unique",
        not pseudobulk.obs["pseudobulk_id"].duplicated().any(),
        pseudobulk.obs["pseudobulk_id"].nunique(),
        104,
    )
    record(
        "retained_cell_conservation",
        int(pseudobulk.obs["cell_count"].sum()) == len(metadata_df) == 46976,
        int(pseudobulk.obs["cell_count"].sum()),
        46976,
    )
    record(
        "feature_ledger_identity",
        pseudobulk.var_names.tolist() == feature_ledger["seurat_feature"].tolist(),
        pseudobulk.n_vars,
        "24,439 P01 feature-ledger genes in frozen order",
    )

    x_matrix = sparse.csr_matrix(pseudobulk.X)
    sum_layer = sparse.csr_matrix(pseudobulk.layers["sum"])
    matrix_difference = x_matrix - sum_layer
    record(
        "X_equals_scanpy_sum_layer",
        matrix_difference.nnz == 0,
        matrix_difference.nnz,
        0,
    )
    integer_counts = np.array_equal(x_matrix.data, x_matrix.data.astype(np.int64))
    record(
        "pseudobulk_raw_integer_nonnegative",
        integer_counts and (x_matrix.data >= 0).all(),
        f"integer={integer_counts}; min={x_matrix.data.min() if x_matrix.nnz else 0}",
        "integer=True; min>=0",
    )

    structural_zero_ids = sorted(
        pseudobulk.obs.loc[pseudobulk.obs["cell_count"] == 0, "pseudobulk_id"].astype(str)
    )
    expected_structural_zero_ids = sorted(
        ["M19__Mast", "M96__Mast", "M19__Perivascular"]
    )
    record(
        "structural_zero_rows_exact",
        structural_zero_ids == expected_structural_zero_ids,
        structural_zero_ids,
        expected_structural_zero_ids,
    )
    record(
        "zero_cells_equal_zero_umi",
        np.array_equal(
            pseudobulk.obs["cell_count"].to_numpy(dtype=int) == 0,
            pseudobulk.obs["total_umi"].to_numpy(dtype=np.int64) == 0,
        ),
        int((pseudobulk.obs["total_umi"] == 0).sum()),
        3,
    )
    record(
        "statistical_unit_library_or_pool",
        set(pseudobulk.obs["statistical_unit"].astype(str)) == {"library_or_pool"},
        sorted(set(pseudobulk.obs["statistical_unit"].astype(str))),
        ["library_or_pool"],
    )

    expected_cell_counts = (
        metadata_df.groupby(["sample_id", "parent_cell_type"], observed=True)
        .size()
        .reindex(
            pd.MultiIndex.from_frame(pseudobulk.obs[["sample_id", "parent_cell_type"]]),
            fill_value=0,
        )
        .to_numpy(dtype=int)
    )
    record(
        "cell_type_aggregation_recalculation",
        np.array_equal(expected_cell_counts, pseudobulk.obs["cell_count"].to_numpy(dtype=int)),
        int(np.max(np.abs(expected_cell_counts - pseudobulk.obs["cell_count"].to_numpy(dtype=int)))),
        0,
    )

    reconstruction = pd.read_csv(P03_DIR / "raw_reconstruction_checks.tsv", sep="\t")
    record(
        "raw_reconstruction_all_samples_PASS",
        len(reconstruction) == 8 and set(reconstruction["check"]) == {"PASS"},
        reconstruction["check"].value_counts().to_dict(),
        "8 PASS",
    )
    record(
        "raw_reconstruction_nCount_exact",
        reconstruction["max_abs_nCount_difference"].max() == 0,
        reconstruction["max_abs_nCount_difference"].max(),
        0,
    )
    record(
        "raw_to_retained_cell_totals",
        int(reconstruction["raw_cells"].sum()) == 71011
        and int(reconstruction["retained_cells"].sum()) == 46976,
        {
            "raw": int(reconstruction["raw_cells"].sum()),
            "retained": int(reconstruction["retained_cells"].sum()),
        },
        {"raw": 71011, "retained": 46976},
    )

    global_design = pd.read_csv(P03_DIR / "design_matrix.tsv", sep="\t").set_index("sample_id")
    global_design = global_design.loc[sample_order, DESIGN_COLUMNS].astype(float)
    record(
        "design_matches_P00_manual_recalculation",
        np.array_equal(global_design.to_numpy(), expected_design.to_numpy()),
        global_design.to_numpy().tolist(),
        expected_design.to_numpy().tolist(),
    )
    design_rank = int(np.linalg.matrix_rank(global_design.to_numpy(dtype=float)))
    record("design_full_rank", design_rank == 4, design_rank, 4)
    record(
        "residual_degrees_of_freedom",
        global_design.shape[0] - design_rank == 4,
        global_design.shape[0] - design_rank,
        4,
    )

    contrast_matrix = pd.read_csv(P03_DIR / "contrast_matrix.tsv", sep="\t").set_index("contrast")
    contrast_matrix = contrast_matrix.loc[CONTRAST_ORDER, DESIGN_COLUMNS].astype(float)
    max_contrast_difference = float(
        np.max(np.abs(contrast_matrix.to_numpy() - EXPECTED_CONTRASTS.to_numpy()))
    )
    record("contrast_matrix_exact", max_contrast_difference == 0.0, max_contrast_difference, 0.0)

    estimability = pd.read_csv(P03_DIR / "cell_type_estimability.tsv", sep="\t")
    eligible = sorted(estimability.loc[estimability["estimable"], "parent_cell_type"].astype(str))
    nonestimable = sorted(
        estimability.loc[~estimability["estimable"], "parent_cell_type"].astype(str)
    )
    expected_nonestimable = ["Mast", "Perivascular"]
    record("estimable_lineage_count", len(eligible) == 11, len(eligible), 11)
    record(
        "nonestimable_lineages_exact",
        nonestimable == expected_nonestimable,
        nonestimable,
        expected_nonestimable,
    )
    record(
        "nonestimable_models_not_fabricated",
        not (P03_DIR / "models" / "Mast").exists()
        and not (P03_DIR / "models" / "Perivascular").exists(),
        "model directories absent",
        "model directories absent",
    )

    model_summary = pd.read_csv(P03_DIR / "model_run_summary.tsv", sep="\t")
    record(
        "model_summary_all_PASS",
        len(model_summary) == 11 and set(model_summary["status"]) == {"PASS"},
        model_summary["status"].value_counts().to_dict(),
        "11 PASS",
    )
    record(
        "all_model_designs_rank4_df4",
        (model_summary["design_rank"] == 4).all()
        and (model_summary["residual_degrees_of_freedom"] == 4).all(),
        {
            "ranks": sorted(model_summary["design_rank"].unique().tolist()),
            "dfs": sorted(model_summary["residual_degrees_of_freedom"].unique().tolist()),
        },
        {"ranks": [4], "dfs": [4]},
    )

    total_result_rows = 0
    total_modeled_genes = 0
    max_effect_difference = 0.0
    max_int_identity_difference = 0.0
    model_failures: list[str] = []
    required_result_columns = {
        "parent_cell_type",
        "variable",
        "feature_id",
        "feature_symbol",
        "baseMean",
        "log_fc",
        "lfcSE",
        "stat",
        "p_value",
        "adj_p_value",
        "contrast",
    }

    for cell_type in eligible:
        model_dir = P03_DIR / "models" / cell_type
        try:
            results = pd.read_csv(model_dir / "contrast_results.tsv.gz", sep="\t")
            coefficients = pd.read_csv(model_dir / "model_coefficients_log2.tsv.gz", sep="\t")
            input_counts = pd.read_csv(model_dir / "model_input_counts.tsv.gz", sep="\t", index_col=0)
            local_design = pd.read_csv(model_dir / "design_matrix.tsv", sep="\t").set_index("sample_id")
            local_contrasts = pd.read_csv(model_dir / "contrast_matrix.tsv", sep="\t").set_index("contrast")
            run_metadata = read_yaml(model_dir / "run_metadata.yaml")

            n_genes = len(coefficients)
            total_modeled_genes += n_genes
            total_result_rows += len(results)
            if set(results.columns).issuperset(required_result_columns) is False:
                raise RuntimeError("required result columns missing")
            if len(results) != n_genes * 6:
                raise RuntimeError(f"result rows {len(results)} != {n_genes * 6}")
            if results[["variable", "contrast"]].duplicated().any():
                raise RuntimeError("duplicate gene × contrast result keys")
            if set(results["contrast"]) != set(CONTRAST_ORDER):
                raise RuntimeError("contrast set drift")
            if input_counts.shape != (8, n_genes):
                raise RuntimeError(f"model input shape drift: {input_counts.shape}")
            if not np.array_equal(input_counts.to_numpy(), input_counts.to_numpy(dtype=np.int64)):
                raise RuntimeError("model input counts are not integer")
            if (input_counts.to_numpy(dtype=np.int64) < 0).any():
                raise RuntimeError("model input counts are negative")
            if not np.array_equal(
                local_design.loc[sample_order, DESIGN_COLUMNS].to_numpy(dtype=float),
                global_design.to_numpy(dtype=float),
            ):
                raise RuntimeError("local design differs from frozen global design")
            if not np.array_equal(
                local_contrasts.loc[CONTRAST_ORDER, DESIGN_COLUMNS].to_numpy(dtype=float),
                contrast_matrix.to_numpy(dtype=float),
            ):
                raise RuntimeError("local contrast matrix differs from frozen global matrix")
            if run_metadata.get("status") != "PASS":
                raise RuntimeError("run metadata is not PASS")

            coefficient_matrix = coefficients.set_index("variable")[DESIGN_COLUMNS].astype(float)
            recalculated_parts = []
            for contrast in CONTRAST_ORDER:
                recalculated_parts.append(
                    pd.DataFrame(
                        {
                            "variable": coefficient_matrix.index,
                            "contrast": contrast,
                            "recalculated": coefficient_matrix.to_numpy(dtype=float)
                            @ contrast_matrix.loc[contrast].to_numpy(dtype=float),
                        }
                    )
                )
            recalculated = pd.concat(recalculated_parts, ignore_index=True)
            compared = recalculated.merge(
                results[["variable", "contrast", "log_fc"]],
                on=["variable", "contrast"],
                how="left",
                validate="one_to_one",
            )
            finite = np.isfinite(compared["recalculated"]) & np.isfinite(compared["log_fc"])
            finite_difference = np.abs(
                compared.loc[finite, "recalculated"] - compared.loc[finite, "log_fc"]
            )
            lineage_effect_difference = (
                float(finite_difference.max()) if not finite_difference.empty else 0.0
            )
            max_effect_difference = max(max_effect_difference, lineage_effect_difference)
            if lineage_effect_difference > 1e-10:
                raise RuntimeError(
                    f"coefficient effect mismatch {lineage_effect_difference} > 1e-10"
                )

            effect_wide = results.pivot(index="variable", columns="contrast", values="log_fc")
            identity_differences = pd.concat(
                [
                    (effect_wide["INT"] - (effect_wide["C3"] - effect_wide["C1"] - effect_wide["C2"])).abs(),
                    (effect_wide["INT"] - (effect_wide["C4"] - effect_wide["C2"])).abs(),
                    (effect_wide["INT"] - (effect_wide["C5"] - effect_wide["C1"])).abs(),
                ],
                axis=1,
            ).to_numpy(dtype=float)
            lineage_int_difference = (
                float(np.nanmax(identity_differences))
                if np.isfinite(identity_differences).any()
                else 0.0
            )
            max_int_identity_difference = max(max_int_identity_difference, lineage_int_difference)
            if lineage_int_difference > 1e-10:
                raise RuntimeError(f"INT identity mismatch {lineage_int_difference} > 1e-10")

            p_values = results["p_value"].dropna()
            adjusted_p_values = results["adj_p_value"].dropna()
            if not p_values.between(0, 1).all() or not adjusted_p_values.between(0, 1).all():
                raise RuntimeError("p or adjusted p outside [0,1]")
        except Exception as exc:
            model_failures.append(f"{cell_type}: {type(exc).__name__}: {exc}")

    record(
        "all_lineage_output_contracts",
        not model_failures,
        model_failures if model_failures else "11/11 lineage contracts PASS",
        "11/11 lineage contracts PASS",
    )
    record(
        "coefficient_effect_independent_recalculation",
        max_effect_difference <= 1e-10,
        max_effect_difference,
        "<=1e-10",
    )
    record(
        "INT_three_way_identity_recalculation",
        max_int_identity_difference <= 1e-10,
        max_int_identity_difference,
        "<=1e-10",
        "INT=C3-C1-C2=C4-C2=C5-C1",
    )
    record(
        "result_row_total",
        total_result_rows == total_modeled_genes * 6,
        total_result_rows,
        total_modeled_genes * 6,
    )

    versions = pd.read_csv(P03_DIR / "package_versions.tsv", sep="\t").set_index("package")["version"]
    expected_versions = {
        "pertpy": "0.10.0",
        "pydeseq2": "0.5.4",
        "formulaic": "1.2.2",
        "formulaic-contrasts": "1.0.0",
        "flax": "0.12.8",
        "orbax-checkpoint": "0.11.28",
    }
    observed_versions = {package: str(versions.loc[package]) for package in expected_versions}
    record(
        "frozen_package_versions",
        observed_versions == expected_versions,
        observed_versions,
        expected_versions,
    )

    parameters = pd.read_csv(P03_DIR / "p03_frozen_parameters.tsv", sep="\t").set_index("parameter")["value"]
    record(
        "controlled_workers_and_no_pseudocount",
        parameters["fit_n_cpus"] == "1"
        and parameters["contrast_n_cpus"] == "1"
        and parameters["pseudocount"] == "none",
        {
            "fit_n_cpus": parameters["fit_n_cpus"],
            "contrast_n_cpus": parameters["contrast_n_cpus"],
            "pseudocount": parameters["pseudocount"],
        },
        {"fit_n_cpus": "1", "contrast_n_cpus": "1", "pseudocount": "none"},
    )
    record(
        "no_template_external_LOSO",
        parameters["LOSO"] == "not_run_out_of_scope",
        parameters["LOSO"],
        "not_run_out_of_scope",
    )

    forbidden_extensions = {".png", ".pdf", ".svg", ".jpg", ".jpeg", ".tif", ".tiff"}
    figure_files = [
        str(path.relative_to(P03_DIR))
        for path in P03_DIR.rglob("*")
        if path.is_file() and path.suffix.lower() in forbidden_extensions
    ]
    record("no_figures", not figure_files, figure_files, [])

    main_status = read_yaml(P03_DIR / "main_run_status.yaml")
    boundary = str(main_status.get("inference_boundary", ""))
    record(
        "synergy_scope_guard_present",
        "not synergy unless INT itself is supported" in boundary,
        boundary,
        "combination effect alone is not synergy; INT required",
    )

    checks_frame = pd.DataFrame(checks)
    failed_checks = checks_frame.loc[checks_frame["status"] != "PASS", "check_id"].tolist()
    final_status = "PASS" if not failed_checks else "FAIL"
    checks_frame.to_csv(P03_DIR / "independent_verification.tsv", sep="\t", index=False)

    warning_lineages = model_summary.loc[
        model_summary["warning_count"] > 0, "parent_cell_type"
    ].astype(str).tolist()
    verification_summary = {
        "phase_id": "P03",
        "status": final_status,
        "verification_checks": int(len(checks_frame)),
        "checks_passed": int((checks_frame["status"] == "PASS").sum()),
        "checks_failed": int((checks_frame["status"] != "PASS").sum()),
        "failed_checks": failed_checks,
        "pseudobulk_rows": int(pseudobulk.n_obs),
        "modeled_parent_cell_types": len(eligible),
        "nonestimable_parent_cell_types": nonestimable,
        "modeled_gene_lineage_pairs": int(total_modeled_genes),
        "contrast_result_rows": int(total_result_rows),
        "max_abs_coefficient_effect_difference": float(max_effect_difference),
        "max_abs_INT_identity_difference": float(max_int_identity_difference),
        "backend_warning_lineages": warning_lineages,
        "backend_warning_action": "preserved; package automatic mean-based dispersion trend fallback",
        "figures": "none",
    }
    write_yaml(P03_DIR / "independent_verification_summary.yaml", verification_summary)

    summary_lines = [
        "# P03 计算与独立验收摘要",
        "",
        f"- 最终状态：**{final_status}**",
        f"- 独立检查：{verification_summary['checks_passed']}/{verification_summary['verification_checks']} PASS",
        f"- pseudobulk：104 rows（8 文库/混样池 × 13 父细胞类型）× 24,439 genes",
        f"- 正式模型：{len(eligible)} 个可估计父谱系；每个模型 8 文库、design rank=4、residual df=4",
        f"- 不可估计：{', '.join(nonestimable)}（存在结构零文库；未加伪计数、未伪造模型）",
        f"- 模型基因-谱系对：{total_modeled_genes:,}；C1–C5/INT 结果行：{total_result_rows:,}",
        f"- 系数→contrast 最大绝对回算差：{max_effect_difference:.3e}",
        f"- INT 三式最大绝对回算差：{max_int_identity_difference:.3e}",
        f"- backend 自动 dispersion-trend fallback 谱系：{', '.join(warning_lineages)}；原 warning 已留档",
        "- 图件：无（按 P03 规格只输出数值对象）",
        "",
        "## 推断边界",
        "",
        "每臂 n=2，统计单位为文库/混样池；INT 只描述该层面的非加和。联合组效应较大但 INT 本身不支持时，不称为协同。P03 本阶段不作生物学结论筛选或作图。",
        "",
        "## 关键产物",
        "",
        "- `pseudobulk_counts.h5ad` / `pseudobulk_counts.tsv.gz`",
        "- `design_matrix.tsv` / `contrast_matrix.tsv`",
        "- `cell_type_estimability.tsv` / `model_output_manifest.tsv`",
        "- `models/<parent_cell_type>/contrast_results.tsv.gz`",
        "- `models/<parent_cell_type>/model_coefficients_log2.tsv.gz`",
        "- `independent_verification.tsv` / `independent_verification_summary.yaml`",
    ]
    (P03_DIR / "P03_summary.md").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
    write_yaml(
        P03_DIR / "phase_status.yaml",
        {
            "phase_id": "P03",
            "name": "pseudobulk_factorial",
            "status": final_status,
            "completed_at": pd.Timestamp.now(tz="Pacific/Honolulu").isoformat(),
            "current_stage": "complete" if final_status == "PASS" else "verification_failed",
            "depends_on": {"P00": "PASS", "P01": "PASS"},
            "environment": {
                "name": "enpp1_pertpy010",
                "preflight": "PASS",
                "pertpy": "0.10.0",
                "pydeseq2": "0.5.4",
                "formulaic": "1.2.2",
            },
            "formal_run": {
                "pseudobulk_rows": int(pseudobulk.n_obs),
                "parent_cell_types": int(pseudobulk.obs["parent_cell_type"].nunique()),
                "models_fit": len(eligible),
                "models_not_estimable": len(nonestimable),
                "contrasts_per_model": 6,
                "contrast_result_rows": int(total_result_rows),
            },
            "acceptance": {
                "real_library_or_pool_units": "PASS",
                "full_rank_design": "PASS" if design_rank == 4 else "FAIL",
                "independent_INT_recalculation": (
                    "PASS" if max_int_identity_difference <= 1e-10 else "FAIL"
                ),
                "independent_verification": final_status,
                "no_figures": "PASS" if not figure_files else "FAIL",
            },
            "scope_guards": {
                "pseudocount": "none",
                "LOSO": "not_run_out_of_scope",
                "synergy": "requires_supported_INT_not_combination_magnitude",
                "statistical_unit": "library_or_pool",
                "figures": "none",
            },
        },
    )
    print(f"P03_INDEPENDENT_VERIFICATION_{final_status}")
    print(f"checks={verification_summary['checks_passed']}/{verification_summary['verification_checks']}")
    print(f"models={len(eligible)}; result_rows={total_result_rows}")
    if failed_checks:
        raise SystemExit(f"Independent verification failed: {failed_checks}")


if __name__ == "__main__":
    main()
