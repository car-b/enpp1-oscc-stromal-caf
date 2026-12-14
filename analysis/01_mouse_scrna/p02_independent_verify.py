#!/usr/bin/env python
"""Independent deterministic and artifact-level verification for P02."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml


ROOT = Path.cwd().resolve()
RESULTS = ROOT / "计算分析结果_严格模板复现版"
P00 = RESULTS / "P00_data_contract"
P01 = RESULTS / "P01_mouse_qc_annotation"
OUT = RESULTS / "P02_composition"
MODELS = OUT / "models"

GROUP_CONTROL = "Control"
GROUP_ENPP1 = "PC-1/ENPP1 inhibitor"
GROUP_PD1 = "anti-PD-1"
GROUP_COMBINATION = "Combination"
EXPECTED_CONTRASTS = ["C1", "C2", "C3", "C4", "C5", "INT"]
FORMULA = "C(condition, Treatment('reference'))"


checks: list[dict[str, Any]] = []


def add_check(check_id: str, passed: bool, observed: Any, expected: Any) -> None:
    checks.append({
        "check_id": check_id,
        "status": "PASS" if bool(passed) else "FAIL",
        "observed": str(observed),
        "expected": str(expected),
    })


def load_yaml(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def write_yaml(path: Path, payload: dict[str, Any]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        yaml.safe_dump(payload, handle, allow_unicode=True, sort_keys=False)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_matrix(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t")
    return frame.set_index("sample_id")


def sign_direction(values: pd.Series) -> pd.Series:
    return values.map(lambda x: "increase" if x > 0 else ("decrease" if x < 0 else "no_change"))


def main() -> None:
    p00_status = load_yaml(P00 / "phase_status.yaml")
    p01_status = load_yaml(P01 / "phase_status.yaml")
    main_status = load_yaml(OUT / "main_run_status.yaml")
    add_check("P02-IV-01_p00_pass", str(p00_status.get("status")).upper() == "PASS",
              p00_status.get("status"), "PASS")
    add_check("P02-IV-02_p01_pass", str(p01_status.get("status")).upper() == "PASS",
              p01_status.get("status"), "PASS")
    add_check("P02-IV-03_main_run_pass", main_status.get("status") == "MAIN_RUN_PASS",
              main_status.get("status"), "MAIN_RUN_PASS")

    meta = pd.read_csv(
        P01 / "cell_metadata.tsv.gz", sep="\t",
        usecols=["cell_id", "sample_id", "parent_cell_type", "nested_state"],
    )
    design_all = pd.read_csv(P00 / "mouse_design_frozen.tsv", sep="\t")
    design = design_all.loc[design_all["include_in_main_inference"].astype(str).str.upper() == "TRUE"].copy()
    hierarchy = pd.read_csv(P01 / "parent_nested_hierarchy.tsv", sep="\t")
    sample_ids = design["library_id"].tolist()
    main_categories = hierarchy["parent_cell_type"].drop_duplicates().tolist()
    nested_categories = hierarchy["nested_state"].tolist()

    expected_samples = ["M10", "M18", "M19", "M2", "M6", "M8_9", "M93_81", "M96"]
    add_check("P02-IV-04_frozen_sample_order", sample_ids == expected_samples, sample_ids, expected_samples)
    add_check("P02-IV-05_four_arm_balance",
              sorted(design["treatment_label"].value_counts().tolist()) == [2, 2, 2, 2],
              design["treatment_label"].value_counts().to_dict(), "2 units in each of 4 arms")
    add_check("P02-IV-06_statistical_unit",
              set(design["statistical_unit"]) == {"library_or_pool"},
              set(design["statistical_unit"]), {"library_or_pool"})
    add_check("P02-IV-07_cell_ids_unique", meta["cell_id"].is_unique,
              meta["cell_id"].nunique(), len(meta))
    add_check("P02-IV-08_p01_cell_total", len(meta) == 46976, len(meta), 46976)

    recomputed_main = pd.crosstab(meta["sample_id"], meta["parent_cell_type"])
    recomputed_main = recomputed_main.reindex(index=sample_ids, columns=main_categories, fill_value=0).astype(np.int64)
    recomputed_nested = pd.crosstab(meta["sample_id"], meta["nested_state"])
    recomputed_nested = recomputed_nested.reindex(index=sample_ids, columns=nested_categories, fill_value=0).astype(np.int64)
    saved_main = read_matrix(OUT / "sample_by_main_type_counts.tsv").astype(np.int64)
    saved_nested = read_matrix(OUT / "sample_by_nested_state_counts.tsv").astype(np.int64)
    add_check("P02-IV-09_main_shape", saved_main.shape == (8, 13), saved_main.shape, (8, 13))
    add_check("P02-IV-10_nested_shape", saved_nested.shape == (8, 19), saved_nested.shape, (8, 19))
    add_check("P02-IV-11_main_counts_bit_exact", saved_main.equals(recomputed_main),
              int((saved_main.to_numpy() != recomputed_main.to_numpy()).sum()), 0)
    add_check("P02-IV-12_nested_counts_bit_exact", saved_nested.equals(recomputed_nested),
              int((saved_nested.to_numpy() != recomputed_nested.to_numpy()).sum()), 0)
    add_check("P02-IV-13_parent_nested_sample_conservation",
              np.array_equal(saved_main.sum(axis=1).to_numpy(), saved_nested.sum(axis=1).to_numpy()),
              saved_main.sum(axis=1).to_dict(), saved_nested.sum(axis=1).to_dict())
    add_check("P02-IV-14_total_cell_conservation", int(saved_main.to_numpy().sum()) == len(meta),
              int(saved_main.to_numpy().sum()), len(meta))

    saved_main_prop = read_matrix(OUT / "sample_by_main_type_proportions.tsv").astype(float)
    saved_nested_prop = read_matrix(OUT / "sample_by_nested_state_proportions.tsv").astype(float)
    recomputed_main_prop = recomputed_main.div(recomputed_main.sum(axis=1), axis=0)
    recomputed_nested_prop = recomputed_nested.div(recomputed_nested.sum(axis=1), axis=0)
    add_check("P02-IV-15_main_proportions_recomputed",
              np.allclose(saved_main_prop, recomputed_main_prop, atol=1e-12, rtol=0),
              float(np.max(np.abs(saved_main_prop - recomputed_main_prop))), "<=1e-12")
    add_check("P02-IV-16_nested_proportions_recomputed",
              np.allclose(saved_nested_prop, recomputed_nested_prop, atol=1e-12, rtol=0),
              float(np.max(np.abs(saved_nested_prop - recomputed_nested_prop))), "<=1e-12")
    add_check("P02-IV-17_main_rows_sum_one",
              np.allclose(saved_main_prop.sum(axis=1), 1.0, atol=1e-12, rtol=0),
              saved_main_prop.sum(axis=1).to_dict(), "1 per sample")
    add_check("P02-IV-18_nested_rows_sum_one",
              np.allclose(saved_nested_prop.sum(axis=1), 1.0, atol=1e-12, rtol=0),
              saved_nested_prop.sum(axis=1).to_dict(), "1 per sample")

    saved_hierarchy = pd.read_csv(OUT / "frozen_parent_nested_hierarchy.tsv", sep="\t")
    add_check("P02-IV-19_hierarchy_frozen_exact", saved_hierarchy.equals(hierarchy),
              saved_hierarchy.shape, hierarchy.shape)
    parent_from_nested = saved_nested.T.join(hierarchy.set_index("nested_state")[["parent_cell_type"]])
    parent_from_nested = parent_from_nested.groupby("parent_cell_type", sort=False)[sample_ids].sum().T
    parent_from_nested = parent_from_nested.reindex(columns=main_categories)
    add_check("P02-IV-20_parent_reconstructed_from_nested", parent_from_nested.equals(saved_main),
              int((parent_from_nested.to_numpy() != saved_main.to_numpy()).sum()), 0)

    zero_saved = pd.read_csv(OUT / "zero_count_audit.tsv", sep="\t")
    expected_zero = int((saved_main == 0).to_numpy().sum() + (saved_nested == 0).to_numpy().sum())
    add_check("P02-IV-21_zero_audit_complete", len(zero_saved) == expected_zero,
              len(zero_saved), expected_zero)
    filter_log = pd.read_csv(OUT / "category_filter_log.tsv", sep="\t")
    add_check("P02-IV-22_no_category_filtered",
              len(filter_log) == 32 and set(filter_log["status"]) == {"retained"},
              {"rows": len(filter_log), "status": sorted(filter_log["status"].unique())},
              {"rows": 32, "status": ["retained"]})

    contrast_registry = pd.read_csv(OUT / "contrast_registry.tsv", sep="\t")
    add_check("P02-IV-23_contrast_registry_exact",
              contrast_registry["contrast_id"].tolist() == EXPECTED_CONTRASTS,
              contrast_registry["contrast_id"].tolist(), EXPECTED_CONTRASTS)
    add_check("P02-IV-24_pairwise_units_are_2_plus_2",
              (contrast_registry.loc[contrast_registry["contrast_id"] != "INT", "n_target_units"] == 2).all()
              and (contrast_registry.loc[contrast_registry["contrast_id"] != "INT", "n_reference_units"] == 2).all(),
              contrast_registry[["contrast_id", "n_target_units", "n_reference_units"]].to_dict("records"),
              "C1-C5 each 2 target + 2 reference")
    add_check("P02-IV-25_int_boundary_frozen",
              contrast_registry.loc[contrast_registry["contrast_id"] == "INT", "inference_boundary"].iloc[0]
              == "descriptive_library_or_pool_nonadditivity_only",
              contrast_registry.loc[contrast_registry["contrast_id"] == "INT", "inference_boundary"].iloc[0],
              "descriptive_library_or_pool_nonadditivity_only")

    expected_model_dirs = {
        str(MODELS / level / contrast)
        for level in ["main_type", "nested_state"] for contrast in EXPECTED_CONTRASTS[:5]
    }
    observed_model_dirs = {str(p) for p in MODELS.glob("*/*") if p.is_dir()}
    add_check("P02-IV-26_ten_model_directories", observed_model_dirs == expected_model_dirs,
              len(observed_model_dirs), 10)

    model_input_ok = True
    covariate_ok = True
    settings_ok = True
    posterior_draws_ok = True
    posterior_finite_ok = True
    extra_draws_ok = True
    hashes_ok = True
    acceptance_ok = True
    model_versions_ok = True
    for level, full_counts in (("main_type", saved_main), ("nested_state", saved_nested)):
        for contrast_id in EXPECTED_CONTRASTS[:5]:
            model_dir = MODELS / level / contrast_id
            run = load_yaml(model_dir / "run_metadata.yaml")
            input_counts = read_matrix(model_dir / "counts_input.tsv").astype(np.int64)
            expected_counts = full_counts.loc[run["sample_ids"]]
            model_input_ok &= input_counts.equals(expected_counts)
            cov = pd.read_csv(model_dir / "sample_covariates.tsv", sep="\t")
            covariate_ok &= (
                len(cov) == 4 and cov["sample_id"].is_unique
                and cov["condition"].value_counts().to_dict() == {"reference": 2, "target": 2}
            )
            expected_rng = 42 if (level == "nested_state" and contrast_id == "C1") else 0
            settings_ok &= (
                run["n_statistical_units"] == 4 and run["num_samples"] == 10000
                and run["num_warmup"] == 1000 and run["rng_key"] == expected_rng and run["formula"] == FORMULA
            )
            hashes_ok &= run["counts_input_sha256"] == sha256_file(model_dir / "counts_input.tsv")
            hashes_ok &= run["posterior_sha256"] == sha256_file(model_dir / "posterior_samples.npz")
            hashes_ok &= run["extra_fields_sha256"] == sha256_file(model_dir / "mcmc_extra_fields.npz")
            acceptance_ok &= (
                np.isfinite(run["acceptance_rate"])
                and 0.6 <= run["acceptance_rate"] <= 0.95
                and not bool(run["package_acceptance_warning"])
            )
            model_versions_ok &= run["package_versions"].get("pertpy") == "0.10.0"
            with np.load(model_dir / "posterior_samples.npz") as posterior:
                for key in posterior.files:
                    array = posterior[key]
                    posterior_draws_ok &= array.shape[0] == 10000
                    posterior_finite_ok &= np.isfinite(array).all()
            with np.load(model_dir / "mcmc_extra_fields.npz") as extra:
                for key in extra.files:
                    array = extra[key]
                    if array.ndim > 0:
                        extra_draws_ok &= array.shape[0] == 10000

    add_check("P02-IV-27_model_inputs_recomputed", model_input_ok, model_input_ok, True)
    add_check("P02-IV-28_no_cell_level_pseudorep", covariate_ok, covariate_ok,
              "4 unique library/pool rows with 2+2 contrast units")
    add_check("P02-IV-29_nuts_settings_exact", settings_ok, settings_ok,
              "10000 posterior + 1000 warmup + frozen formula; documented nested C1 retry uses rng42")
    add_check("P02-IV-30_posterior_draw_count", posterior_draws_ok, posterior_draws_ok, True)
    add_check("P02-IV-31_posterior_finite", posterior_finite_ok, posterior_finite_ok, True)
    add_check("P02-IV-32_extra_field_draw_count", extra_draws_ok, extra_draws_ok, True)
    add_check("P02-IV-33_artifact_hashes", hashes_ok, hashes_ok, True)
    add_check("P02-IV-34_no_package_acceptance_warning", acceptance_ok, acceptance_ok,
              "0.6<=rate<=0.95 and package_acceptance_warning=False")
    add_check("P02-IV-35_frozen_pertpy_version", model_versions_ok, model_versions_ok, "0.10.0")

    leaf = pd.read_csv(OUT / "coda_leaf_effects.tsv", sep="\t")
    main_leaf = leaf.loc[leaf["analysis_level"] == "main_type"]
    nested_leaf = leaf.loc[leaf["analysis_level"] == "nested_state"]
    add_check("P02-IV-36_leaf_effect_row_counts",
              len(main_leaf) == 65 and len(nested_leaf) == 95,
              {"main": len(main_leaf), "nested": len(nested_leaf)}, {"main": 65, "nested": 95})
    add_check("P02-IV-37_leaf_effect_key_unique",
              not leaf.duplicated(["analysis_level", "contrast_id", "Cell Type"]).any(),
              int(leaf.duplicated(["analysis_level", "contrast_id", "Cell Type"]).sum()), 0)
    add_check("P02-IV-38_leaf_log2fc_finite",
              np.isfinite(leaf["log2-fold change"].astype(float)).all(),
              int((~np.isfinite(leaf["log2-fold change"].astype(float))).sum()), 0)
    add_check("P02-IV-39_leaf_direction_matches_sign",
              (leaf["posterior_direction"] == sign_direction(leaf["log2-fold change"].astype(float))).all(),
              int((leaf["posterior_direction"] != sign_direction(leaf["log2-fold change"].astype(float))).sum()), 0)

    node = pd.read_csv(OUT / "tasccoda_node_effects.tsv", sep="\t")
    nodes_per_contrast = node.groupby("contrast_id").size()
    add_check("P02-IV-40_tasccoda_nodes_complete",
              nodes_per_contrast.nunique() == 1 and len(nodes_per_contrast) == 5 and nodes_per_contrast.iloc[0] >= 19,
              nodes_per_contrast.to_dict(), "same >=19 tree nodes for C1-C5")

    descriptive = pd.read_csv(OUT / "descriptive_composition_contrasts.tsv", sep="\t")
    add_check("P02-IV-41_descriptive_row_count", len(descriptive) == 192, len(descriptive), 192)
    recomputed_desc_rows: list[dict[str, Any]] = []
    group_map = design.set_index("library_id")["treatment_label"]
    group_means_by_level: dict[str, pd.DataFrame] = {}
    for level, prop in (("main_type", recomputed_main_prop), ("nested_state", recomputed_nested_prop)):
        group_means_by_level[level] = prop.groupby(group_map.reindex(prop.index), observed=False).mean()
    descriptive_recomputed_ok = True
    int_recomputed_ok = True
    for row in descriptive.itertuples(index=False):
        means = group_means_by_level[row.analysis_level]
        category = row.category
        if row.contrast_id == "INT":
            expected = (
                means.loc[GROUP_COMBINATION, category] - means.loc[GROUP_ENPP1, category]
                - means.loc[GROUP_PD1, category] + means.loc[GROUP_CONTROL, category]
            )
            int_recomputed_ok &= np.isclose(row.descriptive_proportion_coefficient, expected, atol=1e-12, rtol=0)
        else:
            expected = means.loc[row.target_group, category] - means.loc[row.reference_group, category]
            descriptive_recomputed_ok &= np.isclose(
                row.descriptive_proportion_coefficient, expected, atol=1e-12, rtol=0
            )
    add_check("P02-IV-42_c1_c5_descriptive_recomputed", descriptive_recomputed_ok,
              descriptive_recomputed_ok, True)
    add_check("P02-IV-43_int_algebra_recomputed", int_recomputed_ok, int_recomputed_ok, True)
    add_check("P02-IV-44_descriptive_direction_matches_sign",
              (descriptive["direction"] == sign_direction(descriptive["descriptive_proportion_coefficient"])).all(),
              int((descriptive["direction"] != sign_direction(descriptive["descriptive_proportion_coefficient"])).sum()), 0)

    required_outputs = [
        "sample_design.tsv", "sample_by_main_type_counts.tsv", "sample_by_nested_state_counts.tsv",
        "sample_by_main_type_proportions.tsv", "sample_by_nested_state_proportions.tsv",
        "contrast_registry.tsv", "descriptive_composition_contrasts.tsv", "coda_leaf_effects.tsv",
        "tasccoda_node_effects.tsv", "model_run_summary.tsv", "composition_direction_summary.tsv",
    ]
    missing_outputs = [name for name in required_outputs if not (OUT / name).is_file()]
    add_check("P02-IV-45_required_outputs_present", not missing_outputs, missing_outputs, [])
    forbidden = [
        p for p in OUT.rglob("*") if p.is_file()
        and p.suffix.lower() in {".png", ".pdf", ".jpg", ".jpeg", ".svg", ".tif", ".tiff"}
    ]
    add_check("P02-IV-46_no_figures", not forbidden, [str(p) for p in forbidden], [])

    verification = pd.DataFrame(checks)
    verification.to_csv(OUT / "independent_verification.tsv", sep="\t", index=False,
                        encoding="utf-8", lineterminator="\n")
    failed = verification.loc[verification["status"] != "PASS", "check_id"].tolist()
    status = "PASS" if not failed else "FAIL"
    run_summary = pd.read_csv(OUT / "model_run_summary.tsv", sep="\t")
    credible_main = int(main_leaf["credible_at_package_default_fdr_0.05"].astype(str).str.lower().eq("true").sum())
    credible_nested = int(nested_leaf["credible_at_package_default_fdr_0.05"].astype(str).str.lower().eq("true").sum())
    credible_nodes = int(node["Is credible"].astype(str).str.lower().eq("true").sum())

    write_yaml(
        OUT / "independent_verification_summary.yaml",
        {
            "phase_id": "P02",
            "verification": "independent_recomputation_and_artifact_audit",
            "status": status,
            "checks_total": int(len(verification)),
            "checks_passed": int((verification["status"] == "PASS").sum()),
            "checks_failed": int((verification["status"] != "PASS").sum()),
            "failed_checks": failed,
            "cells_recomputed": int(len(meta)),
            "statistical_units_recomputed": int(len(sample_ids)),
            "main_types_recomputed": int(len(main_categories)),
            "nested_states_recomputed": int(len(nested_categories)),
            "models_audited": 10,
        },
    )
    write_yaml(
        OUT / "phase_status.yaml",
        {
            "phase_id": "P02",
            "status": status,
            "main_run": "PASS",
            "independent_verification": status,
            "checks_total": int(len(verification)),
            "checks_passed": int((verification["status"] == "PASS").sum()),
            "checks_failed": int((verification["status"] != "PASS").sum()),
            "generate_plots": False,
            "downstream_boundary": "INT is descriptive at library/pool level and is not a mouse-level synergy claim",
        },
    )

    summary = f"""# P02｜离散与层级细胞组成变化总结

状态：**{status}**  
方法：Pertpy 0.10.0；scCODA / tascCODA；NUTS 每模型 10,000 posterior draws + 1,000 warmup；无图。

## 1. 输入与统计单位

- 输入为 P01 冻结的 46,976 个细胞、13 个互斥主细胞类型和 19 个 nested states。
- 统计单位严格为 8 个文库/混样池；四个治疗臂各 2 个单位，没有把细胞作为独立重复。
- tascCODA 树严格使用 P01 冻结的 `All_cells → parent_cell_type → nested_state`，未依据治疗结果调整。

## 2. 模型

- 主细胞类型：5 个 scCODA 两臂模型，覆盖 C1–C5。
- nested states：5 个 tascCODA 两臂模型，覆盖 C1–C5。
- 参考类别由 Pertpy `automatic` 规则逐模型选择；模型使用包内默认 FDR 0.05 汇总。
- INT 仅由四臂样本比例计算 `Combination − ENPP1 inhibitor − anti-PD-1 + Control`，没有作为组成协同检验。

## 3. 结果规模与运行诊断

- scCODA 叶效应：{len(main_leaf)} 行；credible：{credible_main} 行。
- tascCODA 叶效应：{len(nested_leaf)} 行；credible：{credible_nested} 行。
- tascCODA 节点效应：{len(node)} 行；credible：{credible_nodes} 行。
- 10 个模型合计 divergences：{int(run_summary['divergences'].sum())}；Pertpy acceptance warning：{int(run_summary['package_acceptance_warning'].astype(str).str.lower().eq('true').sum())} 个模型。

credible 表示 Pertpy/scCODA 或 tascCODA 在其组成模型和参考类别下的后验筛选结果；由于每臂只有 2 个文库/混样池，且联合臂存在治疗–混样潜在混杂，结果只解释为样本/混样池层组成方向。

## 4. 独立验收

独立脚本重新读取 P01 逐细胞元数据，重算两个组成矩阵、比例、层级守恒、C1–C5/INT 代数、模型输入、posterior draw 数和哈希。结果为 **{int((verification['status'] == 'PASS').sum())}/{len(verification)} PASS**。

## 5. 核心产物

- `sample_by_main_type_counts.tsv`、`sample_by_nested_state_counts.tsv`：可回算的原始组成计数；
- `coda_leaf_effects.tsv`、`tasccoda_node_effects.tsv`：C1–C5 后验组成效应；
- `descriptive_composition_contrasts.tsv`：C1–C5 与 INT 的样本比例代数；
- `models/`：10 个模型的输入、协变量、posterior samples、MCMC diagnostics 与运行元数据；
- `independent_verification.tsv`：逐项独立验收记录。
"""
    with (OUT / "P02_summary.md").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(summary)

    print(f"P02_INDEPENDENT_VERIFY\t{status}\t{(verification['status'] == 'PASS').sum()}/{len(verification)}")
    if failed:
        raise RuntimeError(f"P02 verification failed: {failed}")


if __name__ == "__main__":
    main()
