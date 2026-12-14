#!/usr/bin/env python
"""P02: sample-level scCODA/tascCODA composition analysis without plotting."""

from __future__ import annotations

import hashlib
import importlib.metadata as md
import json
import logging
import os
from pathlib import Path
import platform
import sys
import time
import traceback
from typing import Any

os.environ.setdefault("JAX_PLATFORM_NAME", "cpu")
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")

import numpy as np
import pandas as pd
from anndata import AnnData
import pertpy as pt
import yaml


ROOT = Path.cwd().resolve()
PLAN = ROOT / "计算分析计划_严格模板复现版"
RESULTS = ROOT / "计算分析结果_严格模板复现版"
P00 = RESULTS / "P00_data_contract"
P01 = RESULTS / "P01_mouse_qc_annotation"
OUT = RESULTS / "P02_composition"
MODELS = OUT / "models"

FORMULA = "C(condition, Treatment('reference'))"
NUM_SAMPLES = 10_000
NUM_WARMUP = 1_000
RNG_KEY = 0

GROUP_CONTROL = "Control"
GROUP_ENPP1 = "PC-1/ENPP1 inhibitor"
GROUP_PD1 = "anti-PD-1"
GROUP_COMBINATION = "Combination"

CONTRASTS = [
    ("C1", GROUP_ENPP1, GROUP_CONTROL, "ENPP1 inhibitor - Control"),
    ("C2", GROUP_PD1, GROUP_CONTROL, "anti-PD-1 - Control"),
    ("C3", GROUP_COMBINATION, GROUP_CONTROL, "Combination - Control"),
    ("C4", GROUP_COMBINATION, GROUP_ENPP1, "Combination - ENPP1 inhibitor"),
    ("C5", GROUP_COMBINATION, GROUP_PD1, "Combination - anti-PD-1"),
]

EXPECTED_VERSIONS = {
    "pertpy": "0.10.0",
    "numpyro": "0.21.0",
    "arviz": "0.23.4",
    "ete3": "3.1.3",
    "toytree": "3.0.11",
    "flax": "0.12.8",
    "orbax-checkpoint": "0.11.28",
}


def python_value(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, (list, tuple)):
        return [python_value(x) for x in value]
    if isinstance(value, dict):
        return {str(k): python_value(v) for k, v in value.items()}
    return value


def write_yaml(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        yaml.safe_dump(python_value(payload), handle, allow_unicode=True, sort_keys=False)


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(python_value(payload), handle, ensure_ascii=False, indent=2)
        handle.write("\n")


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False, encoding="utf-8", lineterminator="\n")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_phase_status(path: Path, expected_phase: str) -> None:
    with path.open("r", encoding="utf-8") as handle:
        status = yaml.safe_load(handle)
    if str(status.get("phase_id")) != expected_phase or str(status.get("status")).upper() != "PASS":
        raise RuntimeError(f"Upstream {expected_phase} is not PASS: {path}")


def assert_environment() -> dict[str, str]:
    versions = {name: md.version(name) for name in EXPECTED_VERSIONS}
    wrong = {name: (EXPECTED_VERSIONS[name], versions[name]) for name in versions
             if versions[name] != EXPECTED_VERSIONS[name]}
    if wrong:
        raise RuntimeError(f"Frozen environment version drift: {wrong}")
    required = [
        pt.tl.Sccoda.prepare,
        pt.tl.Sccoda.run_nuts,
        pt.tl.Tasccoda.prepare,
        pt.tl.Tasccoda.run_nuts,
    ]
    if not all(callable(x) for x in required):
        raise RuntimeError("Declared Pertpy coda method is missing")
    return versions


def build_counts(meta: pd.DataFrame, sample_ids: list[str], categories: list[str], label: str) -> pd.DataFrame:
    counts = pd.crosstab(meta["sample_id"], meta[label], dropna=False)
    counts = counts.reindex(index=sample_ids, columns=categories, fill_value=0).astype(np.int64)
    if counts.isna().any().any() or (counts < 0).any().any():
        raise RuntimeError(f"Invalid {label} count matrix")
    return counts


def matrix_to_tsv(counts: pd.DataFrame, path: Path) -> None:
    output = counts.copy()
    output.index.name = "sample_id"
    write_tsv(output.reset_index(), path)


def proportions_to_tsv(counts: pd.DataFrame, path: Path) -> pd.DataFrame:
    proportions = counts.div(counts.sum(axis=1), axis=0)
    output = proportions.copy()
    output.index.name = "sample_id"
    write_tsv(output.reset_index(), path)
    return proportions


def direction(value: float) -> str:
    if value > 0:
        return "increase"
    if value < 0:
        return "decrease"
    return "no_change"


def exact_log2_ratio(numerator: float, denominator: float) -> float:
    """Return the exact zero-aware ratio without adding a pseudocount."""
    if numerator == 0 and denominator == 0:
        return np.nan
    if denominator == 0:
        return np.inf
    if numerator == 0:
        return -np.inf
    return float(np.log2(numerator / denominator))


def build_descriptive_effects(
    proportions: pd.DataFrame,
    design: pd.DataFrame,
    analysis_level: str,
) -> pd.DataFrame:
    group_by_sample = design.set_index("library_id")["treatment_label"].reindex(proportions.index)
    group_means = proportions.groupby(group_by_sample, observed=False).mean()
    rows: list[dict[str, Any]] = []
    for contrast_id, target, reference, expression in CONTRASTS:
        for category in proportions.columns:
            target_mean = float(group_means.loc[target, category])
            reference_mean = float(group_means.loc[reference, category])
            log2_fold = exact_log2_ratio(target_mean, reference_mean)
            coefficient = target_mean - reference_mean
            rows.append({
                "analysis_level": analysis_level,
                "contrast_id": contrast_id,
                "contrast_expression": expression,
                "target_group": target,
                "reference_group": reference,
                "category": category,
                "target_mean_proportion": target_mean,
                "reference_mean_proportion": reference_mean,
                "descriptive_proportion_coefficient": coefficient,
                "descriptive_log2_fold_change": log2_fold,
                "direction": direction(coefficient),
                "interpretation_boundary": "sample_or_pool_level",
            })

    for category in proportions.columns:
        control = float(group_means.loc[GROUP_CONTROL, category])
        enpp1 = float(group_means.loc[GROUP_ENPP1, category])
        pd1 = float(group_means.loc[GROUP_PD1, category])
        combination = float(group_means.loc[GROUP_COMBINATION, category])
        coefficient = combination - enpp1 - pd1 + control
        rows.append({
            "analysis_level": analysis_level,
            "contrast_id": "INT",
            "contrast_expression": "Combination - ENPP1 inhibitor - anti-PD-1 + Control",
            "target_group": GROUP_COMBINATION,
            "reference_group": "factorial_additive_expectation",
            "category": category,
            "target_mean_proportion": combination,
            "reference_mean_proportion": enpp1 + pd1 - control,
            "descriptive_proportion_coefficient": coefficient,
            "descriptive_log2_fold_change": np.nan,
            "direction": direction(coefficient),
            "interpretation_boundary": "descriptive_library_or_pool_nonadditivity_only",
        })
    return pd.DataFrame(rows)


def save_posterior(tool: Any, coda: AnnData, model_dir: Path) -> dict[str, Any]:
    posterior = {str(k): np.asarray(v) for k, v in coda.uns["scCODA_params"]["mcmc"]["samples"].items()}
    posterior_path = model_dir / "posterior_samples.npz"
    np.savez_compressed(posterior_path, **posterior)
    extra = {str(k): np.asarray(v) for k, v in tool.mcmc.get_extra_fields().items()}
    extra_path = model_dir / "mcmc_extra_fields.npz"
    np.savez_compressed(extra_path, **extra)
    divergent = np.asarray(extra.get("diverging", np.array([], dtype=bool)))
    return {
        "posterior_file": posterior_path.name,
        "posterior_sha256": sha256_file(posterior_path),
        "posterior_keys": sorted(posterior),
        "posterior_draws_by_key": {k: int(v.shape[0]) for k, v in posterior.items()},
        "extra_fields_file": extra_path.name,
        "extra_fields_sha256": sha256_file(extra_path),
        "extra_field_keys": sorted(extra),
        "divergences": int(divergent.sum()) if divergent.size else 0,
        "divergence_fraction": float(divergent.mean()) if divergent.size else 0.0,
        "mean_accept_prob_from_extra": float(np.asarray(extra["mean_accept_prob"])[-1])
        if "mean_accept_prob" in extra and np.asarray(extra["mean_accept_prob"]).size else np.nan,
        "max_num_steps": int(np.asarray(extra["num_steps"]).max())
        if "num_steps" in extra and np.asarray(extra["num_steps"]).size else 0,
    }


def effect_with_context(
    effect: pd.DataFrame,
    analysis_level: str,
    contrast_id: str,
    target: str,
    reference: str,
    model_class: str,
) -> pd.DataFrame:
    output = effect.reset_index()
    parameter_col = "Final Parameter" if "Final Parameter" in output.columns else "Effect"
    output.insert(0, "model_class", model_class)
    output.insert(0, "reference_group", reference)
    output.insert(0, "target_group", target)
    output.insert(0, "contrast_id", contrast_id)
    output.insert(0, "analysis_level", analysis_level)
    output["credible_at_package_default_fdr_0.05"] = np.abs(output[parameter_col].astype(float)) > 0
    output["posterior_direction"] = output["log2-fold change"].astype(float).map(direction)
    return output


def fit_model(
    analysis_level: str,
    contrast: tuple[str, str, str, str],
    counts: pd.DataFrame,
    design: pd.DataFrame,
    hierarchy: pd.DataFrame | None,
    versions: dict[str, str],
    rng_key: int = RNG_KEY,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame | None, dict[str, Any]]:
    contrast_id, target, reference, expression = contrast
    reference_ids = design.loc[design["treatment_label"] == reference, "library_id"].tolist()
    target_ids = design.loc[design["treatment_label"] == target, "library_id"].tolist()
    if len(reference_ids) != 2 or len(target_ids) != 2:
        raise RuntimeError(f"{contrast_id} does not have 2+2 statistical units")
    model_ids = reference_ids + target_ids
    model_counts = counts.loc[model_ids].copy()
    if (model_counts.sum(axis=0) == 0).any():
        missing = model_counts.columns[model_counts.sum(axis=0) == 0].tolist()
        raise RuntimeError(f"{contrast_id} has all-zero modeled categories: {missing}")
    obs = pd.DataFrame(
        {
            "condition": pd.Categorical(
                ["reference"] * len(reference_ids) + ["target"] * len(target_ids),
                categories=["reference", "target"],
            ),
            "treatment_label": [reference] * len(reference_ids) + [target] * len(target_ids),
        },
        index=model_ids,
    )
    obs.index.name = "sample_id"

    model_dir = MODELS / analysis_level / contrast_id
    model_dir.mkdir(parents=True, exist_ok=True)
    count_path = model_dir / "counts_input.tsv"
    matrix_to_tsv(model_counts, count_path)
    write_tsv(obs.reset_index(), model_dir / "sample_covariates.tsv")

    started = time.time()
    if analysis_level == "main_type":
        adata = AnnData(
            X=model_counts.to_numpy(dtype=float),
            obs=obs.copy(),
            var=pd.DataFrame(index=pd.Index(model_counts.columns, name="parent_cell_type")),
        )
        tool = pt.tl.Sccoda()
        tool.prepare(adata, formula=FORMULA, reference_cell_type="automatic")
        tool.run_nuts(
            adata,
            num_samples=NUM_SAMPLES,
            num_warmup=NUM_WARMUP,
            rng_key=rng_key,
        )
        coda = adata
        effect = effect_with_context(
            tool.get_effect_df(adata), analysis_level, contrast_id, target, reference, "scCODA"
        )
        intercept = tool.get_intercept_df(adata).reset_index()
        node_effect = None
    elif analysis_level == "nested_state":
        if hierarchy is None:
            raise RuntimeError("Nested-state model requires frozen hierarchy")
        var = hierarchy.set_index("nested_state").reindex(model_counts.columns)[["parent_cell_type"]].copy()
        if var["parent_cell_type"].isna().any():
            raise RuntimeError("Nested hierarchy does not cover all modeled leaves")
        var.insert(0, "root", "All_cells")
        var.index.name = "nested_state"
        adata = AnnData(X=model_counts.to_numpy(dtype=float), obs=obs.copy(), var=var)
        tool = pt.tl.Tasccoda()
        mdata = tool.load(
            adata,
            type="sample_level",
            levels_agg=["root", "parent_cell_type", "nested_state"],
            key_added="lineage",
            add_level_name=True,
        )
        tool.prepare(
            mdata,
            formula=FORMULA,
            reference_cell_type="automatic",
            tree_key="lineage",
        )
        tool.run_nuts(
            mdata,
            num_samples=NUM_SAMPLES,
            num_warmup=NUM_WARMUP,
            rng_key=rng_key,
        )
        coda = mdata["coda"]
        effect = effect_with_context(
            tool.get_effect_df(mdata), analysis_level, contrast_id, target, reference, "tascCODA"
        )
        intercept = tool.get_intercept_df(mdata).reset_index()
        node_effect = tool.get_node_df(mdata).reset_index()
        node_effect.insert(0, "reference_group", reference)
        node_effect.insert(0, "target_group", target)
        node_effect.insert(0, "contrast_id", contrast_id)
        node_effect.insert(0, "analysis_level", analysis_level)
    else:
        raise ValueError(analysis_level)

    runtime = time.time() - started
    posterior_meta = save_posterior(tool, coda, model_dir)
    write_tsv(effect, model_dir / "effect.tsv")
    write_tsv(intercept, model_dir / "intercept.tsv")
    if node_effect is not None:
        write_tsv(node_effect, model_dir / "node_effect.tsv")

    coda_params = coda.uns["scCODA_params"]
    acceptance_rate = float(coda_params["mcmc"]["acceptance_rate"])
    run_meta = {
        "phase_id": "P02",
        "analysis_level": analysis_level,
        "model_class": "scCODA" if analysis_level == "main_type" else "tascCODA",
        "contrast_id": contrast_id,
        "contrast_expression": expression,
        "target_group": target,
        "reference_group": reference,
        "formula": FORMULA,
        "sample_ids": model_ids,
        "n_statistical_units": len(model_ids),
        "n_reference_units": len(reference_ids),
        "n_target_units": len(target_ids),
        "n_categories": int(model_counts.shape[1]),
        "modeled_cells": int(model_counts.to_numpy().sum()),
        "reference_cell_type": coda_params["reference_cell_type"],
        "reference_index": coda_params["reference_index"],
        "covariate_names": coda_params["covariate_names"],
        "num_samples": NUM_SAMPLES,
        "num_warmup": NUM_WARMUP,
        "rng_key": rng_key,
        "acceptance_rate": acceptance_rate,
        "package_acceptance_warning": bool(acceptance_rate < 0.6 or acceptance_rate > 0.95),
        "runtime_seconds": runtime,
        "counts_input_sha256": sha256_file(count_path),
        "python_version": platform.python_version(),
        "package_versions": versions,
        **posterior_meta,
    }
    write_yaml(model_dir / "run_metadata.yaml", run_meta)
    logging.info(
        "%s %s complete: categories=%d acceptance=%.6f divergences=%d runtime=%.2fs",
        analysis_level,
        contrast_id,
        model_counts.shape[1],
        acceptance_rate,
        posterior_meta["divergences"],
        runtime,
    )
    return effect, intercept, node_effect, run_meta


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s\t%(levelname)s\t%(message)s",
        handlers=[
            logging.FileHandler(OUT / "execution.log", encoding="utf-8"),
            logging.StreamHandler(sys.stdout),
        ],
        force=True,
    )
    write_yaml(
        OUT / "phase_status.yaml",
        {"phase_id": "P02", "status": "RUNNING", "stage": "formal_models"},
    )
    load_phase_status(P00 / "phase_status.yaml", "P00")
    load_phase_status(P01 / "phase_status.yaml", "P01")
    versions = assert_environment()

    meta_path = P01 / "cell_metadata.tsv.gz"
    design_path = P00 / "mouse_design_frozen.tsv"
    hierarchy_path = P01 / "parent_nested_hierarchy.tsv"
    meta = pd.read_csv(meta_path, sep="\t", low_memory=False)
    design_all = pd.read_csv(design_path, sep="\t")
    hierarchy = pd.read_csv(hierarchy_path, sep="\t")
    required_meta = {"cell_id", "sample_id", "parent_cell_type", "nested_state"}
    if not required_meta.issubset(meta.columns):
        raise RuntimeError(f"P01 metadata missing columns: {sorted(required_meta - set(meta.columns))}")
    design = design_all.loc[design_all["include_in_main_inference"].astype(str).str.upper() == "TRUE"].copy()
    sample_ids = design["library_id"].tolist()
    if len(sample_ids) != 8 or design["treatment_label"].value_counts().to_dict() != {
        GROUP_ENPP1: 2,
        GROUP_CONTROL: 2,
        GROUP_PD1: 2,
        GROUP_COMBINATION: 2,
    }:
        raise RuntimeError("Frozen P00 four-arm design is not 8 units / 2 per arm")
    if set(meta["sample_id"]) != set(sample_ids):
        raise RuntimeError("P01 sample set disagrees with frozen P00 design")

    main_categories = hierarchy["parent_cell_type"].drop_duplicates().tolist()
    nested_categories = hierarchy["nested_state"].tolist()
    main_counts = build_counts(meta, sample_ids, main_categories, "parent_cell_type")
    nested_counts = build_counts(meta, sample_ids, nested_categories, "nested_state")
    if not np.array_equal(main_counts.sum(axis=1).to_numpy(), nested_counts.sum(axis=1).to_numpy()):
        raise RuntimeError("Parent/nested sample totals disagree")
    if int(main_counts.to_numpy().sum()) != len(meta):
        raise RuntimeError("Count matrix does not conserve P01 cells")

    design_columns = [
        "library_id", "treatment_label", "ENPP1_inhibition", "PD1_blockade",
        "interaction_ENPP1xPD1", "statistical_unit", "pooled_before_capture",
        "assumption_locked", "inference_boundary",
    ]
    write_tsv(design[design_columns], OUT / "sample_design.tsv")
    matrix_to_tsv(main_counts, OUT / "sample_by_main_type_counts.tsv")
    matrix_to_tsv(nested_counts, OUT / "sample_by_nested_state_counts.tsv")
    main_prop = proportions_to_tsv(main_counts, OUT / "sample_by_main_type_proportions.tsv")
    nested_prop = proportions_to_tsv(nested_counts, OUT / "sample_by_nested_state_proportions.tsv")
    write_tsv(hierarchy, OUT / "frozen_parent_nested_hierarchy.tsv")

    zero_rows: list[dict[str, Any]] = []
    filter_rows: list[dict[str, Any]] = []
    for level, counts in (("main_type", main_counts), ("nested_state", nested_counts)):
        for category in counts.columns:
            zeros = counts.index[counts[category] == 0].tolist()
            filter_rows.append({
                "analysis_level": level,
                "category": category,
                "total_cells": int(counts[category].sum()),
                "zero_samples": len(zeros),
                "status": "retained",
                "reason": "present_in_full_8-sample_matrix_and_no_pairwise_all-zero_contrast",
            })
            for sample_id in zeros:
                zero_rows.append({"analysis_level": level, "sample_id": sample_id, "category": category, "count": 0})
    write_tsv(pd.DataFrame(zero_rows, columns=["analysis_level", "sample_id", "category", "count"]),
              OUT / "zero_count_audit.tsv")
    write_tsv(pd.DataFrame(filter_rows), OUT / "category_filter_log.tsv")

    contrast_rows: list[dict[str, Any]] = []
    for contrast_id, target, reference, expression in CONTRASTS:
        target_ids = design.loc[design["treatment_label"] == target, "library_id"].tolist()
        reference_ids = design.loc[design["treatment_label"] == reference, "library_id"].tolist()
        contrast_rows.append({
            "contrast_id": contrast_id,
            "contrast_expression": expression,
            "target_group": target,
            "reference_group": reference,
            "target_sample_ids": "|".join(target_ids),
            "reference_sample_ids": "|".join(reference_ids),
            "n_target_units": len(target_ids),
            "n_reference_units": len(reference_ids),
            "model_formula": FORMULA,
            "inference_boundary": "library_or_pool_level",
        })
    contrast_rows.append({
        "contrast_id": "INT",
        "contrast_expression": "Combination - ENPP1 inhibitor - anti-PD-1 + Control",
        "target_group": GROUP_COMBINATION,
        "reference_group": "factorial_additive_expectation",
        "target_sample_ids": "|".join(design.loc[design["treatment_label"] == GROUP_COMBINATION, "library_id"]),
        "reference_sample_ids": "all_four_arms",
        "n_target_units": 2,
        "n_reference_units": 6,
        "model_formula": "descriptive algebra on arm-mean proportions; no Bayesian synergy test",
        "inference_boundary": "descriptive_library_or_pool_nonadditivity_only",
    })
    write_tsv(pd.DataFrame(contrast_rows), OUT / "contrast_registry.tsv")

    descriptive = pd.concat(
        [
            build_descriptive_effects(main_prop, design, "main_type"),
            build_descriptive_effects(nested_prop, design, "nested_state"),
        ],
        ignore_index=True,
    )
    write_tsv(descriptive, OUT / "descriptive_composition_contrasts.tsv")

    effects: list[pd.DataFrame] = []
    intercepts: list[pd.DataFrame] = []
    nodes: list[pd.DataFrame] = []
    run_rows: list[dict[str, Any]] = []
    for contrast in CONTRASTS:
        effect, intercept, node, run_meta = fit_model(
            "main_type", contrast, main_counts, design, None, versions
        )
        effects.append(effect)
        intercept.insert(0, "contrast_id", contrast[0])
        intercept.insert(0, "analysis_level", "main_type")
        intercepts.append(intercept)
        run_rows.append(run_meta)
    for contrast in CONTRASTS:
        effect, intercept, node, run_meta = fit_model(
            "nested_state", contrast, nested_counts, design, hierarchy, versions
        )
        effects.append(effect)
        intercept.insert(0, "contrast_id", contrast[0])
        intercept.insert(0, "analysis_level", "nested_state")
        intercepts.append(intercept)
        if node is None:
            raise RuntimeError("tascCODA did not return node effects")
        nodes.append(node)
        run_rows.append(run_meta)

    all_effects = pd.concat(effects, ignore_index=True)
    all_intercepts = pd.concat(intercepts, ignore_index=True)
    all_nodes = pd.concat(nodes, ignore_index=True)
    write_tsv(all_effects, OUT / "coda_leaf_effects.tsv")
    write_tsv(all_intercepts, OUT / "coda_intercepts.tsv")
    write_tsv(all_nodes, OUT / "tasccoda_node_effects.tsv")

    run_summary = pd.DataFrame([
        {
            "analysis_level": row["analysis_level"],
            "model_class": row["model_class"],
            "contrast_id": row["contrast_id"],
            "n_statistical_units": row["n_statistical_units"],
            "n_categories": row["n_categories"],
            "reference_cell_type": row["reference_cell_type"],
            "num_samples": row["num_samples"],
            "num_warmup": row["num_warmup"],
            "rng_key": row["rng_key"],
            "acceptance_rate": row["acceptance_rate"],
            "package_acceptance_warning": row["package_acceptance_warning"],
            "divergences": row["divergences"],
            "divergence_fraction": row["divergence_fraction"],
            "runtime_seconds": row["runtime_seconds"],
        }
        for row in run_rows
    ])
    write_tsv(run_summary, OUT / "model_run_summary.tsv")

    effect_merge = all_effects.rename(columns={"Cell Type": "category", "log2-fold change": "posterior_log2_fold_change"})
    effect_merge = effect_merge.merge(
        descriptive.loc[descriptive["contrast_id"] != "INT"],
        on=["analysis_level", "contrast_id", "target_group", "reference_group", "category"],
        how="left",
        validate="one_to_one",
        suffixes=("", "_descriptive"),
    )
    int_rows = descriptive.loc[descriptive["contrast_id"] == "INT"].copy()
    int_rows["model_class"] = "descriptive_only"
    int_rows["credible_at_package_default_fdr_0.05"] = pd.NA
    int_rows["posterior_direction"] = pd.NA
    int_rows["posterior_log2_fold_change"] = np.nan
    common_cols = sorted(set(effect_merge.columns).union(int_rows.columns))
    effect_merge = effect_merge.reindex(columns=common_cols)
    int_rows = int_rows.reindex(columns=common_cols)
    direction_summary = pd.concat([effect_merge, int_rows], ignore_index=True)
    write_tsv(direction_summary, OUT / "composition_direction_summary.tsv")

    total_runtime = float(run_summary["runtime_seconds"].sum())
    write_yaml(
        OUT / "main_run_status.yaml",
        {
            "phase_id": "P02",
            "status": "MAIN_RUN_PASS",
            "raw_p01_cells": int(len(meta)),
            "statistical_units": int(len(sample_ids)),
            "main_types": int(main_counts.shape[1]),
            "nested_states": int(nested_counts.shape[1]),
            "sccoda_models": 5,
            "tasccoda_models": 5,
            "posterior_draws_per_model": NUM_SAMPLES,
            "warmup_per_model": NUM_WARMUP,
            "model_runtime_seconds_total": total_runtime,
            "package_acceptance_warnings": int(run_summary["package_acceptance_warning"].sum()),
            "total_divergences": int(run_summary["divergences"].sum()),
            "generate_plots": False,
        },
    )
    write_yaml(
        OUT / "phase_status.yaml",
        {
            "phase_id": "P02",
            "status": "AWAITING_INDEPENDENT_VERIFICATION",
            "main_run": "PASS",
            "independent_verification": "PENDING",
        },
    )
    logging.info("P02 main run complete: 5 scCODA + 5 tascCODA models; no plots generated")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        OUT.mkdir(parents=True, exist_ok=True)
        write_yaml(
            OUT / "phase_status.yaml",
            {
                "phase_id": "P02",
                "status": "FAIL",
                "stage": "formal_models",
                "error_type": type(exc).__name__,
                "error": str(exc),
            },
        )
        with (OUT / "failure_traceback.txt").open("w", encoding="utf-8", newline="\n") as handle:
            handle.write(traceback.format_exc())
        raise
