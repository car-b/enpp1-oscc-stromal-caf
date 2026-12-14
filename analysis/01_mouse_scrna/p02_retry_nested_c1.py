#!/usr/bin/env python
"""Retry only warned tascCODA C1 with a different RNG key, preserving the rejected chain."""

from __future__ import annotations

import shutil
from pathlib import Path

import pandas as pd
import yaml

import p02_composition as p02


RETRY_RNG_KEY = 42


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    frame.to_csv(path, sep="\t", index=False, encoding="utf-8", lineterminator="\n")


def main() -> None:
    formal_dir = p02.MODELS / "nested_state" / "C1"
    original_meta = p02.load_phase_status  # keep import-time API explicit for audit tools
    del original_meta
    with (formal_dir / "run_metadata.yaml").open("r", encoding="utf-8") as handle:
        before = yaml.safe_load(handle)
    if not before.get("package_acceptance_warning", False):
        raise RuntimeError("Formal nested C1 did not carry a package acceptance warning")

    diagnostics = p02.OUT / "diagnostics" / "nested_state_C1_rng_retry"
    rejected_dir = diagnostics / "rejected_rng0"
    candidate_models = diagnostics / "candidate_models"
    diagnostics.mkdir(parents=True, exist_ok=True)
    if not rejected_dir.exists():
        shutil.copytree(formal_dir, rejected_dir)

    design_all = pd.read_csv(p02.P00 / "mouse_design_frozen.tsv", sep="\t")
    design = design_all.loc[
        design_all["include_in_main_inference"].astype(str).str.upper() == "TRUE"
    ].copy()
    hierarchy = pd.read_csv(p02.P01 / "parent_nested_hierarchy.tsv", sep="\t")
    counts = pd.read_csv(p02.OUT / "sample_by_nested_state_counts.tsv", sep="\t").set_index("sample_id")
    versions = p02.assert_environment()

    saved_models = p02.MODELS
    p02.MODELS = candidate_models
    try:
        effect, intercept, node, after = p02.fit_model(
            "nested_state",
            p02.CONTRASTS[0],
            counts,
            design,
            hierarchy,
            versions,
            rng_key=RETRY_RNG_KEY,
        )
    finally:
        p02.MODELS = saved_models

    registry = pd.DataFrame([
        {
            "attempt": "rejected_rng0",
            "rng_key": before["rng_key"],
            "acceptance_rate": before["acceptance_rate"],
            "divergences": before["divergences"],
            "package_acceptance_warning": before["package_acceptance_warning"],
            "formal_status": "rejected_package_warning",
        },
        {
            "attempt": "candidate_rng42",
            "rng_key": after["rng_key"],
            "acceptance_rate": after["acceptance_rate"],
            "divergences": after["divergences"],
            "package_acceptance_warning": after["package_acceptance_warning"],
            "formal_status": "accepted" if not after["package_acceptance_warning"] else "rejected_package_warning",
        },
    ])
    write_tsv(registry, diagnostics / "rng_retry_registry.tsv")
    if after["package_acceptance_warning"]:
        raise RuntimeError(
            f"Retry rng42 still warned: acceptance={after['acceptance_rate']}, divergences={after['divergences']}"
        )

    candidate_dir = candidate_models / "nested_state" / "C1"
    shutil.copytree(candidate_dir, formal_dir, dirs_exist_ok=True)

    leaf = pd.read_csv(p02.OUT / "coda_leaf_effects.tsv", sep="\t")
    leaf = leaf.loc[~((leaf["analysis_level"] == "nested_state") & (leaf["contrast_id"] == "C1"))]
    leaf = pd.concat([leaf, effect], ignore_index=True)
    write_tsv(leaf, p02.OUT / "coda_leaf_effects.tsv")

    intercept.insert(0, "contrast_id", "C1")
    intercept.insert(0, "analysis_level", "nested_state")
    intercepts = pd.read_csv(p02.OUT / "coda_intercepts.tsv", sep="\t")
    intercepts = intercepts.loc[
        ~((intercepts["analysis_level"] == "nested_state") & (intercepts["contrast_id"] == "C1"))
    ]
    intercepts = pd.concat([intercepts, intercept], ignore_index=True)
    write_tsv(intercepts, p02.OUT / "coda_intercepts.tsv")

    if node is None:
        raise RuntimeError("Retry did not return tascCODA node effects")
    nodes = pd.read_csv(p02.OUT / "tasccoda_node_effects.tsv", sep="\t")
    nodes = nodes.loc[~(nodes["contrast_id"] == "C1")]
    nodes = pd.concat([nodes, node], ignore_index=True)
    write_tsv(nodes, p02.OUT / "tasccoda_node_effects.tsv")

    run_summary = pd.read_csv(p02.OUT / "model_run_summary.tsv", sep="\t")
    run_summary = run_summary.loc[
        ~((run_summary["analysis_level"] == "nested_state") & (run_summary["contrast_id"] == "C1"))
    ]
    run_summary = pd.concat([
        run_summary,
        pd.DataFrame([{
            "analysis_level": after["analysis_level"],
            "model_class": after["model_class"],
            "contrast_id": after["contrast_id"],
            "n_statistical_units": after["n_statistical_units"],
            "n_categories": after["n_categories"],
            "reference_cell_type": after["reference_cell_type"],
            "num_samples": after["num_samples"],
            "num_warmup": after["num_warmup"],
            "rng_key": after["rng_key"],
            "acceptance_rate": after["acceptance_rate"],
            "package_acceptance_warning": after["package_acceptance_warning"],
            "divergences": after["divergences"],
            "divergence_fraction": after["divergence_fraction"],
            "runtime_seconds": after["runtime_seconds"],
        }]),
    ], ignore_index=True)
    write_tsv(run_summary, p02.OUT / "model_run_summary.tsv")

    descriptive = pd.read_csv(p02.OUT / "descriptive_composition_contrasts.tsv", sep="\t")
    effect_merge = leaf.rename(
        columns={"Cell Type": "category", "log2-fold change": "posterior_log2_fold_change"}
    )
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
    int_rows["posterior_log2_fold_change"] = float("nan")
    common_cols = sorted(set(effect_merge.columns).union(int_rows.columns))
    direction_summary = pd.concat(
        [effect_merge.reindex(columns=common_cols), int_rows.reindex(columns=common_cols)],
        ignore_index=True,
    )
    write_tsv(direction_summary, p02.OUT / "composition_direction_summary.tsv")

    main_status = p02.load_phase_status  # avoid a second yaml helper with divergent behavior
    del main_status
    with (p02.OUT / "main_run_status.yaml").open("r", encoding="utf-8") as handle:
        status_payload = yaml.safe_load(handle)
    status_payload["model_runtime_seconds_total"] = float(run_summary["runtime_seconds"].sum())
    status_payload["package_acceptance_warnings"] = int(
        run_summary["package_acceptance_warning"].astype(str).str.lower().eq("true").sum()
    )
    status_payload["total_divergences"] = int(run_summary["divergences"].sum())
    status_payload["rng_retry"] = "nested_state C1: rng0 rejected; rng42 accepted without package warning"
    p02.write_yaml(p02.OUT / "main_run_status.yaml", status_payload)
    p02.write_yaml(
        p02.OUT / "phase_status.yaml",
        {
            "phase_id": "P02",
            "status": "AWAITING_INDEPENDENT_VERIFICATION",
            "main_run": "PASS_AFTER_DOCUMENTED_RNG_RETRY",
            "independent_verification": "PENDING",
        },
    )
    print(
        "P02_RETRY_ACCEPTED",
        f"acceptance={after['acceptance_rate']:.6f}",
        f"divergences={after['divergences']}",
        sep="\t",
    )


if __name__ == "__main__":
    main()
