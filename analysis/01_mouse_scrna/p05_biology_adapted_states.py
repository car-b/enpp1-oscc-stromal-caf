#!/usr/bin/env python
"""Biology-first P05 state discovery using the Template-03 NMF method family.

The strict author-parameter run remains immutable in P05_nmf_states/.  This
revision reuses its per-library NMF weights and adapts only the downstream
module-state gates to the frozen eight-library design.
"""

from __future__ import print_function

import argparse
import importlib.util
import logging
import os
import time
from pathlib import Path

for variable in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(variable, "8")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import yaml


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
RESULT_ROOT = PROJECT_ROOT / "计算分析结果_严格模板复现版"
P05 = RESULT_ROOT / "P05_nmf_states"
STRICT_LINEAGES = P05 / "lineages"
OUT = P05 / "biology_adapted"
NORMALIZED = P05 / "normalized" / "p01_log_normalized.h5ad"

TRIM_QUANTILE = 0.05
N_PCS = 30
N_NEIGHBORS = 30
LEIDEN_RESOLUTION = 1.0
MIN_MODULES = 5
MIN_LIBRARIES = 3
MAX_LIBRARY_FRACTION = 0.50
TOP_GENES = 50
MITO_RIBO_TOP50_LIMIT = 2


def load_strict_module():
    path = SCRIPT_DIR / "p05_nmf_states.py"
    spec = importlib.util.spec_from_file_location("p05_strict", str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


STRICT = load_strict_module()


def write_yaml(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(payload, allow_unicode=True, sort_keys=False), encoding="utf-8")


def write_table(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False, compression="gzip" if str(path).endswith(".gz") else None)


def setup_logger(mode):
    OUT.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("P05_biology_adapted")
    logger.handlers.clear()
    logger.setLevel(logging.INFO)
    formatter = logging.Formatter("%(asctime)s\t%(levelname)s\t%(message)s")
    for handler in (logging.FileHandler(OUT / (mode + ".log"), encoding="utf-8"), logging.StreamHandler()):
        handler.setFormatter(formatter)
        logger.addHandler(handler)
    return logger


def sorted_labels(values):
    def key(value):
        text = str(value)
        return (0, int(text)) if text.isdigit() else (1, text)
    return sorted([str(value) for value in values], key=key)


def state_dossier(diagnostics, contrasts, alignment):
    if diagnostics.empty:
        return pd.DataFrame()
    rows = []
    for _, diag in diagnostics.iterrows():
        state_id = str(diag["state_id"])
        c = contrasts.loc[contrasts["state_id"].eq(state_id)].copy() if not contrasts.empty else pd.DataFrame()
        a = alignment.loc[alignment["state_id"].eq(state_id)].copy() if not alignment.empty else pd.DataFrame()
        if c.empty:
            strongest = "NA"
            strongest_difference = np.nan
            c1 = c2 = c3 = c4 = c5 = np.nan
        else:
            hit = c.loc[c["score_difference"].abs().idxmax()]
            strongest = str(hit["contrast"])
            strongest_difference = float(hit["score_difference"])
            cmap = c.set_index("contrast")["score_difference"].to_dict()
            c1, c2, c3, c4, c5 = [float(cmap.get(name, np.nan)) for name in ("C1", "C2", "C3", "C4", "C5")]
        rows.append(
            {
                "parent_cell_type": diag["parent_cell_type"],
                "state_id": state_id,
                "modules": int(diag["modules"]),
                "libraries": int(diag["libraries"]),
                "maximum_library_module_fraction": float(diag["maximum_library_module_fraction"]),
                "orthogonal_genes": int(diag["orthogonal_genes"]),
                "strongest_contrast": strongest,
                "strongest_score_difference": strongest_difference,
                "C1_score_difference": c1,
                "C2_score_difference": c2,
                "C3_score_difference": c3,
                "C4_score_difference": c4,
                "C5_score_difference": c5,
                "p03_concordant_contrasts": int((a["direction_alignment"] == "concordant").sum()) if not a.empty else 0,
                "p03_discordant_contrasts": int((a["direction_alignment"] == "discordant").sum()) if not a.empty else 0,
                "top10_genes": diag["top10_genes"],
                "interpretation_rule": "effect_direction_plus_cross_library_recurrence_plus_P03_alignment_no_FDR_gate",
            }
        )
    return pd.DataFrame(rows).sort_values(["parent_cell_type", "state_id"])


def run_lineage(all_log, design, lineage, output_dir, logger):
    started = time.perf_counter()
    output_dir.mkdir(parents=True, exist_ok=True)
    strict_dir = STRICT_LINEAGES / lineage
    weight_path = strict_dir / "nmf_module_weights.h5ad"
    lineage_cells = int(all_log.obs["parent_cell_type"].astype(str).eq(lineage).sum())
    if not weight_path.exists():
        status = {
            "parent_cell_type": lineage,
            "status": "PASS_NO_ESTIMABLE_MODULES",
            "result_class": "strict_NMF_had_no_eligible_library",
            "cells": lineage_cells,
            "modules_input": 0,
            "modules_after_relative_trim": 0,
            "candidate_clusters": 0,
            "accepted_states": 0,
            "figures": 0,
        }
        write_yaml(output_dir / "lineage_status.yaml", status)
        return status

    module = ad.read_h5ad(weight_path)
    weights = np.asarray(module.X, dtype=np.float32)
    gene_names = module.var_names.astype(str).to_numpy()
    graph = ad.AnnData(X=weights.copy(), obs=module.obs.copy(), var=module.var.copy())
    sc.pp.highly_variable_genes(graph, subset=True)
    hvg_weight_sum = np.asarray(graph.X.sum(axis=1)).ravel()
    lower = float(np.quantile(hvg_weight_sum, TRIM_QUANTILE))
    upper = float(np.quantile(hvg_weight_sum, 1.0 - TRIM_QUANTILE))
    keep = (hvg_weight_sum >= lower) & (hvg_weight_sum <= upper)
    mapping = module.obs.reset_index(drop=True).copy()
    mapping["hvg_weight_sum"] = hvg_weight_sum
    mapping["relative_trim_lower"] = lower
    mapping["relative_trim_upper"] = upper
    mapping["relative_extreme_module"] = ~keep
    mapping["candidate_cluster"] = "NA"
    mapping["biology_adapted_state"] = "NA"

    clustered = graph[keep].copy()
    n_pcs = min(N_PCS, clustered.n_obs - 1, clustered.n_vars - 1)
    n_neighbors = min(N_NEIGHBORS, clustered.n_obs - 1)
    if n_pcs < 2 or n_neighbors < 2:
        raise RuntimeError("Too few modules for adapted graph: {}".format(lineage))
    sc.pp.pca(clustered, n_comps=n_pcs)
    sc.pp.neighbors(clustered, n_neighbors=n_neighbors)
    sc.tl.leiden(clustered, resolution=LEIDEN_RESOLUTION, key_added="candidate_cluster", random_state=0)
    mapping_index = mapping.set_index("module_id")
    mapping_index.loc[clustered.obs_names, "candidate_cluster"] = clustered.obs["candidate_cluster"].astype(str).to_numpy()
    mapping = mapping_index.reset_index()

    kept_positions = module.obs_names.get_indexer(clustered.obs_names)
    candidate_labels = clustered.obs["candidate_cluster"].astype(str)
    filter_rows = []
    retained = []
    marker_frames = {}
    cluster_positions = {}
    for cluster in sorted_labels(candidate_labels.unique()):
        local = candidate_labels.eq(cluster).to_numpy()
        positions = kept_positions[local]
        cluster_positions[cluster] = positions
        meta = module.obs.iloc[positions]
        library_counts = meta["sample_id"].astype(str).value_counts()
        libraries = int(library_counts.shape[0])
        maximum_fraction = float(library_counts.max() / len(positions))
        average = weights[positions].mean(axis=0)
        order = np.argsort(-average, kind="mergesort")[:TOP_GENES]
        top50 = gene_names[order].tolist()
        mitochondrial = sum(gene.upper().startswith("MT-") for gene in top50)
        ribosomal = sum(gene.upper().startswith("RP") for gene in top50)
        recurrent = len(positions) >= MIN_MODULES and libraries >= MIN_LIBRARIES and maximum_fraction <= MAX_LIBRARY_FRACTION
        soup = STRICT.score_soup_cluster(all_log, lineage, top50, "ba_soup_{}_{}".format(lineage, cluster)) if recurrent else {
            "target_score": np.nan,
            "top_other_cell_type": "NA",
            "top_other_score": np.nan,
            "score_margin": np.nan,
            "epithelial_mesenchymal_exception": False,
            "soup_doublet": False,
        }
        mito_ribo = mitochondrial >= MITO_RIBO_TOP50_LIMIT or ribosomal >= MITO_RIBO_TOP50_LIMIT
        accepted = bool(recurrent and not mito_ribo and not soup["soup_doublet"])
        reasons = []
        if len(positions) < MIN_MODULES:
            reasons.append("modules_less_than_5")
        if libraries < MIN_LIBRARIES:
            reasons.append("libraries_less_than_3")
        if maximum_fraction > MAX_LIBRARY_FRACTION:
            reasons.append("single_library_dominance")
        if mito_ribo:
            reasons.append("mitochondrial_or_ribosomal")
        if soup["soup_doublet"]:
            reasons.append("soup_or_doublet")
        if not reasons:
            reasons.append("retained")
        filter_rows.append(
            {
                "parent_cell_type": lineage,
                "candidate_cluster": cluster,
                "modules": int(len(positions)),
                "libraries": libraries,
                "library_ids": ";".join(sorted(meta["sample_id"].astype(str).unique())),
                "maximum_library_module_fraction": maximum_fraction,
                "mitochondrial_top50": mitochondrial,
                "ribosomal_top50": ribosomal,
                "target_lineage_score": soup["target_score"],
                "top_other_cell_type": soup["top_other_cell_type"],
                "top_other_score": soup["top_other_score"],
                "score_margin": soup["score_margin"],
                "epithelial_mesenchymal_exception": soup["epithelial_mesenchymal_exception"],
                "soup_doublet": soup["soup_doublet"],
                "accepted": accepted,
                "reason": ";".join(reasons),
                "top50_genes": ";".join(top50),
            }
        )
        if accepted:
            retained.append(cluster)
            marker_frames[cluster] = pd.DataFrame({"weight": average[order]}, index=gene_names[order])

    cluster_to_state = {cluster: "{}__BA_S{:02d}".format(lineage, index + 1) for index, cluster in enumerate(retained)}
    for cluster, state_id in cluster_to_state.items():
        module_ids = module.obs.iloc[cluster_positions[cluster]]["module_id"].astype(str)
        mapping_index = mapping.set_index("module_id")
        mapping_index.loc[module_ids, "biology_adapted_state"] = state_id
        mapping = mapping_index.reset_index()

    orthogonal = STRICT.orthogonalize_state_genes(retained, marker_frames) if retained else {}
    state_gene_rows = []
    diag_rows = []
    score_rows = []
    lineage_mask = all_log.obs["parent_cell_type"].astype(str).eq(lineage).to_numpy()
    lineage_log = all_log[lineage_mask].copy()
    counts_by_sample = lineage_log.obs["sample_id"].astype(str).value_counts().to_dict()
    for cluster in retained:
        state_id = cluster_to_state[cluster]
        positions = cluster_positions[cluster]
        meta = module.obs.iloc[positions]
        library_counts = meta["sample_id"].astype(str).value_counts()
        raw_marker = marker_frames[cluster].sort_values("weight", ascending=False)
        orth_marker = orthogonal[cluster].sort_values("weight", ascending=False)
        diag_rows.append(
            {
                "parent_cell_type": lineage,
                "state_id": state_id,
                "candidate_cluster": cluster,
                "modules": int(len(positions)),
                "libraries": int(library_counts.shape[0]),
                "library_ids": ";".join(sorted(library_counts.index)),
                "maximum_library_module_fraction": float(library_counts.max() / len(positions)),
                "orthogonal_genes": int(len(orth_marker)),
                "top10_genes": ";".join(raw_marker.index[:10].astype(str)),
            }
        )
        orth_rank = {gene: index + 1 for index, gene in enumerate(orth_marker.index)}
        for rank, (gene, row) in enumerate(raw_marker.iterrows(), start=1):
            state_gene_rows.append(
                {
                    "parent_cell_type": lineage,
                    "state_id": state_id,
                    "gene": str(gene),
                    "weight": float(row["weight"]),
                    "raw_top50_rank": rank,
                    "orthogonal": gene in orth_rank,
                    "orthogonal_rank": orth_rank.get(gene, np.nan),
                }
            )
        genes = orth_marker.index.astype(str).tolist()
        if not genes:
            continue
        score_name = "ba_score_{}".format(state_id)
        sc.tl.score_genes(lineage_log, genes, score_name=score_name, random_state=0)
        score_series = lineage_log.obs.groupby("sample_id", observed=True)[score_name].mean()
        for _, design_row in design.iterrows():
            sample_id = str(design_row["library_id"])
            score_rows.append(
                {
                    "parent_cell_type": lineage,
                    "state_id": state_id,
                    "sample_id": sample_id,
                    "treatment_label": design_row["treatment_label"],
                    "lineage_cells": int(counts_by_sample.get(sample_id, 0)),
                    "mean_state_score": float(score_series.get(sample_id, np.nan)),
                    "score_method": "scanpy.tl.score_genes_mean_within_library_biology_adapted",
                }
            )

    filter_frame = pd.DataFrame(filter_rows)
    diagnostics = pd.DataFrame(diag_rows)
    state_genes = pd.DataFrame(state_gene_rows)
    scores = pd.DataFrame(score_rows)
    contrasts = STRICT.descriptive_contrasts(scores) if not scores.empty else pd.DataFrame()
    alignment = STRICT.p03_alignment(state_genes.loc[state_genes["orthogonal"].eq(True)], contrasts) if not state_genes.empty and not contrasts.empty else pd.DataFrame()
    dossier = state_dossier(diagnostics, contrasts, alignment)

    write_table(mapping, output_dir / "module_to_biology_adapted_state.tsv.gz")
    write_table(filter_frame, output_dir / "candidate_state_filter_log.tsv")
    write_table(diagnostics, output_dir / "state_recurrence_diagnostics.tsv")
    write_table(state_genes, output_dir / "state_genes_top50_orthogonal.tsv")
    write_table(scores, output_dir / "sample_state_scores.tsv")
    write_table(contrasts, output_dir / "state_score_contrasts_descriptive.tsv")
    write_table(alignment, output_dir / "state_p03_direction_alignment.tsv")
    write_table(dossier, output_dir / "state_biological_dossier.tsv")
    status = {
        "parent_cell_type": lineage,
        "status": "PASS",
        "result_class": "accepted_biology_adapted_states" if retained else "no_state_after_biology_specificity_filters",
        "cells": lineage_cells,
        "modules_input": int(module.n_obs),
        "modules_after_relative_trim": int(keep.sum()),
        "candidate_clusters": int(candidate_labels.nunique()),
        "accepted_states": int(len(retained)),
        "trim_lower": lower,
        "trim_upper": upper,
        "elapsed_seconds": float(time.perf_counter() - started),
        "figures": 0,
    }
    write_yaml(output_dir / "lineage_status.yaml", status)
    logger.info("lineage_complete lineage=%s modules=%d candidates=%d states=%d elapsed=%.1f", lineage, module.n_obs, candidate_labels.nunique(), len(retained), status["elapsed_seconds"])
    return status


def combine(lineage_root, filename):
    frames = []
    for path in sorted(lineage_root.glob("*/" + filename)):
        try:
            frame = pd.read_csv(path, sep="\t")
        except pd.errors.EmptyDataError:
            continue
        if not frame.empty:
            frames.append(frame)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def execute(mode):
    logger = setup_logger(mode)
    strict_phase = yaml.safe_load((P05 / "phase_status.yaml").read_text(encoding="utf-8"))
    if strict_phase.get("status") != "PASS":
        raise RuntimeError("Strict P05 module source has not passed")
    all_log = ad.read_h5ad(NORMALIZED)
    design = pd.read_csv(P05 / "sample_design.tsv", sep="\t")
    strict_summary = pd.read_csv(P05 / "lineage_run_summary.tsv", sep="\t")
    if mode == "smoke":
        lineages = ["Epithelial_malignant", "CAF_fibroblast", "Macrophage_myeloid"]
        lineage_root = OUT / "_smoke" / "lineages"
    else:
        lineages = strict_summary["parent_cell_type"].astype(str).tolist()
        lineage_root = OUT / "lineages"
    statuses = []
    for index, lineage in enumerate(lineages, start=1):
        logger.info("progress lineage=%d/%d name=%s", index, len(lineages), lineage)
        statuses.append(run_lineage(all_log, design, lineage, lineage_root / lineage, logger))
    summary = pd.DataFrame(statuses)
    root = OUT / "_smoke" if mode == "smoke" else OUT
    write_table(summary, root / "lineage_run_summary.tsv")
    for filename in (
        "candidate_state_filter_log.tsv",
        "state_recurrence_diagnostics.tsv",
        "state_genes_top50_orthogonal.tsv",
        "sample_state_scores.tsv",
        "state_score_contrasts_descriptive.tsv",
        "state_p03_direction_alignment.tsv",
        "state_biological_dossier.tsv",
    ):
        write_table(combine(lineage_root, filename), root / filename)
    payload = {
        "phase_id": "P05_biology_adapted",
        "status": "PASS",
        "mode": mode,
        "source": "P05 strict per-library NMF weights",
        "lineages": int(len(lineages)),
        "modules_input": int(summary["modules_input"].sum()),
        "accepted_states": int(summary["accepted_states"].sum()),
        "parameters": {
            "relative_trim_each_tail": TRIM_QUANTILE,
            "pcs": N_PCS,
            "neighbors": N_NEIGHBORS,
            "leiden_resolution": LEIDEN_RESOLUTION,
            "minimum_modules": MIN_MODULES,
            "minimum_libraries": MIN_LIBRARIES,
            "maximum_library_module_fraction": MAX_LIBRARY_FRACTION,
            "top_genes": TOP_GENES,
            "mitochondrial_or_ribosomal_top50_limit": MITO_RIBO_TOP50_LIMIT,
        },
        "statistics": "descriptive_library_or_pool_effect_directions; no_FDR_gate",
        "figures": 0,
    }
    write_yaml(root / "phase_status.yaml", payload)
    logger.info("mode_complete mode=%s lineages=%d states=%d", mode, len(lineages), payload["accepted_states"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["smoke", "formal"])
    args = parser.parse_args()
    execute(args.mode)


if __name__ == "__main__":
    main()
