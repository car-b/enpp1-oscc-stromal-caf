#!/usr/bin/env python
"""Independent verification of the biology-adapted P05 state products."""

from pathlib import Path
import os

for variable in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(variable, "8")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import yaml


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "计算分析结果_严格模板复现版"
P05 = RESULT / "P05_nmf_states"
ADAPTED = P05 / "biology_adapted"
STRICT_LINEAGES = P05 / "lineages"
NORMALIZED = P05 / "normalized" / "p01_log_normalized.h5ad"
P03 = RESULT / "P03_pseudobulk_factorial"
OUT = ADAPTED / "verification"
OUT.mkdir(parents=True, exist_ok=True)

Q = 0.05
PCS = 30
NEIGHBORS = 30
RESOLUTION = 1.0
MIN_MODULES = 5
MIN_LIBRARIES = 3
MAX_LIBRARY_FRACTION = 0.5
TOP = 50
SOUP_MARGIN = 0.2
CONTRASTS = {
    "C1": ("PC-1/ENPP1 inhibitor", "Control"),
    "C2": ("anti-PD-1", "Control"),
    "C3": ("Combination", "Control"),
    "C4": ("Combination", "PC-1/ENPP1 inhibitor"),
    "C5": ("Combination", "anti-PD-1"),
}


def read_table(path):
    try:
        return pd.read_csv(path, sep="\t")
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def record(rows, check, scope, passed, observed, expected, note=""):
    rows.append({"check_id": check, "scope": scope, "status": "PASS" if passed else "FAIL", "observed": str(observed), "expected": str(expected), "note": note})


def sorted_labels(values):
    def key(value):
        text = str(value)
        return (0, int(text)) if text.isdigit() else (1, text)
    return sorted([str(x) for x in values], key=key)


def orthogonalize(order, markers):
    mutable = {state: markers[state].copy() for state in order}
    result = {}
    for index, state in enumerate(order):
        a = mutable[state].copy()
        for later in order[index + 1:]:
            b = mutable[later].copy()
            for gene in sorted(set(a.index).intersection(b.index)):
                av, bv = float(a.loc[gene, "weight"]), float(b.loc[gene, "weight"])
                if av > bv:
                    b = b.drop(gene)
                elif av < bv:
                    a = a.drop(gene)
                else:
                    a, b = a.drop(gene), b.drop(gene)
            mutable[later] = b
        result[state] = a
    return result


def verify_soup(all_log, lineage, cluster, top50, row):
    existing = [gene for gene in top50 if gene in all_log.var_names]
    name = "verify_soup_{}_{}".format(lineage, cluster)
    sc.tl.score_genes(all_log, existing, score_name=name, random_state=0)
    means = all_log.obs.groupby("parent_cell_type", observed=True)[name].mean()
    target = float(means.get(lineage, np.nan))
    others = means.drop(index=lineage, errors="ignore")
    other_type = str(others.idxmax())
    other = float(others.max())
    margin = other - target
    exception = lineage == "Epithelial_malignant" and other_type in {"CAF_fibroblast", "Perivascular"} and margin > SOUP_MARGIN
    soup = margin > SOUP_MARGIN and not exception
    return target, other_type, other, margin, exception, soup


def expected_contrasts(scores):
    if scores.empty or "state_id" not in scores.columns:
        return pd.DataFrame(columns=["state_id", "contrast", "score_difference"])
    rows = []
    for state_id, subset in scores.groupby("state_id", observed=True):
        for contrast, (target, reference) in CONTRASTS.items():
            a = subset.loc[subset["treatment_label"].eq(target), "mean_state_score"]
            b = subset.loc[subset["treatment_label"].eq(reference), "mean_state_score"]
            rows.append((str(state_id), contrast, float(a.mean() - b.mean())))
    return pd.DataFrame(rows, columns=["state_id", "contrast", "score_difference"])


def verify_lineage(lineage, all_log, design, rows):
    scope = lineage
    strict_path = STRICT_LINEAGES / lineage / "nmf_module_weights.h5ad"
    folder = ADAPTED / "lineages" / lineage
    status = yaml.safe_load((folder / "lineage_status.yaml").read_text(encoding="utf-8"))
    if not strict_path.exists():
        record(rows, "A10", scope, status["accepted_states"] == 0, status["accepted_states"], 0)
        return

    module = ad.read_h5ad(strict_path)
    weights = np.asarray(module.X, dtype=np.float32)
    genes = module.var_names.astype(str).to_numpy()
    mapping = read_table(folder / "module_to_biology_adapted_state.tsv.gz")
    filter_log = read_table(folder / "candidate_state_filter_log.tsv")
    if not filter_log.empty:
        filter_log["candidate_cluster"] = filter_log["candidate_cluster"].astype(str)
    state_genes = read_table(folder / "state_genes_top50_orthogonal.tsv")
    scores = read_table(folder / "sample_state_scores.tsv")
    contrasts = read_table(folder / "state_score_contrasts_descriptive.tsv")
    alignment = read_table(folder / "state_p03_direction_alignment.tsv")

    graph = ad.AnnData(X=weights.copy(), obs=module.obs.copy(), var=module.var.copy())
    sc.pp.highly_variable_genes(graph, subset=True)
    sums = np.asarray(graph.X.sum(axis=1)).ravel()
    lower, upper = float(np.quantile(sums, Q)), float(np.quantile(sums, 1 - Q))
    keep = (sums >= lower) & (sums <= upper)
    observed_sums = pd.to_numeric(mapping["hvg_weight_sum"], errors="coerce").to_numpy()
    observed_keep = ~mapping["relative_extreme_module"].astype(str).str.lower().eq("true").to_numpy()
    record(rows, "A11", scope, np.max(np.abs(sums - observed_sums)) < 2e-4, "max_diff={:.3g}".format(np.max(np.abs(sums - observed_sums))), "<2e-4")
    record(rows, "A12", scope, np.array_equal(keep, observed_keep), int(keep.sum()), int(observed_keep.sum()))
    record(rows, "A13", scope, abs(lower - float(mapping["relative_trim_lower"].iloc[0])) < 2e-6 and abs(upper - float(mapping["relative_trim_upper"].iloc[0])) < 2e-6, "{:.6g};{:.6g}".format(lower, upper), "stored bounds")

    clustered = graph[keep].copy()
    sc.pp.pca(clustered, n_comps=min(PCS, clustered.n_obs - 1, clustered.n_vars - 1))
    sc.pp.neighbors(clustered, n_neighbors=min(NEIGHBORS, clustered.n_obs - 1))
    sc.tl.leiden(clustered, resolution=RESOLUTION, key_added="candidate_cluster", random_state=0)
    observed_clusters = pd.to_numeric(
        mapping.set_index("module_id").loc[clustered.obs_names, "candidate_cluster"],
        errors="raise",
    ).astype(int).astype(str).to_numpy()
    recomputed_clusters = clustered.obs["candidate_cluster"].astype(str).to_numpy()
    record(rows, "A14", scope, np.array_equal(observed_clusters, recomputed_clusters), int(pd.Series(recomputed_clusters).nunique()), int(pd.Series(observed_clusters).nunique()))

    positions_all = module.obs_names.get_indexer(clustered.obs_names)
    markers = {}
    accepted_clusters = []
    cluster_positions = {}
    filter_index = filter_log.set_index("candidate_cluster")
    cluster_metrics_ok = True
    top_ok = True
    soup_ok = True
    accept_ok = True
    for cluster in sorted_labels(clustered.obs["candidate_cluster"].astype(str).unique()):
        local = clustered.obs["candidate_cluster"].astype(str).eq(cluster).to_numpy()
        positions = positions_all[local]
        cluster_positions[cluster] = positions
        meta = module.obs.iloc[positions]
        vc = meta["sample_id"].astype(str).value_counts()
        average = weights[positions].mean(axis=0)
        order = np.argsort(-average, kind="mergesort")[:TOP]
        top50 = genes[order].tolist()
        row = filter_index.loc[cluster]
        cluster_metrics_ok &= int(row["modules"]) == len(positions) and int(row["libraries"]) == len(vc) and abs(float(row["maximum_library_module_fraction"]) - float(vc.max() / len(positions))) < 1e-10
        top_ok &= str(row["top50_genes"]) == ";".join(top50)
        recurrent = len(positions) >= MIN_MODULES and len(vc) >= MIN_LIBRARIES and float(vc.max() / len(positions)) <= MAX_LIBRARY_FRACTION
        mito = sum(g.upper().startswith("MT-") for g in top50) >= 2
        ribo = sum(g.upper().startswith("RP") for g in top50) >= 2
        if recurrent:
            target, other_type, other, margin, exception, soup = verify_soup(all_log, lineage, cluster, top50, row)
            soup_ok &= abs(target - float(row["target_lineage_score"])) < 2e-6 and other_type == str(row["top_other_cell_type"]) and abs(other - float(row["top_other_score"])) < 2e-6 and abs(margin - float(row["score_margin"])) < 2e-6 and soup == str(row["soup_doublet"]).lower().startswith("true")
        else:
            soup = False
        expected_accept = recurrent and not mito and not ribo and not soup
        observed_accept = str(row["accepted"]).lower().startswith("true")
        accept_ok &= expected_accept == observed_accept
        if expected_accept:
            accepted_clusters.append(cluster)
            markers[cluster] = pd.DataFrame({"weight": average[order]}, index=genes[order])
    record(rows, "A15", scope, cluster_metrics_ok, cluster_metrics_ok, True)
    record(rows, "A16", scope, top_ok, top_ok, True)
    record(rows, "A17", scope, soup_ok, soup_ok, True, "independent score_genes lineage-specificity recalculation")
    record(rows, "A18", scope, accept_ok, len(accepted_clusters), int(status["accepted_states"]))

    expected_states = {cluster: "{}__BA_S{:02d}".format(lineage, i + 1) for i, cluster in enumerate(accepted_clusters)}
    state_map_ok = True
    for cluster, state_id in expected_states.items():
        module_ids = module.obs.iloc[cluster_positions[cluster]]["module_id"].astype(str)
        observed = mapping.set_index("module_id").loc[module_ids, "biology_adapted_state"].astype(str)
        state_map_ok &= observed.eq(state_id).all()
    record(rows, "A19", scope, state_map_ok, state_map_ok, True)

    orth = orthogonalize(accepted_clusters, markers) if accepted_clusters else {}
    genes_ok = True
    score_ok = True
    lineage_data = all_log[all_log.obs["parent_cell_type"].astype(str).eq(lineage).to_numpy()].copy()
    for cluster, state_id in expected_states.items():
        raw = markers[cluster].sort_values("weight", ascending=False)
        expected_gene_order = raw.index.astype(str).tolist()
        observed_gene_order = state_genes.loc[state_genes["state_id"].eq(state_id)].sort_values("raw_top50_rank")["gene"].astype(str).tolist()
        expected_orth = orth[cluster].sort_values("weight", ascending=False).index.astype(str).tolist()
        observed_orth = state_genes.loc[state_genes["state_id"].eq(state_id) & state_genes["orthogonal"].astype(str).str.lower().eq("true")].sort_values("orthogonal_rank")["gene"].astype(str).tolist()
        genes_ok &= expected_gene_order == observed_gene_order and expected_orth == observed_orth
        if expected_orth:
            name = "verify_score_{}".format(state_id)
            sc.tl.score_genes(lineage_data, expected_orth, score_name=name, random_state=0)
            means = lineage_data.obs.groupby("sample_id", observed=True)[name].mean()
            observed_scores = scores.loc[scores["state_id"].eq(state_id)].set_index("sample_id")["mean_state_score"]
            for sample_id in design["library_id"].astype(str):
                score_ok &= abs(float(means.get(sample_id, np.nan)) - float(observed_scores.loc[sample_id])) < 2e-6
    record(rows, "A20", scope, genes_ok, genes_ok, True, "top50 and author-style orthogonal assignment")
    record(rows, "A21", scope, score_ok, score_ok, True, "independent per-cell score_genes and library mean")

    expected_c = expected_contrasts(scores)
    if expected_c.empty and contrasts.empty:
        contrast_ok = True
    else:
        merged = expected_c.merge(contrasts[["state_id", "contrast", "score_difference"]], on=["state_id", "contrast"], suffixes=("_expected", "_observed"))
        contrast_ok = len(merged) == len(expected_c) == len(contrasts) and np.max(np.abs(merged["score_difference_expected"] - merged["score_difference_observed"])) < 2e-10
    record(rows, "A22", scope, contrast_ok, len(contrasts), len(expected_states) * 5)

    expected_alignment = []
    for state_id in expected_states.values():
        orth_genes = state_genes.loc[
            state_genes["state_id"].eq(state_id)
            & state_genes["orthogonal"].astype(str).str.lower().eq("true"),
            "gene",
        ].astype(str)
        p03_path = P03 / "models" / lineage / "contrast_results.tsv.gz"
        for contrast in CONTRASTS:
            score_hit = contrasts.loc[
                contrasts["state_id"].eq(state_id) & contrasts["contrast"].eq(contrast),
                "score_difference",
            ]
            score_difference = float(score_hit.iloc[0])
            if not p03_path.exists():
                expected_alignment.append((state_id, contrast, 0, np.nan, np.nan, np.nan, score_difference, "P03_not_estimable"))
                continue
            p03 = pd.read_csv(p03_path, sep="\t")
            matched = p03.loc[p03["contrast"].eq(contrast) & p03["variable"].isin(orth_genes)]
            median = float(matched["log_fc"].median()) if len(matched) else np.nan
            mean = float(matched["log_fc"].mean()) if len(matched) else np.nan
            fraction = float((matched["log_fc"] > 0).mean()) if len(matched) else np.nan
            if not np.isfinite(score_difference) or not np.isfinite(median):
                direction = "not_estimable"
            elif score_difference == 0 or median == 0:
                direction = "flat"
            elif np.sign(score_difference) == np.sign(median):
                direction = "concordant"
            else:
                direction = "discordant"
            expected_alignment.append((state_id, contrast, len(matched), median, mean, fraction, score_difference, direction))
    expected_a = pd.DataFrame(expected_alignment, columns=["state_id", "contrast", "p03_genes_matched", "p03_median_log_fc", "p03_mean_log_fc", "p03_fraction_positive", "state_score_difference", "direction_alignment"])
    if expected_a.empty and alignment.empty:
        alignment_ok = True
    else:
        observed_a = alignment[["state_id", "contrast", "p03_genes_matched", "p03_median_log_fc", "p03_mean_log_fc", "p03_fraction_positive", "state_score_difference", "direction_alignment"]]
        merged_a = expected_a.merge(observed_a, on=["state_id", "contrast"], suffixes=("_expected", "_observed"))
        alignment_ok = len(merged_a) == len(expected_a) == len(observed_a)
        alignment_ok &= (merged_a["p03_genes_matched_expected"].astype(int) == merged_a["p03_genes_matched_observed"].astype(int)).all()
        alignment_ok &= (merged_a["direction_alignment_expected"].astype(str) == merged_a["direction_alignment_observed"].astype(str)).all()
        for column in ("p03_median_log_fc", "p03_mean_log_fc", "p03_fraction_positive", "state_score_difference"):
            alignment_ok &= np.allclose(merged_a[column + "_expected"], merged_a[column + "_observed"], atol=2e-10, equal_nan=True)
    record(rows, "A23", scope, alignment_ok, len(alignment), len(expected_states) * 5, "independent P03 gene-direction alignment")


def main():
    rows = []
    all_log = ad.read_h5ad(NORMALIZED)
    design = pd.read_csv(P05 / "sample_design.tsv", sep="\t")
    summary = pd.read_csv(ADAPTED / "lineage_run_summary.tsv", sep="\t")
    phase = yaml.safe_load((ADAPTED / "phase_status.yaml").read_text(encoding="utf-8"))
    record(rows, "A00", "global", all_log.shape == (46976, 24439), all_log.shape, (46976, 24439))
    record(rows, "A01", "global", len(summary) == 13, len(summary), 13)
    record(rows, "A02", "global", int(summary["modules_input"].sum()) == 2905, int(summary["modules_input"].sum()), 2905)
    record(rows, "A03", "global", int(summary["accepted_states"].sum()) == int(phase["accepted_states"]), int(summary["accepted_states"].sum()), phase["accepted_states"])
    for lineage in summary["parent_cell_type"].astype(str):
        verify_lineage(lineage, all_log, design, rows)
    figures = [p for p in ADAPTED.rglob("*") if p.is_file() and p.suffix.lower() in {".png", ".pdf", ".svg", ".jpg", ".jpeg"}]
    record(rows, "A99", "global", len(figures) == 0, len(figures), 0)
    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "independent_verification.tsv", sep="\t", index=False)
    failures = audit.loc[audit["status"].eq("FAIL")]
    payload = {
        "phase_id": "P05_biology_adapted",
        "status": "PASS" if failures.empty else "FAIL",
        "checks": int(len(audit)),
        "passed": int(audit["status"].eq("PASS").sum()),
        "failed": int(len(failures)),
        "lineages": int(len(summary)),
        "modules_input": int(summary["modules_input"].sum()),
        "accepted_states": int(summary["accepted_states"].sum()),
        "figures": int(len(figures)),
    }
    (OUT / "independent_verification_summary.yaml").write_text(yaml.safe_dump(payload, allow_unicode=True, sort_keys=False), encoding="utf-8")
    print(yaml.safe_dump(payload, allow_unicode=True, sort_keys=False))
    if not failures.empty:
        print(failures.to_string(index=False))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
