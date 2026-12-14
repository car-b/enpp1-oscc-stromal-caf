#!/usr/bin/env python3
"""Independent P08 recomputation and contract verification."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd


def stable_hash(df: pd.DataFrame, columns: list[str]) -> str:
    clean = df.loc[:, columns].fillna("").astype(str).sort_values(columns, kind="mergesort")
    payload = clean.to_csv(sep="\t", index=False, lineterminator="\n").encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def add(rows: list[dict], check: str, observed, expected, passed: bool, detail: str = "") -> None:
    rows.append({"check": check, "observed": str(observed), "expected": str(expected),
                 "pass": bool(passed), "detail": detail})


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True)
    ap.add_argument("--root", required=True)
    args = ap.parse_args()
    project = Path(args.project).resolve()
    root = Path(args.root).resolve()
    out = root / "verification"
    out.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []

    mouse = pd.read_csv(root / "source_signatures/frozen_mouse_signatures.tsv.gz", sep="\t", dtype=str).fillna("")
    mapped = pd.read_csv(root / "human_signatures/all_mouse_signature_mapping_status.tsv.gz", sep="\t", dtype=str).fillna("")
    human = pd.read_csv(root / "human_signatures/one_to_one_human_signatures.tsv.gz", sep="\t", dtype=str).fillna("")
    lost = pd.read_csv(root / "human_signatures/ambiguous_and_unmapped_mouse_signature_rows.tsv.gz", sep="\t", dtype=str).fillna("")
    sig_manifest = pd.read_csv(root / "signature_version_manifest.tsv", sep="\t", dtype=str).fillna("")
    universes = pd.read_csv(root / "platform_coverage/platform_measured_gene_universes.tsv.gz", sep="\t", dtype=str).fillna("")
    coverage = pd.read_csv(root / "platform_coverage/signature_coverage_by_platform.tsv", sep="\t", dtype=str).fillna("")
    intersections = pd.read_csv(root / "platform_coverage/platform_measured_signature_intersections.tsv.gz", sep="\t", dtype=str).fillna("")
    core = pd.read_csv(root / "ortholog/one_to_one_core.tsv", sep="\t", dtype=str).fillna("")

    required_families = {"P03_receiver_positive_response", "P05_biology_adapted_NMF_state", "P06_CAF_positive_marker"}
    add(rows, "three_frozen_signature_families", set(mouse.signature_family), required_families,
        set(mouse.signature_family) == required_families)
    add(rows, "mouse_signature_row_id_unique", mouse.mouse_signature_row_id.nunique(), len(mouse),
        mouse.mouse_signature_row_id.nunique() == len(mouse))
    add(rows, "signature_gene_unique_within_set", mouse.duplicated(["signature_id", "mouse_symbol"]).sum(), 0,
        not mouse.duplicated(["signature_id", "mouse_symbol"]).any())

    p03 = mouse[mouse.signature_family.eq("P03_receiver_positive_response")].copy()
    p03["effect"] = pd.to_numeric(p03.source_weight_or_effect)
    p03["rank"] = pd.to_numeric(p03.source_rank)
    add(rows, "P03_positive_effect_only", int((p03.effect > 0).sum()), len(p03), bool((p03.effect > 0).all()))
    group_sizes = p03.groupby("signature_id").size()
    add(rows, "P03_top20_exact", sorted(group_sizes.unique()), [20], bool((group_sizes == 20).all()))
    add(rows, "P03_36_receiver_contrast_signatures", p03.signature_id.nunique(), 36, p03.signature_id.nunique() == 36)
    add(rows, "P03_no_FDR_gate", p03.adjusted_p_value.eq("").sum() < len(p03), True,
        p03.selection_rule.str.contains("no FDR gate", case=False).all(),
        "Adjusted p values are retained as diagnostics, not used as a binary inclusion gate")

    p05 = mouse[mouse.signature_family.eq("P05_biology_adapted_NMF_state")]
    p05_src = pd.read_csv(project / "计算分析结果_严格模板复现版/P05_nmf_states/biology_adapted/state_genes_top50_orthogonal.tsv",
                          sep="\t", dtype=str).fillna("")
    expected_p05 = p05_src[p05_src.orthogonal.str.lower().eq("true")][["state_id", "gene"]].drop_duplicates()
    observed_p05 = p05.assign(state_id=p05.source_state_or_contrast, gene=p05.mouse_symbol)[["state_id", "gene"]].drop_duplicates()
    diff_p05 = (set(map(tuple, expected_p05.to_numpy())) ^ set(map(tuple, observed_p05.to_numpy())))
    add(rows, "P05_exact_formal_orthogonal_rows", len(diff_p05), 0, not diff_p05)
    add(rows, "P05_31_biology_adapted_states", p05.signature_id.nunique(), 31, p05.signature_id.nunique() == 31)
    add(rows, "P05_strict_snapshot_not_promoted", mouse.source_file.str.contains("strict_snapshot").sum(), 0,
        not mouse.source_file.str.contains("strict_snapshot").any())

    p06 = mouse[mouse.signature_family.eq("P06_CAF_positive_marker")]
    p06_src = pd.read_csv(project / "计算分析结果_严格模板复现版/P06_caf_state_regulon/core/caf_state_positive_markers.tsv.gz",
                          sep="\t", dtype=str).fillna("")
    expected_p06 = set(map(tuple, p06_src[["cluster", "gene"]].drop_duplicates().to_numpy()))
    observed_p06 = set(map(tuple, p06[["source_state_or_contrast", "mouse_symbol"]].drop_duplicates().to_numpy()))
    add(rows, "P06_exact_complete_positive_markers", len(expected_p06 ^ observed_p06), 0, expected_p06 == observed_p06)
    add(rows, "P06_four_CAF_states", p06.signature_id.nunique(), 4, p06.signature_id.nunique() == 4)

    add(rows, "one_to_one_mouse_unique", core.mouse_symbol.nunique(), len(core), core.mouse_symbol.nunique() == len(core))
    add(rows, "one_to_one_human_unique", core.human_hgnc.nunique(), len(core), core.human_hgnc.nunique() == len(core))
    add(rows, "Ensembl_ortholog_one2one_only", set(core.ensembl_orthology_type), {"ortholog_one2one"},
        set(core.ensembl_orthology_type) == {"ortholog_one2one"})
    lookup = core.set_index("mouse_symbol")
    expected_h = mapped.mouse_symbol.map(lookup.human_hgnc).fillna("")
    add(rows, "human_mapping_recomputed_from_core", int((expected_h != mapped.human_hgnc).sum()), 0,
        bool((expected_h == mapped.human_hgnc).all()))
    add(rows, "human_table_one_to_one_only", set(human.mapping_class), {"one_to_one"}, set(human.mapping_class) == {"one_to_one"})
    add(rows, "ambiguous_unmapped_physically_separate", set(lost.mapping_class) & {"one_to_one"}, set(),
        "one_to_one" not in set(lost.mapping_class))
    add(rows, "mapping_partition_complete", len(human) + len(lost), len(mapped), len(human) + len(lost) == len(mapped))
    uppercase_pseudo = human[(human.mouse_symbol.str.upper() == human.human_hgnc) &
                             (~human.mouse_symbol.isin(core.mouse_symbol))]
    add(rows, "no_uppercase_pseudo_ortholog", len(uppercase_pseudo), 0, len(uppercase_pseudo) == 0)

    versions = sig_manifest.signature_version.unique()
    add(rows, "single_frozen_signature_version", len(versions), 1, len(versions) == 1)
    recomputed_rows = []
    for sig_id, m in mouse.groupby("signature_id", sort=True):
        h = human[human.signature_id.eq(sig_id)]
        recomputed_rows.append({
            "signature_id": sig_id,
            "mouse": stable_hash(m, ["signature_id", "mouse_symbol", "source_rank", "source_weight_or_effect"]),
            "human": stable_hash(h, ["signature_id", "mouse_symbol", "human_hgnc", "human_ensembl"]),
        })
    recomputed = pd.DataFrame(recomputed_rows).set_index("signature_id")
    indexed = sig_manifest.set_index("signature_id")
    hash_ok = (recomputed.mouse == indexed.mouse_signature_sha256).all() and (recomputed.human == indexed.human_signature_sha256).all()
    add(rows, "per_signature_hash_recalculation", hash_ok, True, bool(hash_ok))
    cert = (root / "signature_freeze_certificate.yaml").read_text(encoding="utf-8")
    add(rows, "freeze_certificate_version_matches", versions[0] in cert, True, versions[0] in cert)
    add(rows, "validation_back_modification_forbidden", "validation_can_modify_signature: false" in cert, True,
        "validation_can_modify_signature: false" in cert)

    expected_pairs = set()
    observed_pairs = set(map(tuple, coverage[["dataset_id", "signature_id"]].to_numpy()))
    for dataset_id, u in universes.groupby("dataset_id"):
        symbols = set(u.loc[u.hgnc_symbol.ne(""), "hgnc_symbol"])
        ensembl = set(u.loc[u.human_ensembl.ne(""), "human_ensembl"])
        for sig_id, s in human.groupby("signature_id"):
            expected_pairs.add((dataset_id, sig_id))
            s = s.drop_duplicates("mouse_symbol")
            n = len(s)
            k = int((s.human_hgnc.isin(symbols) | s.human_ensembl.isin(ensembl)).sum())
            row = coverage[(coverage.dataset_id == dataset_id) & (coverage.signature_id == sig_id)]
            if len(row) != 1:
                add(rows, f"coverage_unique::{dataset_id}::{sig_id}", len(row), 1, False)
                continue
            observed_n = int(row.one_to_one_human_genes.iloc[0])
            observed_k = int(row.measured_intersection_genes.iloc[0])
            observed_fraction = float(row.coverage_fraction.iloc[0])
            ok = observed_n == n and observed_k == k and abs(observed_fraction - (k / n if n else 0)) < 1e-12
            if not ok:
                add(rows, f"coverage_recompute::{dataset_id}::{sig_id}", (observed_n, observed_k, observed_fraction),
                    (n, k, k / n if n else 0), False)
    add(rows, "coverage_cartesian_contract", len(observed_pairs), len(expected_pairs), observed_pairs == expected_pairs)
    coverage_failures = [r for r in rows if r["check"].startswith("coverage_recompute::") and not r["pass"]]
    add(rows, "all_coverage_values_independently_recomputed", len(coverage_failures), 0, not coverage_failures)
    method_gate_expected = coverage.measured_intersection_genes.astype(int).ge(1).map({True: "PASS", False: "UNAVAILABLE"})
    add(rows, "min_size_one_gate_exact", int((method_gate_expected != coverage.method_gate).sum()), 0,
        bool((method_gate_expected == coverage.method_gate).all()))
    add(rows, "no_extra_percentage_gate", set(coverage.gate_basis),
        {"downstream template-declared min-size=1; no extra percentage threshold"},
        set(coverage.gate_basis) == {"downstream template-declared min-size=1; no extra percentage threshold"})
    intersection_keys = set(map(tuple, intersections[["dataset_id", "signature_id", "mouse_symbol"]].to_numpy()))
    expected_intersection_rows = int(coverage.measured_intersection_genes.astype(int).sum())
    add(rows, "measured_intersection_row_count", len(intersection_keys), expected_intersection_rows,
        len(intersection_keys) == expected_intersection_rows)

    add(rows, "formal_platform_units", universes.dataset_id.nunique(), 13, universes.dataset_id.nunique() == 13)
    forbidden_model_tokens = ("coxph(", "surv(", "glm(", "metagen(", "logisticregression(")
    analysis_scripts = [project / "计算分析计划_严格模板复现版/scripts/p08_signature_freeze.py",
                        project / "计算分析计划_严格模板复现版/scripts/p08_environment_preflight.R"]
    code = "\n".join(p.read_text(encoding="utf-8", errors="ignore").lower() for p in analysis_scripts)
    outcome_hits = [x for x in forbidden_model_tokens if x in code]
    add(rows, "no_human_outcome_model", outcome_hits, [], not outcome_hits,
        "Response/survival labels may occur in provenance text, but no outcome-model function is present")
    plot_ext = {".png", ".pdf", ".svg", ".jpg", ".jpeg", ".tif", ".tiff"}
    plots = [p for p in root.rglob("*") if p.is_file() and p.suffix.lower() in plot_ext]
    add(rows, "plots_created", len(plots), 0, not plots)

    audit = pd.DataFrame(rows)
    audit.to_csv(out / "P08_independent_verification.tsv", sep="\t", index=False)
    passed = bool(audit["pass"].all())
    status = [
        "phase_id: P08", f"status: {'PASS' if passed else 'FAIL'}",
        f"checks_total: {len(audit)}", f"checks_passed: {int(audit['pass'].sum())}",
        f"signature_version: {versions[0] if len(versions) == 1 else 'INVALID'}",
        f"signatures: {mouse.signature_id.nunique()}", f"mouse_signature_rows: {len(mouse)}",
        f"one_to_one_human_rows: {len(human)}", f"platform_units: {universes.dataset_id.nunique()}",
        f"coverage_rows: {len(coverage)}", f"plots_created: {len(plots)}",
    ]
    (out / "P08_verification_status.yaml").write_text("\n".join(status) + "\n", encoding="utf-8")
    phase_status = [
        "phase_id: P08", "name: mouse_to_human_one_to_one_ortholog_and_signature_freeze",
        f"status: {'PASS' if passed else 'FAIL'}", f"completed_at: '2026-08-10'",
        f"signature_version: {versions[0] if len(versions) == 1 else 'INVALID'}",
        f"frozen_signatures: {mouse.signature_id.nunique()}", f"mouse_signature_rows: {len(mouse)}",
        f"one_to_one_human_rows: {len(human)}", f"ambiguous_or_unmapped_rows: {len(lost)}",
        f"platform_units: {universes.dataset_id.nunique()}",
        f"independent_checks: {len(audit)}", f"independent_checks_passed: {int(audit['pass'].sum())}",
        "getLDS_status: official_server_failed_and_recorded",
        "ortholog_fallback: same_biomaRt_2.54_same_Ensembl_108_getBM_homolog_cache",
        "coverage_gate: downstream_template_min_size_1_only_no_new_percentage_threshold",
        "human_outcomes_consumed: false", "plots_created: 0", "next_phases: [P09, P10]",
    ]
    (root / "P08_phase_status.yaml").write_text("\n".join(phase_status) + "\n", encoding="utf-8")
    print(json.dumps({"status": "PASS" if passed else "FAIL", "checks": len(audit),
                      "passed": int(audit["pass"].sum()), "signatures": int(mouse.signature_id.nunique()),
                      "platform_units": int(universes.dataset_id.nunique())}, ensure_ascii=False))
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
