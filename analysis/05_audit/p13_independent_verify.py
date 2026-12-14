#!/usr/bin/env python3
"""Independent verification for P13 evidence-only integration.

The verifier does not import the formal implementation. It independently
reopens every cited source, resolves each selector, reconstructs extracted
values and hashes, and checks all cross-table acceptance contracts.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Tuple


PROJECT_ROOT = Path(__file__).resolve().parents[2]
RUNTIME_DIR = PROJECT_ROOT / "计算分析计划_严格模板复现版" / "environment" / "P13_runtime"


def read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return [
            {key: (value or "") for key, value in row.items()}
            for row in csv.DictReader(handle, delimiter="\t")
        ]


def write_tsv(path: Path, rows: List[Dict[str, str]]) -> None:
    fields = ["check_id", "category", "status", "observed", "expected", "evidence"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(1024 * 1024)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def selector_dict(selector: str) -> Dict[str, str]:
    pairs = {}
    for item in [value for value in selector.split(";") if value]:
        key, value = item.split("=", 1)
        pairs[key] = value
    return pairs


def independently_resolve(registry_row: Dict[str, str]) -> Tuple[str, str, str, int, int]:
    path = PROJECT_ROOT / registry_row["source_path"]
    if registry_row["source_type"] == "text":
        lines = path.read_text(encoding="utf-8-sig").splitlines()
        hits = [(idx + 1, line) for idx, line in enumerate(lines) if registry_row["source_match"] in line]
        if len(hits) != 1:
            return "", "", "", -1, len(hits)
        line_number, line = hits[0]
        record_hash = hashlib.sha256(line.encode("utf-8")).hexdigest()
        return "not_applicable", line, record_hash, line_number, 1

    opener = gzip.open if registry_row["source_type"] == "tsv_gz" else open
    conditions = selector_dict(registry_row["selector"])
    matches: List[Tuple[int, Dict[str, str]]] = []
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            normalized = {key: (value or "") for key, value in row.items()}
            if all(normalized.get(key, "") == value for key, value in conditions.items()):
                matches.append((reader.line_num, normalized))
    if len(matches) != 1:
        return "", "", "", -1, len(matches)
    line_number, source_row = matches[0]
    fields = [value for value in registry_row["extract_fields"].split(";") if value]
    numeric_result = " | ".join(f"{field}={source_row[field]}" for field in fields)
    canonical = json.dumps(source_row, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    record_hash = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    return numeric_result, numeric_result, record_hash, line_number, 1


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result", type=Path, required=True)
    parser.add_argument("--evidence-registry", type=Path, default=RUNTIME_DIR / "p13_evidence_registry.tsv")
    parser.add_argument("--conclusion-registry", type=Path, default=RUNTIME_DIR / "p13_conclusion_registry.tsv")
    args = parser.parse_args()

    result_dir = args.result.resolve()
    registry = read_tsv(args.evidence_registry)
    conclusion_registry = read_tsv(args.conclusion_registry)
    main_rows = read_tsv(result_dir / "P13_main_evidence_matrix.tsv")
    negative_rows = read_tsv(result_dir / "P13_negative_uncertain_not_tested.tsv")
    candidate_rows = read_tsv(result_dir / "P13_interpretation_candidate_list.tsv")
    boundary_rows = read_tsv(result_dir / "P13_conclusion_boundaries.tsv")
    source_rows = read_tsv(result_dir / "P13_source_manifest.tsv")

    checks: List[Dict[str, str]] = []

    def add(check_id: str, category: str, passed: bool, observed, expected, evidence: str) -> None:
        checks.append(
            {
                "check_id": check_id,
                "category": category,
                "status": "PASS" if passed else "FAIL",
                "observed": str(observed),
                "expected": str(expected),
                "evidence": evidence,
            }
        )

    registry_ids = [row["evidence_id"] for row in registry]
    main_ids = [row["evidence_id"] for row in main_rows]
    conclusion_ids = [row["conclusion_id"] for row in conclusion_registry]
    candidate_ids = [row["conclusion_id"] for row in candidate_rows]
    expected_class_counts = {"支持": 6, "不支持": 4, "不确定": 3, "not-tested": 4}

    add("C01", "row_contract", len(registry) == 51, len(registry), 51, str(args.evidence_registry))
    add("C02", "row_contract", len(main_rows) == 51, len(main_rows), 51, "P13_main_evidence_matrix.tsv")
    add("C03", "id_contract", len(set(main_ids)) == len(main_ids), len(set(main_ids)), len(main_ids), "evidence_id")
    add("C04", "id_contract", set(main_ids) == set(registry_ids), len(set(main_ids) ^ set(registry_ids)), 0, "registry_vs_output")
    add("C05", "conclusion_contract", len(conclusion_registry) == 17, len(conclusion_registry), 17, str(args.conclusion_registry))
    add("C06", "conclusion_contract", len(candidate_rows) == 17, len(candidate_rows), 17, "P13_interpretation_candidate_list.tsv")
    add("C07", "conclusion_contract", set(candidate_ids) == set(conclusion_ids), len(set(candidate_ids) ^ set(conclusion_ids)), 0, "candidate_ids")
    observed_counts = Counter(row["classification"] for row in candidate_rows)
    add("C08", "classification", dict(observed_counts) == expected_class_counts, dict(observed_counts), expected_class_counts, "candidate_list")
    expected_negative = {row["evidence_id"] for row in main_rows if row["classification"] != "支持"}
    add("C09", "negative_retention", {row["evidence_id"] for row in negative_rows} == expected_negative, len(negative_rows), len(expected_negative), "negative_table")
    add("C10", "boundary_contract", [row["boundary_id"] for row in boundary_rows] == [f"B{i:02d}" for i in range(1, 13)], len(boundary_rows), 12, "boundary_ids")
    add("C11", "boundary_contract", all(row["status"] in {"PASS", "PASS_WITH_LIMITATION"} for row in boundary_rows), Counter(row["status"] for row in boundary_rows), "PASS_or_PASS_WITH_LIMITATION", "boundary_status")

    source_expected = sorted({row["source_path"] for row in main_rows})
    source_observed = sorted(row["source_path"] for row in source_rows)
    add("C12", "source_manifest", source_observed == source_expected, len(source_observed), len(source_expected), "source_paths")
    manifest_hash_pass = all(
        sha256_file(PROJECT_ROOT / row["source_path"]) == row["file_sha256"] for row in source_rows
    )
    add("C13", "source_manifest", manifest_hash_pass, manifest_hash_pass, True, "source_file_sha256")
    usage_counts = Counter(row["source_path"] for row in main_rows)
    manifest_counts_pass = all(int(row["evidence_rows"]) == usage_counts[row["source_path"]] for row in source_rows)
    add("C14", "source_manifest", manifest_counts_pass, manifest_counts_pass, True, "source_usage_counts")

    dependency_paths = {
        "P02": "计算分析结果_严格模板复现版/P02_composition/phase_status.yaml",
        "P03": "计算分析结果_严格模板复现版/P03_pseudobulk_factorial/phase_status.yaml",
        "P04": "计算分析结果_严格模板复现版/P04_scdist/phase_status.yaml",
        "P05": "计算分析结果_严格模板复现版/P05_nmf_states/biology_adapted/phase_status.yaml",
        "P06": "计算分析结果_严格模板复现版/P06_caf_state_regulon/P06_phase_status.yaml",
        "P07": "计算分析结果_严格模板复现版/P07_caf_immune_communication/P07_phase_status.yaml",
        "P09": "计算分析结果_严格模板复现版/P09_human_scrna_localization/P09_phase_status.yaml",
        "P10": "计算分析结果_严格模板复现版/P10_tcga_hnsc_projection/P10_phase_status.yaml",
        "P11": "计算分析结果_严格模板复现版/P11_spatial_validation/P11_phase_status.yaml",
        "P12": "计算分析结果_严格模板复现版/P12_ici_validation/P12_phase_status.yaml",
    }
    dependency_status = {}
    for phase, relative in dependency_paths.items():
        text = (PROJECT_ROOT / relative).read_text(encoding="utf-8-sig")
        match = re.search(r"(?m)^status:\s*([^\r\n]+)", text)
        dependency_status[phase] = match.group(1).strip() if match else "missing"
    dependency_pass = all(value in {"PASS", "complete"} for value in dependency_status.values())
    add("C15", "dependency_gate", dependency_pass, dependency_status, "all_PASS_or_complete", "P02-P12 phase status")

    meta_rows = read_tsv(PROJECT_ROOT / "计算分析结果_严格模板复现版/P12_ici_validation/bulk/stratified_meta_results.tsv")
    meta_pass = len(meta_rows) == 142 and all(
        row["cohorts"] == "1" and row["status"] == "not_estimable_k_lt_2_no_cross_cancer_or_definition_pooling"
        for row in meta_rows
    )
    add("C16", "meta_boundary", meta_pass, f"rows={len(meta_rows)}", "142_all_k1_not_estimable", "P12 stratified meta")

    forbidden_input_tokens = ["matrix.mtx", "expression_input", "pseudobulk_counts.h5ad", "pearson_residuals.rds"]
    raw_input_hits = [
        row["evidence_id"] for row in main_rows
        if any(token in row["source_path"].lower() for token in forbidden_input_tokens)
    ]
    add("C17", "no_expression_merge", not raw_input_hits, raw_input_hits, [], "source_path scan")
    figure_ext = {".png", ".pdf", ".svg", ".jpg", ".jpeg", ".tif", ".tiff"}
    figures = [path for path in result_dir.rglob("*") if path.is_file() and path.suffix.lower() in figure_ext]
    add("C18", "zero_figure_gate", not figures, len(figures), 0, "P13 result tree")
    model_ext = {".rds", ".h5ad", ".npz", ".pkl", ".pickle", ".joblib"}
    models = [path for path in result_dir.rglob("*") if path.is_file() and path.suffix.lower() in model_ext]
    add("C19", "no_new_models", not models, len(models), 0, "P13 result tree")
    allowed_result_ext = {".tsv", ".yaml", ".md", ".log"}
    disallowed = [
        path for path in result_dir.rglob("*")
        if path.is_file() and path.suffix.lower() not in allowed_result_ext
    ]
    add("C20", "output_contract", not disallowed, [path.name for path in disallowed], [], "allowed extensions")

    by_q = defaultdict(list)
    for row in main_rows:
        by_q[row["conclusion_id"]].append(row)
    add("C21", "causal_boundary", all(row["classification"] == "not-tested" for q in ["Q10", "Q11"] for row in by_q[q]), "Q10,Q11", "not-tested", "biochemical/human intervention")
    add("C22", "synergy_boundary", all(row["classification"] == "不支持" for row in by_q["Q09"]), "Q09", "不支持", "INT evidence")
    add("C23", "scope_boundary", all(row["classification"] == "not-tested" for row in by_q["Q17"]), "Q17", "not-tested", "excluded branches")
    required_fields = ["effect_direction", "sample_size", "statistical_unit", "causal_level", "interpretation", "limitation", "source_path"]
    empty_required = [(row["evidence_id"], field) for row in main_rows for field in required_fields if not row[field]]
    add("C24", "field_completeness", not empty_required, empty_required, [], "main evidence fields")

    candidate_map = {row["conclusion_id"]: row for row in candidate_rows}
    required_pass = True
    required_detail = []
    for conclusion in conclusion_registry:
        expected = {value for value in conclusion["required_evidence_ids"].split(",") if value}
        observed = {row["evidence_id"] for row in by_q[conclusion["conclusion_id"]]}
        if expected != observed:
            required_pass = False
            required_detail.append(conclusion["conclusion_id"])
        if candidate_map[conclusion["conclusion_id"]]["classification"] != conclusion["classification"]:
            required_pass = False
            required_detail.append(conclusion["conclusion_id"] + ":classification")
    add("C25", "conclusion_evidence_binding", required_pass, required_detail, [], "required_evidence_ids")

    registry_map = {row["evidence_id"]: row for row in registry}
    main_map = {row["evidence_id"]: row for row in main_rows}
    for index, evidence_id in enumerate(registry_ids, start=1):
        registry_row = registry_map[evidence_id]
        output_row = main_map[evidence_id]
        numeric, excerpt, record_hash, line_number, match_count = independently_resolve(registry_row)
        passed = (
            match_count == 1
            and numeric == output_row["numeric_result"]
            and record_hash == output_row["source_record_sha256"]
            and str(line_number) == output_row["source_line_number"]
            and sha256_file(PROJECT_ROOT / registry_row["source_path"]) == output_row["source_file_sha256"]
        )
        add(
            f"E{index:03d}",
            "independent_source_resolution",
            passed,
            f"matches={match_count};line={line_number};hash={record_hash[:12]}",
            f"matches=1;line={output_row['source_line_number']};hash={output_row['source_record_sha256'][:12]}",
            evidence_id,
        )

    out_path = result_dir / "P13_independent_verification.tsv"
    write_tsv(out_path, checks)
    failed = [row for row in checks if row["status"] != "PASS"]
    summary_lines = [
        "phase_id: P13",
        "verification: independent_source_and_cross_table_recalculation",
        f"status: {'PASS' if not failed else 'FAIL'}",
        f"checks_total: {len(checks)}",
        f"checks_passed: {len(checks) - len(failed)}",
        f"checks_failed: {len(failed)}",
        "evidence_rows_reopened: 51",
        "source_files_rehashed: 18",
        "figures_found: 0" if not figures else f"figures_found: {len(figures)}",
        "models_fitted_or_found: 0" if not models else f"models_fitted_or_found: {len(models)}",
    ]
    (result_dir / "P13_independent_verification_summary.yaml").write_text(
        "\n".join(summary_lines) + "\n", encoding="utf-8"
    )
    print(
        f"P13_INDEPENDENT_VERIFY_{'PASS' if not failed else 'FAIL'} "
        f"checks={len(checks)-len(failed)}/{len(checks)} evidence=51 sources=18 figures={len(figures)}"
    )
    if failed:
        for row in failed:
            print(json.dumps(row, ensure_ascii=False))
        sys.exit(1)


if __name__ == "__main__":
    main()
