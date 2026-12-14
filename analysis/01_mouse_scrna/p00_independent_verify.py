#!/usr/bin/env python3
"""Independent recomputation of P00 acceptance facts.

This verifier intentionally does not import p00_data_contract.py.
"""

from __future__ import annotations

import csv
import gzip
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
import yaml


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "原始数据" / "mouse_scrna_10x_matrices"
OUT = ROOT / "计算分析结果_严格模板复现版" / "P00_data_contract"


def now_iso() -> str:
    return datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")


def count_gzip_lines(path: Path) -> int:
    count = 0
    with gzip.open(path, "rb") as handle:
        while chunk := handle.read(8 * 1024 * 1024):
            count += chunk.count(b"\n")
    return count


def mm_dims(path: Path) -> tuple[int, int, int]:
    with gzip.open(path, "rt", encoding="ascii", errors="strict") as handle:
        for line in handle:
            if line.startswith("%") or not line.strip():
                continue
            values = tuple(int(x) for x in line.split())
            if len(values) != 3:
                raise ValueError(path)
            return values
    raise ValueError(f"No dimensions in {path}")


def load_tsv(name: str) -> pd.DataFrame:
    return pd.read_csv(OUT / name, sep="\t", dtype=str, keep_default_na=False)


def add(checks: list[dict[str, Any]], check_id: str, check: str, observed: Any, expected: Any, passed: bool) -> None:
    checks.append({
        "check_id": check_id,
        "check": check,
        "observed": observed,
        "expected": expected,
        "status": "PASS" if passed else "FAIL",
    })


def main() -> int:
    checks: list[dict[str, Any]] = []
    design = load_tsv("mouse_design_frozen.tsv")
    validation = load_tsv("mouse_matrix_validation.tsv")
    public = load_tsv("public_sample_endpoint_master.tsv")
    registry = load_tsv("public_dataset_registry.tsv")
    exclusions = load_tsv("exclusion_log.tsv")
    templates = load_tsv("template_asset_registry.tsv")

    raw_recount = []
    for folder in sorted((p for p in RAW.iterdir() if p.is_dir()), key=lambda p: p.name):
        dims = mm_dims(folder / "matrix.mtx.gz")
        features = count_gzip_lines(folder / "features.tsv.gz")
        barcodes = count_gzip_lines(folder / "barcodes.tsv.gz")
        raw_recount.append({"sample_id": folder.name, "features": features, "barcodes": barcodes, "mm_features": dims[0], "mm_barcodes": dims[1], "nnz": dims[2]})
    raw_frame = pd.DataFrame(raw_recount)
    add(checks, "IV01", "independent_mouse_triad_dimension_recount", int(((raw_frame.features == raw_frame.mm_features) & (raw_frame.barcodes == raw_frame.mm_barcodes)).sum()), 10, len(raw_frame) == 10 and bool(((raw_frame.features == raw_frame.mm_features) & (raw_frame.barcodes == raw_frame.mm_barcodes)).all()))

    expected_main = {"M19", "M96", "M2", "M6", "M10", "M18", "M8_9", "M93_81"}
    actual_main = set(design.loc[design.include_in_main_inference.str.lower() == "true", "library_id"])
    add(checks, "IV02", "frozen_main_ids_exact", "|".join(sorted(actual_main)), "|".join(sorted(expected_main)), actual_main == expected_main)
    expected_excluded = {"M13_14", "M90"}
    actual_excluded = set(design.loc[design.include_in_main_inference.str.lower() != "true", "library_id"])
    add(checks, "IV03", "frozen_excluded_ids_exact", "|".join(sorted(actual_excluded)), "M13_14|M90", actual_excluded == expected_excluded)

    main_design = design[design.library_id.isin(expected_main)]
    balance = main_design.treatment_label.value_counts().to_dict()
    expected_balance = {"Control": 2, "anti-PD-1": 2, "PC-1/ENPP1 inhibitor": 2, "Combination": 2}
    add(checks, "IV04", "four_arm_balance", str(balance), str(expected_balance), balance == expected_balance)
    factorial = set(zip(main_design.ENPP1_inhibition, main_design.PD1_blockade))
    add(checks, "IV05", "factorial_cells_complete", str(sorted(factorial)), "[('0','0'),('0','1'),('1','0'),('1','1')]", factorial == {("0", "0"), ("0", "1"), ("1", "0"), ("1", "1")})

    cells = dict(zip(raw_frame.sample_id, raw_frame.barcodes))
    main_cells = sum(int(cells[x]) for x in expected_main)
    total_cells = int(raw_frame.barcodes.sum())
    add(checks, "IV06", "main_cell_total_recomputed", main_cells, 71011, main_cells == 71011)
    add(checks, "IV07", "inventory_cell_total_recomputed", total_cells, 93665, total_cells == 93665)

    g103 = public[public.accession == "GSE103322"]
    g103_eligible = g103[g103.patient_level_eligible.str.lower() == "true"]
    g103_quarantine = g103[g103.key_status.str.startswith("QUARANTINED")]
    add(checks, "IV08", "GSE103322_contract", f"all={len(g103)};eligible={len(g103_eligible)};quarantine={len(g103_quarantine)};identified_patients={g103_eligible.patient_id.nunique()}", "5902;5793;109;17", len(g103) == 5902 and len(g103_eligible) == 5793 and len(g103_quarantine) == 109 and g103_eligible.patient_id.nunique() == 17)

    tcga = public[public.accession == "TCGA-HNSC"]
    primary_tcga = tcga[tcga.sample_type == "primary_tumor"]
    primary_survival = primary_tcga[primary_tcga.survival_sample_or_patient_match.str.lower() == "true"]
    primary_missing = set(primary_tcga.loc[primary_tcga.survival_sample_or_patient_match.str.lower() != "true", "sample_id"])
    add(checks, "IV09", "TCGA_HNSC_contract", f"all={len(tcga)};primary={len(primary_tcga)};met={sum(tcga.sample_type == 'metastatic')};normal={sum(tcga.sample_type == 'solid_tissue_normal')};primary_survival={len(primary_survival)}", "566;520;2;44;519", len(tcga) == 566 and len(primary_tcga) == 520 and sum(tcga.sample_type == "metastatic") == 2 and sum(tcga.sample_type == "solid_tissue_normal") == 44 and len(primary_survival) == 519 and primary_missing == {"TCGA-CQ-A4CA-01A"})

    g200 = public[public.accession == "GSE200996"]
    patient_stages = g200.groupby("patient_id").timepoint.nunique()
    add(checks, "IV10", "GSE200996_contract", f"libraries={len(g200)};patients={g200.patient_id.nunique()};paired={sum(patient_stages == 2)};barcode_all_1={all(g200.barcode_mapping_rate == '1.0')}", "25;19;6;true", len(g200) == 25 and g200.patient_id.nunique() == 19 and sum(patient_stages == 2) == 6 and all(g200.barcode_mapping_rate == "1.0"))

    g159 = public[public.accession == "GSE159067"]
    g159_endpoints = (~g159.response.str.startswith("NA_") & ~g159.survival_time.str.startswith("NA_") & ~g159.survival_event.str.startswith("NA_") & ~g159.pfs_time.str.startswith("NA_") & ~g159.pfs_event.str.startswith("NA_"))
    add(checks, "IV11", "GSE159067_endpoint_complete_rows", int(g159_endpoints.sum()), 102, len(g159) == 102 and bool(g159_endpoints.all()))

    g218 = public[public.accession == "GSE218989"]
    response_ok = ~g218.response.str.startswith("NA_")
    survival_absent = g218.survival_time.eq("NA_not_available") & g218.survival_event.eq("NA_not_available")
    add(checks, "IV12", "GSE218989_response_only_boundary", f"response={sum(response_ok)};survival_absent={sum(survival_absent)}", "355;355", len(g218) == 355 and bool(response_ok.all()) and bool(survival_absent.all()))

    geomx = public[public.accession == "GSE226134"]
    geomx_boundary = geomx.formal_role.eq("compartment_descriptive_only") & geomx.response.eq("NA_not_available") & geomx.formal_outcome_use.eq("excluded_by_frozen_plan_not_consumed")
    add(checks, "IV12b", "GSE226134_compartment_only_contract", f"normalized_segments={len(geomx)};normalized_patients={geomx.patient_id.nunique()};boundary_rows={sum(geomx_boundary)}", "201;47;201", len(geomx) == 201 and geomx.patient_id.nunique() == 47 and bool(geomx_boundary.all()))

    add(checks, "IV13", "formal_public_roles_unique", f"rows={len(registry)};accessions={registry.accession.nunique()};sources={registry.authoritative_source.nunique()}", "8;8;8", len(registry) == 8 and registry.accession.nunique() == 8 and registry.authoritative_source.nunique() == 8)
    required_exclusions = {"M13_14", "M90", "template01_MP_Cluster1_2", "template05_R_S_signature", "GSE226134_outcome", "MORRISON_survival"}
    add(checks, "IV14", "required_not_tested_boundaries", "|".join(sorted(required_exclusions & set(exclusions.entity))), "all_required", required_exclusions.issubset(set(exclusions.entity)))
    add(checks, "IV15", "template_assets", f"rows={len(templates)};valid={sum(templates.asset_status == 'PASS')};sha256_unique={templates.sha256.nunique()}", "10;10;10", len(templates) == 10 and bool((templates.asset_status == "PASS").all()) and templates.sha256.nunique() == 10)

    figure_files = [p.name for p in OUT.rglob("*") if p.is_file() and p.suffix.lower() in {".png", ".jpg", ".jpeg", ".svg", ".pdf"}]
    add(checks, "IV16", "no_figure_outputs_in_P00", len(figure_files), 0, not figure_files)

    verify_path = OUT / "independent_verification.tsv"
    with verify_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(checks[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(checks)
    passed = all(row["status"] == "PASS" for row in checks)
    summary = {
        "phase_id": "P00",
        "verified_at": now_iso(),
        "verification_method": "independent raw-header/line recount plus output-contract recomputation; execution module not imported",
        "status": "PASS" if passed else "FAIL",
        "checks_passed": sum(row["status"] == "PASS" for row in checks),
        "checks_total": len(checks),
    }
    with (OUT / "independent_verification_summary.yaml").open("w", encoding="utf-8") as handle:
        yaml.safe_dump(summary, handle, allow_unicode=True, sort_keys=False)

    status_path = OUT / "phase_status.yaml"
    with status_path.open("r", encoding="utf-8") as handle:
        phase = yaml.safe_load(handle)
    execution_pass = phase.get("acceptance_passed") == phase.get("acceptance_total")
    phase["execution_acceptance"] = "PASS" if execution_pass else "FAIL"
    phase["independent_verification"] = summary["status"]
    phase["independent_verification_checks"] = f"{summary['checks_passed']}/{summary['checks_total']}"
    phase["status"] = "PASS" if execution_pass and passed else "FAIL"
    with status_path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(phase, handle, allow_unicode=True, sort_keys=False)

    print(yaml.safe_dump(summary, allow_unicode=True, sort_keys=False))
    return 0 if passed else 2


if __name__ == "__main__":
    sys.exit(main())
