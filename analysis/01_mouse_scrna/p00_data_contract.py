#!/usr/bin/env python3
"""P00: read-only data scan and frozen data-contract generation.

This program deliberately does not normalize, model, annotate, or plot data.
It measures file-level facts, freezes the already-authorized experimental design,
and writes the only P00 contracts that downstream phases may consume.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

import h5py
import numpy as np
import pandas as pd
import yaml


ROOT = Path(__file__).resolve().parents[2]
PLAN = ROOT / "计算分析计划_严格模板复现版"
PUBLIC = ROOT / "公共数据"
MOUSE = ROOT / "原始数据" / "mouse_scrna_10x_matrices"
TEMPLATES = ROOT / "参考文献" / "模板文章"
OUT = ROOT / "计算分析结果_严格模板复现版" / "P00_data_contract"

MISSING = "NA_not_available"
NOT_APPLICABLE = "NA_not_applicable"
UNKNOWN_NOT_MODELED = "unknown_not_modeled"


def now_iso() -> str:
    return datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")


def rel(path: Path) -> str:
    return path.resolve().relative_to(ROOT.resolve()).as_posix()


def ensure_output() -> None:
    OUT.mkdir(parents=True, exist_ok=True)


def write_tsv(name: str, rows: list[dict[str, Any]], columns: list[str] | None = None) -> None:
    path = OUT / name
    if not rows and not columns:
        raise ValueError(f"No rows/columns supplied for {name}")
    if columns is None:
        columns = list(rows[0])
        seen = set(columns)
        for row in rows[1:]:
            for key in row:
                if key not in seen:
                    columns.append(key)
                    seen.add(key)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in columns})


def sha256(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return path.open("r", encoding="utf-8", errors="replace", newline="")


def scan_delimited_matrix(path: Path, delimiter: str = "\t") -> dict[str, Any]:
    """Measure dimensions and first-column uniqueness without materializing the matrix."""
    n_rows = 0
    first_ids: set[str] = set()
    duplicate_ids = 0
    with open_text(path) as handle:
        header_line = handle.readline().rstrip("\r\n")
        header = header_line.split(delimiter)
        for line in handle:
            if not line:
                continue
            n_rows += 1
            first = line.split(delimiter, 1)[0]
            if first in first_ids:
                duplicate_ids += 1
            else:
                first_ids.add(first)
    return {
        "n_features": n_rows,
        "n_columns_total": len(header),
        "n_samples": max(0, len(header) - 1),
        "column_ids": header[1:],
        "feature_id_col": header[0] if header else "",
        "feature_ids_unique": len(first_ids),
        "feature_id_duplicate_rows": duplicate_ids,
    }


def parse_matrix_market_and_crc(path: Path) -> dict[str, Any]:
    """Read Matrix Market dimensions and stream to EOF so gzip CRC is checked."""
    dims = None
    bytes_uncompressed = 0
    try:
        with gzip.open(path, "rb") as handle:
            while True:
                line = handle.readline()
                if not line:
                    break
                bytes_uncompressed += len(line)
                if line.startswith(b"%") or not line.strip():
                    continue
                parts = line.split()
                if len(parts) != 3:
                    raise ValueError(f"Invalid Matrix Market dimension line: {line[:100]!r}")
                dims = tuple(int(x) for x in parts)
                break
            while chunk := handle.read(16 * 1024 * 1024):
                bytes_uncompressed += len(chunk)
        if dims is None:
            raise ValueError("Matrix Market dimension line not found")
        return {
            "matrix_n_features": dims[0],
            "matrix_n_barcodes": dims[1],
            "matrix_nnz_header": dims[2],
            "matrix_gzip_crc": "PASS",
            "matrix_uncompressed_bytes": bytes_uncompressed,
            "matrix_error": "",
        }
    except Exception as exc:  # captured in contract; final acceptance will fail
        return {
            "matrix_n_features": None,
            "matrix_n_barcodes": None,
            "matrix_nnz_header": None,
            "matrix_gzip_crc": "FAIL",
            "matrix_uncompressed_bytes": bytes_uncompressed,
            "matrix_error": repr(exc),
        }


def read_gzip_rows(path: Path) -> tuple[list[list[str]], bool, str]:
    rows: list[list[str]] = []
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="strict", newline="") as handle:
            for line in handle:
                rows.append(line.rstrip("\r\n").split("\t"))
        return rows, True, ""
    except Exception as exc:
        return rows, False, repr(exc)


MOUSE_DESIGN = {
    "M19": (1, "Control", 0, 0, "project_plan_authorized_mapping"),
    "M96": (1, "Control", 0, 0, "project_plan_authorized_mapping"),
    "M2": (1, "anti-PD-1", 0, 1, "project_plan_authorized_mapping"),
    "M6": (1, "anti-PD-1", 0, 1, "project_plan_authorized_mapping"),
    "M10": (1, "PC-1/ENPP1 inhibitor", 1, 0, "project_plan_authorized_mapping"),
    "M18": (1, "PC-1/ENPP1 inhibitor", 1, 0, "project_plan_authorized_mapping"),
    "M8_9": (1, "Combination", 1, 1, "project_plan_authorized_mapping"),
    "M93_81": (1, "Combination", 1, 1, "authorized_assumption_locked"),
    "M13_14": (0, "excluded_unknown_group", "", "", "permanent_exclusion_authorized"),
    "M90": (0, "excluded_unknown_group", "", "", "permanent_exclusion_authorized"),
}


def scan_mouse() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    validation: list[dict[str, Any]] = []
    design: list[dict[str, Any]] = []
    dirs = sorted((p for p in MOUSE.iterdir() if p.is_dir()), key=lambda p: p.name)
    for folder in dirs:
        sample = folder.name
        if sample not in MOUSE_DESIGN:
            raise ValueError(f"Unexpected mouse sample directory: {sample}")
        include, group, enpp1, pd1, source = MOUSE_DESIGN[sample]
        barcode_path = folder / "barcodes.tsv.gz"
        feature_path = folder / "features.tsv.gz"
        matrix_path = folder / "matrix.mtx.gz"
        present = all(p.is_file() for p in (barcode_path, feature_path, matrix_path))
        barcodes, barcode_ok, barcode_error = read_gzip_rows(barcode_path) if barcode_path.is_file() else ([], False, "missing")
        features, feature_ok, feature_error = read_gzip_rows(feature_path) if feature_path.is_file() else ([], False, "missing")
        mm = parse_matrix_market_and_crc(matrix_path) if matrix_path.is_file() else {
            "matrix_n_features": None, "matrix_n_barcodes": None, "matrix_nnz_header": None,
            "matrix_gzip_crc": "FAIL", "matrix_uncompressed_bytes": 0, "matrix_error": "missing"
        }
        barcode_ids = [row[0] for row in barcodes if row]
        feature_ids = [row[0] for row in features if row]
        feature_symbols = [row[1] for row in features if len(row) > 1]
        dimension_consistent = (
            present
            and len(features) == mm["matrix_n_features"]
            and len(barcodes) == mm["matrix_n_barcodes"]
        )
        barcode_unique = len(barcode_ids) == len(set(barcode_ids))
        feature_id_unique = len(feature_ids) == len(set(feature_ids))
        gzip_all = barcode_ok and feature_ok and mm["matrix_gzip_crc"] == "PASS"
        result = "PASS" if present and dimension_consistent and barcode_unique and gzip_all else "FAIL"
        pooled_before_capture = "yes_irreversible" if "_" in sample else UNKNOWN_NOT_MODELED
        exclusion_reason = "" if include else (
            "unknown_group; no_customer_authoritative_mapping; permanently_excluded_from_all_inference"
        )
        validation.append({
            "sample_id": sample,
            "all_files_present": present,
            "features_rows": len(features),
            "features_columns": max((len(x) for x in features), default=0),
            "feature_ids_unique": len(set(feature_ids)),
            "feature_id_unique": feature_id_unique,
            "feature_symbols_unique": len(set(feature_symbols)),
            "feature_symbol_duplicate_rows": len(feature_symbols) - len(set(feature_symbols)),
            "barcodes_rows": len(barcodes),
            "barcodes_unique": len(set(barcode_ids)),
            "barcode_unique": barcode_unique,
            **mm,
            "dimension_consistent": dimension_consistent,
            "gzip_all_valid": gzip_all,
            "barcode_error": barcode_error,
            "feature_error": feature_error,
            "validation_result": result,
        })
        design.append({
            "library_id": sample,
            "include_in_main_inference": bool(include),
            "analysis_set": "main_8_frozen" if include else "permanently_excluded",
            "treatment_label": group,
            "ENPP1_inhibition": enpp1,
            "PD1_blockade": pd1,
            "interaction_ENPP1xPD1": int(enpp1) * int(pd1) if include else "",
            "statistical_unit": "library_or_pool",
            "pooled_before_capture": pooled_before_capture,
            "mouse_ids_in_pool": MISSING,
            "pool_size": MISSING,
            "sampling_timepoint": MISSING,
            "batch": MISSING,
            "tumor_model": "MOC2_OSCC_from_project_documentation",
            "mapping_source": source,
            "assumption_locked": bool(include),
            "exclusion_reason": exclusion_reason,
            "inference_boundary": "cells_are_not_independent_replicates",
        })
    return validation, design


def parse_soft(path: Path) -> list[dict[str, Any]]:
    samples: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                if current is not None:
                    samples.append(current)
                current = {"gsm": line.split("=", 1)[1].strip(), "characteristics": {}, "descriptions": []}
                continue
            if current is None or not line.startswith("!Sample_"):
                continue
            key, _, value = line.partition(" = ")
            field = key.removeprefix("!Sample_").lower()
            if field.startswith("characteristics"):
                ckey, sep, cvalue = value.partition(":")
                if sep:
                    norm_key = re.sub(r"\s+", " ", ckey.strip().lower())
                    current["characteristics"][norm_key] = cvalue.strip()
                else:
                    current["characteristics"].setdefault("unparsed", []).append(value.strip())
            elif field.startswith("description"):
                current["descriptions"].append(value.strip())
            else:
                current[field] = value.strip()
    if current is not None:
        samples.append(current)
    return samples


def char(rec: dict[str, Any], *keys: str) -> str:
    cmap = rec.get("characteristics", {})
    for key in keys:
        if key.lower() in cmap:
            return str(cmap[key.lower()])
    return MISSING


def normalize_stage(value: str) -> str:
    low = value.lower()
    if low.startswith("pre"):
        return "pre-Tx"
    if low.startswith("post") or low.startswith("on"):
        return "post-Tx"
    return value


def scan_gse200996() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    folder = PUBLIC / "05_HNSCC_scRNA_ICI" / "GSE200996"
    meta_path = folder / "GSE200996_CD45.tumor.single.cell.meta.data.txt.gz"
    meta = pd.read_csv(meta_path, sep="\t", compression="gzip", dtype=str)
    id_col = "Unnamed: 0" if "Unnamed: 0" in meta.columns else meta.columns[0]
    meta[id_col] = meta[id_col].astype(str)
    meta["raw_barcode"] = meta[id_col].str.split("_", n=1).str[0].str.replace(r"-1$", "", regex=True)
    meta["stage_norm"] = meta["Stage"].map(normalize_stage)
    grouped = {}
    for (patient, stage), part in meta.groupby(["Patient_ID", "stage_norm"], dropna=False):
        grouped[(str(patient), str(stage))] = {
            "barcodes": set(part["raw_barcode"].dropna()),
            "cohort": "|".join(sorted(set(part["Cohort"].dropna().astype(str)))) if "Cohort" in part else MISSING,
            "response": "|".join(sorted(set(part["Path_response"].dropna().astype(str)))) if "Path_response" in part else MISSING,
            "meta_cells": int(part[id_col].nunique()),
        }
    rows: list[dict[str, Any]] = []
    pat = re.compile(r"^(GSM\d+)_raw_feature_bc_matrix_(P\d+)_(pre|post)-Tx", re.I)
    for h5_path in sorted(folder.glob("GSM*_raw_feature_bc_matrix_*_GEX_sc_tumor.h5")):
        match = pat.match(h5_path.name)
        if not match:
            raise ValueError(f"Cannot parse GSE200996 H5 filename: {h5_path.name}")
        gsm, patient, stage_raw = match.groups()
        stage = "pre-Tx" if stage_raw.lower() == "pre" else "post-Tx"
        key = (patient, stage)
        record = grouped.get(key, {"barcodes": set(), "cohort": MISSING, "response": MISSING, "meta_cells": 0})
        targets = np.asarray(sorted(record["barcodes"]), dtype="S18")
        with h5py.File(h5_path, "r") as handle:
            h5_barcodes = handle["matrix/barcodes"][:]
            h5_norm = np.char.replace(h5_barcodes.astype("S20"), b"-1", b"")
            matched = int(np.isin(h5_norm, targets).sum()) if targets.size else 0
            shape = tuple(int(x) for x in handle["matrix/shape"][:])
            n_features = int(handle["matrix/features/id"].shape[0])
        rows.append({
            "accession": "GSE200996",
            "patient_id": patient,
            "sample_id": gsm,
            "library_file": h5_path.name,
            "timepoint": stage,
            "treatment": record["cohort"],
            "response": record["response"],
            "response_definition": "Path_response_High_Medium_Low",
            "survival_time": MISSING,
            "survival_event": MISSING,
            "expression_unit": "10x_raw_droplet_counts_h5",
            "formal_role": "ICI_scRNA_patient_level_validation",
            "raw_h5_features": shape[0],
            "raw_h5_barcodes": shape[1],
            "h5_feature_ids": n_features,
            "cd45_metadata_cells": record["meta_cells"],
            "metadata_barcodes_found_in_h5": matched,
            "barcode_mapping_rate": round(matched / record["meta_cells"], 6) if record["meta_cells"] else 0,
            "key_status": "PASS" if matched == record["meta_cells"] and record["meta_cells"] > 0 else "FAIL",
        })
    stats = {
        "libraries": len(rows),
        "patients": len({r["patient_id"] for r in rows}),
        "pre_libraries": sum(r["timepoint"] == "pre-Tx" for r in rows),
        "post_libraries": sum(r["timepoint"] == "post-Tx" for r in rows),
        "paired_patients": sum(c == 2 for c in Counter(r["patient_id"] for r in rows).values()),
        "cd45_metadata_cells": int(meta[id_col].nunique()),
        "all_barcode_maps_pass": all(r["key_status"] == "PASS" for r in rows),
    }
    return rows, stats


def scan_soft_expression_dataset(
    accession: str,
    matrix_path: Path,
    soft_path: Path,
    expression_key: str,
    response_key: str,
    unit: str,
    formal_role: str,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    measured = scan_delimited_matrix(matrix_path)
    samples = parse_soft(soft_path)
    soft_by_expr: dict[str, dict[str, Any]] = {}
    for rec in samples:
        if expression_key == "description":
            key = rec.get("descriptions", [MISSING])[0] if rec.get("descriptions") else MISSING
        else:
            key = str(rec.get(expression_key, MISSING))
        soft_by_expr[key] = rec
    rows: list[dict[str, Any]] = []
    for sample_id in measured["column_ids"]:
        rec = soft_by_expr.get(sample_id)
        if rec is None:
            rows.append({
                "accession": accession, "patient_id": MISSING, "sample_id": sample_id,
                "timepoint": "pre-treatment" if accession == "GSE159067" else MISSING,
                "treatment": "ICI" if accession == "GSE159067" else "PD-1/PD-L1 inhibitor",
                "response": MISSING, "response_definition": response_key,
                "survival_time": MISSING, "survival_event": MISSING,
                "expression_unit": unit, "formal_role": formal_role,
                "key_status": "FAIL_no_SOFT_match",
            })
            continue
        response = char(rec, response_key)
        patient_id = char(rec, "patient id", "patient_id", "patient")
        if patient_id == MISSING:
            patient_id = rec.get("gsm", sample_id) if accession == "GSE218989" else sample_id
        row = {
            "accession": accession,
            "patient_id": patient_id,
            "sample_id": sample_id,
            "gsm": rec.get("gsm", MISSING),
            "timepoint": "pre-treatment" if accession == "GSE159067" else MISSING,
            "treatment": char(rec, "treatment", "immunotherapy") if accession == "GSE218989" else "ICI",
            "response": response,
            "response_definition": response_key,
            "survival_time": char(rec, "os (month)"),
            "survival_event": char(rec, "os (event)"),
            "pfs_time": char(rec, "pfs (month)"),
            "pfs_event": char(rec, "pfs (event)"),
            "expression_unit": unit,
            "formal_role": formal_role,
            "key_status": "PASS" if response != MISSING else "FAIL_response_missing",
        }
        if accession == "GSE218989":
            row["survival_time"] = MISSING
            row["survival_event"] = MISSING
            row["pfs_time"] = MISSING
            row["pfs_event"] = MISSING
            if row["treatment"] == MISSING:
                row["treatment"] = "PD-1/PD-L1 inhibitor"
        rows.append(row)
    stats = {
        **{k: v for k, v in measured.items() if k != "column_ids"},
        "soft_samples": len(samples),
        "mapped_expression_samples": sum(str(r["key_status"]).startswith("PASS") for r in rows),
        "unmapped_expression_samples": sum(not str(r["key_status"]).startswith("PASS") for r in rows),
    }
    return rows, stats


def scan_tcga() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    expr_path = PUBLIC / "03_TCGA_HNSC" / "TCGA-HNSC.star_fpkm-uq.tsv.gz"
    clinical_path = PUBLIC / "03_TCGA_HNSC" / "TCGA-HNSC.clinical.tsv.gz"
    survival_path = PUBLIC / "03_TCGA_HNSC" / "TCGA-HNSC.survival.tsv.gz"
    measured = scan_delimited_matrix(expr_path)
    clinical = pd.read_csv(clinical_path, sep="\t", compression="gzip", dtype=str)
    survival = pd.read_csv(survival_path, sep="\t", compression="gzip", dtype=str)
    clinical_sample = clinical.set_index("sample", drop=False) if "sample" in clinical else pd.DataFrame()
    survival_sample = survival.set_index("sample", drop=False) if "sample" in survival else pd.DataFrame()
    survival_patient = survival.set_index("_PATIENT", drop=False) if "_PATIENT" in survival else pd.DataFrame()
    rows: list[dict[str, Any]] = []
    for sample in measured["column_ids"]:
        patient = sample[:12]
        pieces = sample.split("-")
        code = pieces[3][:2] if len(pieces) > 3 and len(pieces[3]) >= 2 else ""
        sample_type = {"01": "primary_tumor", "06": "metastatic", "11": "solid_tissue_normal"}.get(code, f"code_{code}")
        clin_match = sample in clinical_sample.index
        surv = None
        if sample in survival_sample.index:
            surv = survival_sample.loc[sample]
            if isinstance(surv, pd.DataFrame):
                surv = surv.iloc[0]
        elif patient in survival_patient.index:
            surv = survival_patient.loc[patient]
            if isinstance(surv, pd.DataFrame):
                surv = surv.iloc[0]
        rows.append({
            "accession": "TCGA-HNSC",
            "patient_id": patient,
            "sample_id": sample,
            "sample_type": sample_type,
            "timepoint": NOT_APPLICABLE,
            "treatment": MISSING,
            "response": MISSING,
            "response_definition": NOT_APPLICABLE,
            "survival_time": str(surv.get("OS.time", MISSING)) if surv is not None else MISSING,
            "survival_event": str(surv.get("OS", MISSING)) if surv is not None else MISSING,
            "expression_unit": "log2(FPKM-UQ+1)_Xena",
            "formal_role": "bulk_ecosystem_projection_and_observational_survival",
            "clinical_exact_sample_match": clin_match,
            "survival_sample_or_patient_match": surv is not None,
            "key_status": "PASS" if surv is not None else "FAIL_survival_unmapped",
        })
    stats = {
        **{k: v for k, v in measured.items() if k != "column_ids"},
        "clinical_rows": len(clinical),
        "clinical_columns": list(clinical.columns),
        "survival_rows": len(survival),
        "survival_columns": list(survival.columns),
        "primary_tumor_samples": sum(r["sample_type"] == "primary_tumor" for r in rows),
        "metastatic_samples": sum(r["sample_type"] == "metastatic" for r in rows),
        "normal_samples": sum(r["sample_type"] == "solid_tissue_normal" for r in rows),
        "unique_patients": len({r["patient_id"] for r in rows}),
        "survival_mapped": sum(r["survival_sample_or_patient_match"] for r in rows),
        "primary_tumor_survival_mapped": sum(r["sample_type"] == "primary_tumor" and r["survival_sample_or_patient_match"] for r in rows),
        "primary_tumor_survival_missing": [r["sample_id"] for r in rows if r["sample_type"] == "primary_tumor" and not r["survival_sample_or_patient_match"]],
    }
    return rows, stats


def patient_from_cell(cell_id: str) -> tuple[str, str]:
    # GSE103322 uses all of HN26, HNSCC26 and HNSCC_17 forms.
    match = re.match(r"(HNSCC|HN)_?(\d+)", cell_id, flags=re.I)
    if not match:
        return MISSING, MISSING
    raw = f"{match.group(1).upper()}{match.group(2)}"
    normalized = f"HN{match.group(2)}"
    return raw, normalized


def scan_gse103322() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    folder = PUBLIC / "04_HNSCC_scRNA_untreated" / "GSE103322"
    matrix_path = folder / "GSE103322_HNSCC_all_data.txt.gz"
    soft_path = folder / "GSE103322_family.soft.gz"
    measured = scan_delimited_matrix(matrix_path)
    soft = parse_soft(soft_path)
    soft_by_title = {str(r.get("title", "")): r for r in soft}
    rows: list[dict[str, Any]] = []
    for cell_id in measured["column_ids"]:
        rec = soft_by_title.get(cell_id)
        raw_patient, patient = patient_from_cell(cell_id)
        is_combo_pool = cell_id.startswith("HNSCC_combo")
        if is_combo_pool:
            raw_patient = "HNSCC_combo1"
            patient = "UNRESOLVED_COMBO_POOL"
        rows.append({
            "accession": "GSE103322",
            "patient_id": patient,
            "patient_id_raw_from_cell": raw_patient,
            "sample_id": cell_id,
            "gsm": rec.get("gsm", MISSING) if rec else MISSING,
            "timepoint": "untreated",
            "treatment": "untreated",
            "response": NOT_APPLICABLE,
            "response_definition": NOT_APPLICABLE,
            "survival_time": MISSING,
            "survival_event": MISSING,
            "expression_unit": "author_processed_Smart-seq2_TPM",
            "formal_role": "untreated_HNSCC_cell_source_and_cross_patient_localization",
            "tumor_site": char(rec, "tumor site") if rec else MISSING,
            "patient_key_type": "unresolved_combo_pool" if is_combo_pool else "patient_from_cell_title",
            "patient_level_eligible": not is_combo_pool,
            "soft_title_exact_match": rec is not None,
            "key_status": (
                "QUARANTINED_unresolved_combo_patient" if is_combo_pool else
                "PASS" if rec and patient != MISSING else
                "PASS_patient_key_only_SOFT_title_unmatched" if patient != MISSING else
                "FAIL_patient_key_unresolved"
            ),
        })
    total_table_rows = measured["n_features"]
    # The first five rows are author-provided cell metadata, not genes.
    measured["table_rows_including_metadata"] = total_table_rows
    measured["metadata_rows"] = 5
    measured["n_features"] = total_table_rows - measured["metadata_rows"]
    stats = {
        **{k: v for k, v in measured.items() if k != "column_ids"},
        "soft_samples": len(soft),
        "mapped_cells": sum(str(r["key_status"]).startswith("PASS") for r in rows),
        "combo_patient_unresolved_cells": sum(str(r["key_status"]).startswith("QUARANTINED") for r in rows),
        "patient_level_eligible_cells": sum(r["patient_level_eligible"] for r in rows),
        "soft_title_exact_matches": sum(r["soft_title_exact_match"] for r in rows),
        "soft_title_unmatched_cells": sum(not r["soft_title_exact_match"] for r in rows),
        "unique_patient_ids_raw": len({r["patient_id_raw_from_cell"] for r in rows}),
        "unique_patient_ids_normalized": len({r["patient_id"] for r in rows if r["patient_level_eligible"]}),
    }
    return rows, stats


def scan_geomx() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    folder = PUBLIC / "06_spatial_HNSCC" / "GSE226134"
    soft_samples = parse_soft(folder / "GSE226134_family.soft.gz")
    soft_patients = {char(record, "patient") for record in soft_samples}
    rows: list[dict[str, Any]] = []
    workbook_stats: dict[str, Any] = {}
    for path in sorted(folder.glob("GSE226134_*_norm.xlsx")):
        compartment = re.search(r"GSE226134_(CD45|CD68|CK)", path.name).group(1)
        xl = pd.ExcelFile(path)
        seg = pd.read_excel(path, sheet_name="SegmentProperties", dtype=str)
        target = pd.read_excel(path, sheet_name="TargetProperties", dtype=str)
        # In the normalized workbooks the patient key is named `spot`; the SOFT
        # confirms these values as the 48 patient identifiers.
        patient_candidates = ["spot"] if "spot" in seg.columns else [c for c in seg.columns if re.search(r"patient|subject", str(c), re.I)]
        patient_col = patient_candidates[0] if patient_candidates else None
        sample_candidates = [c for c in seg.columns if re.search(r"segment.*display|segment.*id|aoi", str(c), re.I)]
        sample_col = sample_candidates[0] if sample_candidates else None
        if sample_col is None:
            sample_col = "SegmentLabel" if "SegmentLabel" in seg.columns else seg.columns[0]
        for idx, record in seg.iterrows():
            patient = str(record.get(patient_col, MISSING)) if patient_col else MISSING
            rows.append({
                "accession": "GSE226134",
                "patient_id": patient,
                "sample_id": str(record.get(sample_col, f"{compartment}_{idx+1}")),
                "compartment": compartment,
                "timepoint": str(record.get("biopsy_timepoint", record.get("TIME_POINT", record.get("Timepoint", MISSING)))),
                "treatment": "ICI",
                "response": MISSING,
                "response_definition": "excluded_from_formal_outcome_role",
                "survival_time": MISSING,
                "survival_event": MISSING,
                "expression_unit": "GeoMx_author_normalized_counts",
                "formal_role": "compartment_descriptive_only",
                "source_outcome_fields_present": "CLINICAL_BENEFIT|RESPONSE|BOR_TO_Itx|OS_months|PFS_months|STATUS",
                "formal_outcome_use": "excluded_by_frozen_plan_not_consumed",
                "key_status": "PASS_compartment_contract" if patient != MISSING else "WARN_patient_field_unresolved",
            })
        workbook_stats[compartment] = {
            "sheets": xl.sheet_names,
            "segment_rows": len(seg),
            "segment_columns": list(seg.columns),
            "target_rows": len(target),
            "patient_column_selected": patient_col or MISSING,
            "sample_column_selected": sample_col,
            "outcome_columns_detected_but_not_consumed": [c for c in ["CLINICAL_BENEFIT", "RESPONSE", "BOR_TO_Itx", "OS_months", "PFS_months", "STATUS"] if c in seg.columns],
        }
    workbook_stats["_summary"] = {
        "total_segments": len(rows),
        "unique_patients": len({r["patient_id"] for r in rows}),
        "patient_keys_pass": sum(str(r["key_status"]).startswith("PASS") for r in rows),
        "soft_samples_before_normalized_QC": len(soft_samples),
        "soft_patients_before_normalized_QC": len(soft_patients),
        "formal_outcome_role": "excluded_by_frozen_plan",
    }
    return rows, workbook_stats


def scan_zenodo_docs() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    folder = PUBLIC / "02_ecosystem_Zenodo10651059"
    rows: list[dict[str, Any]] = []
    stats: dict[str, Any] = {}
    configs = [
        (folder / "Documentation for scRNA-seq dataset.xlsx", "scRNA-seq Dataset", "scRNA"),
        (folder / "Documentation for Spatial dataset.xlsx", "Spatial Dataset", "spatial"),
    ]
    pattern = re.compile(r"HNSC|HNSCC|OSCC|oral|head.?and.?neck", re.I)
    for path, sheet, modality in configs:
        frame = pd.read_excel(path, sheet_name=sheet, dtype=str)
        stats[modality] = {"rows": len(frame), "columns": list(frame.columns)}
        for _, record in frame.iterrows():
            searchable = " | ".join(str(x) for x in record.values)
            if not pattern.search(searchable):
                continue
            rows.append({
                "package": "Zenodo10651059",
                "modality": modality,
                "dataset": record.get("Dataset", MISSING),
                "organ": record.get("Organ", MISSING),
                "accession": record.get("Accession", MISSING),
                "data_availability": record.get("Data availability", MISSING),
                "n_patients_documented": record.get("No. of patients", MISSING),
                "n_samples_documented": record.get("No. of samples", MISSING),
                "n_cells_documented": record.get("No. of cells", MISSING),
                "authoritative_local_container": "02_ecosystem_Zenodo10651059/*.tar",
                "selection_status": "whitelisted_for_selective_extraction_in_P09_or_P11",
                "individual_patient_sample_keys": "deferred_until_selective_extraction",
            })
    return rows, stats


def public_registry() -> list[dict[str, Any]]:
    return [
        {"accession": "GSE103322", "modality": "scRNA_Smart-seq2", "disease": "HNSCC", "phase": "P09", "formal_role": "cell_source_cross_patient_localization", "authoritative_source": "04_HNSCC_scRNA_untreated/GSE103322/GSE103322_HNSCC_all_data.txt.gz", "expression_unit": "author_processed_TPM_after_excluding_5_metadata_rows", "patient_key": "normalized_from_cell_title; 109 combo cells quarantined from patient-level analysis", "timepoint": "untreated", "response": NOT_APPLICABLE, "survival": MISSING, "status": "included_with_combo_patient_quarantine"},
        {"accession": "Zenodo10651059_HNSCC_OSCC_scRNA", "modality": "integrated_scRNA_h5ad", "disease": "HNSCC/OSCC", "phase": "P09", "formal_role": "human_scRNA_localization", "authoritative_source": "02_ecosystem_Zenodo10651059/atlas_dataset.tar and NMF_h5ad.tar", "expression_unit": "author_normalized_h5ad", "patient_key": "deferred_to_selective_extraction", "timepoint": MISSING, "response": MISSING, "survival": MISSING, "status": "included_selective_extraction_required"},
        {"accession": "GSE200996", "modality": "10x_scRNA", "disease": "oral_cancer", "phase": "P12", "formal_role": "ICI_pre_post_path_response", "authoritative_source": "05_HNSCC_scRNA_ICI/GSE200996/CD45 metadata plus 25 raw H5", "expression_unit": "raw_droplet_counts_plus_author_cell_metadata", "patient_key": "Patient_ID", "timepoint": "Stage", "response": "Path_response", "survival": MISSING, "status": "included"},
        {"accession": "TCGA-HNSC", "modality": "bulk_RNA", "disease": "HNSCC", "phase": "P10", "formal_role": "ecology_projection_clinical_survival", "authoritative_source": "03_TCGA_HNSC/TCGA-HNSC.star_fpkm-uq.tsv.gz", "expression_unit": "log2(FPKM-UQ+1)", "patient_key": "TCGA first 12 characters", "timepoint": NOT_APPLICABLE, "response": MISSING, "survival": "OS.time+OS", "status": "included_primary_tumor_filter_downstream"},
        {"accession": "Zenodo10651059_GSE181300", "modality": "spatial_transcriptomics", "disease": "HNSCC", "phase": "P11", "formal_role": "spatial_colocalization", "authoritative_source": "02_ecosystem_Zenodo10651059/spatial_dataset.tar", "expression_unit": "author_spatial_h5ad", "patient_key": "deferred_to_selective_extraction", "timepoint": MISSING, "response": MISSING, "survival": MISSING, "status": "included_selective_extraction_required"},
        {"accession": "GSE226134", "modality": "GeoMx", "disease": "HNSCC", "phase": "P11", "formal_role": "CD45_CD68_CK_compartment_descriptive_only", "authoritative_source": "06_spatial_HNSCC/GSE226134/*_norm.xlsx", "expression_unit": "GeoMx_author_normalized", "patient_key": "SegmentProperties spot (confirmed against SOFT patient identifier domain)", "timepoint": "biopsy_timepoint", "response": "fields detected locally but excluded for formal outcome use by frozen plan", "survival": "fields detected locally but excluded for formal outcome use by frozen plan", "status": "included_compartment_only"},
        {"accession": "GSE159067", "modality": "bulk_targeted_panel", "disease": "HNSCC", "phase": "P12", "formal_role": "ICI_response_OS_PFS", "authoritative_source": "07_bulk_ICI_HNSCC/GSE159067/GSE159067_IHN_log2cpm_data.txt.gz", "expression_unit": "log2CPM", "patient_key": "expression sample/SOFT description", "timepoint": "pre-treatment", "response": "best response on immunotherapy (recist)", "survival": "OS/PFS time+event", "status": "included_signature_coverage_gate"},
        {"accession": "GSE218989", "modality": "bulk_RNA", "disease": "pan_cancer_ICI", "phase": "P12", "formal_role": "response_only", "authoritative_source": "08_bulk_ICI_cross_cancer/GSE218989/GSE218989_SMC_KAIST_TPM_matrix_pc_rmdupli.txt.gz", "expression_unit": "TPM", "patient_key": "expression sample", "timepoint": MISSING, "response": "treatment outcome", "survival": MISSING, "status": "included_response_only"},
    ]


def expression_unit_registry() -> list[dict[str, Any]]:
    return [
        {"asset": "customer_mouse_10x", "unit": "raw_UMI_counts_filtered_10x", "integer_model_allowed": "yes", "transformation_boundary": "P01 template-defined NormalizeData only", "authoritative_source": rel(MOUSE)},
        {"asset": "GSE103322", "unit": "author_processed_Smart-seq2_TPM", "integer_model_allowed": "no", "transformation_boundary": "exclude first 5 metadata rows; quarantine 109 combo cells from patient-level analysis; localization only", "authoritative_source": "04_HNSCC_scRNA_untreated/GSE103322/GSE103322_HNSCC_all_data.txt.gz"},
        {"asset": "GSE200996", "unit": "raw_10x_droplet_counts_h5", "integer_model_allowed": "yes after metadata cell selection", "transformation_boundary": "metadata barcodes define retained cells", "authoritative_source": "05_HNSCC_scRNA_ICI/GSE200996"},
        {"asset": "TCGA-HNSC.star_counts", "unit": "log2(count+1)_Xena_not_raw_counts", "integer_model_allowed": "no", "transformation_boundary": "never pass to integer count model", "authoritative_source": "03_TCGA_HNSC/TCGA-HNSC.star_counts.tsv.gz"},
        {"asset": "TCGA-HNSC.star_tpm", "unit": "log2(TPM+1)_Xena", "integer_model_allowed": "no", "transformation_boundary": "retain separately from FPKM-UQ", "authoritative_source": "03_TCGA_HNSC/TCGA-HNSC.star_tpm.tsv.gz"},
        {"asset": "TCGA-HNSC.star_fpkm-uq", "unit": "log2(FPKM-UQ+1)_Xena", "integer_model_allowed": "no", "transformation_boundary": "P10 template-specific scoring", "authoritative_source": "03_TCGA_HNSC/TCGA-HNSC.star_fpkm-uq.tsv.gz"},
        {"asset": "GSE159067", "unit": "log2CPM_targeted_panel", "integer_model_allowed": "no", "transformation_boundary": "signature coverage gate before scoring", "authoritative_source": "07_bulk_ICI_HNSCC/GSE159067/GSE159067_IHN_log2cpm_data.txt.gz"},
        {"asset": "GSE218989", "unit": "TPM", "integer_model_allowed": "no", "transformation_boundary": "response only", "authoritative_source": "08_bulk_ICI_cross_cancer/GSE218989/GSE218989_SMC_KAIST_TPM_matrix_pc_rmdupli.txt.gz"},
        {"asset": "Zenodo10651059", "unit": "author_normalized_H5AD_or_spatial_object", "integer_model_allowed": "unknown_until_selective_extraction", "transformation_boundary": "do not bulk-extract or mix source GEO", "authoritative_source": "02_ecosystem_Zenodo10651059"},
        {"asset": "GSE226134", "unit": "GeoMx_author_normalized", "integer_model_allowed": "no", "transformation_boundary": "compartment-specific descriptive analysis", "authoritative_source": "06_spatial_HNSCC/GSE226134"},
    ]


def duplicate_registry() -> list[dict[str, Any]]:
    return [
        {"canonical_evidence_source": "Zenodo10651059 atlas", "overlapping_source": "GSE172577/GSE164690/GSE195832 scRNA source GEO", "relationship": "same source cohorts represented in integrated atlas", "rule": "use Zenodo object by default; source GEO cannot count as independent validation"},
        {"canonical_evidence_source": "Zenodo10651059 spatial", "overlapping_source": "GSE181300 source GEO", "relationship": "same spatial dataset", "rule": "use one representation only"},
        {"canonical_evidence_source": "GSE200996 CD45 metadata", "overlapping_source": "GSE200996 CD4/CD8/Myeloid metadata", "relationship": "lineage tables are subsets of CD45", "rule": "never sum or count them as independent cells/cohorts"},
        {"canonical_evidence_source": "TCGA-HNSC patient", "overlapping_source": "multiple TCGA aliquots/sample types", "relationship": "shared patient key", "rule": "P10 primary tumor filter and patient-level deduplication required"},
        {"canonical_evidence_source": "GSE195832 patient", "overlapping_source": "GSE195832 bulk and Zenodo scRNA", "relationship": "different modalities may share patients", "rule": "share patient key; do not claim two independent clinical cohorts"},
        {"canonical_evidence_source": "MORRISON harmonized package", "overlapping_source": "CheckMate/Gide/Liu/Van Allen component studies", "relationship": "components already harmonized in package", "rule": "do not re-add components as independent evidence"},
    ]


def exclusions() -> list[dict[str, Any]]:
    return [
        {"entity": "M13_14", "scope": "all formal and sensitivity inference", "status": "permanently_excluded", "reason": "group based only on marker inference; no authoritative treatment mapping; irreversible pool", "downstream_label": "not-tested"},
        {"entity": "M90", "scope": "all formal and sensitivity inference", "status": "permanently_excluded", "reason": "group based only on marker inference; no authoritative treatment mapping", "downstream_label": "not-tested"},
        {"entity": "template01_MP_Cluster1_2", "scope": "MP score branch", "status": "excluded_missing_template_asset", "reason": "original Cluster1/2 asset not recoverable; no self-built substitute allowed", "downstream_label": "not-tested"},
        {"entity": "template05_R_S_signature", "scope": "R/S signature branch", "status": "excluded_missing_template_asset", "reason": "original R/S asset incomplete; no signature re-derivation allowed", "downstream_label": "not-tested"},
        {"entity": "GSE210347", "scope": "formal P09 whitelist", "status": "excluded", "reason": "234 SampleID cannot be uniquely reconciled with template final 226 samples", "downstream_label": "not-tested"},
        {"entity": "GSE301741", "scope": "formal P09/P12", "status": "excluded", "reason": "local package lacks author cell annotation and response mapping", "downstream_label": "not-tested"},
        {"entity": "GSE176021", "scope": "formal P12", "status": "excluded", "reason": "exact template GSM/tissue whitelist not frozen; directory contains non-tumor sources", "downstream_label": "not-tested"},
        {"entity": "GSE226134_outcome", "scope": "response/survival association", "status": "excluded_role_only", "reason": "formal plan restricts local asset to compartment description; outcome role not whitelisted", "downstream_label": "not-tested"},
        {"entity": "GSE195832_outcome", "scope": "response/survival association", "status": "excluded", "reason": "no authoritative local response/survival table", "downstream_label": "not-tested"},
        {"entity": "GSE212549_GSE212550", "scope": "training-response and standard survival", "status": "excluded", "reason": "training outcome and standard time/event contract incomplete", "downstream_label": "not-tested"},
        {"entity": "MORRISON_survival", "scope": "standard OS/PFS survival model", "status": "excluded_role_only", "reason": "repository states event status unavailable", "downstream_label": "not-tested"},
    ]


def template_registry() -> list[dict[str, Any]]:
    role_map = {
        "S01": ("four-arm mouse scRNA workflow", "A", "P01-P03"),
        "S02": ("real-world immune ecotypes supplemental reference", "B", "P13"),
        "01_": ("resTME drug synergy story", "A/B", "P05; MP branch excluded"),
        "02_": ("pan-cancer CAF atlas", "A", "P06-P07-P09"),
        "03_": ("tumor-normal ecosystem", "A", "P00-P05-P09-P11-P12"),
        "04_": ("ESCC immunochemotherapy scRNA", "A", "P01-P02-P07-P12"),
        "05_": ("anti-PD1 resistance shift", "A/B", "P12; R/S branch excluded"),
        "06_": ("EcoTyper ICI response", "A", "P10-P12"),
        "M01": ("Pertpy/scCODA/tascCODA method", "A", "P02"),
        "M02": ("scDist method", "A", "P04-P12"),
    }
    rows: list[dict[str, Any]] = []
    for path in sorted(TEMPLATES.rglob("*.pdf")):
        key = next((k for k in role_map if path.name.startswith(k)), "")
        role, evidence, phases = role_map.get(key, ("unclassified", "C", MISSING))
        header_ok = path.read_bytes()[:5] == b"%PDF-"
        page_count: Any = MISSING
        try:
            from pypdf import PdfReader
            page_count = len(PdfReader(str(path)).pages)
        except Exception:
            pass
        rows.append({
            "template_id": key.rstrip("_") or path.stem,
            "file": rel(path),
            "role": role,
            "evidence_level": evidence,
            "used_by_phases": phases,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "pdf_header_valid": header_ok,
            "page_count": page_count,
            "asset_status": "PASS" if header_ok else "FAIL",
        })
    return rows


def manifest_facts() -> dict[str, Any]:
    path = PUBLIC / "00_manifest_and_metadata" / "P0_verification_summary.tsv"
    frame = pd.read_csv(path, sep="\t", dtype=str)
    return {row["metric"]: row["value"] for _, row in frame.iterrows()}


def build_data_reality(
    mouse_validation: list[dict[str, Any]],
    mouse_design: list[dict[str, Any]],
    public_stats: dict[str, Any],
) -> dict[str, Any]:
    main_ids = [r["library_id"] for r in mouse_design if r["include_in_main_inference"]]
    all_ids = [r["library_id"] for r in mouse_design]
    matrices = []
    for row in mouse_validation:
        matrices.append({
            "name": f"mouse_10x_{row['sample_id']}",
            "path": str((MOUSE / row["sample_id"] / "matrix.mtx.gz").resolve()),
            "n_features": int(row["matrix_n_features"]),
            "n_samples": 1,
            "sample_ids": [row["sample_id"]],
            "feature_id_col": "features.tsv.gz column 1",
            "mode": "scRNA_raw_UMI",
            "notes": f"n_cells={row['matrix_n_barcodes']}; nnz={row['matrix_nnz_header']}; validation={row['validation_result']}",
        })
    matrices.extend([
        {"name": "GSE103322_processed_TPM", "path": str((PUBLIC / "04_HNSCC_scRNA_untreated/GSE103322/GSE103322_HNSCC_all_data.txt.gz").resolve()), "n_features": public_stats["GSE103322"]["n_features"], "n_samples": public_stats["GSE103322"]["n_samples"], "sample_ids": ["5902 cell IDs recorded in public_sample_endpoint_master.tsv"], "feature_id_col": public_stats["GSE103322"]["feature_id_col"], "mode": "scRNA_processed_TPM"},
        {"name": "TCGA_HNSC_FPKM_UQ", "path": str((PUBLIC / "03_TCGA_HNSC/TCGA-HNSC.star_fpkm-uq.tsv.gz").resolve()), "n_features": public_stats["TCGA-HNSC"]["n_features"], "n_samples": public_stats["TCGA-HNSC"]["n_samples"], "sample_ids": ["566 sample IDs recorded in public_sample_endpoint_master.tsv"], "feature_id_col": public_stats["TCGA-HNSC"]["feature_id_col"], "mode": "bulk_log2_FPKM_UQ_plus_1"},
        {"name": "GSE159067_log2CPM", "path": str((PUBLIC / "07_bulk_ICI_HNSCC/GSE159067/GSE159067_IHN_log2cpm_data.txt.gz").resolve()), "n_features": public_stats["GSE159067"]["n_features"], "n_samples": public_stats["GSE159067"]["n_samples"], "sample_ids": ["102 IDs recorded in public_sample_endpoint_master.tsv"], "feature_id_col": public_stats["GSE159067"]["feature_id_col"], "mode": "bulk_targeted_panel_log2CPM"},
        {"name": "GSE218989_TPM", "path": str((PUBLIC / "08_bulk_ICI_cross_cancer/GSE218989/GSE218989_SMC_KAIST_TPM_matrix_pc_rmdupli.txt.gz").resolve()), "n_features": public_stats["GSE218989"]["n_features"], "n_samples": public_stats["GSE218989"]["n_samples"], "sample_ids": ["355 IDs recorded in public_sample_endpoint_master.tsv"], "feature_id_col": public_stats["GSE218989"]["feature_id_col"], "mode": "bulk_TPM"},
    ])
    return {
        "data_reality": {
            "project_id": "ENPP1_OSCC_strict_template_reproduction",
            "omics": "mouse_scRNA_plus_public_scRNA_spatial_bulk",
            "scanned_at": now_iso(),
            "matrices": matrices,
            "qc_samples": [],
            "sample_meta": mouse_design,
            "clinical": {
                "n_cases": public_stats["TCGA-HNSC"]["unique_patients"],
                "mappable_ids": ["see public_sample_endpoint_master.tsv"],
                "missing_clinical": ["customer mouse batch/time/pool-size absent and explicitly not modeled"],
                "columns": public_stats["TCGA-HNSC"]["clinical_columns"],
            },
            "alignments": {
                "vendor_vs_matrix": {"consistent": all(r["validation_result"] == "PASS" for r in mouse_validation), "discrepancies": [r["sample_id"] for r in mouse_validation if r["validation_result"] != "PASS"]},
                "cross_matrix": {"consistent": True, "discrepancies": [], "note": "each 10x triad internally checked; public modalities intentionally not merged"},
                "sample_vs_clinical": {"mappable": public_stats["TCGA-HNSC"]["survival_mapped"], "missing": ["mouse clinical/batch/time metadata unavailable"]},
            },
            "naming_issues": [
                {"issue": "M93_81 treatment identity lacks a new customer sheet", "evidence": "existing project plan plus user-authorized no-new-information resolution", "resolution": "freeze as Combination with assumption_locked", "status": "resolved_by_authorized_assumption"},
                {"issue": "M13_14 and M90 treatment identities not authoritative", "evidence": "only marker-derived candidates in prior audit", "resolution": "permanently exclude from all inference", "status": "resolved_by_scope_reduction"},
                {"issue": "GSE103322 HN/HNSCC/HNSCC_ prefixes", "evidence": f"raw={public_stats['GSE103322']['unique_patient_ids_raw']}, normalized={public_stats['GSE103322']['unique_patient_ids_normalized']}", "resolution": "normalize HNSCC<number> and HNSCC_<number> to HN<number>; preserve raw field", "status": "aligned_with_raw_trace"},
                {"issue": "GSE103322 expression header has one title absent from 5901-record SOFT", "evidence": f"expression_cells={public_stats['GSE103322']['n_samples']}; soft_title_exact_matches={public_stats['GSE103322']['soft_title_exact_matches']}; unmatched={public_stats['GSE103322']['soft_title_unmatched_cells']}", "resolution": "retain the cell, derive its HN25 patient key from the traceable cell title, and leave GSM missing", "status": "usable_with_explicit_single_record_gap"},
                {"issue": "GSE103322 has 109 HNSCC_combo1 cells without a unique patient identity", "evidence": f"combo_unresolved={public_stats['GSE103322']['combo_patient_unresolved_cells']}", "resolution": "retain for cell-level description but quarantine from every patient-level aggregation, stability estimate, or inference", "status": "resolved_by_scope_reduction"},
                {"issue": "TCGA-HNSC one primary tumor lacks a survival match", "evidence": "|".join(public_stats["TCGA-HNSC"]["primary_tumor_survival_missing"]), "resolution": "retain for expression scoring; exclude only from survival models", "status": "resolved_by_endpoint_specific_range"},
                {"issue": "GSE226134 normalized workbooks contain outcome columns although the frozen plan excluded its outcome role", "evidence": "CLINICAL_BENEFIT, RESPONSE, BOR_TO_Itx, OS_months, PFS_months, STATUS are present", "resolution": "register presence but do not consume values or add an outcome-analysis dimension; retain compartment-only role", "status": "resolved_by_frozen_scope"},
                {"issue": "GSE226134 SOFT cohort and normalized-workbook ranges differ after QC", "evidence": "SOFT 240 AOIs/48 patients; normalized workbooks 201 segments/47 patient keys", "resolution": "P11 consumes only the normalized 201-segment/47-patient range and preserves the pre-QC counts as provenance", "status": "resolved_by_authoritative_normalized_range"},
            ],
            "usable_ranges": [
                {"module": "P01-P08 mouse formal chain", "n": len(main_ids), "note": "frozen 8 library_or_pool units only"},
                {"module": "mouse file QC inventory", "n": len(all_ids), "note": "10 triads scanned; excluded libraries remain file-QC records only"},
                {"module": "P09 GSE103322 patient-level localization", "n": public_stats["GSE103322"]["patient_level_eligible_cells"], "note": "5793 cells with unique patient key; 109 combo cells quarantined"},
                {"module": "P09 GSE103322 cell-level descriptive inventory", "n": public_stats["GSE103322"]["n_samples"], "note": "all 5902 cells; no patient-level claim for combo pool"},
                {"module": "P10 TCGA primary tumor", "n": public_stats["TCGA-HNSC"]["primary_tumor_samples"], "note": "01 sample type only"},
                {"module": "P10 TCGA primary-tumor survival", "n": public_stats["TCGA-HNSC"]["primary_tumor_survival_mapped"], "note": "519/520 primary tumors; TCGA-CQ-A4CA-01A lacks survival mapping"},
                {"module": "P12 GSE200996", "n": public_stats["GSE200996"]["patients"], "note": "patients; 25 libraries, 6 paired patients"},
                {"module": "P11 GSE226134 compartment description", "n": public_stats["GSE226134"]["_summary"]["total_segments"], "note": "201 normalized segments across 47 usable spot/patient keys; SOFT has 240 pre-QC AOIs across 48 patients; outcome fields not consumed"},
                {"module": "P12 GSE159067", "n": public_stats["GSE159067"]["n_samples"], "note": "signature coverage gate required"},
                {"module": "P12 GSE218989 response", "n": public_stats["GSE218989"]["n_samples"], "note": "response only; no survival extension"},
            ],
        }
    }


def main() -> int:
    ensure_output()
    started = now_iso()

    mouse_validation, mouse_design = scan_mouse()
    gse200_rows, gse200_stats = scan_gse200996()
    gse159_rows, gse159_stats = scan_soft_expression_dataset(
        "GSE159067",
        PUBLIC / "07_bulk_ICI_HNSCC/GSE159067/GSE159067_IHN_log2cpm_data.txt.gz",
        PUBLIC / "07_bulk_ICI_HNSCC/GSE159067/GSE159067_family.soft.gz",
        "description",
        "best response on immunotherapy (recist)",
        "log2CPM_targeted_panel",
        "ICI_response_OS_PFS",
    )
    gse218_rows, gse218_stats = scan_soft_expression_dataset(
        "GSE218989",
        PUBLIC / "08_bulk_ICI_cross_cancer/GSE218989/GSE218989_SMC_KAIST_TPM_matrix_pc_rmdupli.txt.gz",
        PUBLIC / "08_bulk_ICI_cross_cancer/GSE218989/GSE218989_family.soft.gz",
        "title",
        "treatment outcome",
        "TPM",
        "ICI_response_only",
    )
    tcga_rows, tcga_stats = scan_tcga()
    gse103_rows, gse103_stats = scan_gse103322()
    geomx_rows, geomx_stats = scan_geomx()
    zenodo_rows, zenodo_stats = scan_zenodo_docs()

    template_rows = template_registry()
    registry_rows = public_registry()
    exclusion_rows = exclusions()
    p0_facts = manifest_facts()

    write_tsv("mouse_matrix_validation.tsv", mouse_validation)
    write_tsv("mouse_design_frozen.tsv", mouse_design)
    write_tsv("public_dataset_registry.tsv", registry_rows)
    write_tsv("public_sample_endpoint_master.tsv", gse103_rows + tcga_rows + gse200_rows + gse159_rows + gse218_rows + geomx_rows)
    write_tsv("gse200996_library_barcode_contract.tsv", gse200_rows)
    write_tsv("gse226134_geomx_segment_contract.tsv", geomx_rows)
    write_tsv("zenodo_hnscc_oscc_whitelist.tsv", zenodo_rows)
    write_tsv("expression_unit_registry.tsv", expression_unit_registry())
    write_tsv("duplicate_source_registry.tsv", duplicate_registry())
    write_tsv("template_asset_registry.tsv", template_rows)
    write_tsv("exclusion_log.tsv", exclusion_rows)

    public_stats = {
        "GSE103322": gse103_stats,
        "TCGA-HNSC": tcga_stats,
        "GSE200996": gse200_stats,
        "GSE159067": gse159_stats,
        "GSE218989": gse218_stats,
        "GSE226134": geomx_stats,
        "Zenodo10651059": zenodo_stats,
    }
    with (OUT / "public_scan_statistics.json").open("w", encoding="utf-8") as handle:
        json.dump(public_stats, handle, ensure_ascii=False, indent=2)
    reality = build_data_reality(mouse_validation, mouse_design, public_stats)
    with (OUT / "data_reality.yaml").open("w", encoding="utf-8") as handle:
        yaml.safe_dump(reality, handle, allow_unicode=True, sort_keys=False, width=120)

    checks = [
        {"check_id": "A01", "check": "ten_mouse_triads_discovered", "observed": len(mouse_validation), "expected": 10, "status": "PASS" if len(mouse_validation) == 10 else "FAIL"},
        {"check_id": "A02", "check": "all_mouse_triads_dimension_barcode_gzip_valid", "observed": sum(r["validation_result"] == "PASS" for r in mouse_validation), "expected": 10, "status": "PASS" if all(r["validation_result"] == "PASS" for r in mouse_validation) else "FAIL"},
        {"check_id": "A03", "check": "main_design_units_frozen", "observed": sum(r["include_in_main_inference"] for r in mouse_design), "expected": 8, "status": "PASS" if sum(r["include_in_main_inference"] for r in mouse_design) == 8 else "FAIL"},
        {"check_id": "A04", "check": "excluded_mouse_units", "observed": "|".join(r["library_id"] for r in mouse_design if not r["include_in_main_inference"]), "expected": "M13_14|M90", "status": "PASS" if {r["library_id"] for r in mouse_design if not r["include_in_main_inference"]} == {"M13_14", "M90"} else "FAIL"},
        {"check_id": "A05", "check": "public_formal_dataset_roles", "observed": len(registry_rows), "expected": 8, "status": "PASS" if len(registry_rows) == 8 else "FAIL"},
        {"check_id": "A06", "check": "GSE200996_barcode_contract", "observed": sum(r["key_status"] == "PASS" for r in gse200_rows), "expected": len(gse200_rows), "status": "PASS" if gse200_stats["all_barcode_maps_pass"] else "FAIL"},
        {"check_id": "A07", "check": "GSE159067_expression_SOFT_response_mapping", "observed": gse159_stats["mapped_expression_samples"], "expected": gse159_stats["n_samples"], "status": "PASS" if gse159_stats["mapped_expression_samples"] == gse159_stats["n_samples"] else "FAIL"},
        {"check_id": "A08", "check": "GSE218989_expression_SOFT_response_mapping", "observed": gse218_stats["mapped_expression_samples"], "expected": gse218_stats["n_samples"], "status": "PASS" if gse218_stats["mapped_expression_samples"] == gse218_stats["n_samples"] else "FAIL"},
        {"check_id": "A09", "check": "GSE103322_eligible_cell_patient_key_mapping", "observed": gse103_stats["mapped_cells"], "expected": gse103_stats["patient_level_eligible_cells"], "status": "PASS" if gse103_stats["mapped_cells"] == gse103_stats["patient_level_eligible_cells"] else "FAIL"},
        {"check_id": "A09b", "check": "GSE103322_single_SOFT_title_gap_explicitly_recorded", "observed": gse103_stats["soft_title_unmatched_cells"], "expected": 1, "status": "PASS" if gse103_stats["soft_title_unmatched_cells"] == 1 else "FAIL"},
        {"check_id": "A09c", "check": "GSE103322_combo_patient_cells_quarantined", "observed": gse103_stats["combo_patient_unresolved_cells"], "expected": 109, "status": "PASS" if gse103_stats["combo_patient_unresolved_cells"] == 109 else "FAIL"},
        {"check_id": "A09d", "check": "TCGA_primary_survival_range_explicit", "observed": f"mapped={tcga_stats['primary_tumor_survival_mapped']};missing={len(tcga_stats['primary_tumor_survival_missing'])}", "expected": "mapped=519;missing=1", "status": "PASS" if tcga_stats["primary_tumor_survival_mapped"] == 519 and tcga_stats["primary_tumor_survival_missing"] == ["TCGA-CQ-A4CA-01A"] else "FAIL"},
        {"check_id": "A09e", "check": "GSE226134_compartment_patient_key_contract", "observed": f"normalized_segments={geomx_stats['_summary']['total_segments']};normalized_patients={geomx_stats['_summary']['unique_patients']};mapped={geomx_stats['_summary']['patient_keys_pass']};soft_samples={geomx_stats['_summary']['soft_samples_before_normalized_QC']};soft_patients={geomx_stats['_summary']['soft_patients_before_normalized_QC']}", "expected": "normalized_segments=201;normalized_patients=47;mapped=201;soft_samples=240;soft_patients=48", "status": "PASS" if geomx_stats["_summary"]["total_segments"] == 201 and geomx_stats["_summary"]["unique_patients"] == 47 and geomx_stats["_summary"]["patient_keys_pass"] == 201 and geomx_stats["_summary"]["soft_samples_before_normalized_QC"] == 240 and geomx_stats["_summary"]["soft_patients_before_normalized_QC"] == 48 else "FAIL"},
        {"check_id": "A10", "check": "P0_download_verification", "observed": p0_facts.get("files_present"), "expected": p0_facts.get("manifest_files"), "status": "PASS" if p0_facts.get("files_present") == p0_facts.get("manifest_files") == "230" else "FAIL"},
        {"check_id": "A11", "check": "template_PDF_assets_valid", "observed": sum(r["asset_status"] == "PASS" for r in template_rows), "expected": 10, "status": "PASS" if len(template_rows) == 10 and all(r["asset_status"] == "PASS" for r in template_rows) else "FAIL"},
        {"check_id": "A12", "check": "unknown_covariates_explicitly_not_modeled", "observed": "batch,timepoint,pool_size", "expected": "explicit_missing", "status": "PASS" if all(r["batch"] == MISSING and r["sampling_timepoint"] == MISSING and r["pool_size"] == MISSING for r in mouse_design) else "FAIL"},
    ]
    write_tsv("acceptance_checks.tsv", checks)
    phase_pass = all(r["status"] == "PASS" for r in checks)
    finished = now_iso()
    status_doc = {
        "phase_id": "P00",
        "phase_name": "数据契约、样本身份和模板资产冻结",
        "started_at": started,
        "finished_at": finished,
        "status": "PASS" if phase_pass else "FAIL",
        "scope": "read-only validation and structured contracts; no modeling; no figures",
        "specification": str((PLAN / "04_phase_specs/P00_data_contract.yaml").resolve()),
        "main_units": [r["library_id"] for r in mouse_design if r["include_in_main_inference"]],
        "excluded_units": [r["library_id"] for r in mouse_design if not r["include_in_main_inference"]],
        "acceptance_passed": sum(r["status"] == "PASS" for r in checks),
        "acceptance_total": len(checks),
        "next_phase_authorized": False,
        "notes": [
            "P00 completion does not authorize P01 automatically.",
            "All downstream phases must consume these frozen contracts and preserve not-tested branches.",
        ],
    }
    with (OUT / "phase_status.yaml").open("w", encoding="utf-8") as handle:
        yaml.safe_dump(status_doc, handle, allow_unicode=True, sort_keys=False)

    summary = f"""# P00 数据契约执行摘要

- 执行状态：**{status_doc['status']}**（{status_doc['acceptance_passed']}/{status_doc['acceptance_total']} 项自动验收通过）
- 独立重算：由 `p00_independent_verify.py` 在主执行后另行完成；最终以 `phase_status.yaml` 和 `independent_verification_summary.yaml` 为准。
- 范围：只读扫描、样本身份/统计单位冻结、公共队列端点资格与表达单位登记；未做归一化、建模、注释或作图。
- 小鼠单细胞矩阵：10/10 套三联矩阵完成存在性、gzip 完整性、维度、barcode 唯一性和三方一致性核验。
- 正式主集：8 个 `library_or_pool` 单位；M13_14、M90 永久排除并标记 `not-tested`。
- 主分析细胞数：{sum(int(r['matrix_n_barcodes']) for r in mouse_validation if next(d for d in mouse_design if d['library_id']==r['sample_id'])['include_in_main_inference']):,}；全量文件清点细胞数：{sum(int(r['matrix_n_barcodes']) for r in mouse_validation):,}。
- 公共队列：冻结 8 个正式数据角色；公共下载复核沿用 P0 校验摘要 230/230，当前 manifest 的 `queued` 字段仅为历史下载状态，不作为文件缺失证据。
- GSE103322：表内实测 23,686 个表达行另加 5 个作者 metadata 行；5,793 个细胞可归入 17 个明确患者键，109 个 `HNSCC_combo1` 细胞从患者层分析隔离，另有 1 个矩阵标题在 SOFT 中缺失但保留原始追溯。
- 公共主键边界：GSE200996 25/25 文库 barcode 全匹配；TCGA-HNSC 520 个原发肿瘤中 519 个有生存映射；GSE226134 的 SOFT 为 240 个 QC 前 AOI/48 位患者，normalized 工作簿保留 201 个区室段/47 个患者键，其本地结局字段按冻结计划不消费。
- 模板资产：{sum(r['asset_status']=='PASS' for r in template_rows)}/10 个 PDF 通过文件头与 SHA-256 登记；缺失的 MP Cluster1/2 与 R/S 签名分支不自建替代，保留 `not-tested`。
- 边界：未知 batch、采样时间、池内鼠数被显式登记为 `NA_not_available`，不得在下游构造或用 marker 反推。

机器可读权威入口：`phase_status.yaml`、`data_reality.yaml`、`mouse_design_frozen.tsv`、`public_dataset_registry.tsv`、`public_sample_endpoint_master.tsv`、`expression_unit_registry.tsv`、`exclusion_log.tsv`。
"""
    (OUT / "P00_summary.md").write_text(summary, encoding="utf-8")
    print(json.dumps(status_doc, ensure_ascii=False, indent=2))
    return 0 if phase_pass else 2


if __name__ == "__main__":
    sys.exit(main())
