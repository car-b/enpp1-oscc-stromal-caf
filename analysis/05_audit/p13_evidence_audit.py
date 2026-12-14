#!/usr/bin/env python3
"""P13 evidence-only integration.

This script does not fit a model or read an expression matrix. It resolves the
pre-frozen evidence registry against completed P02-P12 result rows, preserves
their exact values and provenance, and emits the four-category evidence audit.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Tuple


SCRIPT_PATH = Path(__file__).resolve()
PROJECT_ROOT = SCRIPT_PATH.parents[2]
DEFAULT_RUNTIME = PROJECT_ROOT / "计算分析计划_严格模板复现版" / "environment" / "P13_runtime"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_registry(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = []
        for row in reader:
            rows.append({key: (value or "") for key, value in row.items()})
    if not rows:
        raise RuntimeError(f"Empty registry: {path}")
    return rows


def write_tsv(path: Path, rows: Iterable[Dict[str, str]], fieldnames: List[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def parse_selector(selector: str) -> Dict[str, str]:
    result: Dict[str, str] = {}
    for token in [part for part in selector.split(";") if part]:
        if "=" not in token:
            raise RuntimeError(f"Invalid selector token: {token}")
        key, value = token.split("=", 1)
        result[key] = value
    return result


class SourceCache:
    def __init__(self) -> None:
        self.tables: Dict[Tuple[Path, str], List[Tuple[int, Dict[str, str]]]] = {}
        self.texts: Dict[Path, List[str]] = {}

    def table(self, path: Path, source_type: str) -> List[Tuple[int, Dict[str, str]]]:
        cache_key = (path, source_type)
        if cache_key in self.tables:
            return self.tables[cache_key]
        opener = gzip.open if source_type == "tsv_gz" else open
        with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            rows: List[Tuple[int, Dict[str, str]]] = []
            for row in reader:
                rows.append((reader.line_num, {key: (value or "") for key, value in row.items()}))
        self.tables[cache_key] = rows
        return rows

    def text(self, path: Path) -> List[str]:
        if path not in self.texts:
            self.texts[path] = path.read_text(encoding="utf-8-sig").splitlines()
        return self.texts[path]


def resolve_evidence(row: Dict[str, str], cache: SourceCache) -> Dict[str, str]:
    source_path = PROJECT_ROOT / row["source_path"]
    if not source_path.is_file():
        raise FileNotFoundError(f"{row['evidence_id']}: missing source {source_path}")

    source_type = row["source_type"]
    if source_type == "text":
        needle = row["source_match"]
        hits = [(index + 1, line) for index, line in enumerate(cache.text(source_path)) if needle in line]
        if len(hits) != 1:
            raise RuntimeError(
                f"{row['evidence_id']}: text match count={len(hits)} for {needle!r} in {source_path}"
            )
        line_number, matched_line = hits[0]
        selected_values = "not_applicable"
        source_key = f"text_contains={needle}"
        canonical_record = matched_line
    elif source_type in {"tsv", "tsv_gz"}:
        selector = parse_selector(row["selector"])
        matches = []
        for line_number, source_row in cache.table(source_path, source_type):
            if all(source_row.get(key, "") == value for key, value in selector.items()):
                matches.append((line_number, source_row))
        if len(matches) != 1:
            raise RuntimeError(
                f"{row['evidence_id']}: selector resolved {len(matches)} rows in {source_path}: {selector}"
            )
        line_number, matched_row = matches[0]
        extract_fields = [field for field in row["extract_fields"].split(";") if field]
        missing_fields = [field for field in extract_fields if field not in matched_row]
        if missing_fields:
            raise RuntimeError(f"{row['evidence_id']}: fields absent from source: {missing_fields}")
        selected_values = " | ".join(f"{field}={matched_row[field]}" for field in extract_fields)
        source_key = ";".join(f"{key}={value}" for key, value in selector.items())
        canonical_record = json.dumps(matched_row, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
        matched_line = selected_values
    else:
        raise RuntimeError(f"{row['evidence_id']}: unsupported source_type={source_type}")

    output = dict(row)
    output.update(
        {
            "numeric_result": selected_values,
            "source_key": source_key,
            "source_line_number": str(line_number),
            "source_excerpt": matched_line,
            "source_record_sha256": hashlib.sha256(canonical_record.encode("utf-8")).hexdigest(),
            "source_file_sha256": sha256_file(source_path),
        }
    )
    return output


def make_boundaries() -> List[Dict[str, str]]:
    return [
        {
            "boundary_id": "B01",
            "audit_dimension": "统计单位与伪重复",
            "status": "PASS",
            "scope": "mouse P02-P07; human P09-P12",
            "observed_control": "小鼠以文库或混样池为重复；人源以患者为重复；spot和细胞只在患者或切片内汇总",
            "evidence_refs": "P02,P03,P04,P07,P09,P10,P11,P12",
            "residual_risk": "小鼠每臂仅2个单位",
        },
        {
            "boundary_id": "B02",
            "audit_dimension": "患者重复与嵌套",
            "status": "PASS",
            "scope": "P09-P12",
            "observed_control": "患者内聚合；Visium先切片后患者；GSE200996使用患者随机效应；bulk患者去重",
            "evidence_refs": "P09,P10,P11,P12",
            "residual_risk": "GSE200996 pre-Tx High仅1位患者",
        },
        {
            "boundary_id": "B03",
            "audit_dimension": "表达单位",
            "status": "PASS",
            "scope": "P03,P07,P09-P12",
            "observed_control": "raw UMI、标准化表达、FPKM-UQ和signature score在各自方法内使用，P13不合并表达矩阵",
            "evidence_refs": "P03,P07,P09,P10,P11,P12",
            "residual_risk": "跨平台效应只能比较方向和生物学构成",
        },
        {
            "boundary_id": "B04",
            "audit_dimension": "物种映射",
            "status": "PASS",
            "scope": "P07-P12",
            "observed_control": "只消费冻结的一对一同源层并保留歧义和未映射登记",
            "evidence_refs": "P07,P08,P09,P10,P11,P12",
            "residual_risk": "跨物种程序相似不等于功能等价",
        },
        {
            "boundary_id": "B05",
            "audit_dimension": "签名后改与结局泄漏",
            "status": "PASS",
            "scope": "P09-P12",
            "observed_control": "所有人源结局分析只消费P08冻结signature和逐平台交集，未因疗效或生存改基因",
            "evidence_refs": "P08,P09,P10,P11,P12",
            "residual_risk": "GSE159067低coverage降低排除能力",
        },
        {
            "boundary_id": "B06",
            "audit_dimension": "跨癌种与结局pooling",
            "status": "PASS_WITH_LIMITATION",
            "scope": "P12",
            "observed_control": "HNSCC DCB和NSCLC作者二分类分层保留，k<2记录为不可估计",
            "evidence_refs": "E047",
            "residual_risk": "缺少同定义同癌种的第二独立队列",
        },
        {
            "boundary_id": "B07",
            "audit_dimension": "联合治疗协同措辞",
            "status": "PASS_WITH_LIMITATION",
            "scope": "P02,P03,P07",
            "observed_control": "C3仅称联合相对对照；协同只看INT，空INT完整保留",
            "evidence_refs": "Q09",
            "residual_risk": "联合臂混样使INT仍不能承担鼠水平因果协同",
        },
        {
            "boundary_id": "B08",
            "audit_dimension": "因果层级",
            "status": "PASS",
            "scope": "P02-P13",
            "observed_control": "湿实验因果、小鼠计算干预关联、人源观察性外推明确分层",
            "evidence_refs": "Q03,Q04,Q05,Q06,Q07,Q10,Q11",
            "residual_risk": "cGAMP与STING生化未由计算数据直接测量",
        },
        {
            "boundary_id": "B09",
            "audit_dimension": "负结果与反方向",
            "status": "PASS",
            "scope": "P04-P13",
            "observed_control": "零FDR、方向不一致、透明空集、低coverage和不可估计meta均保留",
            "evidence_refs": "Q02,Q08,Q09,Q12,Q14,Q15,Q16",
            "residual_risk": "生物学优先不等于忽略不确定性",
        },
        {
            "boundary_id": "B10",
            "audit_dimension": "模板C级与模板外方法",
            "status": "PASS",
            "scope": "P13",
            "observed_control": "P13只选择既有行、登记来源和分类，不新增统计、评分、分类器或药物筛选",
            "evidence_refs": "P13_spec,Q17",
            "residual_risk": "被排除分支保持not-tested",
        },
        {
            "boundary_id": "B11",
            "audit_dimension": "白名单与样本身份",
            "status": "PASS",
            "scope": "P00-P13",
            "observed_control": "M13_14/M90、身份不足样本和非白名单结局未进入正式主链",
            "evidence_refs": "E050,E051",
            "residual_risk": "未测试不等于阴性结果",
        },
        {
            "boundary_id": "B12",
            "audit_dimension": "图形与新分析维度",
            "status": "PASS",
            "scope": "P13",
            "observed_control": "P13仅输出TSV、YAML、MD和日志；不创建图形",
            "evidence_refs": "P13_execution_status",
            "residual_risk": "后续作图需另行进入作图阶段",
        },
    ]


def write_status(path: Path, mode: str, evidence_rows: int, conclusion_rows: int, source_files: int,
                 classes: Counter) -> None:
    lines = [
        "phase_id: P13",
        "name: cross_layer_numeric_evidence_and_boundary_audit",
        f"mode: {mode}",
        "status: PASS",
        "new_analysis_methods: 0",
        "expression_matrices_merged: 0",
        "models_fitted: 0",
        "figures_created: 0",
        f"evidence_rows: {evidence_rows}",
        f"conclusions: {conclusion_rows}",
        f"source_files: {source_files}",
        "classification_counts:",
    ]
    for label in ["支持", "不支持", "不确定", "not-tested"]:
        lines.append(f"  {json.dumps(label, ensure_ascii=False)}: {classes.get(label, 0)}")
    lines.extend(
        [
            "outputs:",
            "  - P13_main_evidence_matrix.tsv",
            "  - P13_negative_uncertain_not_tested.tsv",
            "  - P13_conclusion_boundaries.tsv",
            "  - P13_interpretation_candidate_list.tsv",
            "  - P13_source_manifest.tsv",
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--evidence-registry", type=Path, default=DEFAULT_RUNTIME / "p13_evidence_registry.tsv")
    parser.add_argument("--conclusion-registry", type=Path, default=DEFAULT_RUNTIME / "p13_conclusion_registry.tsv")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--mode", choices=["smoke", "formal"], default="formal")
    parser.add_argument("--limit", type=int, default=0)
    args = parser.parse_args()

    evidence_registry = read_registry(args.evidence_registry)
    conclusion_registry = read_registry(args.conclusion_registry)
    if args.limit:
        evidence_registry = evidence_registry[: args.limit]

    evidence_ids = [row["evidence_id"] for row in evidence_registry]
    if len(evidence_ids) != len(set(evidence_ids)):
        raise RuntimeError("Duplicate evidence_id in active registry")
    conclusion_ids = [row["conclusion_id"] for row in conclusion_registry]
    if len(conclusion_ids) != len(set(conclusion_ids)):
        raise RuntimeError("Duplicate conclusion_id")
    conclusion_map = {row["conclusion_id"]: row for row in conclusion_registry}
    allowed_classes = {"支持", "不支持", "不确定", "not-tested"}

    cache = SourceCache()
    resolved: List[Dict[str, str]] = []
    for row in evidence_registry:
        if row["conclusion_id"] not in conclusion_map:
            raise RuntimeError(f"Unknown conclusion_id: {row['conclusion_id']}")
        if row["classification"] != conclusion_map[row["conclusion_id"]]["classification"]:
            raise RuntimeError(f"Classification drift at {row['evidence_id']}")
        if row["classification"] not in allowed_classes:
            raise RuntimeError(f"Unknown classification at {row['evidence_id']}")
        resolved.append(resolve_evidence(row, cache))

    by_conclusion: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    for row in resolved:
        by_conclusion[row["conclusion_id"]].append(row)

    if args.mode == "formal":
        if set(by_conclusion) != set(conclusion_map):
            missing = sorted(set(conclusion_map) - set(by_conclusion))
            raise RuntimeError(f"Conclusions without evidence: {missing}")
        for conclusion_id, conclusion in conclusion_map.items():
            required = {value for value in conclusion["required_evidence_ids"].split(",") if value}
            found = {row["evidence_id"] for row in by_conclusion[conclusion_id]}
            if required != found:
                raise RuntimeError(f"{conclusion_id} evidence contract mismatch: required={required}, found={found}")

    out_dir = args.out.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    evidence_fields = list(evidence_registry[0].keys()) + [
        "numeric_result",
        "source_key",
        "source_line_number",
        "source_excerpt",
        "source_record_sha256",
        "source_file_sha256",
    ]
    write_tsv(out_dir / "P13_main_evidence_matrix.tsv", resolved, evidence_fields)
    negative = [row for row in resolved if row["classification"] != "支持"]
    write_tsv(out_dir / "P13_negative_uncertain_not_tested.tsv", negative, evidence_fields)

    candidate_rows = []
    for conclusion in conclusion_registry:
        present = by_conclusion.get(conclusion["conclusion_id"], [])
        if args.mode == "smoke" and not present:
            continue
        output = dict(conclusion)
        output["evidence_count"] = str(len(present))
        output["evidence_ids_found"] = ",".join(row["evidence_id"] for row in present)
        output["phases_found"] = ",".join(sorted({row["phase"] for row in present}))
        candidate_rows.append(output)
    conclusion_fields = list(conclusion_registry[0].keys()) + ["evidence_count", "evidence_ids_found", "phases_found"]
    write_tsv(out_dir / "P13_interpretation_candidate_list.tsv", candidate_rows, conclusion_fields)

    boundaries = make_boundaries()
    write_tsv(out_dir / "P13_conclusion_boundaries.tsv", boundaries, list(boundaries[0].keys()))

    source_usage: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    for row in resolved:
        source_usage[row["source_path"]].append(row)
    source_rows = []
    for relative_path, rows in sorted(source_usage.items()):
        absolute = PROJECT_ROOT / relative_path
        source_rows.append(
            {
                "source_path": relative_path,
                "source_type": rows[0]["source_type"],
                "file_size_bytes": str(absolute.stat().st_size),
                "file_sha256": sha256_file(absolute),
                "evidence_rows": str(len(rows)),
                "evidence_ids": ",".join(row["evidence_id"] for row in rows),
            }
        )
    write_tsv(
        out_dir / "P13_source_manifest.tsv",
        source_rows,
        ["source_path", "source_type", "file_size_bytes", "file_sha256", "evidence_rows", "evidence_ids"],
    )

    classes = Counter(row["classification"] for row in candidate_rows)
    write_status(
        out_dir / "P13_execution_status.yaml",
        args.mode,
        len(resolved),
        len(candidate_rows),
        len(source_rows),
        classes,
    )
    print(
        f"P13_{args.mode.upper()}_PASS evidence={len(resolved)} conclusions={len(candidate_rows)} "
        f"negative_uncertain_not_tested={len(negative)} sources={len(source_rows)} figures=0"
    )


if __name__ == "__main__":
    main()
