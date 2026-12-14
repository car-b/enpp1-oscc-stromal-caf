from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd


def project_root() -> Path:
    return Path(__file__).resolve().parents[2]


ROOT = project_root()
RESULT = ROOT / "计算分析结果_严格模板复现版" / "P12_ici_validation"
P08 = ROOT / "计算分析结果_严格模板复现版" / "P08_ortholog_signature_freeze"
DATA159 = ROOT / "公共数据" / "07_bulk_ICI_HNSCC" / "GSE159067"
DATA218 = ROOT / "公共数据" / "08_bulk_ICI_cross_cancer" / "GSE218989"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def parse_soft(path: Path) -> list[dict]:
    records: list[dict] = []
    current: dict | None = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                if current is not None:
                    records.append(current)
                current = {"geo_accession": line.split(" = ", 1)[1], "characteristics": {}}
            elif current is not None and line.startswith("!Sample_") and " = " in line:
                key, value = line.split(" = ", 1)
                key = key.removeprefix("!Sample_")
                if key == "characteristics_ch1":
                    if ":" in value:
                        ckey, cvalue = value.split(":", 1)
                        current["characteristics"][ckey.strip().lower()] = cvalue.strip()
                else:
                    current[key.lower()] = value.strip()
    if current is not None:
        records.append(current)
    return records


def numeric(value: str | None) -> float:
    if value is None:
        return float("nan")
    return pd.to_numeric(value, errors="coerce")


def metadata_159(records: list[dict], expression_samples: list[str]) -> pd.DataFrame:
    rows = []
    for rec in records:
        description = rec.get("description")
        if description not in expression_samples:
            continue
        ch = rec["characteristics"]
        recist = ch.get("best response on immunotherapy (recist)", "")
        os_month = numeric(ch.get("os (month)"))
        pfs_month = numeric(ch.get("pfs (month)"))
        os_event = numeric(ch.get("os (event)"))
        pfs_event = numeric(ch.get("pfs (event)"))
        responder = recist in {"CR", "PR"} or (
            recist == "SD" and ((pd.notna(pfs_month) and pfs_month > 6) or (pd.notna(os_month) and os_month > 12))
        )
        rows.append(
            {
                "dataset_id": "GSE159067",
                "sample_id": description,
                "geo_accession": rec["geo_accession"],
                "title": rec.get("title", ""),
                "cancer": "HNSCC",
                "response_definition": "template03_DCB_CR_PR_or_SD_with_PFS_gt6m_or_OS_gt12m",
                "response_raw": recist,
                "response_binary": int(responder),
                "response_label": "responder" if responder else "nonresponder",
                "os_month": os_month,
                "os_event": os_event,
                "pfs_month": pfs_month,
                "pfs_event": pfs_event,
            }
        )
    out = pd.DataFrame(rows)
    if set(out["sample_id"]) != set(expression_samples) or len(out) != len(expression_samples):
        raise RuntimeError("GSE159067 SOFT-description/expression mapping is not 1:1")
    return out.set_index("sample_id").loc[expression_samples].reset_index()


def metadata_218(records: list[dict], expression_samples: list[str]) -> pd.DataFrame:
    rows = []
    for rec in records:
        title = rec.get("title")
        if title not in expression_samples:
            continue
        ch = rec["characteristics"]
        raw = ch.get("treatment outcome", "")
        if raw not in {"Responder", "Non-responder"}:
            raise RuntimeError(f"Unexpected GSE218989 response label: {raw!r}")
        rows.append(
            {
                "dataset_id": "GSE218989",
                "sample_id": title,
                "geo_accession": rec["geo_accession"],
                "title": title,
                "cancer": "NSCLC",
                "response_definition": "author_binary_Responder_vs_Non-responder",
                "response_raw": raw,
                "response_binary": int(raw == "Responder"),
                "response_label": "responder" if raw == "Responder" else "nonresponder",
                "os_month": float("nan"),
                "os_event": float("nan"),
                "pfs_month": float("nan"),
                "pfs_event": float("nan"),
            }
        )
    out = pd.DataFrame(rows)
    if set(out["sample_id"]) != set(expression_samples) or len(out) != len(expression_samples):
        raise RuntimeError("GSE218989 SOFT-title/expression mapping is not 1:1")
    return out.set_index("sample_id").loc[expression_samples].reset_index()


def write_expression(dataset: str, path: Path, gene_column: str) -> tuple[pd.DataFrame, Path]:
    frame = pd.read_csv(path, sep="\t", compression="gzip", low_memory=False)
    if frame.columns[0] != gene_column:
        raise RuntimeError(f"{dataset} gene column drifted: {frame.columns[0]}")
    frame[gene_column] = frame[gene_column].astype(str).str.strip()
    if frame[gene_column].duplicated().any():
        raise RuntimeError(f"{dataset} contains duplicate feature identifiers; no unplanned collapse allowed")
    if frame.iloc[:, 1:].isna().any().any():
        raise RuntimeError(f"{dataset} expression contains missing values")
    out_dir = RESULT / "bulk" / dataset
    out_dir.mkdir(parents=True, exist_ok=True)
    out = frame.rename(columns={gene_column: "Name"})
    out_path = out_dir / "ssgsea_expression_input.tsv"
    out.to_csv(out_path, sep="\t", index=False)
    return frame, out_path


def main() -> None:
    RESULT.mkdir(parents=True, exist_ok=True)
    sig_path = P08 / "human_signatures" / "one_to_one_human_signatures.tsv.gz"
    coverage_path = P08 / "platform_coverage" / "signature_coverage_by_platform.tsv"
    sig = pd.read_csv(sig_path, sep="\t", compression="gzip")
    coverage = pd.read_csv(coverage_path, sep="\t")
    sig = sig.sort_values(["signature_id", "source_rank", "human_signature_row_id"])
    signature_order = sig["signature_id"].drop_duplicates().tolist()
    if len(signature_order) != 71:
        raise RuntimeError(f"Frozen P08 signature count drifted: {len(signature_order)}")

    gmt = RESULT / "bulk" / "frozen_P08_human_signatures.gmt"
    gmt.parent.mkdir(parents=True, exist_ok=True)
    with gmt.open("w", encoding="utf-8", newline="\n") as handle:
        for sid in signature_order:
            genes = sig.loc[sig["signature_id"] == sid, "human_hgnc"].dropna().astype(str).drop_duplicates().tolist()
            if not genes:
                raise RuntimeError(f"Frozen signature has no one-to-one human genes: {sid}")
            handle.write("\t".join([sid, "P08_one_to_one_frozen_before_outcome"] + genes) + "\n")

    manifest = (
        sig.groupby("signature_id", sort=False)
        .agg(
            signature_family=("signature_family", "first"),
            source_phase=("source_phase", "first"),
            source_lineage=("source_lineage", "first"),
            source_state_or_contrast=("source_state_or_contrast", "first"),
            frozen_human_gene_count=("human_hgnc", "nunique"),
        )
        .reset_index()
    )
    manifest.to_csv(RESULT / "bulk" / "frozen_signature_manifest.tsv", sep="\t", index=False)

    exp159_path = DATA159 / "GSE159067_IHN_log2cpm_data.txt.gz"
    exp218_path = DATA218 / "GSE218989_SMC_KAIST_TPM_matrix_pc_rmdupli.txt.gz"
    exp159, input159 = write_expression("GSE159067", exp159_path, "ID_REF")
    exp218, input218 = write_expression("GSE218989", exp218_path, "Gene_Name")
    meta159 = metadata_159(parse_soft(DATA159 / "GSE159067_family.soft.gz"), exp159.columns[1:].tolist())
    meta218 = metadata_218(parse_soft(DATA218 / "GSE218989_family.soft.gz"), exp218.columns[1:].tolist())
    meta159.to_csv(RESULT / "bulk" / "GSE159067" / "endpoint_metadata.tsv", sep="\t", index=False)
    meta218.to_csv(RESULT / "bulk" / "GSE218989" / "endpoint_metadata.tsv", sep="\t", index=False)

    observed_rows = []
    for dataset, frame in [("GSE159067", exp159), ("GSE218989", exp218)]:
        universe = set(frame.iloc[:, 0].astype(str))
        for sid in signature_order:
            genes = set(sig.loc[sig["signature_id"] == sid, "human_hgnc"].dropna().astype(str))
            measured = genes & universe
            observed_rows.append(
                {
                    "dataset_id": dataset,
                    "signature_id": sid,
                    "frozen_human_gene_count": len(genes),
                    "measured_gene_count": len(measured),
                    "coverage_fraction": len(measured) / len(genes),
                    "method_min_size": 1,
                    "method_gate": "PASS" if measured else "FAIL",
                    "measured_genes": ";".join(sorted(measured)),
                }
            )
    observed = pd.DataFrame(observed_rows)
    observed.to_csv(RESULT / "bulk" / "coverage_recalculation.tsv", sep="\t", index=False)
    expected = coverage[coverage["dataset_id"].isin(["GSE159067", "GSE218989"])].copy()
    merged = observed.merge(
        expected[["dataset_id", "signature_id", "one_to_one_human_genes", "measured_intersection_genes", "coverage_fraction", "method_gate"]],
        on=["dataset_id", "signature_id"], suffixes=("_observed", "_P08"), how="outer", indicator=True,
    )
    merged["frozen_count_match"] = merged["frozen_human_gene_count"] == merged["one_to_one_human_genes"]
    merged["count_match"] = merged["measured_gene_count"] == merged["measured_intersection_genes"]
    merged["coverage_match"] = (merged["coverage_fraction_observed"] - merged["coverage_fraction_P08"]).abs() < 1e-12
    merged["gate_match"] = merged["method_gate_observed"] == merged["method_gate_P08"]
    merged.to_csv(RESULT / "bulk" / "coverage_P08_reconciliation.tsv", sep="\t", index=False)
    if not ((merged["_merge"] == "both") & merged["frozen_count_match"] & merged["count_match"] & merged["coverage_match"] & merged["gate_match"]).all():
        raise RuntimeError("P12 coverage recalculation does not reproduce P08")

    contracts = pd.DataFrame(
        [
            ["GSE159067", len(meta159), int(meta159["response_binary"].sum()), int((meta159["response_binary"] == 0).sum()), "HNSCC", meta159["response_definition"].iloc[0], True, input159.as_posix()],
            ["GSE218989", len(meta218), int(meta218["response_binary"].sum()), int((meta218["response_binary"] == 0).sum()), "NSCLC", meta218["response_definition"].iloc[0], False, input218.as_posix()],
        ],
        columns=["dataset_id", "patients", "responders", "nonresponders", "cancer", "response_definition", "survival_complete", "expression_input"],
    )
    contracts.to_csv(RESULT / "bulk" / "bulk_input_contracts.tsv", sep="\t", index=False)
    provenance = {
        "P08_signature_sha256": sha256(sig_path),
        "P08_coverage_sha256": sha256(coverage_path),
        "GSE159067_expression_sha256": sha256(exp159_path),
        "GSE159067_soft_sha256": sha256(DATA159 / "GSE159067_family.soft.gz"),
        "GSE218989_expression_sha256": sha256(exp218_path),
        "GSE218989_soft_sha256": sha256(DATA218 / "GSE218989_family.soft.gz"),
    }
    (RESULT / "bulk" / "input_sha256.json").write_text(json.dumps(provenance, ensure_ascii=False, indent=2), encoding="utf-8")
    (RESULT / "bulk" / "prepare_status.yaml").write_text(
        "phase_id: P12\nstage: bulk_prepare\nstatus: PASS\nsignatures: 71\nGSE159067_patients: 102\nGSE218989_patients: 355\nfigures_written: 0\n",
        encoding="utf-8",
    )
    print("P12 bulk prepare PASS")


if __name__ == "__main__":
    main()
