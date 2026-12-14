from __future__ import annotations

import csv
import gzip
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "计算分析结果_严格模板复现版"
OUT = RESULTS / "P09_human_scrna_localization"
MASTER = RESULTS / "P00_data_contract" / "public_sample_endpoint_master.tsv"
G103 = ROOT / "公共数据" / "04_HNSCC_scRNA_untreated" / "GSE103322" / "GSE103322_HNSCC_all_data.txt.gz"
G200 = ROOT / "公共数据" / "05_HNSCC_scRNA_ICI" / "GSE200996"


checks = []


def check(name: str, passed: bool, observed: object, expected: object) -> None:
    checks.append(
        {
            "check": name,
            "observed": str(observed),
            "expected": str(expected),
            "status": "PASS" if passed else "FAIL",
        }
    )


def strip_quote(x: str) -> str:
    x = str(x).strip()
    return x[1:-1] if len(x) >= 2 and x[0] == "'" and x[-1] == "'" else x


def verify_g103_numeric(primary: pd.DataFrame) -> None:
    with gzip.open(G103, "rt", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        cells = header[1:]
        meta = {}
        for _ in range(5):
            row = next(reader)
            meta[row[0]] = row[1:]
        enpp1 = None
        for row in reader:
            if strip_quote(row[0]) == "ENPP1":
                enpp1 = np.asarray(row[1:], dtype=np.float64)
                break
    check("GSE103322_ENPP1_row_found", enpp1 is not None, enpp1 is not None, True)
    if enpp1 is None:
        return
    master = pd.read_csv(MASTER, sep="\t", dtype=str)
    master = master[master["accession"] == "GSE103322"].drop_duplicates("sample_id").set_index("sample_id")
    cancer = np.asarray(meta["classified  as cancer cell"])
    noncancer = np.asarray(meta["classified as non-cancer cells"])
    author = np.asarray(meta["non-cancer cell type"])
    types = np.repeat("Unclassified", len(cells)).astype(object)
    types[cancer == "1"] = "Malignant epithelial"
    valid_non = (noncancer == "1") & (author != "0") & (author != "")
    types[valid_non] = author[valid_non]
    tmp = pd.DataFrame(
        {
            "cell_id": cells,
            "patient_id": [master["patient_id"].get(x, np.nan) for x in cells],
            "eligible": [str(master["patient_level_eligible"].get(x, "False")).lower() == "true" for x in cells],
            "tissue_context": [master["tumor_site"].get(x, np.nan) for x in cells],
            "cell_type": types,
            "value": enpp1,
        }
    )
    tmp = tmp[tmp["eligible"] & ~tmp["cell_type"].isin(["Unclassified", "-Fibroblast"])]
    independent_total = len(tmp)
    reported = primary[primary["dataset_id"] == "GSE103322"]
    check("GSE103322_independent_cell_total", int(reported["n_cells"].sum()) == independent_total, int(reported["n_cells"].sum()), independent_total)
    key = (
        tmp.groupby(["patient_id", "tissue_context", "cell_type"]).size().sort_values(ascending=False).index[0]
    )
    sub = tmp[(tmp["patient_id"] == key[0]) & (tmp["tissue_context"] == key[1]) & (tmp["cell_type"] == key[2])]
    got = reported[(reported["patient_id"] == key[0]) & (reported["tissue_context"] == key[1]) & (reported["cell_type"] == key[2])].iloc[0]
    check("GSE103322_ENPP1_mean_independent_recalc", np.isclose(got["ENPP1_mean_expression"], sub["value"].mean(), atol=1e-6), got["ENPP1_mean_expression"], sub["value"].mean())
    check("GSE103322_ENPP1_detection_independent_recalc", np.isclose(got["ENPP1_detection_fraction"], (sub["value"] > 0).mean(), atol=1e-9), got["ENPP1_detection_fraction"], (sub["value"] > 0).mean())


def verify_g200_numeric(primary: pd.DataFrame) -> None:
    master = pd.read_csv(MASTER, sep="\t", dtype=str)
    row = master[(master["accession"] == "GSE200996") & (master["sample_id"] == "GSM6048148")].iloc[0]
    meta = pd.read_csv(G200 / "GSE200996_CD45.tumor.single.cell.meta.data.txt.gz", sep="\t", compression="gzip").rename(columns={"Unnamed: 0": "cell_id"})
    sub = meta[(meta["Patient_ID"] == row["patient_id"]) & (meta["Stage"].str.lower() == row["timepoint"].lower())].copy()
    wanted = [x.split("_", 1)[0] + "-1" for x in sub["cell_id"]]
    with h5py.File(G200 / row["library_file"], "r") as h:
        g = h["matrix"]
        barcodes = [x.decode() if isinstance(x, bytes) else str(x) for x in g["barcodes"][()]]
        pos = {b: i for i, b in enumerate(barcodes)}
        cols = np.asarray([pos[x] for x in wanted])
        names = [x.decode() if isinstance(x, bytes) else str(x) for x in g["features"]["name"][()]]
        types = [x.decode() if isinstance(x, bytes) else str(x) for x in g["features"]["feature_type"][()]]
        gene_rows = np.flatnonzero(np.asarray(types) == "Gene Expression")
        fc = sparse.csc_matrix((g["data"][()], g["indices"][()], g["indptr"][()]), shape=tuple(g["shape"][()]))
        totals = np.asarray(fc[gene_rows, :][:, cols].sum(axis=0)).ravel()
        enpp1_row = names.index("ENPP1")
        counts = np.asarray(fc[enpp1_row, cols].todense()).ravel()
    normalized = np.log1p(np.divide(counts * 1e4, totals, out=np.zeros_like(counts, dtype=float), where=totals > 0))
    sub["value"] = normalized
    independent = sub.groupby("CellType_ID")["value"].agg(["size", "mean", lambda x: (x > 0).mean()]).reset_index()
    independent.columns = ["cell_type", "n", "mean", "detection"]
    reported = primary[(primary["dataset_id"] == "GSE200996") & (primary["patient_id"] == row["patient_id"]) & (primary["timepoint"].str.lower() == row["timepoint"].lower())]
    check("GSE200996_GSM6048148_cell_total", int(reported["n_cells"].sum()) == len(sub), int(reported["n_cells"].sum()), len(sub))
    merged = independent.merge(reported[["cell_type", "n_cells", "ENPP1_mean_expression", "ENPP1_detection_fraction"]], on="cell_type", how="outer")
    check("GSE200996_GSM6048148_group_count", len(merged) == len(independent) and merged["n_cells"].notna().all(), len(merged), len(independent))
    check("GSE200996_GSM6048148_ENPP1_mean_independent_recalc", np.allclose(merged["mean"], merged["ENPP1_mean_expression"], atol=1e-6), float(np.nanmax(np.abs(merged["mean"] - merged["ENPP1_mean_expression"]))), "<=1e-6")
    check("GSE200996_GSM6048148_ENPP1_detection_independent_recalc", np.allclose(merged["detection"], merged["ENPP1_detection_fraction"], atol=1e-9), float(np.nanmax(np.abs(merged["detection"] - merged["ENPP1_detection_fraction"]))), "<=1e-9")


def main() -> None:
    primary = pd.read_csv(OUT / "combined" / "patient_celltype_ENPP1.tsv.gz", sep="\t")
    state = pd.read_csv(OUT / "combined" / "patient_cellstate_ENPP1.tsv.gz", sep="\t")
    scores = pd.read_csv(OUT / "combined" / "patient_celltype_signature_scores.tsv.gz", sep="\t")
    state_scores = pd.read_csv(OUT / "combined" / "patient_cellstate_signature_scores.tsv.gz", sep="\t")
    coverage = pd.read_csv(OUT / "qc" / "signature_coverage_observed.tsv", sep="\t")
    cohort = pd.read_csv(OUT / "cohort_eligibility.tsv", sep="\t")
    expected_cells = dict(zip(cohort["dataset_id"], cohort["n_cells"]))
    primary_cells = primary.groupby("dataset_id")["n_cells"].sum().to_dict()
    state_cells = state.groupby("dataset_id")["n_cells"].sum().to_dict()
    check("all_dataset_primary_cell_conservation", primary_cells == expected_cells, primary_cells, expected_cells)
    check("all_dataset_state_cell_conservation", state_cells == expected_cells, state_cells, expected_cells)
    check("signature_count_frozen", scores["signature_id"].nunique() == 71, scores["signature_id"].nunique(), 71)
    check("all_signature_scores_finite", np.isfinite(scores["signature_score_mean"]).all() and np.isfinite(state_scores["signature_score_mean"]).all(), "finite" if np.isfinite(scores["signature_score_mean"]).all() else "nonfinite", "finite")
    expected_score_rows = len(primary) * 71
    expected_state_score_rows = len(state) * 71
    check("primary_score_cartesian_completeness", len(scores) == expected_score_rows, len(scores), expected_score_rows)
    check("state_score_cartesian_completeness", len(state_scores) == expected_state_score_rows, len(state_scores), expected_state_score_rows)
    check("coverage_all_pass", len(coverage) == 6 * 71 and (coverage["method_gate"] == "PASS").all(), {"rows": len(coverage), "pass": int((coverage["method_gate"] == "PASS").sum())}, {"rows": 426, "pass": 426})
    p08 = pd.read_csv(RESULTS / "P08_ortholog_signature_freeze" / "platform_coverage" / "signature_coverage_by_platform.tsv", sep="\t")
    mapping = {
        "GSE103322": "GSE103322",
        "GSE200996": "GSE200996",
        "Zenodo10651059_GSE195832_scRNA": "Zenodo10651059_GSE195832_scRNA",
        "Zenodo10651059_GSE172577_OSCC_scRNA": "Zenodo10651059_GSE172577_OSCC_scRNA",
        "Zenodo10651059_GSE140042_HNSCC_scRNA": "Zenodo10651059_GSE140042_HNSCC_scRNA",
        "Zenodo10651059_GSE164690_HNSCC_scRNA": "Zenodo10651059_GSE164690_HNSCC_scRNA",
    }
    ref = p08[p08["dataset_id"].isin(mapping.values())][["dataset_id", "signature_id", "measured_intersection_genes"]]
    merged = coverage.merge(ref, on=["dataset_id", "signature_id"], suffixes=("_p09", "_p08"), how="left")
    check("coverage_matches_P08_freeze", merged["measured_intersection_genes_p08"].notna().all() and (merged["measured_intersection_genes_p09"] == merged["measured_intersection_genes_p08"]).all(), int((merged["measured_intersection_genes_p09"] == merged["measured_intersection_genes_p08"]).sum()), len(merged))
    master = pd.read_csv(MASTER, sep="\t", dtype=str)
    g200 = master[master["accession"] == "GSE200996"]
    paired_expected = set(g200.groupby("patient_id")["timepoint"].nunique().loc[lambda x: x == 2].index)
    paired = pd.read_csv(OUT / "ici_direction" / "paired_prepost_signature_deltas.tsv.gz", sep="\t")
    check("GSE200996_paired_patient_key", set(paired["patient_id"]) == paired_expected, sorted(set(paired["patient_id"])), sorted(paired_expected))
    direction = pd.read_csv(OUT / "ici_direction" / "post_treatment_high_vs_low_direction.tsv", sep="\t")
    check("ICI_direction_patient_counts_bounded", direction[["n_high_patients", "n_low_patients"]].max().max() <= 10, int(direction[["n_high_patients", "n_low_patients"]].max().max()), "<=10 patients/treatment cohort")
    verify_g103_numeric(primary)
    verify_g200_numeric(primary)
    figures = [p for p in OUT.rglob("*") if p.suffix.lower() in {".png", ".pdf", ".svg", ".jpg", ".jpeg"}]
    check("no_plots_created", len(figures) == 0, len(figures), 0)
    out = pd.DataFrame(checks)
    out.to_csv(OUT / "qc" / "independent_verification.tsv", sep="\t", index=False)
    status = "PASS" if (out["status"] == "PASS").all() else "FAIL"
    pd.DataFrame([{"phase_id": "P09", "status": status, "checks": len(out), "passed": int((out["status"] == "PASS").sum()), "failed": int((out["status"] == "FAIL").sum())}]).to_csv(OUT / "status.tsv", sep="\t", index=False)
    print(out.to_string(index=False))
    if status != "PASS":
        raise SystemExit("P09 independent verification failed")


if __name__ == "__main__":
    main()
