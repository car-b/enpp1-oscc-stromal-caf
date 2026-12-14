from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
from pathlib import Path

import gseapy
import numpy
import pandas as pd
import scipy


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "计算分析结果_严格模板复现版" / "P12_ici_validation"
RUNTIME = ROOT / "计算分析计划_严格模板复现版" / "environment" / "P12_runtime"


def read_nes(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t", comment="#", skip_blank_lines=True)
    frame = frame.rename(columns={frame.columns[0]: "signature_id"})
    long = frame.melt(id_vars="signature_id", var_name="sample_id", value_name="NES")
    long["NES"] = pd.to_numeric(long["NES"], errors="raise")
    return long


def run_cli(data: Path, gmt: Path, out: Path) -> tuple[list[str], Path]:
    executable = shutil.which("gseapy")
    if executable is None:
        raise RuntimeError("gseapy CLI executable is absent from PATH")
    out.mkdir(parents=True, exist_ok=True)
    command = [
        executable, "ssgsea", "-d", str(data), "-g", str(gmt), "-o", str(out),
        "--no-plot", "-p", "40", "--min-size", "1", "-s", "1234",
    ]
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    (out / "cli.stdout.log").write_text(completed.stdout, encoding="utf-8")
    (out / "cli.stderr.log").write_text(completed.stderr, encoding="utf-8")
    (out / "cli_command.json").write_text(json.dumps(command, ensure_ascii=False, indent=2), encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(f"gseapy CLI failed ({completed.returncode}): {completed.stderr[-2000:]}")
    normalized = out / "gseapy.samples.normalized.es.txt"
    if not normalized.exists():
        raise RuntimeError("gseapy normalized NES output is missing")
    return command, normalized


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["smoke", "formal"], required=True)
    args = parser.parse_args()
    if gseapy.__version__ != "0.10.8":
        raise RuntimeError(f"P12 requires gseapy 0.10.8, observed {gseapy.__version__}")

    if args.mode == "smoke":
        out = RESULT / "_smoke" / "gseapy"
        command, normalized = run_cli(
            RUNTIME / "ssgsea_smoke_expression.tsv",
            RUNTIME / "ssgsea_smoke_signatures.gmt",
            out,
        )
        score = read_nes(normalized)
        if score.shape != (8, 3) or not numpy.isfinite(score["NES"]).all():
            raise RuntimeError("gseapy real CLI smoke output contract failed")
        (out / "smoke_status.yaml").write_text(
            "phase_id: P12\nstage: gseapy_real_cli_smoke\nstatus: PASS\ngseapy: 0.10.8\nthreads: 40\nmin_size: 1\nseed: 1234\nfigures_written: 0\n",
            encoding="utf-8",
        )
        print("P12 gseapy CLI smoke PASS")
        return

    gmt = RESULT / "bulk" / "frozen_P08_human_signatures.gmt"
    coverage = pd.read_csv(RESULT / "bulk" / "coverage_recalculation.tsv", sep="\t")
    contract = pd.read_csv(RESULT / "bulk" / "bulk_input_contracts.tsv", sep="\t")
    all_scores = []
    command_rows = []
    for dataset in ["GSE159067", "GSE218989"]:
        dataset_dir = RESULT / "bulk" / dataset
        out = dataset_dir / "gseapy_ssgsea"
        command, normalized = run_cli(dataset_dir / "ssgsea_expression_input.tsv", gmt, out)
        score = read_nes(normalized)
        score.insert(0, "dataset_id", dataset)
        expected_samples = int(contract.loc[contract["dataset_id"] == dataset, "patients"].iloc[0])
        if score["sample_id"].nunique() != expected_samples or score["signature_id"].nunique() != 71:
            raise RuntimeError(f"{dataset} NES dimensions failed")
        if not numpy.isfinite(score["NES"]).all():
            raise RuntimeError(f"{dataset} NES contains non-finite values")
        score = score.merge(
            coverage[["dataset_id", "signature_id", "frozen_human_gene_count", "measured_gene_count", "coverage_fraction", "method_gate"]],
            on=["dataset_id", "signature_id"], validate="many_to_one",
        )
        if not (score["method_gate"] == "PASS").all():
            raise RuntimeError(f"{dataset} contains a coverage-failed score")
        score.to_csv(dataset_dir / "ssgsea_scores.tsv.gz", sep="\t", index=False, compression="gzip")
        all_scores.append(score)
        command_rows.append({"dataset_id": dataset, "command": subprocess.list2cmdline(command), "normalized_output": str(normalized)})
    combined = pd.concat(all_scores, ignore_index=True)
    combined.to_csv(RESULT / "bulk" / "ssgsea_scores_all.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame(command_rows).to_csv(RESULT / "bulk" / "ssgsea_cli_registry.tsv", sep="\t", index=False)
    versions = {
        "gseapy": gseapy.__version__, "numpy": numpy.__version__, "pandas": pd.__version__,
        "scipy": scipy.__version__, "python": os.sys.version,
    }
    (RESULT / "bulk" / "gseapy_versions.json").write_text(json.dumps(versions, indent=2), encoding="utf-8")
    (RESULT / "bulk" / "ssgsea_status.yaml").write_text(
        f"phase_id: P12\nstage: formal_ssgsea\nstatus: PASS\nscore_rows: {len(combined)}\nsignatures_per_cohort: 71\nthreads: 40\nmin_size: 1\nseed: 1234\nfigures_written: 0\n",
        encoding="utf-8",
    )
    print("P12 formal ssGSEA PASS")


if __name__ == "__main__":
    main()
