#!/usr/bin/env python3
"""Independent recomputation checks for P07; does not reuse analysis code."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd


CONTEXTS = ["CAF_all", "CAF_S03"]
RECEIVERS = ["CD8_T", "Dendritic", "Macrophage_myeloid", "Neutrophil_myeloid",
             "Osteoclast_like_myeloid", "NK"]
CONTRASTS = ["C1", "C2", "C3", "C4", "C5", "INT"]


def check_counts(path: Path) -> tuple[int, int, bool]:
    n_rows = 0
    n_cells = -1
    ok = True
    with path.open("r", encoding="utf-8", newline="") as fh:
        header = fh.readline().rstrip("\n\r").split("\t")
        n_cells = len(header) - 1
        for line in fh:
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) != n_cells + 1:
                ok = False
                continue
            x = np.fromstring(" ".join(fields[1:]), sep=" ")
            if len(x) != n_cells or np.any(x < 0) or np.any(x != np.floor(x)):
                ok = False
            n_rows += 1
    return n_rows, n_cells, ok


def add(rows, name, observed, expected, passed, detail=""):
    rows.append(dict(check=name, observed=str(observed), expected=str(expected),
                     pass_=bool(passed), detail=detail))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--scripts", required=True)
    args = ap.parse_args()
    root = Path(args.root).resolve()
    scripts = Path(args.scripts).resolve()
    out = root / "verification"
    out.mkdir(parents=True, exist_ok=True)
    rows = []

    orth = pd.read_csv(root / "ortholog" / "one_to_one_core.tsv", sep="\t")
    add(rows, "ortholog_mouse_unique", orth.mouse_symbol.nunique(), len(orth),
        orth.mouse_symbol.nunique() == len(orth))
    add(rows, "ortholog_human_unique", orth.human_hgnc.nunique(), len(orth),
        orth.human_hgnc.nunique() == len(orth))
    add(rows, "orthology_type_one2one", set(orth.ensembl_orthology_type), {"ortholog_one2one"},
        set(orth.ensembl_orthology_type) == {"ortholog_one2one"})

    coverage = pd.read_csv(root / "inputs" / "cell_coverage_summary.tsv", sep="\t")
    expected_groups = {(c, c) for c in CONTEXTS} | {(c, r) for c in CONTEXTS for r in RECEIVERS}
    observed_groups = set(map(tuple, coverage[["context", "cell_type"]].to_numpy()))
    add(rows, "context_celltype_contract", len(observed_groups), len(expected_groups),
        observed_groups == expected_groups)
    s03 = int(coverage.query("context == 'CAF_S03' and cell_type == 'CAF_S03'").n_cells.iloc[0])
    add(rows, "CAF_S03_cell_count", s03, 100, s03 == 100)

    for context in CONTEXTS:
        meta = pd.read_csv(root / "inputs" / "cpdb" / context / "meta.tsv", sep="\t")
        n_rows, n_cells, integer_ok = check_counts(root / "inputs" / "cpdb" / context / "counts.tsv")
        add(rows, f"{context}_counts_meta_alignment", n_cells, len(meta), n_cells == len(meta))
        add(rows, f"{context}_counts_integer_nonnegative", integer_ok, True, integer_ok)
        add(rows, f"{context}_cpdb_gene_rows", n_rows, ">0", n_rows > 0)
        add(rows, f"{context}_celltype_set", sorted(meta.cell_type.unique()),
            sorted([context] + RECEIVERS), set(meta.cell_type) == set([context] + RECEIVERS))
        for filename in ("pvalues.tsv", "means.tsv", "significant_means.tsv", "deconvoluted.tsv"):
            add(rows, f"{context}_cpdb_{filename}_exists", (root / "cpdb" / context / filename).exists(),
                True, (root / "cpdb" / context / filename).exists())

    manifest = pd.read_csv(root / "cpdb" / "cpdb_run_manifest.tsv", sep="\t")
    add(rows, "cpdb_1000_iterations", sorted(manifest.iterations.unique()), [1000],
        set(manifest.iterations) == {1000})
    add(rows, "cpdb_threshold", sorted(manifest.threshold.unique()), [0.1],
        set(manifest.threshold) == {0.1})
    add(rows, "cpdb_pvalue", sorted(manifest.pvalue.unique()), [0.05],
        set(manifest.pvalue) == {0.05})
    add(rows, "cpdb_contexts", set(manifest.context), set(CONTEXTS), set(manifest.context) == set(CONTEXTS))

    n_dir = root / "nichenet"
    summary = pd.read_csv(n_dir / "context_receiver_contrast_summary.tsv", sep="\t")
    combos = set(map(tuple, summary[["context", "receiver", "contrast"]].to_numpy()))
    expected_combos = {(c, r, k) for c in CONTEXTS for r in RECEIVERS for k in CONTRASTS}
    add(rows, "nichenet_72_frozen_combinations", len(combos), 72, combos == expected_combos)

    targets = pd.read_csv(n_dir / "p03_top20_positive_response_gene_registry.tsv.gz", sep="\t")
    add(rows, "top20_positive_logfc", int((targets.log_fc > 0).sum()), len(targets),
        bool((targets.log_fc > 0).all()))
    max_per = targets.groupby(["context", "receiver", "contrast"]).size().max()
    add(rows, "top20_max_per_combination", max_per, 20, max_per <= 20)

    evidence_path = n_dir / "caf_immune_three_layer_evidence.tsv.gz"
    evidence = pd.read_csv(evidence_path, sep="\t") if evidence_path.stat().st_size > 40 else pd.DataFrame()
    if len(evidence):
        add(rows, "evidence_cpdb_p_below_0.05", evidence.cpdb_p_value.max(), "<0.05",
            bool((evidence.cpdb_p_value < 0.05).all()))
        add(rows, "evidence_sender_expression_gt_0.10", evidence.sender_ligand_pct_expressed.min(), ">0.10",
            bool((evidence.sender_ligand_pct_expressed > 0.10).all()))
        add(rows, "evidence_receptor_expression_gt_0.10", evidence.receiver_receptor_pct_expressed.min(), ">0.10",
            bool((evidence.receiver_receptor_pct_expressed > 0.10).all()))
        add(rows, "evidence_positive_target_response", evidence.log_fc.min(), ">0",
            bool((evidence.log_fc > 0).all()))
        add(rows, "evidence_three_layer_flag", evidence.three_layer_complete.unique().tolist(), [True],
            bool(evidence.three_layer_complete.astype(bool).all()))
        target_keys = set(map(tuple, targets[["context", "receiver", "contrast", "human_hgnc"]].dropna().to_numpy()))
        ev_keys = set(map(tuple, evidence[["context", "receiver", "contrast", "target"]].to_numpy()))
        add(rows, "evidence_targets_trace_to_frozen_top20", len(ev_keys - target_keys), 0, not (ev_keys - target_keys))
    else:
        add(rows, "three_layer_empty_is_transparent", 0, ">=0", True,
            "No edge was forced when all three biological layers did not overlap")

    forbidden = ["cellchat", "cellcall", "liana"]
    analysis_files = [p for p in scripts.glob("p07_*")
                      if p.suffix in {".R", ".py"} and p.name != "p07_independent_verify.py"]
    code_text = "\n".join(p.read_text(encoding="utf-8", errors="ignore").lower()
                          for p in analysis_files)
    hits = [x for x in forbidden if x in code_text]
    add(rows, "no_unplanned_communication_packages", hits, [], not hits)
    add(rows, "no_artificial_enpp1_cgamp_edge", "enpp1-cgamp" in code_text, False,
        "enpp1-cgamp" not in code_text)
    plot_ext = {".png", ".pdf", ".svg", ".jpg", ".jpeg", ".tif", ".tiff"}
    plots = [str(p.relative_to(root)) for p in root.rglob("*") if p.is_file() and p.suffix.lower() in plot_ext]
    add(rows, "plots_created", len(plots), 0, len(plots) == 0)

    audit = pd.DataFrame(rows).rename(columns={"pass_": "pass"})
    audit.to_csv(out / "P07_independent_verification.tsv", sep="\t", index=False)
    passed = bool(audit["pass"].all())
    status = ["phase_id: P07", f"status: {'PASS' if passed else 'FAIL'}",
              f"checks_total: {len(audit)}", f"checks_passed: {int(audit['pass'].sum())}",
              f"three_layer_rows: {len(evidence)}", f"plots_created: {len(plots)}"]
    (out / "P07_verification_status.yaml").write_text("\n".join(status) + "\n", encoding="utf-8")
    print(json.dumps({"status": "PASS" if passed else "FAIL", "checks": len(audit),
                      "three_layer_rows": len(evidence)}, ensure_ascii=False))
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
