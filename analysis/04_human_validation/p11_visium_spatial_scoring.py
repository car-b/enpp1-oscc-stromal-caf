# -*- coding: utf-8 -*-
"""
P11 human Visium spatial validation workflow (GSE181300; 2 patients, 8 sections, 11,925 spots).

Uses the author-deposited cell2location posterior spot abundances
(`q05_cell_abundance_w_sf`, 39 states; Zenodo record 10651059) without retraining
cell2location, scores the 71 frozen one-to-one human gene signatures with
`scanpy.tl.score_genes` (Scanpy 1.9.1 defaults, `random_state=0`), computes
within-section spot-wise Pearson correlations, and summarises correlations as
per-patient medians across sections (avoiding spot pseudo-replication).

Usage:
    python analysis/04_human_validation/p11_visium_spatial_scoring.py \
        --visium-dir /path/to/zenodo_10651059/visium_h5ad \
        --signatures resources/one_to_one_human_signatures.tsv.gz \
        --out-dir /path/to/p11_output
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc

SLIDE_PATIENT = {
    "GSM5494475": ("UPN1", "invasive_front"),
    "GSM5494476": ("UPN1", "invasive_front"),
    "GSM5494477": ("UPN1", "inner_site"),
    "GSM5494478": ("UPN1", "inner_site"),
    "GSM5494479": ("UPN2", "invasive_front"),
    "GSM5494480": ("UPN2", "invasive_front"),
    "GSM5494481": ("UPN2", "inner_site"),
    "GSM5494482": ("UPN2", "inner_site"),
}


def load_signatures(sig_path: Path) -> dict[str, list[str]]:
    df = pd.read_csv(sig_path, sep="\t")
    gene_col = "human_symbol" if "human_symbol" in df.columns else df.columns[-1]
    sig_col = "signature_id" if "signature_id" in df.columns else df.columns[0]
    return {sid: sorted(set(sub[gene_col].dropna().astype(str))) for sid, sub in df.groupby(sig_col)}


def score_slide(h5ad_path: Path, signatures: dict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    adata = sc.read_h5ad(h5ad_path)
    slide_id = next((k for k in SLIDE_PATIENT if k in h5ad_path.name), h5ad_path.stem)
    patient, site = SLIDE_PATIENT.get(slide_id, ("UNKNOWN", "UNKNOWN"))

    # Score frozen signatures on spot counts with Scanpy defaults and fixed random_state=0
    score_cols = []
    for sid, genes in signatures.items():
        present = [g for g in genes if g in adata.var_names]
        if len(present) < 1:
            continue
        col = f"sig__{sid}"
        sc.tl.score_genes(adata, gene_list=present, score_name=col, random_state=0)
        score_cols.append(col)

    # Extract author cell2location q05 posterior cell abundances
    if "q05_cell_abundance_w_sf" in adata.obsm:
        abund = pd.DataFrame(adata.obsm["q05_cell_abundance_w_sf"], index=adata.obs_names)
    else:
        q05_cols = [c for c in adata.obs.columns if c.startswith("q05cell_abundance_w_sf_")]
        abund = adata.obs[q05_cols].copy()

    scores = adata.obs[score_cols].copy()
    corr_rows = []
    for sc_col in score_cols:
        s_vec = scores[sc_col]
        for ab_col in abund.columns:
            r = s_vec.corr(abund[ab_col], method="pearson")
            corr_rows.append({
                "slide_id": slide_id,
                "patient": patient,
                "site": site,
                "n_spots": adata.n_obs,
                "signature_id": sc_col.removeprefix("sig__"),
                "target": ab_col.removeprefix("q05cell_abundance_w_sf_"),
                "pearson_r": float(r) if pd.notna(r) else np.nan,
            })
        # Also correlate CAF_S03 with other frozen signatures (e.g., CAF_S01)
        if sc_col == "sig__CAF_S03":
            for other_col in score_cols:
                if other_col == sc_col:
                    continue
                r = s_vec.corr(scores[other_col], method="pearson")
                corr_rows.append({
                    "slide_id": slide_id,
                    "patient": patient,
                    "site": site,
                    "n_spots": adata.n_obs,
                    "signature_id": "CAF_S03",
                    "target": other_col.removeprefix("sig__"),
                    "pearson_r": float(r) if pd.notna(r) else np.nan,
                })

    enpp1_measured = "ENPP1" in adata.var_names
    enpp1_pos = int((adata[:, "ENPP1"].X > 0).sum()) if enpp1_measured else 0
    meta = pd.DataFrame([{
        "slide_id": slide_id, "patient": patient, "site": site,
        "n_spots": adata.n_obs, "enpp1_measured": enpp1_measured,
        "enpp1_positive_spots": enpp1_pos,
    }])
    return pd.DataFrame(corr_rows), meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--visium-dir", type=Path, required=True)
    ap.add_argument("--signatures", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    sigs = load_signatures(args.signatures)
    all_corrs, all_meta = [], []
    for h5 in sorted(args.visium_dir.glob("*.h5ad")):
        c_df, m_df = score_slide(h5, sigs)
        all_corrs.append(c_df)
        all_meta.append(m_df)

    corr_df = pd.concat(all_corrs, ignore_index=True)
    meta_df = pd.concat(all_meta, ignore_index=True)
    patient_df = (
        corr_df.groupby(["signature_id", "target", "patient"], as_index=False)["pearson_r"]
        .agg(median_r="median", min_r="min", max_r="max", n_slides="count")
    )

    corr_df.to_csv(args.out_dir / "spotwise_pearson_by_slide.tsv", sep="\t", index=False)
    patient_df.to_csv(args.out_dir / "patient_nested_correlation_summary.tsv", sep="\t", index=False)
    meta_df.to_csv(args.out_dir / "visium_slide_enpp1_coverage.tsv", sep="\t", index=False)
    print(f"Processed {len(meta_df)} Visium slides ({meta_df['n_spots'].sum()} spots).")


if __name__ == "__main__":
    main()
