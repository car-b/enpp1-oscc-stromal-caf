from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import lzma
import shutil
import tarfile
import tempfile
import time
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


ROOT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "计算分析结果_严格模板复现版"
OUT = RESULTS / "P09_human_scrna_localization"
P08 = RESULTS / "P08_ortholog_signature_freeze"
P00_MASTER = RESULTS / "P00_data_contract" / "public_sample_endpoint_master.tsv"
G103_DIR = ROOT / "公共数据" / "04_HNSCC_scRNA_untreated" / "GSE103322"
G200_DIR = ROOT / "公共数据" / "05_HNSCC_scRNA_ICI" / "GSE200996"
ATLAS_TAR = ROOT / "公共数据" / "02_ecosystem_Zenodo10651059" / "atlas_dataset.tar"

ATLAS_OBJECTS = [
    (
        "Zenodo10651059_GSE195832_scRNA",
        "atlas_dataset/hn_GSE195832.h5ad.xz",
        "HNSCC",
    ),
    (
        "Zenodo10651059_GSE172577_OSCC_scRNA",
        "atlas_dataset/hn_oscc_GSE172577.h5ad.xz",
        "OSCC",
    ),
    (
        "Zenodo10651059_GSE140042_HNSCC_scRNA",
        "atlas_dataset/hn_scc_GSE140042.h5ad.xz",
        "HNSCC",
    ),
    (
        "Zenodo10651059_GSE164690_HNSCC_scRNA",
        "atlas_dataset/hn_scc_GSE164690.h5ad.xz",
        "HNSCC",
    ),
]


def stamp(message: str) -> None:
    print(time.strftime("[%Y-%m-%d %H:%M:%S]"), message, flush=True)


def write_tsv(df: pd.DataFrame, path: Path, gzip_output: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    compression = "gzip" if gzip_output or path.suffix == ".gz" else None
    df.to_csv(path, sep="\t", index=False, compression=compression, na_rep="NA")


def enclosing_quote_strip(value: str) -> str:
    value = str(value).strip()
    if len(value) >= 2 and value[0] == "'" and value[-1] == "'":
        return value[1:-1]
    return value


def load_signatures(limit: int | None = None) -> Tuple[pd.DataFrame, Dict[str, List[str]], pd.DataFrame]:
    path = P08 / "human_signatures" / "one_to_one_human_signatures.tsv.gz"
    d = pd.read_csv(path, sep="\t")
    d = d.sort_values(["signature_id", "source_rank", "human_signature_row_id"], na_position="last")
    signature_ids = d["signature_id"].drop_duplicates().tolist()
    if limit is not None:
        signature_ids = signature_ids[:limit]
        d = d[d["signature_id"].isin(signature_ids)].copy()
    genes = {sid: g["human_hgnc"].dropna().drop_duplicates().tolist() for sid, g in d.groupby("signature_id", sort=False)}
    meta = (
        d.groupby("signature_id", sort=False)
        .agg(
            source_phase=("source_phase", "first"),
            signature_family=("signature_family", "first"),
            source_lineage=("source_lineage", "first"),
            source_state_or_contrast=("source_state_or_contrast", "first"),
            frozen_human_genes=("human_hgnc", "nunique"),
        )
        .reset_index()
    )
    return d, genes, meta


def parse_g103_metadata(path: Path, cell_limit: int | None) -> Tuple[List[str], Dict[str, List[str]], pd.DataFrame]:
    with gzip.open(path, "rt", newline="") as fh:
        header = next(csv.reader([fh.readline()], delimiter="\t"))
        cells = header[1:]
        if cell_limit is not None:
            cells = cells[:cell_limit]
        meta_rows: Dict[str, List[str]] = {}
        for _ in range(5):
            row = next(csv.reader([fh.readline()], delimiter="\t"))
            meta_rows[row[0]] = row[1 : 1 + len(cells)]
        usecols = list(range(len(cells) + 1))
        expr = pd.read_csv(
            fh,
            sep="\t",
            header=None,
            index_col=0,
            usecols=usecols,
            dtype={i: np.float32 for i in range(1, len(cells) + 1)},
        )
    expr.index = pd.Index([enclosing_quote_strip(x) for x in expr.index], name="gene_symbol")
    expr.columns = cells
    return cells, meta_rows, expr


def load_g103(cell_limit: int | None) -> Tuple[ad.AnnData, pd.DataFrame]:
    matrix = G103_DIR / "GSE103322_HNSCC_all_data.txt.gz"
    cells, m, expr = parse_g103_metadata(matrix, cell_limit)
    master = pd.read_csv(P00_MASTER, sep="\t", dtype=str)
    master = master[master["accession"] == "GSE103322"].drop_duplicates("sample_id").set_index("sample_id")
    obs = pd.DataFrame(index=pd.Index(cells, name="cell_id"))
    obs["patient_id"] = [master["patient_id"].get(x, np.nan) for x in cells]
    obs["patient_level_eligible"] = [master["patient_level_eligible"].get(x, "False") for x in cells]
    obs["sample_id"] = cells
    obs["timepoint"] = "untreated"
    obs["treatment"] = "untreated"
    obs["response"] = "NA_not_applicable"
    obs["tissue_context"] = [master["tumor_site"].get(x, np.nan) for x in cells]
    cancer = np.asarray(m["classified  as cancer cell"], dtype=str)
    noncancer = np.asarray(m["classified as non-cancer cells"], dtype=str)
    author_type = np.asarray(m["non-cancer cell type"], dtype=str)
    cell_type = np.repeat("Unclassified", len(cells)).astype(object)
    cell_type[cancer == "1"] = "Malignant epithelial"
    valid_non = (noncancer == "1") & (author_type != "0") & (author_type != "")
    cell_type[valid_non] = author_type[valid_non]
    obs["cell_type"] = cell_type
    obs["cell_state"] = cell_type
    obs["annotation_status"] = "PASS"
    obs.loc[obs["cell_type"] == "Unclassified", "annotation_status"] = "EXCLUDE_unclassified"
    obs.loc[obs["cell_type"] == "-Fibroblast", "annotation_status"] = "EXCLUDE_ambiguous_author_-Fibroblast"
    obs.loc[obs["patient_level_eligible"].astype(str).str.lower() != "true", "annotation_status"] = "EXCLUDE_nonunique_patient_pool"
    keep = obs["annotation_status"] == "PASS"
    x = expr.to_numpy(dtype=np.float32, copy=False).T
    a = ad.AnnData(X=x, obs=obs.copy(), var=pd.DataFrame(index=expr.index.copy()))
    a.var_names_make_unique()
    audit = obs.assign(keep=keep.values).groupby(["annotation_status"], dropna=False).size().reset_index(name="n_cells")
    a = a[keep.values].copy()
    return a, audit


def extract_atlas_member(tf: tarfile.TarFile, member: str, destination: Path) -> None:
    source = tf.extractfile(member)
    if source is None:
        raise FileNotFoundError(member)
    with source, lzma.LZMAFile(source, "rb") as decompressed, open(destination, "wb") as out:
        shutil.copyfileobj(decompressed, out, length=16 * 1024 * 1024)


def load_atlas(path: Path, cell_limit: int | None) -> ad.AnnData:
    # The atlas was written by a newer anndata.  Scanpy 1.8.2/anndata 0.7.8
    # cannot decode its empty ``layers`` dictionary, so read only the declared
    # analysis contract (X, obs author annotations, var names) without altering it.
    def read_vector(obj: h5py.Dataset | h5py.Group) -> np.ndarray:
        if isinstance(obj, h5py.Group) and "codes" in obj and "categories" in obj:
            codes = np.asarray(obj["codes"][()])
            categories = np.asarray(decode_bytes(obj["categories"][()]), dtype=object)
            out = np.empty(len(codes), dtype=object)
            valid = codes >= 0
            out[valid] = categories[codes[valid]]
            out[~valid] = np.nan
            return out
        values = obj[()]
        if getattr(values, "dtype", None) is not None and values.dtype.kind in {"O", "S", "U"}:
            return np.asarray(decode_bytes(values), dtype=object)
        return np.asarray(values)

    with h5py.File(path, "r") as h:
        xg = h["X"]
        encoding = xg.attrs.get("encoding-type", xg.attrs.get("encoding_type", "csr_matrix"))
        if isinstance(encoding, bytes):
            encoding = encoding.decode()
        shape_attr = xg.attrs.get("shape")
        if shape_attr is None:
            n_obs = len(h["obs"]["_index"])
            n_vars = len(h["var"]["_index"])
            shape = (n_obs, n_vars)
        else:
            shape = tuple(int(x) for x in shape_attr)
        constructor = sparse.csc_matrix if "csc" in str(encoding).lower() else sparse.csr_matrix
        x = constructor((xg["data"][()], xg["indices"][()], xg["indptr"][()]), shape=shape).astype(np.float32)
        obs_group = h["obs"]
        obs_index = read_vector(obs_group["_index"])
        obs = pd.DataFrame(index=pd.Index(obs_index.astype(str), name="cell_id"))
        for col in ["Patient", "Sample", "Celltype", "Tissue", "cnv_status"]:
            if col not in obs_group:
                raise ValueError(f"atlas missing author annotation: {col}")
            obs[col] = read_vector(obs_group[col])
        var_names = read_vector(h["var"]["_index"]).astype(str)
    a = ad.AnnData(X=x, obs=obs, var=pd.DataFrame(index=pd.Index(var_names, name="gene_symbol")))
    required = ["Patient", "Sample", "Celltype", "Tissue", "cnv_status"]
    missing = [x for x in required if x not in a.obs.columns]
    if missing:
        raise ValueError(f"atlas missing author annotations: {missing}")
    if cell_limit is not None:
        a = a[:cell_limit].copy()
    a.var_names = pd.Index([str(x) for x in a.var_names])
    a.var_names_make_unique()
    a.obs["patient_id"] = a.obs["Patient"].astype(str).values
    a.obs["sample_id"] = a.obs["Sample"].astype(str).values
    a.obs["timepoint"] = "author_tumor"
    a.obs["treatment"] = "not_available"
    a.obs["response"] = "not_available"
    a.obs["tissue_context"] = a.obs["Tissue"].astype(str).values
    a.obs["cell_type"] = a.obs["Celltype"].astype(str).values
    cnv = a.obs["cnv_status"].astype(str)
    a.obs["cell_state"] = a.obs["cell_type"].astype(str).values
    epi = a.obs["cell_type"].astype(str) == "Epithelial"
    a.obs.loc[epi, "cell_state"] = "Epithelial/cnv_" + cnv[epi]
    return a


def read_meta(name: str) -> pd.DataFrame:
    p = G200_DIR / name
    d = pd.read_csv(p, sep="\t", compression="gzip", dtype={"CellType_ID": str})
    return d.rename(columns={"Unnamed: 0": "cell_id"})


def decode_bytes(values: Iterable[bytes]) -> List[str]:
    return [x.decode("utf-8", "replace") if isinstance(x, bytes) else str(x) for x in values]


def read_selected_10x_h5(path: Path, wanted_barcodes: Sequence[str]) -> Tuple[sparse.csr_matrix, List[str], List[str]]:
    with h5py.File(path, "r") as h:
        g = h["matrix"]
        barcodes = decode_bytes(g["barcodes"][()])
        pos = {b: i for i, b in enumerate(barcodes)}
        missing = [x for x in wanted_barcodes if x not in pos]
        if missing:
            raise ValueError(f"{path.name}: {len(missing)} metadata barcodes absent from H5")
        selected = np.asarray([pos[x] for x in wanted_barcodes], dtype=np.int64)
        shape = tuple(int(x) for x in g["shape"][()])
        fc = sparse.csc_matrix(
            (g["data"][()], g["indices"][()], g["indptr"][()]),
            shape=shape,
        )
        fg = g["features"]
        names = decode_bytes(fg["name"][()])
        ids = decode_bytes(fg["id"][()])
        if "feature_type" in fg:
            ftype = np.asarray(decode_bytes(fg["feature_type"][()]))
            gene_rows = np.flatnonzero(ftype == "Gene Expression")
        else:
            gene_rows = np.arange(len(names))
        x = fc[gene_rows, :][:, selected].T.tocsr().astype(np.float32)
        return x, [names[i] for i in gene_rows], [ids[i] for i in gene_rows]


def load_g200(
    library_limit: int | None, cell_limit_per_library: int | None
) -> Tuple[ad.AnnData, pd.DataFrame, pd.DataFrame]:
    cd45 = read_meta("GSE200996_CD45.tumor.single.cell.meta.data.txt.gz")
    cd4 = read_meta("GSE200996_CD4.tumor.single.cell.meta.data.txt.gz")
    cd8 = read_meta("GSE200996_CD8.tumor.single.cell.meta.data.txt.gz")
    myeloid = read_meta("GSE200996_Myeloid.tumor.single.cell.meta.data.txt.gz")
    if cd45["cell_id"].duplicated().any():
        raise ValueError("GSE200996 CD45 metadata cell IDs are not unique")
    cd45_ids = set(cd45["cell_id"])
    nested_audits = []
    nested_maps = {}
    for label, d in [("CD4", cd4), ("CD8", cd8), ("Myeloid", myeloid)]:
        ids = set(d["cell_id"])
        nested_audits.append(
            {
                "dataset_id": "GSE200996",
                "annotation_object": label,
                "n_rows": len(d),
                "n_unique_cells": d["cell_id"].nunique(),
                "outside_cd45": len(ids - cd45_ids),
            }
        )
        nested_maps[label] = d.set_index("cell_id")["CellType_ID"].astype(str).to_dict()
    nested_audits.append(
        {
            "dataset_id": "GSE200996",
            "annotation_object": "CD4_CD8_overlap",
            "n_rows": len(set(cd4["cell_id"]) & set(cd8["cell_id"])),
            "n_unique_cells": len(set(cd4["cell_id"]) & set(cd8["cell_id"])),
            "outside_cd45": 0,
        }
    )
    master = pd.read_csv(P00_MASTER, sep="\t", dtype=str)
    master = master[master["accession"] == "GSE200996"].copy()
    stage_order = pd.Categorical(master["timepoint"], categories=["pre-Tx", "post-Tx"], ordered=True)
    master = master.assign(_stage_order=stage_order).sort_values(["_stage_order", "patient_id", "sample_id"])
    if library_limit is not None:
        master = master.iloc[:library_limit]
    matrices = []
    obs_parts = []
    reference_names = None
    reference_ids = None
    mapped_total = 0
    for row in master.itertuples(index=False):
        stage = str(row.timepoint).lower()
        sub = cd45[(cd45["Patient_ID"] == row.patient_id) & (cd45["Stage"].str.lower() == stage)].copy()
        if cell_limit_per_library is not None:
            sub = sub.iloc[:cell_limit_per_library].copy()
        if sub.empty:
            raise ValueError(f"no CD45 metadata for {row.patient_id} {row.timepoint}")
        barcodes = [x.split("_", 1)[0] + "-1" for x in sub["cell_id"]]
        x, names, ids = read_selected_10x_h5(G200_DIR / row.library_file, barcodes)
        if reference_names is None:
            reference_names, reference_ids = names, ids
        elif names != reference_names or ids != reference_ids:
            raise ValueError(f"feature order mismatch: {row.library_file}")
        sub = sub.set_index("cell_id")
        sub["patient_id"] = row.patient_id
        sub["sample_id"] = row.sample_id
        sub["timepoint"] = row.timepoint
        sub["treatment"] = row.treatment
        sub["response"] = row.response
        sub["tissue_context"] = "Tumor"
        sub["cell_type"] = sub["CellType_ID"].astype(str)
        sub["cd4_cluster"] = [nested_maps["CD4"].get(x, np.nan) for x in sub.index]
        sub["cd8_cluster"] = [nested_maps["CD8"].get(x, np.nan) for x in sub.index]
        sub["myeloid_cluster"] = [nested_maps["Myeloid"].get(x, np.nan) for x in sub.index]
        state = sub["cell_type"].astype(str).copy()
        for idx in sub.index:
            if pd.notna(sub.at[idx, "cd4_cluster"]):
                state.at[idx] = "T cell/CD4_cluster_" + str(sub.at[idx, "cd4_cluster"])
            elif pd.notna(sub.at[idx, "cd8_cluster"]):
                state.at[idx] = "T cell/CD8_cluster_" + str(sub.at[idx, "cd8_cluster"])
            elif pd.notna(sub.at[idx, "myeloid_cluster"]):
                state.at[idx] = "Myeloid/Myeloid_cluster_" + str(sub.at[idx, "myeloid_cluster"])
        sub["cell_state"] = state
        matrices.append(x)
        obs_parts.append(sub)
        mapped_total += len(sub)
        stamp(f"GSE200996 loaded {row.sample_id} {row.patient_id} {row.timepoint}: {len(sub)} cells")
    x_all = sparse.vstack(matrices, format="csr", dtype=np.float32)
    obs = pd.concat(obs_parts, axis=0)
    if obs.index.duplicated().any():
        raise ValueError("GSE200996 cell duplicated across libraries")
    frozen = pd.read_csv(
        P08 / "human_signatures" / "one_to_one_human_signatures.tsv.gz",
        sep="\t",
        usecols=["human_hgnc", "human_ensembl"],
    ).dropna().drop_duplicates()
    counts_per_ensembl = frozen.groupby("human_ensembl")["human_hgnc"].nunique()
    frozen = frozen[frozen["human_ensembl"].map(counts_per_ensembl) == 1]
    ensembl_to_frozen = frozen.drop_duplicates("human_ensembl").set_index("human_ensembl")["human_hgnc"].to_dict()
    present_symbols = set(reference_names)
    aligned_names = list(reference_names)
    alias_rows = []
    for i, (old_symbol, ensembl_id) in enumerate(zip(reference_names, reference_ids)):
        frozen_symbol = ensembl_to_frozen.get(ensembl_id)
        if frozen_symbol and frozen_symbol != old_symbol and frozen_symbol not in present_symbols:
            aligned_names[i] = frozen_symbol
            present_symbols.add(frozen_symbol)
            alias_rows.append(
                {
                    "dataset_id": "GSE200996",
                    "ensembl_id": ensembl_id,
                    "source_h5_symbol": old_symbol,
                    "p08_frozen_hgnc": frozen_symbol,
                    "action": "rename_same_ensembl_feature_to_P08_frozen_HGNC",
                }
            )
    var = pd.DataFrame({"ensembl_id": reference_ids, "source_h5_symbol": reference_names}, index=pd.Index(aligned_names, name="gene_symbol"))
    a = ad.AnnData(X=x_all, obs=obs, var=var)
    a.var_names_make_unique()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    nested_audits.append(
        {
            "dataset_id": "GSE200996",
            "annotation_object": "CD45_primary_analysis",
            "n_rows": mapped_total,
            "n_unique_cells": obs.index.nunique(),
            "outside_cd45": 0,
        }
    )
    return a, pd.DataFrame(nested_audits), pd.DataFrame(alias_rows)


PRIMARY_KEYS = ["patient_id", "timepoint", "treatment", "response", "tissue_context", "cell_type"]
STATE_KEYS = ["patient_id", "timepoint", "treatment", "response", "tissue_context", "cell_state"]


def score_dataset(
    a: ad.AnnData,
    dataset_id: str,
    signature_genes: Dict[str, List[str]],
    signature_meta: pd.DataFrame,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    if "ENPP1" not in a.var_names:
        raise ValueError(f"{dataset_id}: ENPP1 absent")
    available = set(a.var_names)
    coverage_rows = []
    score_cols = []
    sid_by_col = {}
    for i, (sid, frozen_genes) in enumerate(signature_genes.items(), start=1):
        genes = [g for g in frozen_genes if g in available]
        if not genes:
            raise ValueError(f"{dataset_id}: no genes available for {sid}")
        col = f"P09S{i:03d}"
        sc.tl.score_genes(a, genes, score_name=col)
        score_cols.append(col)
        sid_by_col[col] = sid
        coverage_rows.append(
            {
                "dataset_id": dataset_id,
                "signature_id": sid,
                "frozen_human_genes": len(frozen_genes),
                "measured_intersection_genes": len(genes),
                "coverage_fraction": len(genes) / len(frozen_genes),
                "method_gate": "PASS" if len(genes) >= 1 else "FAIL",
                "scoring_function": "scanpy.tl.score_genes",
                "ctrl_size": 50,
                "n_bins": 25,
                "random_state": 0,
            }
        )
    enpp1 = a[:, ["ENPP1"]].X
    if sparse.issparse(enpp1):
        enpp1 = enpp1.toarray()
    a.obs["ENPP1_expression"] = np.asarray(enpp1).ravel().astype(np.float32)
    a.obs["ENPP1_detected"] = (a.obs["ENPP1_expression"] > 0).astype(np.int8)
    meta_lookup = signature_meta.set_index("signature_id")

    def aggregate(keys: Sequence[str], label_col: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
        o = a.obs.copy()
        for key in keys:
            o[key] = o[key].astype(str)
        g = o.groupby(list(keys), observed=True, dropna=False)
        n = g.size().rename("n_cells")
        samples = g["sample_id"].nunique().rename("n_author_samples")
        e = g[["ENPP1_detected", "ENPP1_expression"]].agg(
            ENPP1_detected_cells=("ENPP1_detected", "sum"),
            ENPP1_mean_expression=("ENPP1_expression", "mean"),
        )
        e = pd.concat([n, samples, e], axis=1).reset_index()
        e["ENPP1_detection_fraction"] = e["ENPP1_detected_cells"] / e["n_cells"]
        e.insert(0, "dataset_id", dataset_id)
        e.insert(1, "aggregation_level", label_col)
        sm = g[score_cols].mean().reset_index().melt(
            id_vars=list(keys), var_name="score_column", value_name="signature_score_mean"
        )
        sm["signature_id"] = sm["score_column"].map(sid_by_col)
        sm = sm.merge(n.reset_index(), on=list(keys), how="left")
        sm = sm.merge(samples.reset_index(), on=list(keys), how="left")
        sm = sm.merge(signature_meta, on="signature_id", how="left")
        sm.insert(0, "dataset_id", dataset_id)
        sm.insert(1, "aggregation_level", label_col)
        return e, sm.drop(columns="score_column")

    primary_e, primary_s = aggregate(PRIMARY_KEYS, "primary_cell_type")
    state_e, state_s = aggregate(STATE_KEYS, "author_refined_state")
    return primary_e, primary_s, state_e, state_s, pd.DataFrame(coverage_rows)


def response_direction(
    score_tables: List[pd.DataFrame], enpp1_tables: List[pd.DataFrame]
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    score_long = []
    score_direction = []
    enpp1_long = []
    paired_score = []
    paired_enpp1 = []
    for s in score_tables:
        if s.empty:
            continue
        label = "cell_type" if "cell_type" in s.columns else "cell_state"
        scope = s["aggregation_level"].iloc[0]
        post = s[(s["dataset_id"] == "GSE200996") & (s["timepoint"].str.lower() == "post-tx")].copy()
        group_keys = ["treatment", label, "signature_id", "source_phase", "signature_family"]
        summary = (
            post.groupby(group_keys + ["response"], dropna=False)
            .agg(n_patients=("patient_id", "nunique"), mean_patient_score=("signature_score_mean", "mean"), median_patient_score=("signature_score_mean", "median"))
            .reset_index()
        )
        summary.insert(0, "analysis_scope", scope)
        score_long.append(summary)
        rows = []
        for key, g in post.groupby(group_keys, dropna=False):
            high = g[g["response"] == "High"]["signature_score_mean"]
            low = g[g["response"] == "Low"]["signature_score_mean"]
            rows.append(
                dict(
                    zip(group_keys, key if isinstance(key, tuple) else (key,)),
                    analysis_scope=scope,
                    n_high_patients=len(high),
                    n_low_patients=len(low),
                    high_mean=float(high.mean()) if len(high) else np.nan,
                    low_mean=float(low.mean()) if len(low) else np.nan,
                    high_minus_low=float(high.mean() - low.mean()) if len(high) and len(low) else np.nan,
                    direction=("higher_in_high_response" if high.mean() > low.mean() else "lower_in_high_response") if len(high) and len(low) else "not_estimable",
                )
            )
        paired = s[s["dataset_id"] == "GSE200996"].pivot_table(
            index=["patient_id", "treatment", "response", label, "signature_id", "source_phase", "signature_family"],
            columns="timepoint",
            values="signature_score_mean",
            aggfunc="first",
        ).reset_index()
        if "pre-Tx" in paired.columns and "post-Tx" in paired.columns:
            paired = paired.dropna(subset=["pre-Tx", "post-Tx"]).copy()
            paired["post_minus_pre"] = paired["post-Tx"] - paired["pre-Tx"]
            paired.insert(0, "analysis_scope", scope)
            paired_score.append(paired)
        score_direction.append(pd.DataFrame(rows))
    for e in enpp1_tables:
        if e.empty:
            continue
        label = "cell_type" if "cell_type" in e.columns else "cell_state"
        scope = e["aggregation_level"].iloc[0]
        post = e[(e["dataset_id"] == "GSE200996") & (e["timepoint"].str.lower() == "post-tx")]
        rows = []
        for key, g in post.groupby(["treatment", label], dropna=False):
            high = g[g["response"] == "High"]["ENPP1_mean_expression"]
            low = g[g["response"] == "Low"]["ENPP1_mean_expression"]
            rows.append(
                {
                    "analysis_scope": scope,
                    "treatment": key[0],
                    label: key[1],
                    "n_high_patients": len(high),
                    "n_low_patients": len(low),
                    "high_mean": high.mean() if len(high) else np.nan,
                    "low_mean": low.mean() if len(low) else np.nan,
                    "high_minus_low": high.mean() - low.mean() if len(high) and len(low) else np.nan,
                    "direction": ("higher_in_high_response" if high.mean() > low.mean() else "lower_in_high_response") if len(high) and len(low) else "not_estimable",
                }
            )
        enpp1_long.append(pd.DataFrame(rows))
        paired = e[e["dataset_id"] == "GSE200996"].pivot_table(
            index=["patient_id", "treatment", "response", label],
            columns="timepoint",
            values="ENPP1_mean_expression",
            aggfunc="first",
        ).reset_index()
        if "pre-Tx" in paired.columns and "post-Tx" in paired.columns:
            paired = paired.dropna(subset=["pre-Tx", "post-Tx"]).copy()
            paired["post_minus_pre"] = paired["post-Tx"] - paired["pre-Tx"]
            paired.insert(0, "analysis_scope", scope)
            paired_enpp1.append(paired)
    return (
        pd.concat(score_long, ignore_index=True) if score_long else pd.DataFrame(),
        pd.concat(score_direction, ignore_index=True) if score_direction else pd.DataFrame(),
        pd.concat(paired_score, ignore_index=True) if paired_score else pd.DataFrame(),
        pd.concat(enpp1_long, ignore_index=True) if enpp1_long else pd.DataFrame(),
        pd.concat(paired_enpp1, ignore_index=True) if paired_enpp1 else pd.DataFrame(),
    )


def file_manifest(paths: Sequence[Path]) -> pd.DataFrame:
    rows = []
    for p in paths:
        st = p.stat()
        rows.append({"path": str(p), "size_bytes": st.st_size, "mtime_ns": st.st_mtime_ns})
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["smoke", "full"], default="full")
    args = parser.parse_args()
    smoke = args.mode == "smoke"
    base = OUT / "smoke" if smoke else OUT
    for d in ["cohort_specific", "combined", "ici_direction", "qc", "provenance"]:
        (base / d).mkdir(parents=True, exist_ok=True)
    sig_rows, signatures, sig_meta = load_signatures(3 if smoke else None)
    stamp(f"P09 {args.mode} start; signatures={len(signatures)}")
    primary_e_all = []
    primary_s_all = []
    state_e_all = []
    state_s_all = []
    coverage_all = []
    cohort_rows = []
    audit_rows = []

    stamp("load GSE103322")
    a, audit = load_g103(300 if smoke else None)
    audit.insert(0, "dataset_id", "GSE103322")
    audit_rows.append(audit)
    pe, ps, se, ss, cov = score_dataset(a, "GSE103322", signatures, sig_meta)
    primary_e_all.append(pe); primary_s_all.append(ps); state_e_all.append(se); state_s_all.append(ss); coverage_all.append(cov)
    cohort_rows.append({"dataset_id": "GSE103322", "source": "author_processed_Smart-seq2", "n_cells": a.n_obs, "n_patients": a.obs["patient_id"].nunique(), "annotation_gate": "PASS", "ici_direction_eligible": "NO"})
    del a

    atlas_selection = ATLAS_OBJECTS[:1] if smoke else ATLAS_OBJECTS
    with tarfile.open(ATLAS_TAR, "r") as tf, tempfile.TemporaryDirectory(prefix="p09_atlas_") as td:
        for dataset_id, member, disease in atlas_selection:
            h5 = Path(td) / (Path(member).name[:-3])
            stamp(f"extract {dataset_id}")
            extract_atlas_member(tf, member, h5)
            a = load_atlas(h5, 500 if smoke else None)
            pe, ps, se, ss, cov = score_dataset(a, dataset_id, signatures, sig_meta)
            primary_e_all.append(pe); primary_s_all.append(ps); state_e_all.append(se); state_s_all.append(ss); coverage_all.append(cov)
            cohort_rows.append({"dataset_id": dataset_id, "source": "Zenodo_author_processed_h5ad", "n_cells": a.n_obs, "n_patients": a.obs["patient_id"].nunique(), "annotation_gate": "PASS", "ici_direction_eligible": "NO"})
            stamp(f"scored {dataset_id}: cells={a.n_obs}, patients={a.obs['patient_id'].nunique()}")
            del a

    stamp("load GSE200996")
    a, nested_audit, g200_aliases = load_g200(1 if smoke else None, 500 if smoke else None)
    pe, ps, se, ss, cov = score_dataset(a, "GSE200996", signatures, sig_meta)
    primary_e_all.append(pe); primary_s_all.append(ps); state_e_all.append(se); state_s_all.append(ss); coverage_all.append(cov)
    cohort_rows.append({"dataset_id": "GSE200996", "source": "raw_UMI_plus_author_barcode_metadata", "n_cells": a.n_obs, "n_patients": a.obs["patient_id"].nunique(), "annotation_gate": "PASS", "ici_direction_eligible": "YES"})
    del a

    primary_e = pd.concat(primary_e_all, ignore_index=True)
    primary_s = pd.concat(primary_s_all, ignore_index=True)
    state_e = pd.concat(state_e_all, ignore_index=True)
    state_s = pd.concat(state_s_all, ignore_index=True)
    coverage = pd.concat(coverage_all, ignore_index=True)
    write_tsv(primary_e, base / "combined" / "patient_celltype_ENPP1.tsv.gz", True)
    write_tsv(primary_s, base / "combined" / "patient_celltype_signature_scores.tsv.gz", True)
    write_tsv(state_e, base / "combined" / "patient_cellstate_ENPP1.tsv.gz", True)
    write_tsv(state_s, base / "combined" / "patient_cellstate_signature_scores.tsv.gz", True)
    write_tsv(coverage, base / "qc" / "signature_coverage_observed.tsv")
    write_tsv(pd.DataFrame(cohort_rows), base / "cohort_eligibility.tsv")
    write_tsv(pd.concat(audit_rows, ignore_index=True), base / "qc" / "excluded_cell_audit.tsv")
    write_tsv(nested_audit, base / "qc" / "nested_annotation_audit.tsv")
    write_tsv(g200_aliases, base / "provenance" / "GSE200996_ensembl_to_frozen_HGNC_alias.tsv")

    ici = response_direction([primary_s, state_s], [primary_e, state_e])
    write_tsv(ici[0], base / "ici_direction" / "post_treatment_response_group_summary.tsv")
    write_tsv(ici[1], base / "ici_direction" / "post_treatment_high_vs_low_direction.tsv")
    write_tsv(ici[2], base / "ici_direction" / "paired_prepost_signature_deltas.tsv.gz", True)
    write_tsv(ici[3], base / "ici_direction" / "ENPP1_high_vs_low_direction.tsv")
    write_tsv(ici[4], base / "ici_direction" / "paired_prepost_ENPP1_deltas.tsv.gz", True)

    # Patient-weighted, descriptive localization only; no cell is an independent replicate.
    patient_localization = primary_e.copy()
    patient_localization["ENPP1_expression_sum"] = patient_localization["ENPP1_mean_expression"] * patient_localization["n_cells"]
    patient_localization = (
        patient_localization.groupby(["dataset_id", "patient_id", "cell_type"], dropna=False)
        .agg(
            n_cells=("n_cells", "sum"),
            ENPP1_detected_cells=("ENPP1_detected_cells", "sum"),
            ENPP1_expression_sum=("ENPP1_expression_sum", "sum"),
        )
        .reset_index()
    )
    patient_localization["ENPP1_detection_fraction"] = patient_localization["ENPP1_detected_cells"] / patient_localization["n_cells"]
    patient_localization["ENPP1_mean_expression"] = patient_localization["ENPP1_expression_sum"] / patient_localization["n_cells"]
    consensus = (
        patient_localization.groupby(["dataset_id", "cell_type"], dropna=False)
        .agg(
            n_patients=("patient_id", "nunique"),
            median_patient_detection_fraction=("ENPP1_detection_fraction", "median"),
            median_patient_mean_expression=("ENPP1_mean_expression", "median"),
            patients_with_detected_ENPP1=("ENPP1_detected_cells", lambda x: int((x > 0).sum())),
        )
        .reset_index()
    )
    consensus["fraction_patients_with_detected_ENPP1"] = consensus["patients_with_detected_ENPP1"] / consensus["n_patients"]
    consensus["within_dataset_detection_rank"] = consensus.groupby("dataset_id")["median_patient_detection_fraction"].rank(method="min", ascending=False)
    write_tsv(consensus, base / "combined" / "ENPP1_celltype_localization_consensus.tsv")

    if not smoke:
        inputs = [
            G103_DIR / "GSE103322_HNSCC_all_data.txt.gz",
            G103_DIR / "GSE103322_family.soft.gz",
            G200_DIR / "GSE200996_CD45.tumor.single.cell.meta.data.txt.gz",
            G200_DIR / "GSE200996_CD4.tumor.single.cell.meta.data.txt.gz",
            G200_DIR / "GSE200996_CD8.tumor.single.cell.meta.data.txt.gz",
            G200_DIR / "GSE200996_Myeloid.tumor.single.cell.meta.data.txt.gz",
            ATLAS_TAR,
            P08 / "human_signatures" / "one_to_one_human_signatures.tsv.gz",
            P00_MASTER,
        ] + sorted(G200_DIR.glob("*_raw_feature_bc_matrix_*_tumor.h5"))
        write_tsv(file_manifest(inputs), base / "provenance" / "input_manifest.tsv")
        params = pd.DataFrame(
            [
                {"component": "signature_scoring", "method": "scanpy.tl.score_genes", "parameters": "ctrl_size=50(default);n_bins=25(default);random_state=0(default);gene_pool=all measured genes"},
                {"component": "GSE200996_normalization", "method": "Scanpy equivalent of source Seurat NormalizeData defaults", "parameters": "normalize_total(target_sum=10000);log1p"},
                {"component": "GSE103322_expression", "method": "author processed matrix", "parameters": "retain supplied log-scale-like TPM values; no additional transformation"},
                {"component": "Zenodo_atlas_expression", "method": "author processed H5AD", "parameters": "retain supplied X; no reintegration/reclustering"},
                {"component": "replicate_unit", "method": "patient mean", "parameters": "cells aggregated within patient x timepoint x author cell annotation"},
                {"component": "ICI_direction", "method": "descriptive patient-level direction", "parameters": "post-Tx High minus Low within treatment cohort; paired post minus pre; no FDR gate"},
            ]
        )
        write_tsv(params, base / "provenance" / "method_parameters.tsv")
    stamp(f"P09 {args.mode} complete")


if __name__ == "__main__":
    main()
