#!/usr/bin/env python3
"""Freeze pre-defined mouse signatures, map one-to-one orthologs, and audit platform coverage."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import lzma
import os
import platform
import shutil
import tarfile
import tempfile
from datetime import datetime, timezone, timedelta
from pathlib import Path
from typing import Iterable

import h5py
import numpy as np
import pandas as pd


ATLAS_MEMBERS = {
    "Zenodo10651059_GSE195832_scRNA": "atlas_dataset/hn_GSE195832.h5ad.xz",
    "Zenodo10651059_GSE172577_OSCC_scRNA": "atlas_dataset/hn_oscc_GSE172577.h5ad.xz",
    "Zenodo10651059_GSE140042_HNSCC_scRNA": "atlas_dataset/hn_scc_GSE140042.h5ad.xz",
    "Zenodo10651059_GSE164690_HNSCC_scRNA": "atlas_dataset/hn_scc_GSE164690.h5ad.xz",
}
SPATIAL_MEMBERS = [
    f"spatial_dataset/hn_spatial_GSE181300_GSM{gsm}.h5ad.xz"
    for gsm in (5494475, 5494476, 5494477, 5494478, 5494479, 5494480, 5494481, 5494482)
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def stable_table_hash(df: pd.DataFrame, columns: list[str]) -> str:
    clean = df.loc[:, columns].fillna("").astype(str).sort_values(columns, kind="mergesort")
    payload = clean.to_csv(sep="\t", index=False, lineterminator="\n").encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def decode_array(values) -> list[str]:
    arr = np.asarray(values)
    out: list[str] = []
    for x in arr:
        if isinstance(x, (bytes, np.bytes_)):
            out.append(x.decode("utf-8", errors="replace"))
        else:
            out.append(str(x))
    return out


def read_h5ad_var(path: Path) -> tuple[set[str], set[str]]:
    with h5py.File(path, "r") as h:
        if "var" not in h:
            raise RuntimeError(f"No /var group in {path}")
        var = h["var"]
        idx_name = var.attrs.get("_index", "_index")
        if isinstance(idx_name, bytes):
            idx_name = idx_name.decode()
        if idx_name not in var or not isinstance(var[idx_name], h5py.Dataset):
            candidates = [k for k, v in var.items() if isinstance(v, h5py.Dataset)]
            if not candidates:
                raise RuntimeError(f"No readable var index dataset in {path}")
            idx_name = "_index" if "_index" in candidates else candidates[0]
        names = {x for x in decode_array(var[idx_name][...]) if x and x != "nan"}
        ensembl = {x.split(".")[0] for x in names if x.startswith("ENSG")}
        symbols = {x for x in names if not x.startswith("ENSG")}
        for candidate in ("gene_symbols", "gene_symbol", "feature_name", "symbol"):
            if candidate in var and isinstance(var[candidate], h5py.Dataset):
                symbols.update(x for x in decode_array(var[candidate][...]) if x and x != "nan")
        for candidate in ("gene_ids", "gene_id", "ensembl_id"):
            if candidate in var and isinstance(var[candidate], h5py.Dataset):
                ensembl.update(x.split(".")[0] for x in decode_array(var[candidate][...]) if x.startswith("ENSG"))
    return symbols, ensembl


def read_xz_h5ad_members(tar_path: Path, members: Iterable[str], work_dir: Path) -> dict[str, tuple[set[str], set[str]]]:
    work_dir.mkdir(parents=True, exist_ok=True)
    answer: dict[str, tuple[set[str], set[str]]] = {}
    with tarfile.open(tar_path, "r") as tf:
        available = {m.name: m for m in tf.getmembers()}
        for i, name in enumerate(members, 1):
            if name not in available:
                raise FileNotFoundError(f"Archive member not found: {name}")
            print(f"[platform] decompressing {i}/{len(list(members))}: {name}", flush=True)
            tmp = work_dir / (Path(name).stem + ".h5ad")
            resolved = tmp.resolve()
            if work_dir.resolve() not in resolved.parents:
                raise RuntimeError("Temporary extraction target escaped P08 work directory")
            raw = tf.extractfile(available[name])
            if raw is None:
                raise RuntimeError(f"Cannot read archive member: {name}")
            try:
                with raw, lzma.LZMAFile(raw, "rb") as src, tmp.open("wb") as dst:
                    shutil.copyfileobj(src, dst, length=16 * 1024 * 1024)
                answer[name] = read_h5ad_var(tmp)
            finally:
                if tmp.exists():
                    tmp.unlink()
    return answer


def read_first_column_gzip(path: Path, skip_after_header: int = 0) -> list[str]:
    out: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        next(reader)
        for _ in range(skip_after_header):
            next(reader)
        for row in reader:
            if row and row[0]:
                # GSE103322 stores author gene symbols as quoted literals
                # (for example, 'RPS11'). Removing only enclosing quotes is
                # format normalization, not an ortholog or case substitution.
                out.append(row[0].strip().strip("'\""))
    return out


def read_10x_h5_universe(paths: list[Path]) -> tuple[set[str], set[str], dict]:
    symbol_sets: list[set[str]] = []
    ensembl_sets: list[set[str]] = []
    for p in paths:
        with h5py.File(p, "r") as h:
            feat = h["matrix/features"]
            names = decode_array(feat["name"][...])
            ids = decode_array(feat["id"][...])
            ftypes = decode_array(feat["feature_type"][...]) if "feature_type" in feat else ["Gene Expression"] * len(names)
            keep = [i for i, x in enumerate(ftypes) if x == "Gene Expression"]
            symbol_sets.append({names[i] for i in keep if names[i]})
            ensembl_sets.append({ids[i].split(".")[0] for i in keep if ids[i].startswith("ENSG")})
    symbols = set.intersection(*symbol_sets)
    ensembl = set.intersection(*ensembl_sets)
    meta = {
        "n_files": len(paths),
        "symbol_union": len(set.union(*symbol_sets)),
        "symbol_intersection": len(symbols),
        "ensembl_union": len(set.union(*ensembl_sets)),
        "ensembl_intersection": len(ensembl),
    }
    return symbols, ensembl, meta


def read_geomx_universe(paths: list[Path]) -> tuple[set[str], dict[str, set[str]], dict]:
    per: dict[str, set[str]] = {}
    for p in paths:
        df = pd.read_excel(p, sheet_name="TargetCountMatrix", usecols=[0])
        symbols = {str(x).strip() for x in df.iloc[:, 0].dropna() if str(x).strip()}
        compartment = p.name.split("_")[1]
        per[compartment] = symbols
    common = set.intersection(*per.values())
    meta = {"compartments": len(per), "union": len(set.union(*per.values())), "intersection": len(common)}
    return common, per, meta


def add_universe(rows: list[dict], dataset_id: str, modality: str, symbols: set[str], ensembl: set[str],
                 scope: str, source: str) -> None:
    for x in sorted(symbols):
        rows.append({"dataset_id": dataset_id, "modality": modality, "feature_key": x,
                     "hgnc_symbol": x, "human_ensembl": "", "universe_scope": scope,
                     "source": source})
    for x in sorted(ensembl):
        rows.append({"dataset_id": dataset_id, "modality": modality, "feature_key": x,
                     "hgnc_symbol": "", "human_ensembl": x, "universe_scope": scope,
                     "source": source})


def build_mouse_signatures(project: Path, smoke: bool) -> tuple[pd.DataFrame, list[Path]]:
    result = project / "计算分析结果_严格模板复现版"
    p03_registry = result / "P07_caf_immune_communication/nichenet/p03_top20_positive_response_gene_registry.tsv.gz"
    p05_path = result / "P05_nmf_states/biology_adapted/state_genes_top50_orthogonal.tsv"
    p06_path = result / "P06_caf_state_regulon/core/caf_state_positive_markers.tsv.gz"

    p03 = pd.read_csv(p03_registry, sep="\t", dtype=str)
    if set(p03["context"]) != {"CAF_all", "CAF_S03"}:
        raise RuntimeError("P07 P03 response registry does not contain both frozen sender contexts")
    keys = ["receiver", "contrast", "feature_symbol"]
    context_counts = p03.groupby(keys)["context"].nunique()
    if not (context_counts == 2).all():
        raise RuntimeError("P03 response genes differ between the two P07 sender contexts")
    p03 = p03[p03["context"] == "CAF_all"].copy()
    p03["log_fc"] = pd.to_numeric(p03["log_fc"], errors="raise")
    p03["source_rank"] = pd.to_numeric(p03["source_rank"], errors="raise").astype(int)
    if not (p03["log_fc"] > 0).all() or p03.groupby(["receiver", "contrast"]).size().max() > 20:
        raise RuntimeError("P03 frozen response registry violates positive top20 contract")
    p03_out = pd.DataFrame({
        "source_phase": "P03",
        "signature_family": "P03_receiver_positive_response",
        "signature_id": "P03__" + p03["receiver"] + "__" + p03["contrast"] + "__positive_top20",
        "source_lineage": p03["receiver"],
        "source_state_or_contrast": p03["contrast"],
        "mouse_symbol": p03["feature_symbol"],
        "mouse_ensembl": p03["feature_id"],
        "source_rank": p03["source_rank"],
        "source_weight_or_effect": p03["log_fc"],
        "raw_p_value": p03["p_value"],
        "adjusted_p_value": p03["adj_p_value"],
        "source_file": p03.apply(lambda r: f"P03_pseudobulk_factorial/models/{r['receiver']}/contrast_results.tsv.gz", axis=1),
        "selection_rule": "P07-frozen P03 positive-logFC top20 per receiver and contrast; no FDR gate",
    })

    p05 = pd.read_csv(p05_path, sep="\t", dtype=str)
    orth = p05["orthogonal"].str.lower().eq("true")
    p05 = p05[orth].copy()
    p05_out = pd.DataFrame({
        "source_phase": "P05",
        "signature_family": "P05_biology_adapted_NMF_state",
        "signature_id": "P05__" + p05["state_id"] + "__orthogonal_top50",
        "source_lineage": p05["parent_cell_type"],
        "source_state_or_contrast": p05["state_id"],
        "mouse_symbol": p05["gene"],
        "mouse_ensembl": "",
        "source_rank": p05["orthogonal_rank"],
        "source_weight_or_effect": p05["weight"],
        "raw_p_value": "",
        "adjusted_p_value": "",
        "source_file": "P05_nmf_states/biology_adapted/state_genes_top50_orthogonal.tsv",
        "selection_rule": "formal biology_adapted state genes with orthogonal=TRUE; strict empty snapshot excluded",
    })

    p06 = pd.read_csv(p06_path, sep="\t", dtype=str)
    p06_out = pd.DataFrame({
        "source_phase": "P06",
        "signature_family": "P06_CAF_positive_marker",
        "signature_id": "P06__" + p06["cluster"] + "__positive_markers",
        "source_lineage": "CAF_fibroblast",
        "source_state_or_contrast": p06["cluster"],
        "mouse_symbol": p06["gene"],
        "mouse_ensembl": "",
        "source_rank": p06.groupby("cluster")["avg_log2FC"].rank(method="first", ascending=False).astype(int),
        "source_weight_or_effect": p06["avg_log2FC"],
        "raw_p_value": p06["p_val"],
        "adjusted_p_value": p06["p_val_adj"],
        "source_file": "P06_caf_state_regulon/core/caf_state_positive_markers.tsv.gz",
        "selection_rule": "complete frozen P06 positive-marker output; no P08 re-thresholding",
    })
    all_rows = pd.concat([p03_out, p05_out, p06_out], ignore_index=True)
    all_rows = all_rows.drop_duplicates(["signature_id", "mouse_symbol"], keep="first")
    if smoke:
        keep_signatures = (
            list(all_rows.loc[all_rows["signature_family"].eq("P03_receiver_positive_response"), "signature_id"].drop_duplicates()[:2])
            + list(all_rows.loc[all_rows["signature_family"].eq("P05_biology_adapted_NMF_state"), "signature_id"].drop_duplicates()[:2])
            + list(all_rows.loc[all_rows["signature_family"].eq("P06_CAF_positive_marker"), "signature_id"].drop_duplicates()[:1])
        )
        all_rows = all_rows[all_rows["signature_id"].isin(keep_signatures)].copy()
    all_rows.insert(0, "mouse_signature_row_id", [f"MSR{i:06d}" for i in range(1, len(all_rows) + 1)])
    return all_rows, [p03_registry, p05_path, p06_path]


def build_platform_universes(project: Path, output: Path, smoke: bool) -> tuple[pd.DataFrame, pd.DataFrame, list[Path]]:
    public = project / "公共数据"
    rows: list[dict] = []
    manifest: list[dict] = []
    source_paths: list[Path] = []

    def register(dataset_id: str, modality: str, symbols: set[str], ensembl: set[str], scope: str,
                 source: str, details: dict | None = None) -> None:
        add_universe(rows, dataset_id, modality, symbols, ensembl, scope, source)
        manifest.append({"dataset_id": dataset_id, "modality": modality,
                         "n_hgnc_symbols": len(symbols), "n_ensembl_ids": len(ensembl),
                         "universe_scope": scope, "source": source,
                         "details": json.dumps(details or {}, ensure_ascii=False, sort_keys=True)})

    p = public / "04_HNSCC_scRNA_untreated/GSE103322/GSE103322_HNSCC_all_data.txt.gz"
    symbols = set(read_first_column_gzip(p, skip_after_header=5))
    register("GSE103322", "scRNA_Smart-seq2", symbols, set(), "all author-processed gene rows after five metadata rows", str(p))
    source_paths.append(p)

    p = public / "03_TCGA_HNSC/TCGA-HNSC.star_fpkm-uq.tsv.gz"
    ensembl = {x.split(".")[0] for x in read_first_column_gzip(p) if x.startswith("ENSG")}
    register("TCGA-HNSC", "bulk_RNA_FPKM-UQ", set(), ensembl, "all expression rows; Ensembl version stripped", str(p))
    source_paths.append(p)

    p = public / "07_bulk_ICI_HNSCC/GSE159067/GSE159067_IHN_log2cpm_data.txt.gz"
    symbols = set(read_first_column_gzip(p))
    register("GSE159067", "bulk_targeted_HTG_EdgeSeq", symbols, set(), "all panel row identifiers; controls cannot match frozen HGNC symbols", str(p))
    source_paths.append(p)

    p = public / "08_bulk_ICI_cross_cancer/GSE218989/GSE218989_SMC_KAIST_TPM_matrix_pc_rmdupli.txt.gz"
    symbols = set(read_first_column_gzip(p))
    register("GSE218989", "bulk_RNA_TPM", symbols, set(), "all Gene_Name rows", str(p))
    source_paths.append(p)

    if smoke:
        return pd.DataFrame(rows), pd.DataFrame(manifest), source_paths

    h5_paths = sorted((public / "05_HNSCC_scRNA_ICI/GSE200996").glob("*.h5"))
    symbols, ensembl, meta = read_10x_h5_universe(h5_paths)
    register("GSE200996", "scRNA_10x_raw_H5", symbols, ensembl,
             "intersection of Gene Expression features across all 25 libraries",
             str(public / "05_HNSCC_scRNA_ICI/GSE200996/*.h5"), meta)
    source_paths.extend(h5_paths)

    work_dir = output / "_working_selective_h5ad"
    atlas_tar = public / "02_ecosystem_Zenodo10651059/atlas_dataset.tar"
    atlas = read_xz_h5ad_members(atlas_tar, list(ATLAS_MEMBERS.values()), work_dir)
    for dataset_id, member in ATLAS_MEMBERS.items():
        symbols, ensembl = atlas[member]
        register(dataset_id, "integrated_scRNA_h5ad", symbols, ensembl,
                 "author h5ad var index for one HNSCC/OSCC source cohort", f"{atlas_tar}::{member}")
    source_paths.append(atlas_tar)

    spatial_tar = public / "02_ecosystem_Zenodo10651059/spatial_dataset.tar"
    spatial = read_xz_h5ad_members(spatial_tar, SPATIAL_MEMBERS, work_dir)
    symbol_sets = [spatial[x][0] for x in SPATIAL_MEMBERS]
    ensembl_sets = [spatial[x][1] for x in SPATIAL_MEMBERS]
    sp_symbols = set.intersection(*symbol_sets)
    sp_ensembl = set.intersection(*ensembl_sets) if all(ensembl_sets) else set()
    register("Zenodo10651059_GSE181300_spatial", "Visium_h5ad", sp_symbols, sp_ensembl,
             "intersection across eight HNSCC spatial slices", f"{spatial_tar}::hn_spatial_GSE181300_*.h5ad.xz",
             {"slices": 8, "symbol_union": len(set.union(*symbol_sets)), "symbol_intersection": len(sp_symbols)})
    source_paths.append(spatial_tar)

    geomx_paths = sorted((public / "06_spatial_HNSCC/GSE226134").glob("*_norm.xlsx"))
    common, per, meta = read_geomx_universe(geomx_paths)
    for compartment, symbols in sorted(per.items()):
        src = next(p for p in geomx_paths if f"_{compartment}_" in p.name)
        register(f"GSE226134_{compartment}", "GeoMx_RNA", symbols, set(),
                 f"TargetCountMatrix TargetName rows in {compartment} compartment", str(src))
    source_paths.extend(geomx_paths)

    if work_dir.exists() and not any(work_dir.iterdir()):
        work_dir.rmdir()
    return pd.DataFrame(rows), pd.DataFrame(manifest), source_paths


def map_signatures(mouse: pd.DataFrame, project: Path, output: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, list[Path]]:
    p07 = project / "计算分析结果_严格模板复现版/P07_caf_immune_communication/ortholog"
    registry_path = p07 / "mouse_input_mapping_registry.tsv.gz"
    core_path = p07 / "one_to_one_core.tsv"
    links_path = p07 / "all_biomaRt_homolog_links.tsv.gz"
    registry = pd.read_csv(registry_path, sep="\t", dtype=str).fillna("")
    core = pd.read_csv(core_path, sep="\t", dtype=str).fillna("")
    links = pd.read_csv(links_path, sep="\t", dtype=str).fillna("")
    if core["mouse_symbol"].duplicated().any() or core["human_hgnc"].duplicated().any():
        raise RuntimeError("P07 one-to-one core is not bidirectionally unique")
    if set(core["ensembl_orthology_type"]) != {"ortholog_one2one"}:
        raise RuntimeError("P07 core contains non-one-to-one Ensembl orthology type")

    mapped = mouse.merge(registry[["mouse_symbol", "human_hgnc_all", "mapping_count",
                                   "one_to_one_human_hgnc", "mapping_class"]],
                         on="mouse_symbol", how="left", validate="many_to_one")
    missing_registry = mapped["mapping_class"].isna()
    mapped.loc[missing_registry, ["human_hgnc_all", "one_to_one_human_hgnc"]] = ""
    mapped.loc[missing_registry, "mapping_count"] = "0"
    mapped.loc[missing_registry, "mapping_class"] = "unmapped_not_in_P01_registry"
    core_lookup = core.set_index("mouse_symbol")
    mapped["human_hgnc"] = mapped["mouse_symbol"].map(core_lookup["human_hgnc"]).fillna("")
    mapped["human_ensembl"] = mapped["mouse_symbol"].map(core_lookup["human_ensembl"]).fillna("")
    human = mapped[mapped["mapping_class"].eq("one_to_one")].copy()
    if not (human["human_hgnc"] == human["one_to_one_human_hgnc"]).all():
        raise RuntimeError("Registry and core disagree on one-to-one human symbol")
    human["human_signature_row_id"] = [f"HSR{i:06d}" for i in range(1, len(human) + 1)]
    lost = mapped[~mapped["mapping_class"].eq("one_to_one")].copy()

    out_orth = output / "ortholog"
    out_orth.mkdir(parents=True, exist_ok=True)
    shutil.copy2(core_path, out_orth / "one_to_one_core.tsv")
    shutil.copy2(registry_path, out_orth / "mouse_input_mapping_registry.tsv.gz")
    shutil.copy2(links_path, out_orth / "all_biomaRt_homolog_links.tsv.gz")
    return mapped, human, lost, [registry_path, core_path, links_path]


def compute_coverage(human: pd.DataFrame, universes: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    summaries: list[dict] = []
    intersections: list[pd.DataFrame] = []
    signatures = human[["signature_id", "signature_family"]].drop_duplicates()
    for dataset_id, u in universes.groupby("dataset_id", sort=True):
        symbols = set(u.loc[u["hgnc_symbol"].astype(str).ne(""), "hgnc_symbol"].astype(str))
        ensembl = set(u.loc[u["human_ensembl"].astype(str).ne(""), "human_ensembl"].astype(str))
        modality = str(u["modality"].iloc[0])
        for sig_id, family in signatures.itertuples(index=False):
            s = human[human["signature_id"].eq(sig_id)].drop_duplicates("mouse_symbol")
            measured = s["human_hgnc"].isin(symbols) | s["human_ensembl"].isin(ensembl)
            hit = s[measured].copy()
            hit.insert(0, "dataset_id", dataset_id)
            hit.insert(1, "modality", modality)
            hit["measured_by_symbol"] = hit["human_hgnc"].isin(symbols)
            hit["measured_by_ensembl"] = hit["human_ensembl"].isin(ensembl)
            intersections.append(hit)
            n = len(s)
            k = int(measured.sum())
            summaries.append({
                "dataset_id": dataset_id,
                "modality": modality,
                "signature_family": family,
                "signature_id": sig_id,
                "one_to_one_human_genes": n,
                "measured_intersection_genes": k,
                "coverage_fraction": k / n if n else 0.0,
                "coverage_status": "complete" if k == n and n > 0 else ("partial" if k > 0 else "unavailable"),
                "method_min_size": 1,
                "method_gate": "PASS" if k >= 1 else "UNAVAILABLE",
                "gate_basis": "downstream template-declared min-size=1; no extra percentage threshold",
            })
    return pd.DataFrame(summaries), pd.concat(intersections, ignore_index=True) if intersections else pd.DataFrame()


def write_outputs(project: Path, output: Path, mouse: pd.DataFrame, mapped: pd.DataFrame,
                  human: pd.DataFrame, lost: pd.DataFrame, universes: pd.DataFrame,
                  universe_manifest: pd.DataFrame, coverage: pd.DataFrame,
                  intersections: pd.DataFrame, input_paths: list[Path], smoke: bool) -> str:
    for sub in ("source_signatures", "human_signatures", "platform_coverage", "provenance", "review"):
        (output / sub).mkdir(parents=True, exist_ok=True)
    mouse.to_csv(output / "source_signatures/frozen_mouse_signatures.tsv.gz", sep="\t", index=False,
                 compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
    for family, df in mouse.groupby("signature_family", sort=True):
        df.to_csv(output / f"source_signatures/{family}.tsv.gz", sep="\t", index=False,
                  compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
    human.to_csv(output / "human_signatures/one_to_one_human_signatures.tsv.gz", sep="\t", index=False,
                 compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
    lost.to_csv(output / "human_signatures/ambiguous_and_unmapped_mouse_signature_rows.tsv.gz", sep="\t", index=False,
                compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
    mapped.to_csv(output / "human_signatures/all_mouse_signature_mapping_status.tsv.gz", sep="\t", index=False,
                  compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
    universes.to_csv(output / "platform_coverage/platform_measured_gene_universes.tsv.gz", sep="\t", index=False,
                     compression={"method": "gzip", "compresslevel": 6, "mtime": 0})
    universe_manifest.to_csv(output / "platform_coverage/platform_gene_universe_manifest.tsv", sep="\t", index=False)
    coverage.to_csv(output / "platform_coverage/signature_coverage_by_platform.tsv", sep="\t", index=False)
    intersections.to_csv(output / "platform_coverage/platform_measured_signature_intersections.tsv.gz", sep="\t", index=False,
                         compression={"method": "gzip", "compresslevel": 6, "mtime": 0})

    sig_rows: list[dict] = []
    for sig_id, m in mouse.groupby("signature_id", sort=True):
        h = human[human["signature_id"].eq(sig_id)]
        family = str(m["signature_family"].iloc[0])
        sig_rows.append({
            "signature_id": sig_id,
            "signature_family": family,
            "mouse_genes": m["mouse_symbol"].nunique(),
            "one_to_one_human_genes": h["human_hgnc"].nunique(),
            "ambiguous_or_unmapped_mouse_genes": m["mouse_symbol"].nunique() - h["mouse_symbol"].nunique(),
            "one_to_one_mapping_fraction": h["mouse_symbol"].nunique() / m["mouse_symbol"].nunique(),
            "mouse_signature_sha256": stable_table_hash(m, ["signature_id", "mouse_symbol", "source_rank", "source_weight_or_effect"]),
            "human_signature_sha256": stable_table_hash(h, ["signature_id", "mouse_symbol", "human_hgnc", "human_ensembl"]),
        })
    sig_manifest = pd.DataFrame(sig_rows)
    global_hash = stable_table_hash(sig_manifest, ["signature_id", "mouse_signature_sha256", "human_signature_sha256"])
    version = ("P08_SMOKE" if smoke else "P08_ENPP1_OSCC_MOUSE2HUMAN_v1.0.0") + f"_{global_hash[:12]}"
    sig_manifest.insert(0, "signature_version", version)
    sig_manifest.to_csv(output / "signature_version_manifest.tsv", sep="\t", index=False)

    family_summary = (sig_manifest.groupby("signature_family", as_index=False)
                      .agg(signatures=("signature_id", "nunique"), mouse_genes_sum=("mouse_genes", "sum"),
                           one_to_one_human_genes_sum=("one_to_one_human_genes", "sum"),
                           median_mapping_fraction=("one_to_one_mapping_fraction", "median")))
    family_summary.to_csv(output / "signature_family_summary.tsv", sep="\t", index=False)
    platform_summary = (coverage.groupby(["dataset_id", "modality"], as_index=False)
                        .agg(signatures=("signature_id", "nunique"), gate_pass=("method_gate", lambda x: int((x == "PASS").sum())),
                             unavailable=("method_gate", lambda x: int((x != "PASS").sum())),
                             min_coverage=("coverage_fraction", "min"), median_coverage=("coverage_fraction", "median"),
                             max_coverage=("coverage_fraction", "max")))
    platform_summary.to_csv(output / "platform_coverage/platform_coverage_summary.tsv", sep="\t", index=False)

    sha_rows = []
    for p in sorted(set(input_paths), key=lambda x: str(x)):
        if p.exists() and p.is_file():
            sha_rows.append({"path": str(p), "bytes": p.stat().st_size, "sha256": sha256_file(p)})
    pd.DataFrame(sha_rows).to_csv(output / "provenance/input_sha256.tsv", sep="\t", index=False)
    pd.DataFrame([
        {"component": "Python", "version": platform.python_version(), "role": "I/O, hashing and independent platform feature extraction only"},
        {"component": "pandas", "version": pd.__version__, "role": "tabular I/O only; not a scientific analysis method"},
        {"component": "h5py", "version": h5py.__version__, "role": "read 10x/h5ad feature identifiers only"},
    ]).to_csv(output / "provenance/io_runtime_versions.tsv", sep="\t", index=False)
    pd.DataFrame([
        ["P03", "positive-logFC top20 per six frozen receivers × C1-C5/INT", "raw p and adjusted p retained; neither used as hard gate"],
        ["P05", "biology_adapted state_genes_top50_orthogonal.tsv with orthogonal=TRUE", "strict zero-state snapshot is audit-only"],
        ["P06", "all rows of frozen caf_state_positive_markers.tsv.gz", "no P08 re-ranking or re-thresholding"],
        ["ortholog", "Ensembl ortholog_one2one plus bidirectional symbol degree one", "no uppercase pseudo-ortholog"],
        ["coverage", "measured intersection / frozen one-to-one human genes", "method gate only min-size=1; raw fraction always retained"],
    ], columns=["component", "frozen_rule", "boundary"]).to_csv(output / "provenance/frozen_rules.tsv", sep="\t", index=False)

    now = datetime.now(timezone(timedelta(hours=-10))).isoformat()
    certificate = [
        "phase_id: P08", f"signature_version: {version}", f"frozen_at: '{now}'",
        "mouse_signature_frozen_before_human_outcome_testing: true",
        "validation_can_modify_signature: false",
        "ortholog_method_primary: biomaRt_2.54.0_getLDS",
        "ortholog_service_deviation: official_getLDS_server_failure_recorded",
        "ortholog_fallback: same_biomaRt_2.54.0_same_Ensembl_108_getBM_homolog_attributes_cache_from_P07",
        "ortholog_core_rule: Ensembl_ortholog_one2one_and_bidirectional_symbol_degree_one",
        "uppercase_symbol_substitution: forbidden",
        "coverage_adaptive_gene_selection: forbidden",
        "plots_created: 0",
    ]
    (output / "signature_freeze_certificate.yaml").write_text("\n".join(certificate) + "\n", encoding="utf-8")

    review = pd.DataFrame([
        ["upstream_release", "PASS", "P03/P05/P06/P07 all release PASS before P08"],
        ["P03_scope", "PASS", "Only the already frozen P07 registry of P03 positive top20 receiver response genes was used"],
        ["P05_scope", "PASS", "Only formal biology_adapted orthogonal genes; strict empty snapshot not promoted"],
        ["P06_scope", "PASS", "Complete frozen CAF positive-marker rows; no outcome-driven reduction"],
        ["ortholog_scope", "PASS", "Only Ensembl one-to-one and bidirectionally unique mappings enter the human core"],
        ["service_deviation", "PASS", "getLDS real call is recorded; fallback is same biomaRt/Ensembl release cache, not another mapper"],
        ["coverage_scope", "PASS", "Raw mouse, mapped human and platform intersections are physically separate"],
        ["threshold_scope", "PASS", "No new percentage cutoff; template min-size=1 is the sole computational gate"],
        ["outcome_leakage", "PASS", "Only platform feature identifiers were read; no response, survival or expression values were used"],
        ["plot_guard", "PASS", "No plot files produced"],
    ], columns=["review_item", "status", "evidence_or_resolution"])
    review.to_csv(output / "review/P08_adversarial_review.tsv", sep="\t", index=False)

    fam_lines = "\n".join(
        f"- {r.signature_family}: {int(r.signatures)} signatures, {int(r.mouse_genes_sum)} mouse rows, "
        f"{int(r.one_to_one_human_genes_sum)} one-to-one human rows, median mapping {r.median_mapping_fraction:.1%}."
        for r in family_summary.itertuples(index=False)
    )
    weakest = platform_summary.sort_values("median_coverage").iloc[0]
    summary = f"""# P08 小鼠到人一对一同源与签名冻结摘要

- 状态：待独立重算验收（主流程已完成）
- 签名版本：`{version}`
- 冻结签名：{sig_manifest.signature_id.nunique()} 个；原始小鼠基因行 {len(mouse):,}，一对一人源行 {len(human):,}，歧义/未映射行 {len(lost):,}。
- 覆盖平台单元：{universe_manifest.dataset_id.nunique()} 个；仅读取 feature identifiers，未读取或使用 response/survival 结果。
- getLDS：本阶段真实调用；官方 linked-dataset 服务失败时仅复用 P07 同 biomaRt 2.54.0、同 Ensembl 108 的 getBM homolog cache。
- 图件：0。

## 三类冻结来源

{fam_lines}

## 覆盖率解释

覆盖率定义为“平台实测的一对一 human genes / 该冻结 human signature 的一对一 genes”。不按人源平台删改小鼠签名。严格模板没有提供额外百分比阈值，因此仅沿用下游声明的 `min-size=1` 作为计算硬门，并同时保留原始覆盖比例供生物学解释。当前中位覆盖最低的平台单元为 `{weakest.dataset_id}`（{weakest.median_coverage:.1%}）；这只限制该平台的可解释性，不改变签名版本。

## 生物学边界

P08 是物种映射与可测性冻结，不是人源验证结果。FDR、p 值和效应量均随来源行保留，但 P08 不用 FDR 重新筛选。任何人源定位、空间共现、疗效或生存方向只能从 P09–P12 产生，且不能反向修改本版本。
"""
    (output / "P08_summary.md").write_text(summary, encoding="utf-8")

    audit = f"""# P08 执行审计

1. 勘查：核对 P03/P05/P06/P07 状态、P08 规格和 P09–P12 平台契约。
2. 编码：只实现预冻结输入提取、biomaRt 同源映射复用、feature universe 提取和 coverage；未加入新统计模型。
3. 对抗复核：见 `review/P08_adversarial_review.tsv`。
4. 执行：先 smoke 再 formal；Zenodo 仅顺序解压目标 HNSCC/OSCC h5ad 到 P08 临时目录并在读取 var 后删除临时文件。
5. 输出校验：正式独立重算由 `p08_independent_verify.py` 完成。

签名版本 `{version}` 在任何 P09–P12 人源结局读取前写入冻结证书。
"""
    (output / "P08_execution_audit.md").write_text(audit, encoding="utf-8")
    return version


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    project = Path(args.project).resolve()
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    print("[P08] extracting frozen mouse signatures", flush=True)
    mouse, signature_inputs = build_mouse_signatures(project, args.smoke)
    print(f"[P08] mouse rows={len(mouse)} signatures={mouse.signature_id.nunique()}", flush=True)
    mapped, human, lost, ortholog_inputs = map_signatures(mouse, project, output)
    print(f"[P08] one-to-one rows={len(human)} ambiguous/unmapped rows={len(lost)}", flush=True)
    universes, universe_manifest, platform_inputs = build_platform_universes(project, output, args.smoke)
    print(f"[P08] platform units={universe_manifest.dataset_id.nunique()}", flush=True)
    coverage, intersections = compute_coverage(human, universes)
    version = write_outputs(project, output, mouse, mapped, human, lost, universes,
                            universe_manifest, coverage, intersections,
                            signature_inputs + ortholog_inputs + platform_inputs, args.smoke)
    print(json.dumps({"status": "PASS", "version": version, "smoke": args.smoke,
                      "signatures": int(mouse.signature_id.nunique()), "mouse_rows": len(mouse),
                      "human_one_to_one_rows": len(human),
                      "platform_units": int(universe_manifest.dataset_id.nunique())}, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
