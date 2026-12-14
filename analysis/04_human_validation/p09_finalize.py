# -*- coding: utf-8 -*-
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "计算分析结果_严格模板复现版" / "P09_human_scrna_localization"
INTERP = OUT / "interpretation"
INTERP.mkdir(parents=True, exist_ok=True)


def write_tsv(d: pd.DataFrame, name: str) -> None:
    d.to_csv(INTERP / name, sep="\t", index=False, na_rep="NA")


def main() -> None:
    status = pd.read_csv(OUT / "status.tsv", sep="\t")
    if status.iloc[0]["status"] != "PASS":
        raise SystemExit("independent verification is not PASS")
    enpp1 = pd.read_csv(OUT / "combined" / "patient_celltype_ENPP1.tsv.gz", sep="\t")
    scores = pd.read_csv(OUT / "combined" / "patient_celltype_signature_scores.tsv.gz", sep="\t")

    # Collapse multiple author samples/tissues to one contribution per patient and cell type.
    enpp1["expression_sum"] = enpp1["ENPP1_mean_expression"] * enpp1["n_cells"]
    patient = (
        enpp1.groupby(["dataset_id", "patient_id", "cell_type"], dropna=False)
        .agg(
            n_cells=("n_cells", "sum"),
            ENPP1_detected_cells=("ENPP1_detected_cells", "sum"),
            expression_sum=("expression_sum", "sum"),
        )
        .reset_index()
    )
    patient["ENPP1_detection_fraction"] = patient["ENPP1_detected_cells"] / patient["n_cells"]
    patient["ENPP1_mean_expression"] = patient["expression_sum"] / patient["n_cells"]
    consensus = (
        patient.groupby(["dataset_id", "cell_type"], dropna=False)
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
    consensus.to_csv(OUT / "combined" / "ENPP1_celltype_localization_consensus.tsv", sep="\t", index=False)

    # Test only the locked CAF-derived programs in datasets containing stromal cells.
    stromal_scores = scores[scores["dataset_id"] != "GSE200996"].copy()
    stromal_scores["score_sum"] = stromal_scores["signature_score_mean"] * stromal_scores["n_cells"]
    pat_score = (
        stromal_scores.groupby(
            ["dataset_id", "patient_id", "cell_type", "signature_id", "source_phase", "source_lineage"],
            dropna=False,
        )
        .agg(n_cells=("n_cells", "sum"), score_sum=("score_sum", "sum"))
        .reset_index()
    )
    pat_score["patient_score"] = pat_score["score_sum"] / pat_score["n_cells"]
    sig_consensus = (
        pat_score.groupby(
            ["dataset_id", "cell_type", "signature_id", "source_phase", "source_lineage"],
            dropna=False,
        )
        .agg(n_patients=("patient_id", "nunique"), median_patient_score=("patient_score", "median"))
        .reset_index()
    )
    caf = sig_consensus[
        (sig_consensus["source_phase"] == "P06")
        | ((sig_consensus["source_phase"] == "P05") & (sig_consensus["source_lineage"] == "CAF_fibroblast"))
    ].copy()
    caf["within_dataset_signature_rank"] = caf.groupby(["dataset_id", "signature_id"])["median_patient_score"].rank(method="min", ascending=False)
    write_tsv(caf.sort_values(["dataset_id", "signature_id", "within_dataset_signature_rank"]), "CAF_signature_celltype_localization.tsv")
    caf_top = caf[caf["within_dataset_signature_rank"] == 1].copy()
    write_tsv(caf_top, "CAF_signature_top_celltype.tsv")

    ici_direction = pd.read_csv(OUT / "ici_direction" / "post_treatment_high_vs_low_direction.tsv", sep="\t")
    p03 = ici_direction[(ici_direction["analysis_scope"] == "primary_cell_type") & (ici_direction["source_phase"] == "P03")].copy()
    p03["source_lineage_from_id"] = p03["signature_id"].str.extract(r"P03__(.*?)__")[0]
    matched = (
        ((p03["cell_type"] == "T cell") & (p03["source_lineage_from_id"] == "CD8_T"))
        | ((p03["cell_type"] == "NK cell") & (p03["source_lineage_from_id"] == "NK"))
        | (
            (p03["cell_type"] == "Myeloid")
            & p03["source_lineage_from_id"].isin(
                ["Macrophage_myeloid", "Neutrophil_myeloid", "Osteoclast_like_myeloid", "Dendritic"]
            )
        )
    )
    p03 = p03[matched]
    p03_summary = (
        p03.groupby(["treatment", "cell_type"])
        .agg(
            n_matched_signatures=("signature_id", "size"),
            higher_in_high_response=("high_minus_low", lambda x: int((x > 0).sum())),
            lower_in_high_response=("high_minus_low", lambda x: int((x < 0).sum())),
            median_high_minus_low=("high_minus_low", "median"),
        )
        .reset_index()
    )
    write_tsv(p03_summary, "ICI_P03_lineage_matched_direction_summary.tsv")

    paired_enpp1 = pd.read_csv(OUT / "ici_direction" / "paired_prepost_ENPP1_deltas.tsv.gz", sep="\t")
    paired_enpp1 = paired_enpp1[paired_enpp1["analysis_scope"] == "primary_cell_type"]
    paired_summary = (
        paired_enpp1.groupby("cell_type")
        .agg(
            n_paired_patients=("patient_id", "nunique"),
            median_post_minus_pre=("post_minus_pre", "median"),
            patients_increased=("post_minus_pre", lambda x: int((x > 0).sum())),
            patients_decreased=("post_minus_pre", lambda x: int((x < 0).sum())),
        )
        .reset_index()
    )
    write_tsv(paired_summary, "ICI_ENPP1_paired_direction_summary.tsv")

    g103 = consensus[consensus["dataset_id"] == "GSE103322"].set_index("cell_type")
    fibro_mean = float(g103.loc["Fibroblast", "median_patient_mean_expression"])
    malignant_mean = float(g103.loc["Malignant epithelial", "median_patient_mean_expression"])
    fold = fibro_mean / malignant_mean
    atlas_ids = [x for x in consensus["dataset_id"].unique() if x.startswith("Zenodo")]
    atlas_fibro_top = int(
        (
            consensus[consensus["dataset_id"].isin(atlas_ids)]
            .sort_values(["dataset_id", "within_dataset_detection_rank"])
            .groupby("dataset_id")
            .head(1)["cell_type"]
            == "Fibroblast"
        ).sum()
    )
    s03 = caf[(caf["signature_id"] == "P06__CAF_S03__positive_markers") & (caf["within_dataset_signature_rank"] == 1)]
    s03_fibro_top = int((s03["cell_type"] == "Fibroblast").sum())
    g200 = consensus[consensus["dataset_id"] == "GSE200996"].set_index("cell_type")
    myeloid_detect = float(g200.loc["Myeloid", "median_patient_detection_fraction"])
    paired_nk = paired_summary.set_index("cell_type").loc["NK cell"]
    paired_myeloid = paired_summary.set_index("cell_type").loc["Myeloid"]

    findings = pd.DataFrame(
        [
            {"finding_id": "P09_B01", "evidence": f"Fibroblast ranked first for median patient ENPP1 detection in {atlas_fibro_top}/4 Zenodo HNSCC/OSCC cohorts (35 patients total)", "biological_read": "Human ENPP1 is reproducibly stromal/fibroblast enriched", "confidence": "high"},
            {"finding_id": "P09_B02", "evidence": f"In GSE103322, fibroblast median patient mean ENPP1={fibro_mean:.4f} versus malignant epithelial={malignant_mean:.4f} ({fold:.1f}-fold)", "biological_read": "Malignant cells can express ENPP1, but fibroblasts carry a much higher expression level", "confidence": "high"},
            {"finding_id": "P09_B03", "evidence": f"The ENPP1-containing CAF_S03 signature ranked first in Fibroblast in {s03_fibro_top}/5 stromal-containing cohorts", "biological_read": "The cross-species ENPP1-positive CAF program, not only the single gene, localizes to fibroblasts", "confidence": "high"},
            {"finding_id": "P09_B04", "evidence": "Dendritic cells ranked second for ENPP1 detection in all four Zenodo cohorts; GSE200996 Myeloid median detection was {:.2%}".format(myeloid_detect), "biological_read": "A secondary dendritic/myeloid ENPP1 compartment exists and should not be erased by a CAF-only model", "confidence": "moderate"},
            {"finding_id": "P09_B05", "evidence": f"In six paired ICI patients, NK-cell ENPP1 decreased in {int(paired_nk['patients_decreased'])}/6 (median delta {paired_nk['median_post_minus_pre']:.4f}); Myeloid decreased in {int(paired_myeloid['patients_decreased'])}/6 (median delta {paired_myeloid['median_post_minus_pre']:.4f})", "biological_read": "ICI is accompanied by reduced immune-compartment ENPP1 in some lineages, but this is not an ENPP1-inhibitor experiment", "confidence": "exploratory"},
            {"finding_id": "P09_B06", "evidence": "Lineage-matched P03 response signatures showed mixed High-Low directions across T, NK and Myeloid compartments", "biological_read": "P09 does not yet establish a coherent human ICI-response program; formal validation remains for P12", "confidence": "high_as_limitation"},
        ]
    )
    write_tsv(findings, "P09_biological_findings.tsv")

    interpretation = f"""# P09 生物学解释：人源 OSCC/HNSCC 单细胞定位与 ICI 方向复核

## 结论先行

P09 对项目 Q3 的第一部分给出强支持：**人源 ENPP1 的主导定位更符合 CAF/成纤维细胞富集，而不是稳定的恶性上皮内在表达。** 四个 Zenodo HNSCC/OSCC 队列（合计 35 位独立患者）中，Fibroblast 的患者中位 ENPP1 检出率均在作者细胞类型内排第 1。GSE103322 的 17 位明确患者中，Fibroblast 的患者中位平均表达为 {fibro_mean:.4f}，Malignant epithelial 为 {malignant_mean:.4f}，约 {fold:.1f} 倍。恶性细胞并非绝对不表达 ENPP1，但差异主要体现在表达水平与跨患者稳定性。

更重要的是，这不是单基因孤立现象。P08 冻结且包含 ENPP1 的 `P06__CAF_S03__positive_markers` 在 GSE103322 与四个 Zenodo 队列的 5/5 数据集中均以 Fibroblast 得分最高；因此，小鼠队列中识别的 ENPP1 阳性 CAF 状态在人源数据中保留了细胞谱系定位。

## 对机制链的支持程度

- **支持较强：CAF/基质来源。** 单基因 ENPP1 与 ENPP1 阳性 CAF_S03 程序跨平台、跨患者指向同一细胞来源，可补强实验 mIF/IHC 的基质判读。
- **需要保留：DC/髓系次级来源。** 四个 Zenodo 队列中 Dendritic cell 均为检出率第 2；在 CD45-only 的 GSE200996 中，Myeloid 的患者中位检出率为 {myeloid_detect:.2%}，高于其他免疫区室。结论应写成“CAF 主导、DC/髓系次级”，不宜写成“仅 CAF 表达”。
- **不支持恶性上皮为稳定主来源。** 作者 `cnv_status` 划分的 tumor/normal epithelial 方向在四个 atlas 中不一致，且总体检出稀疏；不能据此把 ENPP1 归为肿瘤细胞特异程序。
- **ICI 方向尚未闭环。** GSE200996 只有 CD45 细胞，不能直接估计 CAF 丰度或 CAF 来源 ENPP1。联合队列治疗后 High 与 Low 各 3 位患者，单药队列 High 仅 1 位、Low 5 位；ENPP1 与 71 个冻结签名的 High–Low 方向呈混合。P03 谱系匹配程序在 Myeloid 中略偏向 High response，但 CD8/NK 并不一致，不能上升为稳定疗效标志物。
- **配对变化仅作线索。** 六位配对患者中 NK-cell ENPP1 在 {int(paired_nk['patients_decreased'])}/6 下降（中位 post−pre={paired_nk['median_post_minus_pre']:.4f}），Myeloid 在 {int(paired_myeloid['patients_decreased'])}/6 下降（中位={paired_myeloid['median_post_minus_pre']:.4f}）。这是 anti-PD-1/anti-CTLA-4 后的观察性变化，不是 ENPP1 抑制因果证据。

## 与本研究科学问题的对位

本阶段最可靠地补上了本研究湿实验的“人源大队列来源定位”短板：公共单细胞数据支持 **CAF/基质富集 ENPP1**，并允许把恶性上皮表达解释为“可检出但水平较低、稳定性较差”。这与本研究“CAF–ENPP1 → STING/IFN 受限 → CD8 受限”的上游来源假说一致，但 P09 本身没有测量胞外 cGAMP 水解，也没有空间邻近或大队列疗效终点，不能单独证明完整机制链或 ICI 增敏因果。

## 后续承接

P10 应检验大队列中的 CAF–ENPP1 与 IFN/STING、CD8/细胞毒、免疫排斥程序对应；P11 负责空间区室；P12 再以正式 ICI 方法验证疗效方向。P09 的 ICI 混合结果应作为约束传递，而不是通过 FDR 或挑选少数签名隐藏。

## 统计与解释边界

所有定位和方向均以患者为独立单位；细胞仅在患者内汇总。未进行新的显著性检验或 FDR 筛选。不同数据集使用不同表达处理，表达数值只在各自队列内部比较，不跨队列直接比较绝对大小。
"""
    (INTERP / "P09_biological_interpretation.md").write_text(interpretation, encoding="utf-8")

    summary = f"""# P09 阶段总结

- 状态：PASS（独立验收 19/19）
- 数据：GSE103322 5,467 个合格细胞/17 位患者；四个 Zenodo HNSCC/OSCC 对象 228,854 个细胞/35 位患者；GSE200996 74,557 个 CD45 细胞/19 位患者，其中 6 位有 pre/post 配对。
- 方法：模板 03 的 `scanpy.tl.score_genes`（Scanpy 1.8.2 默认参数）；71 个 P08 冻结签名逐队列评分；患者内聚合；不合并表达矩阵。
- Coverage：6 个数据对象 × 71 签名 = 426/426 通过，并与 P08 冻结表逐项一致。
- 核心生物学结果：四个 atlas 的 Fibroblast ENPP1 检出率均排第 1；ENPP1-containing CAF_S03 在 5/5 含基质队列中以 Fibroblast 得分最高。
- ICI：方向混合，仅保留探索性 paired/High–Low 描述，不宣称疗效验证完成。
- 作图：0；本阶段未创建任何图。
"""
    (OUT / "P09_summary.md").write_text(summary, encoding="utf-8")

    audit = """# P09 执行审计

1. 勘查：核对 P08 冻结签名、GSE103322 患者键、四个 atlas 作者注释及 GSE200996 嵌套注释。
2. 编码：逐队列读取，作者注释原样保留，不跨队列整合表达；GSE200996 仅按原文 NormalizeData 默认口径做等价 normalize_total(1e4)+log1p。
3. 对抗复核：冒烟发现并修复 GSE103322 首列类型约束、H5AD 新旧编码兼容、三个旧符号与冻结 HGNC 的同 Ensembl 对齐。
4. 冒烟：三个真实队列均通过，细胞守恒且得分有限。
5. 正式执行：71 个冻结签名在 6 个对象中全量运行。
6. 独立重算：从 GSE103322 原始矩阵与 GSE200996 原始 H5 分别重算 ENPP1；19/19 验收通过。

符号对齐仅涉及同一 Ensembl feature：AC118549.1→ZZZ3、ATP5MD→ATP5MK、CCDC130→YJU2B；未替换或新增签名基因。
"""
    (OUT / "P09_execution_audit.md").write_text(audit, encoding="utf-8")

    readme = """# P09_human_scrna_localization

本目录为 P09 数值结果，未作图。

- `combined/`：患者×细胞类型/作者状态的 ENPP1 与 71 个冻结签名得分。
- `ici_direction/`：GSE200996 的治疗后 High–Low 描述与 6 位配对患者 post−pre 描述。
- `interpretation/`：生物学取舍、CAF 定位和 ICI 方向汇总。
- `qc/`：coverage、嵌套注释、排除细胞及独立验收。
- `provenance/`：环境、方法参数、输入与 Ensembl/HGNC 对齐记录。
- `scripts/`：环境预检、主执行、独立重算和定稿脚本。
- `smoke/`：最小真实数据冒烟产物，不用于正式生物学结论。
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8")

    phase_status = """phase_id: P09
status: PASS
verification: 19/19
signatures: 71
dataset_objects: 6
coverage_gates: 426/426
plots_created: 0
primary_conclusion: human_ENPP1_and_ENPP1_positive_CAF_program_are_fibroblast_enriched
ici_conclusion: mixed_direction_exploratory_only
next_phase: P10
"""
    (OUT / "P09_phase_status.yaml").write_text(phase_status, encoding="utf-8")

    trace = pd.DataFrame(
        [
            {"component": "processed_object_scoring", "source": "Template 03 author Step2 code", "implementation": "scanpy.tl.score_genes; per-dataset object; patient mean", "status": "MATCH"},
            {"component": "GSE200996_normalization", "source": "GSE200996 source Methods", "implementation": "Seurat NormalizeData default-equivalent normalize_total(1e4)+log1p", "status": "MATCH_EQUIVALENT"},
            {"component": "replicate_unit", "source": "Template 03 patient/individual aggregation and P09 contract", "implementation": "patient; nested annotation never added as new cells", "status": "MATCH"},
            {"component": "ICI_direction", "source": "P09 contract", "implementation": "post-Tx High-Low within treatment; paired post-pre; descriptive, no FDR gate", "status": "MATCH"},
        ]
    )
    trace.to_csv(OUT / "provenance" / "template_method_trace.tsv", sep="\t", index=False)

    review = pd.DataFrame(
        [
            {"issue": "GSE103322 gene-symbol column was initially typed as float", "risk": "parse failure", "resolution": "float32 restricted to expression columns", "status": "RESOLVED"},
            {"issue": "newer H5AD empty-layers encoding incompatible with anndata 0.7.8", "risk": "template environment drift or read failure", "resolution": "read only X/obs/var contract through h5py in same environment", "status": "RESOLVED"},
            {"issue": "three GSE200996 features used legacy symbols", "risk": "3/426 coverage mismatch", "resolution": "same-Ensembl alias to P08-frozen HGNC; full rerun; 426/426 match", "status": "RESOLVED"},
            {"issue": "CD45/CD4/CD8/Myeloid are nested", "risk": "cell double counting", "resolution": "CD45 is sole mother set; nested objects are labels only; primary/state counts conserved", "status": "RESOLVED"},
            {"issue": "Mono High-response group contains one patient", "risk": "unstable direction", "resolution": "retain as descriptive and prohibit efficacy claim", "status": "CONSTRAINED"},
        ]
    )
    review.to_csv(OUT / "qc" / "adversarial_review.tsv", sep="\t", index=False)

    manifest_rows = []
    for path in sorted(OUT.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.name == "result_manifest.tsv":
            continue
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        rows = "NA"
        cols = "NA"
        if path.suffix in {".tsv", ".gz"} and ".tsv" in path.name:
            try:
                tab = pd.read_csv(path, sep="\t")
                rows, cols = len(tab), len(tab.columns)
            except Exception:
                pass
        manifest_rows.append({"relative_path": str(path.relative_to(OUT)), "size_bytes": path.stat().st_size, "rows": rows, "columns": cols, "sha256": digest})
    pd.DataFrame(manifest_rows).to_csv(OUT / "result_manifest.tsv", sep="\t", index=False)
    print(findings.to_string(index=False))


if __name__ == "__main__":
    main()
