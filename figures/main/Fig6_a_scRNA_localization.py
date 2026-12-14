# -*- coding: utf-8 -*-
"""Fig6_a  冻结 CAF_S03 程序在 5 个含基质人源 scRNA 队列中的细胞类型定位（患者级）。

P13 结论号：Q05（人源观察性定位与共现；成纤维定位不排除次级髓系来源）。
统计单位：患者（每点 = 1 名患者在该细胞类型内的 CAF_S03 平均得分）；细胞不是重复，不做检验。
数据源（真实结果，结果章节标准化模块/Module_R06/02_results/02_composition/）：
  R06_A008__P09__patient_celltype_signature_scores.tsv.gz
      signature_id == P06__CAF_S03__positive_markers；列 dataset_id, patient_id, cell_type,
      signature_score_mean, n_cells。同一患者同一细胞类型有多行（如 GSE103322 原发灶+淋巴结）时，
      按 n_cells 加权平均为 1 个患者值（该规则可逐位复现 A009 的 n_patients 与 median_patient_score）。
  R06_A009__P09__CAF_signature_celltype_localization.tsv
      median_patient_score, within_dataset_signature_rank, n_patients（rank 直接取自此表）。
GSE200996 无 Fibroblast 注释（schema 不同），与 A009 一致不纳入。
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

R06 = MOD + "/Module_R06_跨物种人源单细胞_bulk_空间验证/02_results"
OUT = SOP + "/01_主图单图/Fig6"
SIG = "P06__CAF_S03__positive_markers"

COHORTS = [  # (dataset_id, 显示名, 第二行)
    ("GSE103322", "GSE103322", "HNSCC"),
    ("Zenodo10651059_GSE140042_HNSCC_scRNA", "GSE140042", "HNSCC"),
    ("Zenodo10651059_GSE164690_HNSCC_scRNA", "GSE164690", "HNSCC"),
    ("Zenodo10651059_GSE172577_OSCC_scRNA", "GSE172577", "OSCC"),
    ("Zenodo10651059_GSE195832_scRNA", "GSE195832", "HNSCC"),
]
CT_HARM = {"Malignant epithelial": "Epithelial/malignant", "Epithelial": "Epithelial/malignant",
           "Dendritic": "Dendritic cell", "myocyte": "Myocyte"}
ROWS = ["Fibroblast", "Endothelial", "Macrophage", "Mast", "pDC", "Epithelial/malignant", "Myocyte",
        "Dendritic cell", "Plasma cell", "NK cell", "T cell", "B cell"]
FIB = CELLTYPE_COLOR["CAF_fibroblast"]


def load():
    a8 = pd.read_csv(R06 + "/02_composition/R06_A008__P09__patient_celltype_signature_scores.tsv.gz", sep="\t")
    a9 = pd.read_csv(R06 + "/02_composition/R06_A009__P09__CAF_signature_celltype_localization.tsv", sep="\t")
    a8 = a8[a8.signature_id == SIG].copy()
    a9 = a9[a9.signature_id == SIG].copy()
    a8["w"] = a8.n_cells * a8.signature_score_mean
    pt = (a8.groupby(["dataset_id", "cell_type", "patient_id"])
            .agg(w=("w", "sum"), n=("n_cells", "sum")).reset_index())
    pt["score"] = pt.w / pt.n
    # 断言：与 A009 逐位一致
    chk = pt.groupby(["dataset_id", "cell_type"]).score.agg(["size", "median"]).join(
        a9.set_index(["dataset_id", "cell_type"])[["n_patients", "median_patient_score"]], how="inner")
    assert len(chk) == len(a9) and (chk["size"] == chk.n_patients).all()
    assert np.allclose(chk["median"], chk.median_patient_score, atol=1e-9)
    assert (a9[a9.cell_type == "Fibroblast"].within_dataset_signature_rank == 1).all() and \
        (a9.cell_type == "Fibroblast").sum() == 5
    pt["row"] = pt.cell_type.replace(CT_HARM)
    a9["row"] = a9.cell_type.replace(CT_HARM)
    return pt, a9


def main():
    pt, a9 = load()
    rng = np.random.default_rng(6)
    ypos = {r: i for i, r in enumerate(ROWS)}
    # 2026-11-24 8 pt 重排：v1 111 × 56 mm（组图缩放 0.88）→ 整行宽 176 × 64 mm 画布（tight 后约 177 mm 宽）
    FW, FH = 176.0, 64.0
    fig = plt.figure(figsize=(FW * MM, FH * MM))
    gs = fig.add_gridspec(1, 5, left=31.0 / FW, right=1 - 4.5 / FW, bottom=13.0 / FH, top=1 - 9.0 / FH, wspace=0.25)
    for k, (did, short, sub) in enumerate(COHORTS):
        ax = fig.add_subplot(gs[0, k])
        d = pt[pt.dataset_id == did]
        s9 = a9[a9.dataset_id == did].set_index("row")
        ntype = len(s9)
        lo, hi = d.score.min(), d.score.max()
        span = hi - lo
        ax.axvline(0, color=LIGHT, lw=0.6, zorder=0)
        for r in ROWS:
            y = ypos[r]
            if r not in s9.index:
                ax.text(0.5, y, "n/a", transform=ax.get_yaxis_transform(), ha="center", va="center",
                        fontsize=8, color=LIGHT)
                continue
            v = d[d.row == r].score.values
            isfib = r == "Fibroblast"
            col = FIB if isfib else GREY
            if isfib:
                ax.axhspan(y - 0.48, y + 0.48, color=FIB, alpha=0.10, lw=0, zorder=0)
            bp = ax.boxplot(v, positions=[y], vert=False, widths=0.62, showfliers=False, patch_artist=True,
                            whis=1.5, manage_ticks=False, zorder=2)
            for b in bp["boxes"]:
                b.set(facecolor=(FIB if isfib else "white"), alpha=1, edgecolor=(DARK if isfib else GREY), lw=0.6)
            for key in ("whiskers", "caps"):
                for l in bp[key]:
                    l.set(color=(DARK if isfib else GREY), lw=0.6)
            for l in bp["medians"]:
                l.set(color=(DARK if isfib else "#4D4D4D"), lw=1.0)
            jit = rng.uniform(-0.22, 0.22, len(v))
            ax.scatter(v, y + jit, s=2.2, c=("#7A3B00" if isfib else "#6E6E6E"), lw=0, alpha=0.75, zorder=3,
                       rasterized=False)
            rk = int(s9.loc[r, "within_dataset_signature_rank"])
            ax.text(1.015, y, f"{rk}", transform=ax.get_yaxis_transform(), ha="left", va="center",
                    fontsize=8, color=(FIB if isfib else GREY), fontweight=("bold" if isfib else "normal"),
                    clip_on=False)
        ax.set_ylim(len(ROWS) - 0.5, -0.5)
        ax.set_xlim(lo - 0.06 * span, hi + 0.06 * span)
        ax.set_yticks(range(len(ROWS)))
        if k == 0:
            ax.set_yticklabels(ROWS)
            for t in ax.get_yticklabels():
                if t.get_text() == "Fibroblast":
                    t.set_color(FIB); t.set_fontweight("bold")
        else:
            ax.set_yticklabels([])
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(3))
        npt = d.patient_id.nunique()
        ax.set_title(f"{short}\n{sub}, {npt} pts", fontsize=8, linespacing=1.1, pad=2)
    fig.text(0.585, 0.02, "CAF_S03 program score (per-patient mean within cell type)", ha="center", va="bottom")
    h = [Line2D([0], [0], marker="o", ls="", mfc="#6E6E6E", mec="none", ms=2, label="Patient"),
         Line2D([0], [0], marker="s", ls="", mfc="white", mec=GREY, mew=0.6, ms=4, label="Median, IQR"),
         Line2D([0], [0], marker="$1$", ls="", mfc=GREY, mec=GREY, mew=0, ms=5.7, label="Rank in cohort")]
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 0.0), ncol=1, fontsize=8,
               handletextpad=0.3, labelspacing=0.15, borderaxespad=0, handlelength=0.8)
    return save_panel(fig, OUT, "Fig6_a_scRNA_localization")


if __name__ == "__main__":
    print(main())
