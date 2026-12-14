# -*- coding: utf-8 -*-
"""FigS3_a  scDist 全部 142 个可估计检验（主谱系 + 嵌套状态）× C1–C5 的排序点–须图 + 18 个不可估计 (NE) 行

数据源（真实结果，只读）：
    结果章节标准化模块/Module_R03_小鼠全生态状态重塑/02_results/03_differential/
        R03_A011__P04__scdist_results_all.tsv  （142 行，全部 eligible_for_scdist == TRUE）
            列 contrast, hierarchy, cluster, distance_posterior_median, distance_ci95_low, distance_ci95_high,
               monte_carlo_p, BH_FDR（BH 校正族 = contrast × hierarchy，已核对 max|diff| ≈ 1e-15）,
               reference_libraries, target_libraries
        R03_A012__P04__cluster_estimability.tsv （160 行；eligible_for_scdist == FALSE 的 18 行 → NE）
    对比定义：计算分析结果_严格模板复现版/P02_composition/contrast_registry.tsv（scDist 表的 C1–C5 与之一致，已核对 reference/target 标签）
    层级映射（嵌套状态 → 父谱系，用于行首色块）：P01_mouse_qc_annotation/parent_nested_hierarchy.tsv
P13 结论号：Q02（探索性状态扰动；scDist 只给幅度、不给方向）
统计单位：文库/混样池（每臂 2 个）；scDist 模型 y ~ condition + (1 | sample_id)。本脚本不做任何新检验。
x 轴：带符号平方根刻度（与 Fig3_d 一致；距离 0 与 0–202 的宽 CI 同时可见）。
运行：python scripts/supp/FigS3_a_scdist_all.py
"""
import sys, os
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

OUT = SOP + "/02_附图单图/FigS3"
NAME = "FigS3_a_scdist_all"
D = MOD + "/Module_R03_小鼠全生态状态重塑/02_results/03_differential"
sd = pd.read_csv(D + "/R03_A011__P04__scdist_results_all.tsv", sep="\t")
est = pd.read_csv(D + "/R03_A012__P04__cluster_estimability.tsv", sep="\t")
reg = pd.read_csv(RES + "/P02_composition/contrast_registry.tsv", sep="\t")
hier = pd.read_csv(RES + "/P01_mouse_qc_annotation/parent_nested_hierarchy.tsv", sep="\t")

# ── 核对 ───────────────────────────────────────────────────────
assert len(sd) == 142 and (sd["eligible_for_scdist"].astype(str).str.upper() == "TRUE").all()
assert (sd["BH_FDR"] >= 0.05).all()
for _, r in reg[reg.contrast_id.str.startswith("C")].iterrows():
    s = sd[sd.contrast == r.contrast_id]
    assert (s.reference_label == r.reference_group).all() and (s.target_label == r.target_group).all()
ne = est[est["eligible_for_scdist"].astype(str).str.upper() != "TRUE"].copy()
assert len(ne) == 18 and len(est) == 160

PARENT = dict(zip(hier.nested_state, hier.parent_cell_type))
def parent_of(row):
    return row["cluster"] if row["hierarchy"] == "parent_cell_type" else PARENT[row["cluster"]]

SHORT = {
    "Epithelial_malignant": "Malig. epi", "T_cell_CD4_CD8": "T CD4/CD8", "CD8_T": "Cyc. CD8 T",
    "NK": "NK", "B_plasma": "B/plasma", "Dendritic": "Dendritic", "Macrophage_myeloid": "Macrophage",
    "Neutrophil_myeloid": "Neutrophil", "Osteoclast_like_myeloid": "Osteoclast", "Mast": "Mast",
    "CAF_fibroblast": "CAF", "Endothelial": "Endothelial", "Perivascular": "Perivascular",
    "B_plasma_G5": "B/plasma G5", "CAF_C1": "CAF C1", "Cycling_CD8_T_C2": "Cyc. CD8 T C2",
    "Dendritic_C2": "Dendritic C2", "Dendritic_C3": "Dendritic C3", "Endothelial_C0": "Endoth. C0",
    "Lymphatic_endothelial_C2": "Lymph. EC C2", "Epithelial_like_C1": "Epi-like C1",
    "Epithelial_malignant_G0": "Malig. epi G0", "Epithelial_malignant_G3": "Malig. epi G3",
    "Epithelial_malignant_G6": "Malig. epi G6", "Macrophage_C0": "Macroph. C0", "Mast_C5": "Mast C5",
    "Neutrophil_C3": "Neutrophil C3", "NK_C4": "NK C4", "Osteoclast_like_C5": "Osteoclast C5",
    "Perivascular_C3": "Perivasc. C3", "T_CD4_CD8_C0": "T CD4/CD8 C0", "T_CD4_CD8_C4": "T CD4/CD8 C4",
}
CONTRASTS = ["C1", "C2", "C3", "C4", "C5"]
HEAD = {"C1": ("Enpp1-In", "Ctrl"), "C2": ("αPD-1", "Ctrl"), "C3": ("αPD-1+Enpp1-In", "Ctrl"),
        "C4": ("αPD-1+Enpp1-In", "Enpp1-In"), "C5": ("αPD-1+Enpp1-In", "αPD-1")}

def fwd(v):
    v = np.asarray(v, float); return np.sign(v) * np.sqrt(np.abs(v))
def inv(v):
    v = np.asarray(v, float); return np.sign(v) * v ** 2

XMIN, XMAX = -0.8, 215
NROW = max(int((sd.contrast == c).sum() + (ne.contrast == c).sum()) for c in CONTRASTS)   # 32

# ── 版式（mm）────────────────────────────────────────────────────
# 2026-11-24 8 pt 重排：v1 为 5 个对比一行（行标签 6 pt，180 × 100 mm）；8 pt 下 5 列放不下（行标签 + "NE (1 vs 15 cells)"
# 每列需 ≈ 44 mm），改为两行：上 C1–C3，下 C4–C5 + 第三格放图例与说明。行高 3.0 mm，全部文字 8 pt。
FS = 8
W = 174.2                                   # 右端 "200" 刻度外伸 ≈ 1.2 mm，留出余量使原生宽 ≤ 177
cgap, rgap = 1.4, 3.0                       # 列间距、两行之间的间距
colw = (W - 0.3 - 2 * cgap) / 3             # 每个对比一格（≈ 57.3 mm）
lab_w = 21.2                                # 行标签宽（色块 + 8 pt 名称）
pw = colw - lab_w - 0.6                     # 绘图宽（≈ 35.5 mm）
row_h = 3.0
plot_h = NROW * row_h                       # 96 mm
head_h = 10.6                               # 每格顶部三行：C# + 目标 / vs 参照 / 检验数与 min FDR
axis_h = 4.8                                # 刻度
blk_h = head_h + plot_h + axis_h
title_h = 4.2
H = title_h + 2 * blk_h + rgap
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
def cell_xy(j):                             # 第 j 个对比所在格的左边、格顶
    r, c = (0, j) if j < 3 else (1, j - 3)
    return 0.3 + c * (colw + cgap), H - title_h - r * (blk_h + rgap)
rows_out = []
for j, cid in enumerate(CONTRASTS):
    x0, ytop = cell_xy(j)
    bot = ytop - head_h - plot_h
    a = fig.add_axes([(x0 + lab_w) / W, bot / H, pw / W, plot_h / H])
    a.set_xscale("function", functions=(fwd, inv))
    a.set_xlim(XMIN, XMAX); a.set_ylim(NROW - 0.5, -0.5)
    a.set_xticks([0, 25, 100, 200]); a.set_xticks([10, 50, 150], minor=True)
    a.tick_params(axis="x", which="minor", length=1.5, width=0.5)
    a.set_yticks([]); a.spines["left"].set_visible(False)
    sub = sd[sd.contrast == cid].sort_values(["distance_posterior_median", "distance_ci95_high"],
                                             ascending=False).reset_index(drop=True)
    nsub = ne[ne.contrast == cid].sort_values(["hierarchy", "cluster"], ascending=[False, True])
    for i, r in sub.iterrows():
        if i % 2 == 0:
            a.add_patch(Rectangle((XMIN, i - 0.5), XMAX - XMIN, 1, fc="#F2F2F2", ec="none", zorder=0))
        lo, md, hi = r.distance_ci95_low, r.distance_posterior_median, r.distance_ci95_high
        a.plot([lo, hi], [i, i], color=NS_COLOR, lw=0.9, solid_capstyle="butt", zorder=2)
        one_lib = min(r.reference_libraries, r.target_libraries) < 2
        mk = "o" if r.hierarchy == "parent_cell_type" else "D"
        a.scatter(md, i, s=8 if mk == "o" else 6, marker=mk, zorder=3, linewidths=0.6,
                  facecolors="white" if one_lib else GREY, edgecolors=GREY)
        par = parent_of(r)
        yy = bot + plot_h - (i + 0.5) * row_h
        cv.add_patch(Rectangle((x0 + 0.1, yy - 0.75), 1.1, 1.5, fc=CELLTYPE_COLOR[par], ec="none"))
        cv.text(x0 + 1.6, yy, SHORT[r.cluster], ha="left", va="center", fontsize=FS, color=DARK,
                fontweight="bold" if r.hierarchy == "parent_cell_type" else "normal")
        rows_out.append(dict(contrast=cid, rank=i + 1, hierarchy=r.hierarchy, cluster=r.cluster, parent=par,
                             distance_median=r.distance_posterior_median, ci95_low=lo, ci95_high=hi,
                             monte_carlo_p=r.monte_carlo_p, BH_FDR=r.BH_FDR,
                             reference_libraries=r.reference_libraries, target_libraries=r.target_libraries,
                             status="estimable"))
    # NE 行（白底 + "NE"）
    k0 = len(sub)
    a.axhline(k0 - 0.5, color=GREY, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
    for k, (_, r) in enumerate(nsub.iterrows()):
        i = k0 + k
        par = r.cluster if r.hierarchy == "parent_cell_type" else PARENT[r.cluster]
        yy = bot + plot_h - (i + 0.5) * row_h
        cv.add_patch(Rectangle((x0 + 0.1, yy - 0.75), 1.1, 1.5, fc="white", ec=CELLTYPE_COLOR[par], lw=0.5))
        cv.text(x0 + 1.6, yy, SHORT[r.cluster], ha="left", va="center", fontsize=FS, color=GREY,
                fontweight="bold" if r.hierarchy == "parent_cell_type" else "normal")
        a.text(0.5, i, f"NE ({int(r.reference_cells)} vs {int(r.target_cells)} cells)", ha="left",
               va="center", fontsize=FS, color=GREY)
        rows_out.append(dict(contrast=cid, rank=np.nan, hierarchy=r.hierarchy, cluster=r.cluster, parent=par,
                             reference_cells=r.reference_cells, target_cells=r.target_cells,
                             status="NE: " + r.eligibility_reason))
    if j == 0:
        a.set_xticklabels(["0", "25", "100", "200"])
    # 面板头（三行）
    fmin = sub.BH_FDR.min(); rmin = sub.loc[sub.BH_FDR.idxmin()]
    cv.text(x0 + 0.1, ytop - 2.4, cid, ha="left", va="baseline", fontweight="bold", color=DARK)
    cv.text(x0 + 4.4, ytop - 2.4, HEAD[cid][0], ha="left", va="baseline", color=DARK)
    cv.text(x0 + 4.4, ytop - 5.6, "vs " + HEAD[cid][1], ha="left", va="baseline", color=DARK)
    cv.text(x0 + 0.1, ytop - 8.8, f"{len(sub)} tests + {len(nsub)} NE; min FDR {fmin:.2f}",
            ha="left", va="baseline", color=GREY)

# 标题（顶行）；图例 + 轴说明放在第二行空出的第三格
cv.text(0.4, H - 0.4, "scDist perturbation, all main lineages and nested states", ha="left", va="top",
        fontweight="bold")
lx0, ly0 = cell_xy(5)
h = [Line2D([0], [0], marker="o", ls="", mfc=GREY, mec=GREY, ms=3.2, mew=0.6, label="main lineage (bold)"),
     Line2D([0], [0], marker="D", ls="", mfc=GREY, mec=GREY, ms=2.6, mew=0.6, label="nested state"),
     Line2D([0], [0], marker="o", ls="", mfc="white", mec=GREY, ms=3.2, mew=0.6, label="1 ref. library"),
     Line2D([0], [0], color=NS_COLOR, lw=0.9, label="95% CI")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=((lx0 + 1.0) / W, (ly0 - 1.0) / H), ncol=1, frameon=False,
           borderaxespad=0, handletextpad=0.5, labelspacing=0.45)
cv.text(lx0 + 1.0, ly0 - 18.5, "scDist posterior distance\n(median, 95% CI; √ scale);\nrows sorted by median\nwithin contrast;\n"
        "all 142 tests BH-FDR ≥ 0.05\n(grey);\nNE = ≤20 cells, not estimable", ha="left", va="top", linespacing=1.25)

save_panel(fig, OUT, NAME)
vals = pd.DataFrame(rows_out)
vals.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)

pd.set_option("display.width", 220)
print(sd.groupby(["contrast", "hierarchy"]).BH_FDR.min().round(3).unstack())
g = sd.loc[sd.BH_FDR.idxmin()]
print("global min FDR", g[["contrast", "cluster", "hierarchy", "BH_FDR", "monte_carlo_p"]].to_dict())
print("min MC p", sd.monte_carlo_p.min(), sd.loc[sd.monte_carlo_p.idxmin(), ["contrast", "cluster"]].to_dict())
print(sd.sort_values("distance_posterior_median", ascending=False).head(6)[
    ["contrast", "cluster", "distance_posterior_median", "distance_ci95_low", "distance_ci95_high", "BH_FDR"]].round(3).to_string())
print("zero medians", (sd.distance_posterior_median == 0).sum())
print(sd[sd.reference_libraries < 2][["contrast", "cluster", "reference_cells", "reference_libraries"]].to_string())
