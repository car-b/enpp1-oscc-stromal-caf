# -*- coding: utf-8 -*-
"""FigS3_b  2×2 析因伪 bulk DE 概览：细胞类型 × 对比（C1–C5、INT）的 FDR<0.05 基因数（上调 / 下调分开）

数据源（真实结果，只读）：
    计算分析结果_严格模板复现版/P03_pseudobulk_factorial/models/<parent_cell_type>/contrast_results.tsv.gz
        列 parent_cell_type, variable(=基因), log_fc(log2FC), p_value, adj_p_value(BH, pydeseq2), contrast(C1–C5, INT)
    P03_pseudobulk_factorial/cell_type_estimability.tsv
        列 parent_cell_type, total_cells, libraries_with_cells, missing_libraries, estimable, reason
    P03_pseudobulk_factorial/model_run_summary.tsv（genes_nonzero_modeled, residual_degrees_of_freedom）
    P03_pseudobulk_factorial/contrast_matrix.tsv（模型 ~ ENPP1_inhibition + PD1_blockade + ENPP1_inhibition:PD1_blockade；
        C1 = ENPP1_inhibition，C2 = PD1_blockade，C3 = 三项和，C4 = PD1+INT，C5 = ENPP1+INT，INT = 交互项）
计数规则：adj_p_value < 0.05；上调 = log_fc > 0，下调 = log_fc < 0；adj_p_value 为 NaN（pydeseq2 独立过滤）计为不显著。
P13 结论号：Q03（CAF Enpp1 方向，描述性）、Q09（INT 不支持非加和协同的措辞上限）
统计单位：文库/混样池（每臂 n=2，残差 df=4）；本脚本不做新检验。
运行：python scripts/supp/FigS3_b_pseudobulk_DE_counts.py
"""
import sys, os, glob
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap, Normalize
import matplotlib.colorbar as mcb

OUT = SOP + "/02_附图单图/FigS3"
NAME = "FigS3_b_pseudobulk_DE_counts"
P03 = RES + "/P03_pseudobulk_factorial"
estm = pd.read_csv(P03 + "/cell_type_estimability.tsv", sep="\t")
runs = pd.read_csv(P03 + "/model_run_summary.tsv", sep="\t").set_index("parent_cell_type")
cmat = pd.read_csv(P03 + "/contrast_matrix.tsv", sep="\t").set_index("contrast")
assert cmat.loc["INT"].tolist() == [0, 0, 0, 1] and cmat.loc["C1"].tolist() == [0, 1, 0, 0]

CONTRASTS = ["C1", "C2", "C3", "C4", "C5", "INT"]
rows = []
for f in sorted(glob.glob(P03 + "/models/*/contrast_results.tsv.gz")):
    ct = os.path.basename(os.path.dirname(f))
    d = pd.read_csv(f, sep="\t", usecols=["variable", "log_fc", "adj_p_value", "contrast"])
    for c in CONTRASTS:
        g = d[d.contrast == c]
        s = g[g.adj_p_value < 0.05]
        rows.append(dict(cell_type=ct, contrast=c, genes_tested=len(g), padj_na=int(g.adj_p_value.isna().sum()),
                         up=int((s.log_fc > 0).sum()), down=int((s.log_fc < 0).sum()),
                         min_FDR=g.adj_p_value.min()))
cnt = pd.DataFrame(rows)
assert set(cnt.cell_type) == set(estm[estm.estimable].parent_cell_type)

ORDER = ["Epithelial_malignant", "T_cell_CD4_CD8", "CD8_T", "NK", "B_plasma", "Dendritic",
         "Macrophage_myeloid", "Neutrophil_myeloid", "Osteoclast_like_myeloid", "Mast",
         "CAF_fibroblast", "Endothelial", "Perivascular"]
SHORT = {"Epithelial_malignant": "Malig. epi.", "T_cell_CD4_CD8": "T CD4/CD8", "CD8_T": "Cyc. CD8 T", "NK": "NK",
         "B_plasma": "B/plasma", "Dendritic": "Dendritic", "Macrophage_myeloid": "Macrophage",
         "Neutrophil_myeloid": "Neutrophil", "Osteoclast_like_myeloid": "Osteoclast", "Mast": "Mast",
         "CAF_fibroblast": "CAF", "Endothelial": "Endothelial", "Perivascular": "Perivascular"}
TARGET = {"C1": ("ENPP1i", "Control"), "C2": ("anti-PD-1", "Control"), "C3": ("Combination", "Control"),
          "C4": ("Combination", "ENPP1i"), "C5": ("Combination", "anti-PD-1")}

UP_CMAP = LinearSegmentedColormap.from_list("up", ["#FCE4D8", "#F2A07B", "#D6604D", "#B2182B", "#67000D"])
DN_CMAP = LinearSegmentedColormap.from_list("dn", ["#E1EAF7", "#9DB8E8", "#5B84C8", "#2A5496", "#0B2559"])
VMAX = max(cnt.up.max(), cnt.down.max())
norm = Normalize(0, np.log10(VMAX))

# ── 版式（mm）────────────────────────────────────────────────────
# 2026-11-24 8 pt 重排：v1 为 85 × 62 mm（与 S3d 同行，字号 6.5 / 6 / 5.5 pt）；8 pt 下三位数格需 ≥ 5 mm，
# 改为整行宽面板（175 × 70 mm），格宽 3.5 → 8.2 mm、行高 3.24 → 3.6 mm，全部文字 8 pt。
W, H = 175.0, 70.3                     # 画布；save_panel 四边各加 0.8 mm
FS_ROW, FS_CELL, FS_HDR = 8, 8, 8
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
x0, cw, cg, rh = 19.0, 8.2, 1.8, 3.6
ytop = H - 13.0
def cx(ci, k):           # 对比 ci 的第 k 个子列（0=up, 1=down）左边界
    return x0 + ci * (2 * cw + cg) + k * cw
xr = cx(len(CONTRASTS) - 1, 1) + cw          # 矩阵右边界

def cell(x, y, n, cmap):
    if n == 0:
        cv.add_patch(Rectangle((x, y), cw, rh, fc="white", ec=LIGHT, lw=0.5))
        cv.text(x + cw / 2, y + rh / 2, "0", ha="center", va="center", fontsize=FS_CELL, color=GREY)
    else:
        v = norm(np.log10(n))
        cv.add_patch(Rectangle((x, y), cw, rh, fc=cmap(v), ec="white", lw=0.5))
        cv.text(x + cw / 2, y + rh / 2, str(n), ha="center", va="center", fontsize=FS_CELL,
                color="white" if v > 0.55 else DARK)

# 表头：对比号 + 臂色块（target vs reference）+ ↑/↓
for ci, c in enumerate(CONTRASTS):
    xm = cx(ci, 0) + cw
    cv.text(xm, ytop + 7.0, c, ha="center", va="bottom", fontweight="bold")
    if c in TARGET:
        t, r = TARGET[c]
        cv.add_patch(Rectangle((xm - 4.6, ytop + 3.5), 2.0, 1.8, fc=ARM_COLOR[t], ec=ARM_EDGE[t], lw=0.5))
        cv.text(xm, ytop + 4.4, "vs", ha="center", va="center", fontsize=8, color=GREY)
        cv.add_patch(Rectangle((xm + 2.6, ytop + 3.5), 2.0, 1.8, fc=ARM_COLOR[r], ec=ARM_EDGE[r], lw=0.5))
    else:
        cv.text(xm, ytop + 4.4, "2×2", ha="center", va="center", fontsize=FS_HDR, color=DARK)
    cv.text(cx(ci, 0) + cw / 2, ytop + 1.5, "↑", ha="center", va="center", color="#B2182B", fontweight="bold",
            fontsize=FS_HDR)
    cv.text(cx(ci, 1) + cw / 2, ytop + 1.5, "↓", ha="center", va="center", color="#2A5496", fontweight="bold",
            fontsize=FS_HDR)

# 右侧可估计性注释
xa_lib = xr + 6.0                 # 文库数（居中）
xa_bar = xr + 11.0; bar_w = 11.0  # 细胞数条（log 长度）+ 数字
xa_gen = W - 0.15                 # 模型基因数（右对齐）
cv.text(xr + 1.0, ytop + 4.4, "Estimability", ha="left", va="center", fontweight="bold")
cv.text(xa_lib, ytop + 1.5, "Libs", ha="center", va="center", fontsize=FS_HDR)
cv.text(xa_bar, ytop + 1.5, "Cells", ha="left", va="center", fontsize=FS_HDR)
cv.text(xa_gen, ytop + 1.5, "Genes", ha="right", va="center", fontsize=FS_HDR)

lmax = np.log10(estm.total_cells.max())
y = ytop
row_y = {}
for ct in ORDER:
    y -= rh
    row_y[ct] = y
    e = estm.set_index("parent_cell_type").loc[ct]
    cv.add_patch(Rectangle((0.3, y + 0.6), 1.2, rh - 1.2, fc=CELLTYPE_COLOR[ct], ec="none"))
    cv.text(2.0, y + rh / 2, SHORT[ct], ha="left", va="center", fontsize=FS_ROW,
            color=DARK if e.estimable else GREY)
    if e.estimable:
        sub = cnt[cnt.cell_type == ct].set_index("contrast")
        for ci, c in enumerate(CONTRASTS):
            cell(cx(ci, 0), y, int(sub.loc[c, "up"]), UP_CMAP)
            cell(cx(ci, 1), y, int(sub.loc[c, "down"]), DN_CMAP)
        genes = int(runs.loc[ct, "genes_nonzero_modeled"])
        cv.text(xa_gen, y + rh / 2, f"{genes / 1000:.1f}k", ha="right", va="center", fontsize=FS_HDR)
    else:
        cv.add_patch(Rectangle((x0, y), xr - x0, rh, fc="white", ec=LIGHT, lw=0.5))
        miss = str(e.missing_libraries).replace(",", ", ")
        cv.text((x0 + xr) / 2, y + rh / 2, f"NE  (no cells in {miss}; not modelled)", ha="center", va="center",
                fontsize=FS_HDR, color=GREY)
        cv.text(xa_gen, y + rh / 2, "–", ha="right", va="center", color=GREY, fontsize=FS_HDR)
    cv.text(xa_lib, y + rh / 2, f"{int(e.libraries_with_cells)}/8", ha="center", va="center", fontsize=FS_HDR,
            color=DARK if e.estimable else "#B2182B")
    bw = bar_w * np.log10(e.total_cells) / lmax
    cv.add_patch(Rectangle((xa_bar, y + 0.75), bw, rh - 1.5, fc=GREY if e.estimable else LIGHT, ec="none"))
    cv.text(xa_bar + bw + 0.3, y + rh / 2, f"{int(e.total_cells):,}", ha="left", va="center", fontsize=FS_CELL,
            color=DARK if e.estimable else GREY)

# 合计行
y -= rh + 0.5
cv.plot([x0, xr], [y + rh + 0.25, y + rh + 0.25], color=DARK, lw=0.5)
cv.text(2.0, y + rh / 2, "Total (11)", ha="left", va="center", fontweight="bold", fontsize=FS_ROW)
tot = cnt.groupby("contrast")[["up", "down"]].sum()
for ci, c in enumerate(CONTRASTS):
    for k, col in enumerate(["up", "down"]):
        cv.text(cx(ci, k) + cw / 2, y + rh / 2, str(int(tot.loc[c, col])), ha="center", va="center",
                fontsize=FS_CELL, fontweight="bold", color="#B2182B" if k == 0 else "#2A5496")
cv.text(xr + 1.0, y + rh / 2, "resid. df = 4 / model", ha="left", va="center", fontsize=FS_CELL, color=GREY)
y_tot = y

# 标题
cv.text(0.3, H - 0.1, "Pseudobulk 2×2 factorial DE: genes at BH-FDR < 0.05", ha="left", va="top",
        fontweight="bold")

# 图例：色标 + 臂色（底行）
yl = 4.0                               # 色标底边（其下为 8 pt 刻度标签）
xx = 0.3
for cm, lab in [(UP_CMAP, "↑ up"), (DN_CMAP, "↓ down")]:
    t = cv.text(xx, yl + 0.6, lab, ha="left", va="center", fontsize=FS_HDR)
    tw = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi / MM
    cax = fig.add_axes([(xx + tw + 0.5) / W, yl / H, 12.0 / W, 1.2 / H])
    cb = mcb.ColorbarBase(cax, cmap=cm, norm=norm, orientation="horizontal", ticks=[0, 1, 2])
    cb.set_ticklabels(["1", "10", "100"]); cb.outline.set_linewidth(0.5)
    cax.tick_params(length=1.2, width=0.5, pad=0.6, labelsize=FS_CELL)
    xx += tw + 0.5 + 12.0 + 3.0
xx += 0.4
for a_ in ARMS:
    cv.add_patch(Rectangle((xx, yl - 0.2), 2.0, 1.6, fc=ARM_COLOR[a_], ec=ARM_EDGE[a_], lw=0.5))
    t = cv.text(xx + 2.5, yl + 0.6, ARM_LABEL[a_], ha="left", va="center", fontsize=FS_HDR)
    xx += 2.5 + t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi / MM + 1.3
print("legend right edge (mm):", round(xx - 1.3, 1), "of", W)

save_panel(fig, OUT, NAME)
cnt.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)
pd.set_option("display.width", 220)
piv = cnt.pivot(index="cell_type", columns="contrast", values=["up", "down"])
print(piv.to_string())
print(tot.to_string())
print("NA padj rows:", cnt[cnt.padj_na > 0][["cell_type", "contrast", "padj_na", "genes_tested"]].to_string())
