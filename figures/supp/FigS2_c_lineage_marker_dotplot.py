# -*- coding: utf-8 -*-
"""FigS2_c  13 个主谱系 canonical marker 点图（点大小 = 检出比例，颜色 = 按基因 min–max 缩放的平均 log-normalized 表达）

数据源（真实结果，只读）：
    计算分析结果_严格模板复现版/P01_mouse_qc_annotation/global_cluster_canonical_marker_evidence.tsv
        列：p01_global_cluster, lineage, gene, average_log_normalized_expression, detection_fraction, cluster_cells
        → marker 候选集（lineage → gene）；并用于核对（全局 cluster 5 = B_plasma，逐基因核对均值/检出比例）
    计算分析结果_严格模板复现版/P01_mouse_qc_annotation/nested_reclustering/nested_canonical_marker_evidence.tsv
        → 全局表未覆盖的谱系（Macrophage、Neutrophil、Osteoclast_like、Mast、Perivascular、CD8_T）的 marker 候选集
    计算分析结果_严格模板复现版/P05_nmf_states/normalized/p01_log_normalized.h5ad
        X = LogNormalize(10000) 表达（46,976 cells × 24,439 genes）；obs.parent_cell_type
        → 按 parent_cell_type 汇总：mean(X)、mean(X > 0)
marker 选择规则（先验、不看治疗）：每个主谱系取 2 个 canonical marker，均出自上面两张 canonical-marker 证据表的
    该谱系候选集，且与 P01 annotation_evidence.tsv 的 marker_evidence 一致；另加机制锚点 Enpp1（证据表 Mechanism_anchor）。
P13 结论号：无直接结论（注释证据；Q01/Q03 的上游）；描述性，无检验。
运行：python scripts/supp/FigS2_c_lineage_marker_dotplot.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
import anndata as ad
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

OUT = SOP + "/02_附图单图/FigS2"
P01 = RES + "/P01_mouse_qc_annotation"
H5 = RES + "/P05_nmf_states/normalized/p01_log_normalized.h5ad"

gev = pd.read_csv(P01 + "/global_cluster_canonical_marker_evidence.tsv", sep="\t")
nev = pd.read_csv(P01 + "/nested_reclustering/nested_canonical_marker_evidence.tsv", sep="\t")
ann = pd.read_csv(P01 + "/annotation_evidence.tsv", sep="\t")

ORDER = ["Epithelial_malignant", "T_cell_CD4_CD8", "CD8_T", "NK", "B_plasma", "Dendritic",
         "Macrophage_myeloid", "Neutrophil_myeloid", "Osteoclast_like_myeloid", "Mast",
         "CAF_fibroblast", "Endothelial", "Perivascular"]
# 主谱系 → (证据表, 证据表中的 lineage 名, 2 个 marker)
MARKERS = {
    "Epithelial_malignant": ("global", "Epithelial_malignant", ["Krt8", "Krt18"]),
    "T_cell_CD4_CD8": ("global", "T_cell", ["Cd3e", "Cd4"]),
    "CD8_T": ("nested", "CD8_T", ["Cd8a"]), "CD8_T__2": ("global", "Cycling", ["Mki67"]),
    "NK": ("global", "NK", ["Ncr1", "Klrb1c"]),
    "B_plasma": ("global", "B_cell", ["Cd79a"]), "B_plasma__2": ("global", "Plasma", ["Jchain"]),
    "Dendritic": ("global", "Dendritic", ["H2-Ab1", "Flt3"]),
    "Macrophage_myeloid": ("nested", "Macrophage", ["C1qa", "Mrc1"]),
    "Neutrophil_myeloid": ("nested", "Neutrophil", ["S100a8", "Csf3r"]),
    "Osteoclast_like_myeloid": ("nested", "Osteoclast_like", ["Ctsk", "Acp5"]),
    "Mast": ("nested", "Mast", ["Cpa3", "Tpsb2"]),
    "CAF_fibroblast": ("global", "CAF_fibroblast", ["Col1a1", "Dcn"]),
    "Endothelial": ("global", "Endothelial", ["Pecam1", "Cdh5"]),
    "Perivascular": ("nested", "Perivascular", ["Rgs5", "Notch3"]),
    "__anchor": ("global", "Mechanism_anchor", ["Enpp1"]),
}
cols, col_owner = [], []
for ct in ORDER + ["__anchor"]:
    for key in [ct, ct + "__2"]:
        if key not in MARKERS:
            continue
        src, lin, genes = MARKERS[key]
        tab = gev if src == "global" else nev
        cand = set(tab.loc[tab["lineage"] == lin, "gene"])
        assert set(genes) <= cand, (key, genes, cand)       # marker 必须出自证据表该谱系候选集
        cols += genes; col_owner += [ct] * len(genes)
assert len(cols) == len(set(cols)) == 27

# ── 从 log-normalized h5ad 按主谱系汇总（分块读取 CSR）──────────────
a = ad.read_h5ad(H5, backed="r")
assert a.shape == (46976, 24439)
gi = np.array([a.var_names.get_loc(g) for g in cols])
grp = a.obs["parent_cell_type"].astype(str).to_numpy()
assert set(grp) == set(ORDER)
S = np.zeros((len(ORDER), len(cols))); D = np.zeros_like(S); N = np.zeros(len(ORDER))
gidx = {ct: i for i, ct in enumerate(ORDER)}
codes = np.array([gidx[g] for g in grp])
step = 4000
for i0 in range(0, a.shape[0], step):
    X = a.X[i0:i0 + step][:, gi].toarray()
    c = codes[i0:i0 + step]
    for k in range(len(ORDER)):
        m = c == k
        if m.any():
            S[k] += X[m].sum(0); D[k] += (X[m] > 0).sum(0); N[k] += m.sum()
MEAN = S / N[:, None]; FRAC = D / N[:, None]
assert N.sum() == 46976

# 核对：B_plasma = 全局 cluster 5（590 个细胞），与 P01 证据表逐基因一致
ev5 = gev[gev["p01_global_cluster"] == 5].drop_duplicates("gene").set_index("gene")
assert int(ev5["cluster_cells"].iloc[0]) == int(N[gidx["B_plasma"]]) == 590
chk = [g for g in cols if g in ev5.index]
dm = np.abs(MEAN[gidx["B_plasma"], [cols.index(g) for g in chk]] - ev5.loc[chk, "average_log_normalized_expression"])
df = np.abs(FRAC[gidx["B_plasma"], [cols.index(g) for g in chk]] - ev5.loc[chk, "detection_fraction"])
assert dm.max() < 1e-4 and df.max() < 1e-9, (dm.max(), df.max())

SC = (MEAN - MEAN.min(0)) / (MEAN.max(0) - MEAN.min(0))     # 每基因 min–max 缩放（13 个谱系之间）

# ── 版式（mm；雕琢 2026-10-28：目标印刷尺寸 177 × 45 mm，整行；放宽列距 + 细胞数列）────
nr, nc = len(ORDER), len(cols)
# 2026-11-24 8 pt 重排：全部文字 8 pt；行高 2.47 → 3.1 mm；内容宽 175 mm（+ 两侧 0.8 mm ≈ 176.6 mm）
lab_w = 32.3                                  # 色块 + 谱系名（8 pt）
n_w = 10.0                                    # 细胞数列（8 pt，灰）
mx_l = lab_w + n_w                            # 矩阵左边
leg_gap, leg_w = 2.4, 17.5
gap = 2.4                                     # Enpp1 前的间隔（mm）
W = 175.0                                     # 内容宽
cw = (W - mx_l - leg_gap - leg_w - gap) / nc  # 列宽（≈ 4.1 mm）
rh = 3.1
strip_h = 1.3
glab_h = 10.8                                 # 基因名（旋转 90°，8 pt 斜体）高度
mx_w = nc * cw + gap
mx_h = nr * rh
y0 = 0.3
H = y0 + mx_h + strip_h + glab_h
fig = plt.figure(figsize=(W * MM, H * MM))
def add_ax(l, b, w, h):
    return fig.add_axes([l / W, b / H, w / W, h / H])
def ftext(xmm, ymm, t, **kw):
    kw.setdefault("fontsize", 8)
    return fig.text(xmm / W, ymm / H, t, **kw)
xpos = np.array([j * cw + (gap if j == nc - 1 else 0) for j in range(nc)]) + cw / 2   # mm，相对矩阵左边
ax = add_ax(mx_l, y0, mx_w, mx_h)
ax.set_xlim(0, mx_w); ax.set_ylim(nr * rh, 0)
ax.axis("off")
# 对角块：每个谱系自己的 marker 列，浅灰底
for i, ct in enumerate(ORDER):
    js = [j for j, o in enumerate(col_owner) if o == ct]
    ax.add_patch(Rectangle((xpos[js[0]] - cw / 2, i * rh), cw * len(js), rh, facecolor="#EFEFEF",
                           edgecolor="none", zorder=0))
SMAX = 30.0                                  # 检出比例 100% 时的点面积（pt²）
cmap = CMAP_EXPR
for i in range(nr):
    for j in range(nc):
        f = FRAC[i, j]
        if f <= 0:
            continue
        ax.scatter(xpos[j], (i + 0.5) * rh, s=SMAX * f, c=[cmap(SC[i, j])], edgecolors=DARK if f >= 0.05 else "none",
                   linewidths=0.3, zorder=3)
# Enpp1 分隔线
ax.axvline(xpos[-1] - cw / 2 - gap / 2, color=LIGHT, lw=0.5, zorder=1)
# 行标签：色块 + 名称 + 细胞数
for i, ct in enumerate(ORDER):
    yy = y0 + mx_h - (i + 0.5) * rh
    fig.patches.append(Rectangle((0.3 / W, (yy - 0.9) / H), 1.8 / W, 1.8 / H, transform=fig.transFigure,
                                 facecolor=CELLTYPE_COLOR[ct], edgecolor="none"))
    ftext(2.7, yy, CELLTYPE_LABEL[ct], ha="left", va="center", color=DARK)
    ftext(mx_l - 0.9, yy, f"{int(N[i]):,}", ha="right", va="center", fontsize=8, color=GREY)
top = y0 + mx_h
ftext(mx_l - 0.9, top + 0.4, "cells", ha="right", va="bottom", fontsize=8, color=GREY)
# 顶部：marker 所属谱系色条 + 基因名（斜体）
for j, (g, o) in enumerate(zip(cols, col_owner)):
    xx = mx_l + xpos[j]
    fc = CELLTYPE_COLOR[o] if o in CELLTYPE_COLOR else DARK
    fig.patches.append(Rectangle(((xx - cw / 2 + 0.2) / W, (top + 0.35) / H), (cw - 0.4) / W, (strip_h - 0.35) / H,
                                 transform=fig.transFigure, facecolor=fc, edgecolor="none"))
    ftext(xx, top + strip_h + 0.5, g, rotation=90, ha="center", va="bottom", fontstyle="italic", color=DARK)

# ── 图例（右侧竖排：色条在上，点大小在下）──────────────────────────
lx = mx_l + mx_w + leg_gap
ftext(lx, H - 0.2, "Mean expr.\n(scaled/gene)", ha="left", va="top", linespacing=1.0)
cax = add_ax(lx, H - 17.8, 2.0, 11.0)
cb = fig.colorbar(ScalarMappable(norm=Normalize(0, 1), cmap=cmap), cax=cax, ticks=[0, 0.5, 1])
cb.ax.set_yticklabels(["min", "", "max"])
cb.outline.set_linewidth(0.5); cb.ax.tick_params(width=0.5, length=1.5, pad=1)
sz_h = H - 20.0 - y0
sz = add_ax(lx, y0, leg_w, sz_h)
sz.set_xlim(0, leg_w); sz.set_ylim(0, sz_h); sz.axis("off")
sz.text(0, sz_h, "Detected (%)", ha="left", va="top", fontsize=8)
for k, v in enumerate([10, 25, 50, 100]):
    yy = sz_h - 4.6 - k * 3.2
    sz.scatter(1.1, yy, s=SMAX * v / 100, c=LIGHT, edgecolors=DARK, linewidths=0.3)
    sz.text(2.8, yy, f"{v}", ha="left", va="center", fontsize=8)

save_panel(fig, OUT, "FigS2_c_lineage_marker_dotplot")

# ── 关键数值 ─────────────────────────────────────────────────────
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
fr = pd.DataFrame(FRAC * 100, index=ORDER, columns=cols).round(1)
mn = pd.DataFrame(MEAN, index=ORDER, columns=cols).round(3)
print("cells:", dict(zip(ORDER, N.astype(int))))
print("detection % (own-lineage markers):")
for j, (g, o) in enumerate(zip(cols, col_owner)):
    if o == "__anchor":
        continue
    i = gidx[o]
    others = np.delete(FRAC[:, j], i)
    print(f"  {o:24s} {g:7s} own={100 * FRAC[i, j]:5.1f}%  mean={MEAN[i, j]:.2f}  max_other={100 * others.max():5.1f}% "
          f"({ORDER[int(np.argmax(np.where(np.arange(nr) == i, -1, FRAC[:, j])))]})")
print("Enpp1 detection %:", fr["Enpp1"].to_dict())
print("Enpp1 mean:", mn["Enpp1"].to_dict())
print("B_plasma vs evidence max|diff| mean/frac:", dm.max(), df.max())

print("panel size (mm):", panel_size_mm(OUT + "/FigS2_c_lineage_marker_dotplot.pdf"))
