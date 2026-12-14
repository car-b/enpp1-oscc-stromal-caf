# -*- coding: utf-8 -*-
"""FigS2_d  嵌套状态：层级树（All cells → 13 主谱系 → 19 嵌套状态）+ 嵌套 marker 热图 + 各文库嵌套状态比例堆叠条

数据源（真实结果，只读）：
    计算分析结果_严格模板复现版/P01_mouse_qc_annotation/parent_nested_hierarchy.tsv        （parent_cell_type, nested_state, cells）
    计算分析结果_严格模板复现版/P01_mouse_qc_annotation/annotation_evidence.tsv            （nested_state 的 marker_evidence → 选基因）
    计算分析结果_严格模板复现版/P01_mouse_qc_annotation/nested_reclustering/nested_canonical_marker_evidence.tsv
        列：recluster_group, nested_cluster, lineage, gene, average_log_normalized_expression, detection_fraction, cluster_cells
        → 用于核对：与嵌套 cluster 一一对应的嵌套状态，h5ad 汇总值须与该表逐基因一致
    计算分析结果_严格模板复现版/P05_nmf_states/normalized/p01_log_normalized.h5ad（X = LogNormalize 表达；obs.nested_state）
        → 19 个嵌套状态 × 23 个 marker 的平均表达（含 4 个直接来自全局 cluster 的状态，证据表不覆盖它们，故统一从 h5ad 计算）
    计算分析结果_严格模板复现版/P02_composition/sample_by_nested_state_proportions.tsv / sample_by_nested_state_counts.tsv
        （8 文库 × 19 嵌套状态）
热图颜色 = 每基因在 19 个状态间 min–max 缩放的平均 log-normalized 表达（与 c 同一色板）。
P13 结论号：无直接结论（注释证据；Q01/Q03 的上游）；描述性，无检验。
运行：python scripts/supp/FigS2_d_nested_states.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
import anndata as ad
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize, to_rgb
from matplotlib.cm import ScalarMappable

OUT = SOP + "/02_附图单图/FigS2"
P01 = RES + "/P01_mouse_qc_annotation"
P02 = RES + "/P02_composition"
H5 = RES + "/P05_nmf_states/normalized/p01_log_normalized.h5ad"

hier = pd.read_csv(P01 + "/parent_nested_hierarchy.tsv", sep="\t")
ann = pd.read_csv(P01 + "/annotation_evidence.tsv", sep="\t")
nev = pd.read_csv(P01 + "/nested_reclustering/nested_canonical_marker_evidence.tsv", sep="\t")
prop = pd.read_csv(P02 + "/sample_by_nested_state_proportions.tsv", sep="\t", index_col=0)
cnt = pd.read_csv(P02 + "/sample_by_nested_state_counts.tsv", sep="\t", index_col=0)

PARENTS = ["Epithelial_malignant", "T_cell_CD4_CD8", "CD8_T", "NK", "B_plasma", "Dendritic",
           "Macrophage_myeloid", "Neutrophil_myeloid", "Osteoclast_like_myeloid", "Mast",
           "CAF_fibroblast", "Endothelial", "Perivascular"]
STATE_ORDER = {"Epithelial_malignant": ["Epithelial_malignant_G0", "Epithelial_malignant_G3",
                                        "Epithelial_malignant_G6", "Epithelial_like_C1"],
               "T_cell_CD4_CD8": ["T_CD4_CD8_C0", "T_CD4_CD8_C4"], "Dendritic": ["Dendritic_C2", "Dendritic_C3"],
               "Endothelial": ["Endothelial_C0", "Lymphatic_endothelial_C2"]}
STATE_LABEL = {"Epithelial_malignant_G0": "Epithelial G0", "Epithelial_malignant_G3": "Epithelial G3",
               "Epithelial_malignant_G6": "Epithelial G6", "Epithelial_like_C1": "Epithelial-like C1",
               "T_CD4_CD8_C0": "T CD4/CD8 C0", "T_CD4_CD8_C4": "T CD4/CD8 C4", "Cycling_CD8_T_C2": "Cycling CD8 T C2",
               "NK_C4": "NK C4", "B_plasma_G5": "B/plasma G5", "Dendritic_C2": "Dendritic C2",
               "Dendritic_C3": "Dendritic C3", "Macrophage_C0": "Macrophage C0", "Neutrophil_C3": "Neutrophil C3",
               "Osteoclast_like_C5": "Osteoclast-like C5", "Mast_C5": "Mast C5", "CAF_C1": "CAF C1",
               "Endothelial_C0": "Endothelial C0", "Lymphatic_endothelial_C2": "Lymphatic endo. C2",
               "Perivascular_C3": "Perivascular C3"}
p2s = hier.groupby("parent_cell_type")["nested_state"].apply(list).to_dict()
STATES, PAR_OF = [], {}
for p in PARENTS:
    ss = STATE_ORDER.get(p, p2s[p])
    assert sorted(ss) == sorted(p2s[p])
    STATES += ss
    for s_ in ss:
        PAR_OF[s_] = p
assert len(STATES) == 19 and set(STATES) == set(prop.columns)
NCELL = hier.set_index("nested_state")["cells"]

# 嵌套状态颜色：主谱系色；同一主谱系内多个状态用该色的明暗变体
def mix(c, t, w):
    c, t = np.array(to_rgb(c)), np.array(to_rgb(t))
    return tuple(c * (1 - w) + t * w)
SHADE = {"Epithelial_malignant_G0": 0, "Epithelial_malignant_G3": ("k", 0.42), "Epithelial_malignant_G6": ("k", 0.2),
         "Epithelial_like_C1": ("w", 0.55), "T_CD4_CD8_C4": ("w", 0.5), "Dendritic_C3": ("w", 0.5),
         "Lymphatic_endothelial_C2": ("k", 0.35)}
SCOL = {}
for s_ in STATES:
    base = CELLTYPE_COLOR[PAR_OF[s_]]
    sh = SHADE.get(s_, 0)
    SCOL[s_] = base if sh == 0 else mix(base, "black" if sh[0] == "k" else "white", sh[1])

# marker：每个嵌套状态 1 个（共享谱系 marker 只列一次），全部出自 annotation_evidence.tsv 的 marker_evidence
GENES = [("Krt19", "Epithelial_malignant_G0"), ("Tm4sf1", "Epithelial_like_C1"), ("Hbb-bs", "Epithelial_malignant_G3"),
         ("Ube2c", "Epithelial_malignant_G6"), ("Cd3e", "T_CD4_CD8_C0"),
         ("Ccl5", "T_CD4_CD8_C4"), ("Cd8b1", "Cycling_CD8_T_C2"), ("Mki67", "Cycling_CD8_T_C2"),
         ("Ncr1", "NK_C4"), ("Cd79a", "B_plasma_G5"), ("Cd209a", "Dendritic_C2"),
         ("Ccr7", "Dendritic_C3"), ("C1qa", "Macrophage_C0"), ("S100a8", "Neutrophil_C3"),
         ("Ctsk", "Osteoclast_like_C5"), ("Cpa3", "Mast_C5"), ("Col1a1", "CAF_C1"), ("Pecam1", "Endothelial_C0"),
         ("Ccl21a", "Lymphatic_endothelial_C2"), ("Rgs5", "Perivascular_C3"), ("Enpp1", None)]
ev_m = ann.groupby("nested_state")["marker_evidence"].apply(lambda v: set(";".join(v).split(";")))
for g, s_ in GENES:
    if s_ is not None:
        assert g in ev_m[s_], (g, s_, ev_m[s_])
genes = [g for g, _ in GENES]

# ── h5ad 汇总 ────────────────────────────────────────────────────
a = ad.read_h5ad(H5, backed="r")
gi = np.array([a.var_names.get_loc(g) for g in genes])
lab = a.obs["nested_state"].astype(str).to_numpy()
code = np.array([STATES.index(v) for v in lab])
S = np.zeros((19, len(genes))); D = np.zeros_like(S); N = np.zeros(19)
for i0 in range(0, a.shape[0], 4000):
    X = a.X[i0:i0 + 4000][:, gi].toarray()
    c = code[i0:i0 + 4000]
    for k in np.unique(c):
        m = c == k
        S[k] += X[m].sum(0); D[k] += (X[m] > 0).sum(0); N[k] += m.sum()
MEAN = S / N[:, None]; FRAC = D / N[:, None]
assert (N == NCELL.loc[STATES].to_numpy()).all()
# 核对：与嵌套 cluster 一一对应的状态（cells 相同）→ h5ad 均值与 nested_canonical_marker_evidence 一致
nmap = ann[ann["annotation_origin"].str.startswith("nested")].set_index("annotation_unit")["nested_state"]
n_chk, max_d = 0, 0.0
for cl, st in nmap.items():
    if (nmap == st).sum() != 1:
        continue                                # Epithelial_like_C1 来自两个嵌套 cluster，跳过
    sub = nev[(nev["nested_cluster"] == cl)].drop_duplicates("gene").set_index("gene")
    assert int(sub["cluster_cells"].iloc[0]) == int(NCELL[st])
    for g in set(genes) & set(sub.index):
        max_d = max(max_d, abs(MEAN[STATES.index(st), genes.index(g)] - sub.loc[g, "average_log_normalized_expression"]))
        n_chk += 1
assert max_d < 1e-4, max_d
SC = (MEAN - MEAN.min(0)) / (MEAN.max(0) - MEAN.min(0))

# ── 版式（mm）──────────────────────────────────────────────────────
# 2026-11-24 8 pt 重排：全部文字 8 pt（v1 为 6 / 5.5 pt，与 S2e 同行 100 × 68 mm）；改为整行宽面板（≈ 172 × 85 mm）
FS = 8
FS_ROT = 8
nr, ng = 19, len(genes)
bot = 11.6                                    # 底部：文库名（旋转）与热图图例区
glab = 11.0                                   # 顶部：基因名（旋转 90°）区
rh = 3.2
x_root, x_par, x_leaf = 0.4, 2.3, 4.5         # 层级树
sw_x, lab_x = 4.6, 6.6                        # 状态色块 / 行名
_pf = plt.figure(figsize=(3, 3)); _pr = _pf.canvas.get_renderer()
def _tw(t):
    x = _pf.text(0, 0, t, fontsize=FS); w = x.get_window_extent(_pr).width / _pf.dpi * 25.4; x.remove(); return w
# 热图左边 = 每行（行名 + 细胞数）所需宽度的最大值（长行名的细胞数都短，两列交错排）
hx = lab_x + max(_tw(STATE_LABEL[s_]) + 0.8 + _tw(f"{int(NCELL[s_]):,}") for s_ in STATES) + 0.8
plt.close(_pf)
axis_w, bar_w = 9.6, 33.0                     # 堆叠条 y 轴块 / 堆叠条宽
egap = 0.8                                    # Enpp1 前留空
cw = 4.2                                      # 热图列宽（旋转基因名 8 pt）
heat_w = ng * cw + egap
heat_h = nr * rh
W = hx + heat_w + axis_w + bar_w + 0.2
H = bot + heat_h + glab
b_l = hx + heat_w + axis_w
fig = plt.figure(figsize=(W * MM, H * MM))
def add_ax(l, b, w, h):
    return fig.add_axes([l / W, b / H, w / W, h / H])
def ftext(xmm, ymm, t, **kw):
    kw.setdefault("fontsize", FS)
    return fig.text(xmm / W, ymm / H, t, **kw)
row_y = lambda i: bot + heat_h - (i + 0.5) * rh          # 第 i 行中线（mm）

# 层级树：根（All cells）→ 主谱系节点（色点）→ 嵌套状态叶
tr = add_ax(0, bot, x_leaf + 0.1, heat_h)
tr.set_xlim(0, x_leaf + 0.1); tr.set_ylim(bot, bot + heat_h); tr.axis("off")
pys = []
for p in PARENTS:
    idx = [STATES.index(s_) for s_ in STATES if PAR_OF[s_] == p]
    ys = [row_y(i) for i in idx]
    py = float(np.mean(ys))
    pys.append(py)
    for yy in ys:
        tr.plot([x_par, x_par + 0.7, x_par + 0.7, x_leaf + 0.1], [py, py, yy, yy], color=CELLTYPE_COLOR[p], lw=0.75,
                solid_joinstyle="miter")
    tr.plot([x_root, x_par], [py, py], color=GREY, lw=0.5)
    tr.scatter([x_par], [py], s=5, c=[CELLTYPE_COLOR[p]], edgecolors=DARK, linewidths=0.3, zorder=3)
tr.plot([x_root, x_root], [min(pys), max(pys)], color=GREY, lw=0.5)
# 行标签 + 细胞数
for i, s_ in enumerate(STATES):
    yy = row_y(i)
    fig.patches.append(Rectangle((sw_x / W, (yy - 0.8) / H), 1.6 / W, 1.6 / H, transform=fig.transFigure,
                                 facecolor=SCOL[s_], edgecolor="none"))
    ftext(lab_x, yy, STATE_LABEL[s_], ha="left", va="center", color=DARK)
    ftext(hx - 0.6, yy, f"{int(NCELL[s_]):,}", ha="right", va="center", color=GREY)
ftext(hx - 0.6, bot + heat_h + 0.4, "cells", ha="right", va="bottom", color=GREY)
ftext(0.3, bot + heat_h + 2.9, "All cells → lineage → state", ha="left", va="bottom", color=DARK)

# 热图
hm = add_ax(hx, bot, heat_w, heat_h)
hm.set_xlim(0, heat_w); hm.set_ylim(heat_h, 0); hm.axis("off")
gx = [j * cw + (egap if j == ng - 1 else 0) for j in range(ng)]
for i in range(nr):
    for j in range(ng):
        hm.add_patch(Rectangle((gx[j], i * rh), cw, rh, facecolor=CMAP_EXPR(SC[i, j]), edgecolor="white",
                               linewidth=0.3))
# 本状态 marker 框
for j, (g, s_) in enumerate(GENES):
    if s_ is not None:
        i = STATES.index(s_)
        hm.add_patch(Rectangle((gx[j], i * rh), cw, rh, facecolor="none", edgecolor=DARK, linewidth=0.6))
for j, g in enumerate(genes):
    ftext(hx + gx[j] + cw / 2, bot + heat_h + 0.4, g, rotation=90, ha="center", va="bottom", fontstyle="italic",
          fontsize=FS_ROT)
# 热图图例（热图下方两行）：色条 + 黑框含义
ly1, ly2 = 7.4, 3.3
ftext(hx, ly1, "min", ha="left", va="center")
cax = add_ax(hx + 5.6, ly1 - 0.7, 9.0, 1.4)
cb = fig.colorbar(ScalarMappable(norm=Normalize(0, 1), cmap=CMAP_EXPR), cax=cax, orientation="horizontal", ticks=[])
cb.outline.set_linewidth(0.5)
ftext(hx + 15.2, ly1, "max", ha="left", va="center")
ftext(hx + 21.6, ly1, "Mean expr. (scaled/gene)", ha="left", va="center")
fig.patches.append(Rectangle(((hx + 0.2) / W, (ly2 - 0.8) / H), 1.6 / W, 1.6 / H, transform=fig.transFigure,
                             facecolor="white", edgecolor=DARK, linewidth=0.6))
ftext(hx + 2.6, ly2, "marker of the row's state", ha="left", va="center")

# ── 堆叠条：各文库嵌套状态比例 ─────────────────────────────────────
ab = add_ax(b_l, bot, bar_w, heat_h)
xs = np.array([(i // 2) * 2.55 + (i % 2) * 1.2 for i in range(8)])   # 臂内两库间距 1.2、臂间 1.35（文库名旋转后不相碰）
bwid = 0.85
bottom = np.zeros(8)
for s_ in STATES[::-1]:                       # 自下而上与热图自上而下顺序一致（顶部 = 第一行）
    v = prop.loc[LIB_ORDER, s_].to_numpy() * 100
    ab.bar(xs, v, bottom=bottom, width=bwid, color=SCOL[s_], edgecolor="white", linewidth=0.2)
    bottom += v
assert np.allclose(bottom, 100)
ab.set_xlim(xs[0] - 0.45, xs[-1] + 0.45); ab.set_ylim(0, 100)
ab.set_yticks([0, 50, 100])
ab.set_ylabel("Cells per library (%)", fontsize=8, labelpad=1)
ab.set_xticks(xs); ab.set_xticklabels(LIB_ORDER, rotation=90)
ab.tick_params(axis="x", length=0, pad=1.5, labelsize=FS_ROT)
ab.tick_params(axis="y", labelsize=FS, pad=1)
ab.spines["bottom"].set_visible(False)
# 文库内出现的状态数（0 计数状态照实标出）
present = (cnt.loc[LIB_ORDER, STATES] > 0).sum(1)
absent = [(lib, 19 - int(present[lib])) for lib in LIB_ORDER if present[lib] < 19]
ab.text(xs[-1] + bwid / 2, 107.0, "States with 0 cells:\n" + (" · ".join(f"{l} {k}" for l, k in absent) or "none"),
        ha="right", va="bottom", fontsize=FS, color=DARK, linespacing=1.0)
# 臂色带
for arm in ARMS:
    idx = [i for i, l in enumerate(LIB_ORDER) if LIB_ARM[l] == arm]
    x0, x1 = xs[idx[0]] - bwid / 2, xs[idx[-1]] + bwid / 2
    ab.add_patch(Rectangle((x0, 101.5), x1 - x0, 3.6, facecolor=ARM_COLOR[arm], edgecolor=ARM_EDGE[arm],
                           linewidth=0.5, clip_on=False))

save_panel(fig, OUT, "FigS2_d_nested_states")

# ── 关键数值 ─────────────────────────────────────────────────────
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print("check vs nested evidence: n =", n_chk, "max|diff| =", max_d)
print("states present per library:", present.to_dict())
z = cnt.loc[LIB_ORDER, STATES]
print("zero-count cells:", [(l, s_) for l in LIB_ORDER for s_ in STATES if z.loc[l, s_] == 0])
print((prop.loc[LIB_ORDER, STATES] * 100).round(1).T.to_string())
for j, (g, s_) in enumerate(GENES):
    if s_:
        i = STATES.index(s_)
        print(f"{s_:26s} {g:7s} mean={MEAN[i, j]:.2f} det={100 * FRAC[i, j]:.1f}%  rank={int((MEAN[:, j] > MEAN[i, j]).sum()) + 1}")

print("panel size (mm):", panel_size_mm(OUT + "/FigS2_d_nested_states.pdf"))
