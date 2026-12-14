# -*- coding: utf-8 -*-
"""Fig5_d  体内 CAF 伪 bulk 读数（描述性）

数据源（只读真实结果）：
    计算分析结果_严格模板复现版/P03_pseudobulk_factorial/pseudobulk_counts.h5ad
        obs: sample_id, parent_cell_type, cell_count, treatment_label；layer `sum` = 原始 UMI 计数
P13 结论号：Q04（CAF 下游网络，候选级）、Q09（不支持非加和协同）、Q10（cGAMP/STING 生化环节未检验）
统计单位：文库/混样池（8 个，每臂 2 个）；细胞不是重复。本面板不做任何显著性检验，仅描述。
变换：log2CPM = log2(count / 该伪 bulk 总计数 × 1e6 + 1)；热图颜色 = 行 z-score（8 文库，ddof=1）。
输出：01_主图单图/Fig5/Fig5_d_invivo_CAF_pseudobulk.{pdf,png} + 同名 _values.tsv（图上全部数值）
"""
import sys, os
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *
import numpy as np, pandas as pd
import anndata as ad
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
import matplotlib.colorbar as mcb

H5AD = RES + "/P03_pseudobulk_factorial/pseudobulk_counts.h5ad"
OUT = SOP + "/01_主图单图/Fig5"
NAME = "Fig5_d_invivo_CAF_pseudobulk"

# ── 基因（Tnf 每文库 ≤2 reads、Ifnb1 全 0 → 不进图，README 中说明）──
CAF_GROUPS = [["Enpp1", "Nt5e"], ["Cxcl12", "Mdk"], ["Cgas", "Tmem173"],
              ["Nfkbia", "Il6"], ["Cxcl10", "Isg15", "Ccl5"]]
SHOW = {"Tmem173": "Sting1"}
REC_CT = ["CD8_T", "T_cell_CD4_CD8"]
REC_GENES = ["Cxcr4", "Itga4"]
LOWREAD = 10      # 原始计数 < 10 的格子：灰色斜体
LOWCELL = 20      # 细胞数 < 20 的文库：红色标出

a = ad.read_h5ad(H5AD)
X = a.layers["sum"]
X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
X = X.astype(float)
tot = X.sum(1)
assert np.allclose(tot, a.obs["total_umi"].values)
obs_idx = {k: i for i, k in enumerate(a.obs_names)}
var_idx = {g: i for i, g in enumerate(a.var_names)}

def block(ct, genes):
    ri = [obs_idx[f"{l}__{ct}"] for l in LIB_ORDER]
    vi = [var_idx[g] for g in genes]
    cnt = pd.DataFrame(X[np.ix_(ri, vi)], index=LIB_ORDER, columns=genes)
    lcpm = np.log2(cnt.div(tot[ri], axis=0) * 1e6 + 1)
    ncell = a.obs.iloc[ri]["cell_count"].astype(int).values
    # 核对 sample_id / treatment_label 与 LIB_ARM 一致
    for l, (_, r) in zip(LIB_ORDER, a.obs.iloc[ri].iterrows()):
        assert r["sample_id"] == l and ARM_KEY[r["treatment_label"]] == LIB_ARM[l]
    return cnt.T, lcpm.T, ncell

def zrow(m):
    mu = m.mean(1).values[:, None]; sd = m.std(1, ddof=1).values[:, None]
    return (m.values - mu) / sd

caf_genes = [g for grp in CAF_GROUPS for g in grp]
caf_cnt, caf_l, caf_n = block("CAF_fibroblast", caf_genes)
caf_z = zrow(caf_l)
rec = {ct: block(ct, REC_GENES) for ct in REC_CT}

# ── 导出图上数值 ──
rows = []
for ct, (cnt, lc, nc) in [("CAF_fibroblast", (caf_cnt, caf_l, caf_n))] + [(c, rec[c]) for c in REC_CT]:
    z = zrow(lc)
    for gi, g in enumerate(lc.index):
        for li, l in enumerate(LIB_ORDER):
            rows.append(dict(cell_type=ct, gene=g, gene_label=SHOW.get(g, g), library=l, arm=LIB_ARM[l],
                             n_cells=nc[li], raw_count=int(cnt.loc[g, l]), log2CPM=round(lc.loc[g, l], 4),
                             row_z=round(z[gi, li], 4)))
vals = pd.DataFrame(rows)
os.makedirs(OUT, exist_ok=True)
vals.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)
arm_mean = (vals.groupby(["cell_type", "gene_label", "arm"])["log2CPM"].mean().unstack("arm")[ARMS].round(3))
arm_mean.to_csv(os.path.join(OUT, NAME + "_arm_means.tsv"), sep="\t")

# ── 版式（全部以 mm 为单位）──
# 雕琢（2026-10-28）：按组图整行宽度重绘，成品目标 177 × 58 mm。
# 画布 cv 覆盖整张 figure，save_panel(bbox tight, pad 0.8 mm) 四周各外延 0.8 mm → 画布取 175.4 × 56.4。
W, H = 174.2, 59.0   # 2026-11-24：8 pt 版（v1 175.4 × 56.4 @ 7/6 pt）
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
norm = Normalize(-2.5, 2.5)
RED = "#B2182B"
FS_CELL = FONT_PT      # 格内数字、细胞数行（2026-11-24 起统一 8 pt）
ARM_GAP = 0.9          # 臂间留白（mm）

def col_x(x0, cw, i, gap=ARM_GAP):
    return x0 + i * cw + (i // 2) * gap

def draw_heat(x0, ytop, cw, rh, zmat, lmat, cmat, labels, gaps_after=(), fs=FS_CELL, rgap=0.8):
    """逐行画热图；返回每行 y 中心与底边 y。"""
    y = ytop; centers = []
    for r in range(zmat.shape[0]):
        y -= rh
        for c in range(zmat.shape[1]):
            x = col_x(x0, cw, c)
            cv.add_patch(Rectangle((x, y), cw, rh, fc=CMAP_DIV(norm(zmat[r, c])), ec="white", lw=0.5))
            low = cmat[r, c] < LOWREAD
            tc = "white" if abs(zmat[r, c]) > 1.6 else (GREY if low else DARK)
            cv.text(x + cw / 2, y + rh / 2, f"{lmat[r, c]:.1f}", ha="center", va="center", fontsize=fs,
                    color=tc, style="italic" if low else "normal")
        cv.text(x0 - 0.9, y + rh / 2, labels[r], ha="right", va="center",
                fontweight="bold" if labels[r] in ("Cxcl12", "Mdk") else "normal")
        centers.append(y + rh / 2)
        if r in gaps_after:
            y -= rgap
    return centers, y

def arm_band(x0, cw, y, h=1.5):
    for i, l in enumerate(LIB_ORDER):
        cv.add_patch(Rectangle((col_x(x0, cw, i), y), cw, h, fc=ARM_COLOR[LIB_ARM[l]], ec="white", lw=0.5))

def lib_labels(x0, cw, y):
    for i, l in enumerate(LIB_ORDER):
        cv.text(col_x(x0, cw, i) + cw / 2, y, l, rotation=90, ha="center", va="top")

# ---------- 左：主热图 CAF（8 文库 × 11 基因）----------
x0, cw, rh = 13.5, 6.6, 3.25
gaps = []; k = -1
for grp in CAF_GROUPS[:-1]:
    k += len(grp); gaps.append(k)
ytop = 48.6
cent, ybot = draw_heat(x0, ytop, cw, rh, caf_z, caf_l.values, caf_cnt.values,
                       [SHOW.get(g, g) for g in caf_genes], gaps_after=gaps)
lib_labels(x0, cw, ybot - 0.6)
arm_band(x0, cw, ytop + 0.5)
# CAF 细胞数注释条
yb = ytop + 2.4; bh = 3.6; nmax = max(caf_n.max(), 1)
for i, n in enumerate(caf_n):
    x = col_x(x0, cw, i); low = n < LOWCELL
    c = RED if low else GREY
    cv.add_patch(Rectangle((x + 1.3, yb), cw - 2.6, bh * n / nmax, fc=c, ec="none"))
    cv.text(x + cw / 2, yb + bh * n / nmax + 0.3, str(n), ha="center", va="bottom",
            color=RED if low else DARK, fontweight="bold" if low else "normal")
cv.text(x0 - 0.9, yb + 2.3, "CAF cells", ha="right", va="center")
cv.text(x0 - 0.9, ytop + 1.25, "Arm", ha="right", va="center")
cv.text(0.3, H - 0.3, "In vivo CAF pseudobulk (log2CPM)", ha="left", va="top", fontweight="bold")

# ---------- 中：T 细胞受体小热图 ----------
xr, cwr, rhr = 80.3, 6.6, 3.25
ytop_r = 53.2
arm_band(xr, cwr, ytop_r + 0.5)
cv.text(xr, H - 0.3, "Receptors in T cells", ha="left", va="top", fontweight="bold")
y = ytop_r
for ct in REC_CT:
    cnt, lc, nc = rec[ct]
    y -= 3.2
    cv.text(xr, y + 1.5, CELLTYPE_LABEL[ct], ha="left", va="center", fontweight="bold",
            color=CELLTYPE_COLOR[ct])
    y -= 3.0
    cv.text(xr - 0.9, y + 1.4, "cells", ha="right", va="center", color=GREY, fontsize=FS_CELL)
    for i, n in enumerate(nc):
        low = n < LOWCELL
        # 2026-11-25（Codex 组图复核 #17）：四位数细胞数 8 pt 宽 ≈ 6.3 mm，几乎占满 6.6 mm 列宽，同臂相邻两库
        #   （M8_9 = 1499、M93_81 = 1204）在成品里粘成 "14991204" → 四位数按臂内位置向外错开 0.6 mm
        #   （臂内第 1 库左移、第 2 库右移；字间距 ≥ 1.4 mm），数值与字号不变。
        dx = (-0.6 if i % 2 == 0 else 0.6) if n >= 1000 else 0.0
        cv.text(col_x(xr, cwr, i) + cwr / 2 + dx, y + 1.4, str(n), ha="center", va="center", fontsize=FS_CELL,
                color=RED if low else GREY, fontweight="bold" if low else "normal")
    _, y = draw_heat(xr, y, cwr, rhr, zrow(lc), lc.values, cnt.values, REC_GENES)
    y -= 0.6
lib_labels(xr, cwr, y - 0.2)

# ---------- 中下：臂图例 + 色标 + 低计数说明 ----------
from matplotlib.patches import Patch
xk = xr - 8.0
fig.legend(handles=[Patch(fc=ARM_COLOR[a_], ec="none", label=ARM_LABEL[a_]) for a_ in ARMS],
           loc="upper left", bbox_to_anchor=(xk / W, 15.2 / H), ncol=2, frameon=False,
           handlelength=1.0, handleheight=0.7, columnspacing=1.0, borderaxespad=0, borderpad=0)
cax = fig.add_axes([(xr + cwr * 8 + 3 * ARM_GAP - 18.0) / W, 9.6 / H, 18.0 / W, 1.3 / H])
cb = mcb.ColorbarBase(cax, cmap=CMAP_DIV, norm=norm, orientation="horizontal", ticks=[-2, 0, 2])
cb.outline.set_linewidth(0.5); cax.tick_params(length=1.5, width=0.5, pad=1)
cax.set_title("Row z-score", fontsize=FONT_PT, pad=1.5)
cv.text(xk, 3.4, "italic grey: <10 reads" + chr(10) + "red: <20 cells per library", ha="left", va="center",
        fontsize=FS_CELL, color=DARK, linespacing=1.1)

# ---------- 右：Cxcl12 / Mdk 臂均值 ± 两文库 ----------
def armdot(ax, gene, show_x):
    for j, arm in enumerate(ARMS):
        libs = [l for l in LIB_ORDER if LIB_ARM[l] == arm]
        v = caf_l.loc[gene, libs].values
        ax.plot([j, j], [v.min(), v.max()], color=ARM_EDGE[arm], lw=1.0, zorder=1)
        ax.scatter(np.full(len(v), j), v, s=14, fc=ARM_COLOR[arm], ec=ARM_EDGE[arm], lw=0.6, zorder=3)
        ax.plot([j - 0.3, j + 0.3], [v.mean()] * 2, color=DARK, lw=1.0, zorder=2)
    ctrl = caf_l.loc[gene, [l for l in LIB_ORDER if LIB_ARM[l] == "Control"]].mean()
    ax.axhline(ctrl, color=GREY, lw=0.5, ls=(0, (2, 1.5)), zorder=0)
    lo, hi = caf_l.loc[gene].min(), caf_l.loc[gene].max(); pad = (hi - lo) * 0.12
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_xlim(-0.5, 3.5); ax.set_xticks(range(4))
    ax.set_xticklabels([ARM_LABEL[x] for x in ARMS] if show_x else [], rotation=45, ha="right",
                       rotation_mode="anchor")
    ax.set_title(gene, fontsize=FONT_PT, pad=1.5, fontweight="bold", loc="left")
    ax.set_ylabel("log2CPM", labelpad=1.5)

xd, wd = 146.0, 27.0
ax1 = fig.add_axes([xd / W, 33.6 / H, wd / W, 11.0 / H])
ax2 = fig.add_axes([xd / W, 17.4 / H, wd / W, 11.0 / H])
armdot(ax1, "Cxcl12", False); armdot(ax2, "Mdk", True)
cv.text(W - 0.3, H - 0.3, "descriptive;\nn = 2 libraries per arm", ha="right", va="top", style="italic",
        linespacing=1.1)
cv.text(138.5, 48.9, "CAF, by arm", ha="left", va="bottom", fontweight="bold")

print(save_panel(fig, OUT, NAME))
print("panel size (mm):", panel_size_mm(os.path.join(OUT, NAME + ".pdf")))
print(arm_mean.to_string())
