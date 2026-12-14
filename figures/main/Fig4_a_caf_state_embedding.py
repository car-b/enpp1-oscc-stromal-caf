# -*- coding: utf-8 -*-
"""Fig4_a  CAF 状态嵌入双联：左 = 4 状态着色 + CAF_S03 50% KDE 轮廓 + 质心标签；右 = 细胞级 Enpp1 叠加

数据源（真实结果，只读）：
    结果章节标准化模块/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results/01_overview/
        R04_A023__P06_derived_extract__CAF_fastMNN_embedding.tsv.gz   列：cell_id, sample_id, caf_state, MNN_1, MNN_2
        R04_A003__P06__caf_state_counts.tsv                            列：caf_state, n_cells（核对）
    计算分析结果_严格模板复现版/P05_nmf_states/normalized/p01_log_normalized.h5ad
        X = log-normalized 表达；按 obs_names == cell_id 精确关联，只取 376 个 CAF × Enpp1
        （cell id 格式一致，形如 M10__AAGTCGTCAAATCCCA-1；已核对与 R04_A007 文库×状态均值一致，最大差 < 1e-7）
P13 结论号：Q03（Enpp1 集中于收缩型 ECM 重塑 CAF 状态；措辞上限：小鼠文库层描述性干预关联）
统计单位：细胞仅用于可视化；本面板不含任何检验。嵌入邻近不等于谱系关系。
运行：python scripts/main/Fig4_a_caf_state_embedding.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import os
import numpy as np
import pandas as pd
import anndata as ad
import matplotlib.patheffects as pe
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
from scipy.stats import gaussian_kde

OUT = SOP + "/01_主图单图/Fig4"
SRC = OUT + "/source_data"
R04 = MOD + "/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results"
F_EMB = R04 + "/01_overview/R04_A023__P06_derived_extract__CAF_fastMNN_embedding.tsv.gz"
F_CNT = R04 + "/01_overview/R04_A003__P06__caf_state_counts.tsv"
F_A007 = R04 + "/02_composition/R04_A007__P06__enpp1_by_library_caf_state.tsv"
F_H5 = RES + "/P05_nmf_states/normalized/p01_log_normalized.h5ad"
STATES = ["CAF_S01", "CAF_S02", "CAF_S03", "CAF_S04"]


def cell_expr(cell_ids, genes):
    """backed 模式只读取所需细胞与基因（log-normalized）。"""
    a = ad.read_h5ad(F_H5, backed="r")
    idx = a.obs_names.get_indexer(cell_ids)
    assert (idx >= 0).all(), "cell id 未全部匹配"
    order = np.sort(idx)
    sub = a[order].to_memory()
    a.file.close()
    m = sub[:, genes].X
    m = m.toarray() if hasattr(m, "toarray") else np.asarray(m)
    return pd.DataFrame(m, index=sub.obs_names, columns=genes).reindex(cell_ids)


# ── 数据 ─────────────────────────────────────────────────────────
d = pd.read_csv(F_EMB, sep="\t")
assert len(d) == 376
cnt = pd.read_csv(F_CNT, sep="\t").set_index("caf_state")["n_cells"]
assert (d["caf_state"].value_counts().reindex(STATES) == cnt.reindex(STATES)).all()
d["Enpp1"] = cell_expr(d["cell_id"].tolist(), ["Enpp1"])["Enpp1"].to_numpy()

# 与 R04_A007 文库×状态均值交叉核对
a7 = pd.read_csv(F_A007, sep="\t").dropna(subset=["enpp1_mean_log_normalized"])
chk = d.groupby(["sample_id", "caf_state"])["Enpp1"].mean()
diff = (chk.reindex(pd.MultiIndex.from_frame(a7[["sample_id", "caf_state"]])).to_numpy()
        - a7["enpp1_mean_log_normalized"].to_numpy())
assert np.nanmax(np.abs(diff)) < 1e-6, "h5ad Enpp1 与 R04_A007 不一致"

os.makedirs(SRC, exist_ok=True)
d[["cell_id", "sample_id", "caf_state", "MNN_1", "MNN_2", "Enpp1"]].to_csv(
    SRC + "/Fig4_a_cell_embedding_enpp1.tsv", sep="\t", index=False)

x, y = d["MNN_1"].to_numpy(), d["MNN_2"].to_numpy()
padx = 0.06 * (x.max() - x.min()); pady = 0.06 * (y.max() - y.min())
xlim = (x.min() - padx, x.max() + padx)
ylim = (y.min() - pady, y.max() + pady)

# S03 50% KDE 轮廓（HDR：取 S03 细胞处密度的中位数作为阈值 → 约 50% S03 细胞落在轮廓内）
s3 = d[d["caf_state"] == "CAF_S03"][["MNN_1", "MNN_2"]].to_numpy().T
kde = gaussian_kde(s3)  # Scott 带宽
gx = np.linspace(*xlim, 220); gy = np.linspace(*ylim, 220)
GX, GY = np.meshgrid(gx, gy)
Z = kde(np.vstack([GX.ravel(), GY.ravel()])).reshape(GX.shape)
lv50 = np.quantile(kde(s3), 0.5)
inside = (kde(s3) >= lv50).mean()

# ── 布局 ─────────────────────────────────────────────────────────
W, H = 94, 53.2   # 2026-11-24：8 pt 版（v1 为 102 × 50 @ 7 pt）
fig = plt.figure(figsize=(W * MM, H * MM))
gs = GridSpec(2, 3, figure=fig, width_ratios=[1, 1, 0.05], height_ratios=[1, 0.34],
              left=0.01, right=0.90, bottom=0.0, top=0.90, wspace=0.08, hspace=0.04)
axL = fig.add_subplot(gs[0, 0]); axR = fig.add_subplot(gs[0, 1]); cax = fig.add_subplot(gs[0, 2])
axLeg = fig.add_subplot(gs[1, :2]); axLeg.axis("off")

def frame(ax):
    ax.set_xlim(xlim); ax.set_ylim(ylim)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    # 方向小箭头
    x0 = xlim[0] + 0.01 * (xlim[1] - xlim[0]); y0 = ylim[0] + 0.01 * (ylim[1] - ylim[0])
    Lx = 0.16 * (xlim[1] - xlim[0]); Ly = 0.16 * (ylim[1] - ylim[0])
    kw = dict(arrowstyle="-|>", lw=0.8, color=DARK, mutation_scale=5, shrinkA=0, shrinkB=0)
    ax.annotate("", xy=(x0 + Lx, y0), xytext=(x0, y0), arrowprops=kw)
    ax.annotate("", xy=(x0, y0 + Ly), xytext=(x0, y0), arrowprops=kw)
    ax.text(x0 + Lx + 0.01 * (xlim[1] - xlim[0]), y0, "MNN 1", ha="left", va="center", fontsize=FONT_PT)
    ax.text(x0, y0 + Ly + 0.01 * (ylim[1] - ylim[0]), "MNN 2", ha="center", va="bottom", fontsize=FONT_PT)

# 左：状态着色（随机绘制顺序）
rng = np.random.default_rng(1)
perm = rng.permutation(len(d))
axL.scatter(x[perm], y[perm], s=5, c=d["caf_state"].map(CAF_COLOR).to_numpy()[perm],
            lw=0.15, edgecolors="white", rasterized=True, zorder=2)
axL.contour(GX, GY, Z, levels=[lv50], colors=["#7A1012"], linewidths=0.8, zorder=3)
# 标签底衬用半透明白框（不用描边 path effect，以保持 PDF 文本可编辑）
lbox = dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.8)
med = d.groupby("caf_state")[["MNN_1", "MNN_2"]].median()
# 标签放在各状态点云旁（只移动标签，不动数据；颜色与状态一致，不加引线）
OFFS = {"CAF_S01": (0.03, 0.075), "CAF_S02": (0.0, -0.095), "CAF_S03": (-0.04, 0.115), "CAF_S04": (0.05, 0.085)}
for st, (mx, my) in med.iterrows():
    dx, dy = OFFS[st]
    axL.text(mx + dx, my + dy, st.replace("CAF_", ""), ha="center", va="center",
             fontsize=FONT_PT, fontweight="bold", color=CAF_COLOR[st], bbox=lbox, zorder=6)
frame(axL)
axL.set_title(f"CAF states\nn = {len(d)} cells, 8 libraries", fontsize=FONT_PT, pad=2, linespacing=1.15)

# 右：Enpp1 叠加（零表达灰色在底层，表达>0 的细胞按表达升序绘制）
e = d["Enpp1"].to_numpy()
vmax = float(np.ceil(e.max() * 10) / 10)
norm = Normalize(0, vmax)
z0 = e <= 0
axR.scatter(x[z0], y[z0], s=5, c=LIGHT, lw=0, rasterized=True, zorder=1)
o = np.where(~z0)[0]; o = o[np.argsort(e[o])]
sc = axR.scatter(x[o], y[o], s=6, c=e[o], cmap=CMAP_EXPR, norm=norm, lw=0.15, edgecolors=DARK,
                 rasterized=True, zorder=2)
axR.contour(GX, GY, Z, levels=[lv50], colors=["#7A1012"], linewidths=0.8, linestyles="--", zorder=3)
frame(axR)
npos = int((~z0).sum())
s3pos = int(((~z0) & (d["caf_state"] == "CAF_S03")).sum())
axR.set_title(f"Enpp1 expression\n> 0 in {npos}/{len(d)} cells (S03: {s3pos}/{int(cnt['CAF_S03'])})",
              fontsize=FONT_PT, pad=2, linespacing=1.15)

cb = fig.colorbar(sc, cax=cax)
cb.outline.set_linewidth(0.5)
cb.set_ticks([0, 1, 2] if vmax >= 2 else [0, 1])
cb.ax.tick_params(width=0.5, length=1.5, pad=1)
cb.set_label("Enpp1 (log-norm.)", fontsize=FONT_PT, labelpad=1.5)
# colorbar 只占上部 ~60%
pos = cax.get_position()
cax.set_position([pos.x0, pos.y0 + pos.height * 0.30, pos.width, pos.height * 0.62])

# 图例：状态全称 + 细胞数；轮廓含义
hs = [Line2D([0], [0], marker="o", ls="", mfc=CAF_COLOR[s], mec="white", mew=0.3, ms=4.5,
             label=f"{CAF_LABEL[s]} (n = {int(cnt[s])})") for s in STATES]
hs.append(Line2D([0], [0], color="#7A1012", lw=0.8, label="S03 50% KDE contour"))
hs.append(Line2D([0], [0], marker="o", ls="", mfc=LIGHT, mec=LIGHT, ms=4.5, label="Enpp1 = 0"))
# 8 pt 版：第 1 列放 4 个状态，第 2 列放轮廓与 Enpp1 = 0（空白占位使两列为 4 + 2）
blank = Line2D([0], [0], ls="", marker="", label=" ")
hs = hs[:4] + hs[4:] + [blank, blank]
axLeg.legend(handles=hs, ncol=2, loc="upper left", bbox_to_anchor=(-0.01, 1.0), frameon=False,
             columnspacing=1.0, handletextpad=0.3, borderaxespad=0, labelspacing=0.2)

save_panel(fig, OUT, "Fig4_a_caf_state_embedding")
print("S03 50% contour: fraction of S03 cells inside =", round(inside, 3))
print("Enpp1+ cells:", npos, "/", len(d), "; by state:")
print(d.assign(pos=d["Enpp1"] > 0).groupby("caf_state")["pos"].agg(["sum", "count", "mean"]))
print("Enpp1 max:", e.max(), "vmax:", vmax)
print(med.round(3))
