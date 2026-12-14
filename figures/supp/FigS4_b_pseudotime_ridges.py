# -*- coding: utf-8 -*-
"""FigS4_b  Monocle 横截面拟时序：fastMNN 嵌入按拟时序着色 + 4 个 CAF 状态沿拟时序的 ridgeline 密度

数据源（只读真实结果，结果章节标准化模块/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results/）：
    06_trajectory/R04_A016__P06__monocle_cell_pseudotime.tsv
        列：cell_id, sample_id, caf_state, Pseudotime, State, root_caf_state, root_monocle_state, orientation_note
    01_overview/R04_A023__P06_derived_extract__CAF_fastMNN_embedding.tsv.gz
        列：cell_id, caf_state, MNN_1, MNN_2
    （参数核对）计算分析结果_严格模板复现版/P06_caf_state_regulon/core/monocle_trajectory_parameters_and_counts.tsv
变换：ridgeline = 每个状态细胞拟时序的高斯 KDE（scipy gaussian_kde，Scott 带宽），面积归一，
      在 [0, max pseudotime] 区间评估；竖线 = 状态中位数；底部短线 = 单细胞位置（rug）。
P13 结论号：Q03（CAF_S03 状态定位；拟时序仅作横截面连续谱，措辞上限：不写分化/谱系转换/治疗诱导）。
统计单位：细胞仅用于可视化（376 个 CAF 细胞，8 个文库），不做检验。
输出：02_附图单图/FigS4/FigS4_b_pseudotime_ridges.{pdf,png} + _values.tsv
"""
import sys, os
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
import matplotlib.colorbar as mcb

R04 = MOD + "/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results"
OUT = SOP + "/02_附图单图/FigS4"
NAME = "FigS4_b_pseudotime_ridges"
STATES = ["CAF_S01", "CAF_S02", "CAF_S03", "CAF_S04"]

pt = pd.read_csv(R04 + "/06_trajectory/R04_A016__P06__monocle_cell_pseudotime.tsv", sep="\t")
emb = pd.read_csv(R04 + "/01_overview/R04_A023__P06_derived_extract__CAF_fastMNN_embedding.tsv.gz", sep="\t")
par = pd.read_csv(RES + "/P06_caf_state_regulon/core/monocle_trajectory_parameters_and_counts.tsv", sep="\t")
d = emb.merge(pt[["cell_id", "caf_state", "Pseudotime", "State"]], on="cell_id", suffixes=("", "_pt"))
assert len(d) == len(pt) == len(emb) == 376 and (d.caf_state == d.caf_state_pt).all()
root_state = pt["root_caf_state"].unique(); assert len(root_state) == 1; root_state = root_state[0]
par = dict(zip(par.metric, par.value))
pmax = d.Pseudotime.max()

summ = d.groupby("caf_state")["Pseudotime"].describe()[["count", "min", "25%", "50%", "75%", "max"]].loc[STATES]
os.makedirs(OUT, exist_ok=True)
d[["cell_id", "sample_id", "caf_state", "MNN_1", "MNN_2", "Pseudotime", "State"]].to_csv(
    os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)
summ.to_csv(os.path.join(OUT, NAME + "_state_summary.tsv"), sep="\t")
print(summ.round(2).to_string()); print(par)

# ════════════════════════ 绘图 ════════════════════════
# 2026-11-24 8 pt 重排：文字 7→8 pt；画布 112×50 → 93.2×50.4（输出 94.8×52，与 S4c 同行等高、合计铺满 177 mm）；
#   左标题与右副标题换行；嵌入图 40×38.5 → 33×38.5 mm，色标与 ridge 轴左移/收窄，全部内容收在画布内。
W, H = 93.2, 50.4
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
def axmm(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])

# ---------- 左：嵌入按拟时序着色 ----------
cmap = LinearSegmentedColormap.from_list("pt", CMAP_SEQ(np.linspace(0.14, 1.0, 256)))
norm = Normalize(0, pmax)
ax = axmm(3.2, 1.5, 30.3, 38.5)   # 左留 2.7 mm 给竖排 "MNN 2"（不再压在散点上）
o = np.argsort(d.Pseudotime.values)
ax.scatter(d.MNN_1.values[o], d.MNN_2.values[o], c=d.Pseudotime.values[o], cmap=cmap, norm=norm,
           s=5.5, lw=0.2, edgecolors="#555555", rasterized=True)
med = d.groupby("caf_state")[["MNN_1", "MNN_2"]].median()
for s in STATES:
    ax.text(med.loc[s, "MNN_1"], med.loc[s, "MNN_2"], s.replace("CAF_", ""), fontsize=8, fontweight="bold",
            color=CAF_COLOR[s], ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75))
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values(): sp.set_visible(False)
xl, yl = ax.get_xlim(), ax.get_ylim()
x0a, y0a = xl[0], yl[0]; Lx, Ly = 0.16 * (xl[1] - xl[0]), 0.16 * (yl[1] - yl[0])
ax.annotate("", (x0a + Lx, y0a), (x0a, y0a), arrowprops=dict(arrowstyle="-|>", lw=0.8, color=DARK,
            mutation_scale=5, shrinkA=0, shrinkB=0))
ax.annotate("", (x0a, y0a + Ly), (x0a, y0a), arrowprops=dict(arrowstyle="-|>", lw=0.8, color=DARK,
            mutation_scale=5, shrinkA=0, shrinkB=0))
ax.text(x0a + Lx * 1.08, y0a, "MNN 1", ha="left", va="center", fontsize=8)
ax.text(x0a - 0.06 * Lx, y0a, "MNN 2", rotation=90, ha="right", va="bottom", fontsize=8)   # 竖排于纵向箭头左侧，避开散点
cv.text(0.5, H - 0.4, "Pseudotime on\nfastMNN embedding", ha="left", va="top", fontsize=8,
        fontweight="bold", linespacing=1.05)
cv.text(0.5, H - 6.3, "%d cells; root: state %s (%s-rich)" % (len(d), par["root_monocle_state"], root_state.replace("CAF_", "")),
        ha="left", va="top", fontsize=8, color=GREY)
cax = axmm(34.5, 6.0, 1.4, 14.0)
cb = mcb.ColorbarBase(cax, cmap=cmap, norm=norm, ticks=[0, 10, 20])
cb.outline.set_linewidth(0.5); cax.tick_params(length=1.5, width=0.5, pad=1)
cb.set_label("pseudotime", fontsize=8, labelpad=1.5)

# ---------- 右：ridgeline ----------
axr = axmm(54.0, 8.0, 29.0, 32.0)
grid = np.linspace(0, pmax, 400)
step = 1.0                                   # 相邻 ridge 基线间距
dens = {s: gaussian_kde(d.loc[d.caf_state == s, "Pseudotime"].values)(grid) for s in STATES}
SC = 0.93 / max(v.max() for v in dens.values())
for k, s in enumerate(STATES):
    base = (len(STATES) - 1 - k) * step
    y = dens[s] * SC
    c = CAF_COLOR[s]
    axr.fill_between(grid, base, base + y, color=c, alpha=0.55, lw=0, zorder=3 + k)
    axr.plot(grid, base + y, color=c, lw=0.9, zorder=3 + k)
    axr.plot([0, pmax], [base, base], color=DARK, lw=0.5, zorder=3 + k)
    v = d.loc[d.caf_state == s, "Pseudotime"].values
    axr.vlines(v, base - 0.13, base - 0.02, color=c, lw=0.35, alpha=0.8, zorder=2)
    m = np.median(v); ym = base + np.interp(m, grid, y)
    axr.plot([m, m], [base, ym], color=DARK, lw=0.8, ls=(0, (2, 1)), zorder=10)
    axr.text(-0.6, base + 0.36, s.replace("CAF_", ""), ha="right", va="bottom", fontsize=8, color=c,
             fontweight="bold")
    axr.text(-0.6, base + 0.02, "n = %d" % len(v), ha="right", va="bottom", fontsize=8, color=GREY)
    axr.text(pmax + 0.4, base + 0.12, "%.1f" % m, ha="left", va="bottom", fontsize=8)
axr.text(pmax + 0.4, (len(STATES) - 1) * step + 0.62, "median", ha="left", va="bottom", fontsize=8,
         color=GREY)
axr.set_xlim(0, pmax); axr.set_ylim(-0.2, (len(STATES) - 1) * step + 1.0)
axr.set_yticks([]); axr.spines["left"].set_visible(False)
axr.set_xticks([0, 5, 10, 15, 20])
axr.set_xlabel("Monocle pseudotime (a.u.)")
cv.text(46.5, H - 0.4, "CAF states along pseudotime", ha="left", va="top", fontsize=8, fontweight="bold")
cv.text(46.5, H - 3.4, "cross-sectional pseudotime,\nnot lineage conversion", ha="left", va="top",
        fontsize=8, color=GREY, style="italic", linespacing=1.05)

save_panel(fig, OUT, NAME)
