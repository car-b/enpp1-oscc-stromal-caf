# -*- coding: utf-8 -*-
"""Fig3_d  scDist 细胞内状态扰动幅度点–须图（主谱系 × C1–C5；点 = 后验中位距离，须 = 95% CI）

数据源（真实结果，只读）：
    结果章节标准化模块/Module_R03_小鼠全生态状态重塑/02_results/03_differential/R03_A011__P04__scdist_results_all.tsv
        取 hierarchy == parent_cell_type 且 eligible_for_scdist == True（57 行）；
        列 contrast, cluster, distance_posterior_median, distance_ci95_low, distance_ci95_high, BH_FDR,
           reference_cells, target_cells, reference_libraries, target_libraries
    不可估计行：同目录 R03_A012__P04__cluster_estimability.tsv（eligible_for_scdist == FALSE），不画，README 列出
P13 结论号：Q02（措辞上限：探索性状态扰动；scDist 只给幅度、不给方向）
统计单位：文库/混样池（每臂 2 个）；scDist 在细胞层估计距离，P 值为 Monte-Carlo、BH 校正在 P04 中完成，此处不再检验。
x 轴：带符号平方根刻度（0 与 0–202 的宽 CI 同时可见；距离为 0 的点无法用 log 轴）。
运行：python scripts/main/Fig3_d_scdist_perturbation.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

OUT = SOP + "/01_主图单图/Fig3"
D = MOD + "/Module_R03_小鼠全生态状态重塑/02_results/03_differential"
sd = pd.read_csv(D + "/R03_A011__P04__scdist_results_all.tsv", sep="\t")
est = pd.read_csv(D + "/R03_A012__P04__cluster_estimability.tsv", sep="\t")

assert len(sd) == 142 and (sd["BH_FDR"] >= 0.05).all()
p = sd[(sd["hierarchy"] == "parent_cell_type") & (sd["eligible_for_scdist"].astype(str).str.upper() == "TRUE")].copy()
assert len(p) == 57
ne = est[(est["hierarchy"] == "parent_cell_type") & (est["eligible_for_scdist"].astype(str).str.upper() != "TRUE")]

ORDER = ["Epithelial_malignant", "T_cell_CD4_CD8", "CD8_T", "NK", "B_plasma", "Dendritic",
         "Macrophage_myeloid", "Neutrophil_myeloid", "Osteoclast_like_myeloid", "Mast",
         "CAF_fibroblast", "Endothelial", "Perivascular"]
ROWS = [c for c in ORDER if c in set(p["cluster"])]          # Mast 在 5 个对比中均不可估计 → 不占行
CONTRASTS = ["C1", "C2", "C3", "C4", "C5"]
LAB = dict(CELLTYPE_LABEL)   # 雕琢后行高 3.3 mm，Osteoclast-like myeloid 改为单行

def fwd(v):
    v = np.asarray(v, float); return np.sign(v) * np.sqrt(np.abs(v))
def inv(v):
    v = np.asarray(v, float); return np.sign(v) * v ** 2

# ── 版式（mm）────────────────────────────────────────────────────
# 雕琢（2026-10-28）：按组图整行 177 × 58 mm 重排——5 个对比分面横排、更宽更矮；
# 画布 W、H 经迭代使 PDF 实际尺寸（bbox tight + 0.8 mm 边距）落在目标 ±3 mm 内。
# 2026-11-24（8 pt 合规重出，新 Fig 3E）：全部文字 8 pt；行标签列 26.6→30.6 mm（“Osteoclast-like myeloid” 单行），
# 分面宽 28.15→27.1 mm，行高 3.36→3.25 mm，列标题行距 2.75→3.15 mm，底部留白 7.7→8.4 mm；刻度与数据不变。
lab_w, fg = 30.6, 1.7
row_h = 3.25
plot_h = row_h * len(ROWS)
bot = 8.4
LINE = 3.15       # 列标题行距（mm）：Cn + target / vs reference / 该列最小 FDR
W = 174.4
fw = (W - 1.4 - lab_w - 4 * fg) / 5      # 右端留 1.4 mm 给最后一个分面的 “200” 刻度标签
H = bot + plot_h + 0.5 + 2 * LINE + 2.7
fig = plt.figure(figsize=(W * MM, H * MM))
rend = fig.canvas.get_renderer()
def tw(txt, **kw):   # 文字宽度（mm）
    t = fig.text(0, 0, txt, fontsize=8, **kw); w = t.get_window_extent(rend).width / fig.dpi * 25.4; t.remove()
    return w
XMIN, XMAX = -2.5, 216   # 两端留白，使相邻分面的 “200” 与 “0” 刻度标签分开
axes = []
for j, cid in enumerate(CONTRASTS):
    x_l = lab_w + j * (fw + fg)
    a = fig.add_axes([x_l / W, bot / H, fw / W, plot_h / H])
    axes.append(a)
    a.set_xscale("function", functions=(fwd, inv))
    a.set_xlim(XMIN, XMAX)
    a.set_ylim(len(ROWS) - 0.5, -0.5)
    a.set_xticks([0, 20, 50, 100, 200]); a.set_xticks([10], minor=True)
    a.tick_params(axis="x", which="minor", length=1.5, width=0.5)
    a.set_yticks([])
    a.spines["left"].set_visible(False)
    for r in range(len(ROWS)):
        if r % 2 == 0:
            a.add_patch(Rectangle((XMIN, r - 0.5), XMAX - XMIN, 1, facecolor="#F4F4F4", edgecolor="none", zorder=0))
    sub = p[p["contrast"] == cid].set_index("cluster")
    for i, ct in enumerate(ROWS):
        if ct not in sub.index:
            a.text(18, i, "n.e.", ha="center", va="center", fontsize=8, color=NS_COLOR)
            continue
        r = sub.loc[ct]
        lo, md, hi = r["distance_ci95_low"], r["distance_posterior_median"], r["distance_ci95_high"]
        a.plot([lo, hi], [i, i], color=GREY, lw=1.0, solid_capstyle="butt", zorder=2)
        one_lib = min(r["reference_libraries"], r["target_libraries"]) < 2
        a.scatter(md, i, s=8, marker="o", zorder=3, linewidths=0.6,
                  facecolors="white" if one_lib else NS_COLOR, edgecolors=GREY)
    # 列标题（居中）：粗体 Cn + target / vs reference（取自 CONTRAST_LABEL）/ 灰色该列最小 BH-FDR
    tg, rf = CONTRAST_LABEL[cid].split(" vs ")
    cx = x_l + fw / 2
    y0 = bot + plot_h + 0.5
    wb, wn, sp = tw(cid, fontweight="bold"), tw(tg), 1.0
    xs0 = cx - (wb + sp + wn) / 2
    fig.text(xs0 / W, (y0 + 2 * LINE) / H, cid, ha="left", va="bottom", fontsize=8, fontweight="bold", color=DARK)
    fig.text((xs0 + wb + sp) / W, (y0 + 2 * LINE) / H, tg, ha="left", va="bottom", fontsize=8, color=DARK)
    fig.text(cx / W, (y0 + LINE) / H, f"vs {rf}", ha="center", va="bottom", fontsize=8, color=DARK)
    fdr_min = sub["BH_FDR"].min()
    fig.text(cx / W, y0 / H, f"min FDR {fdr_min:.2f}", ha="center", va="bottom", fontsize=8, color=GREY)
# 行标签（单行）
for i, ct in enumerate(ROWS):
    yy = bot + plot_h - (i + 0.5) * row_h
    fig.text((lab_w - 1.0) / W, yy / H, LAB[ct], ha="right", va="center", fontsize=8, color=DARK)
# x 轴标题
fig.text((lab_w + (5 * fw + 4 * fg) / 2) / W, 0.0, "scDist posterior distance (median, 95% CI; √ scale)",
         ha="center", va="bottom", fontsize=8)
# 角标：全局最小 BH-FDR（左上，与列标题三行对齐）
gmin = p.loc[p["BH_FDR"].idxmin()]
y0 = bot + plot_h + 0.5
fig.text(0.2 / W, (y0 + 2 * LINE) / H, "scDist", ha="left", va="bottom", fontsize=8, fontweight="bold")
fig.text(0.2 / W, (y0 + LINE) / H, "all BH-FDR ≥ 0.05", ha="left", va="bottom", fontsize=8, color=DARK)
fig.text(0.2 / W, y0 / H,
         f"min {gmin['BH_FDR']:.2f} ({'Epi' if gmin['cluster'] == 'Epithelial_malignant' else gmin['cluster']}, {gmin['contrast']})",
         ha="left", va="bottom", fontsize=8, color=DARK)
# 左下：符号说明
ax_lg = fig.add_axes([0, 0, lab_w / W, (bot - 0.4) / H]); ax_lg.set_xlim(0, lab_w); ax_lg.set_ylim(0, bot - 0.4)
ax_lg.axis("off")
ax_lg.scatter(2.3, 5.0, s=8, marker="o", facecolors="white", edgecolors=GREY, linewidths=0.6)
ax_lg.text(5.2, 5.0, "1 ref. cell", ha="left", va="center", fontsize=8)
ax_lg.text(2.3, 1.8, "n.e.", ha="center", va="center", fontsize=8, color=NS_COLOR)
ax_lg.text(5.2, 1.8, "not estimable", ha="left", va="center", fontsize=8)

pdf, _ = save_panel(fig, OUT, "Fig3_d_scdist_perturbation")
print("panel size (mm):", panel_size_mm(pdf), "target 177 x 58")

pd.set_option("display.width", 220)
print(p[["contrast", "cluster", "distance_posterior_median", "distance_ci95_low", "distance_ci95_high",
         "BH_FDR", "reference_cells", "target_cells", "reference_libraries"]].round(3).to_string())
print("global min", gmin[["contrast", "cluster", "BH_FDR", "monte_carlo_p"]].to_dict())
print("nested min", sd[sd.hierarchy == "nested_state"]["BH_FDR"].min())
print(ne[["contrast", "cluster", "reference_cells", "target_cells", "eligibility_reason"]].to_string())
print(p.groupby("contrast")["BH_FDR"].min().round(3).to_dict())
