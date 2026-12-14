# -*- coding: utf-8 -*-
"""Fig1_B（新 Fig 1B，= v1 Fig1f / 单图 Fig1_d）GSE103322 患者级成纤维 vs 恶性上皮 ENPP1 + 各含基质队列成纤维排名。

2026-11-24 版：figstyle 改为 8 pt 后按最终印刷尺寸（目标约 81 × 55 mm，拼图不再缩小）重排版面。
**数据处理与 v1 脚本 `Fig1_d_patient_fibroblast_vs_malignant.py` 逐行相同**（跨 tissue_context 合并、
精确二项符号检验、排名重算方式均未改），只改几何：
  - 行高 2.3 mm；x 轴标题改为单行（"ENPP1 (log-norm.)"、"Detection fraction"）；
  - "Patient" 列头去掉（图注说明每行一名患者）；符号检验说明移入右侧图例；
  - 排名格、图例单列紧凑排布。
数值写入 source_data/Fig1_B_patient_source.csv、Fig1_B_stats_source.csv、Fig1_B_rank_source.csv。

P13 结论号：Q05；恶性上皮"低而非零"。统计单位 = 患者。符号检验为探索性，不加星号。
"""
import os, sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest

sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

R01 = MOD + "/Module_R01_人源ENPP1来源定位/02_results"
F_PAT = R01 + "/02_composition/patient_celltype_ENPP1_GSE103322_subset.tsv.gz"
F_CONS = R01 + "/01_overview/ENPP1_celltype_localization_consensus_by_cohort.tsv"
OUT = SOP + "/01_主图单图/Fig1"
SRC = OUT + "/source_data"
NAME = "Fig1_B_patient_fibroblast_vs_malignant"
FIB, MAL = "Fibroblast", "Malignant epithelial"
C_FIB, C_MAL = CELLTYPE_COLOR["CAF_fibroblast"], CELLTYPE_COLOR["Epithelial_malignant"]
LOW_N = 5

# ── 患者级数据（与 v1 相同）──────────────────────────────────────────
d = pd.read_csv(F_PAT, sep="\t")
def pool(x):
    n = x["n_cells"].sum()
    return pd.Series({"n": n, "det": x["ENPP1_detected_cells"].sum() / n,
                      "expr": (x["ENPP1_mean_expression"] * x["n_cells"]).sum() / n})
g = d.groupby(["patient_id", "cell_type"]).apply(pool, include_groups=False).unstack("cell_type")
pts = g.index.tolist()
paired = g.dropna().index.tolist()

def stats(v):
    f, m = g.loc[paired, (v, FIB)], g.loc[paired, (v, MAL)]
    hi, eq, lo = int((f > m).sum()), int((f == m).sum()), int((f < m).sum())
    p = binomtest(hi, hi + lo, 0.5).pvalue
    return dict(hi=hi, eq=eq, lo=lo, p=p, n=len(paired),
                medF=g[(v, FIB)].median(), medM=g[(v, MAL)].median(),
                nF=int(g[(v, FIB)].notna().sum()), nM=int(g[(v, MAL)].notna().sum()))
S = {v: stats(v) for v in ["expr", "det"]}
order = g[("expr", FIB)].sort_values(ascending=False).index.tolist()

cons = pd.read_csv(F_CONS, sep="\t")
cons["cohort"] = cons["dataset_id"].map(lambda s: [t for t in s.split("_") if t.startswith("GSE")][0])
cons["expr_rank"] = cons.groupby("cohort")["median_patient_mean_expression"].rank(ascending=False, method="min")
cons["n_ct"] = cons.groupby("cohort")["cell_type"].transform("count")
STROMAL = ["GSE103322", "GSE140042", "GSE164690", "GSE172577", "GSE195832"]
rk = cons[cons["cell_type"] == FIB].set_index("cohort").loc[STROMAL,
        ["expr_rank", "within_dataset_detection_rank", "n_ct", "n_patients"]]

# ── source data ───────────────────────────────────────────────────
os.makedirs(SRC, exist_ok=True)
rows = []
for i, p in enumerate(order):
    for ct, key in [(FIB, "fibroblast"), (MAL, "malignant_epithelial")]:
        rows.append(dict(panel="Fig1B", patient_id=p, row_order=i + 1, compartment=key,
                         n_cells=g.loc[p, ("n", ct)], mean_ENPP1_lognorm=g.loc[p, ("expr", ct)],
                         detection_fraction=g.loc[p, ("det", ct)],
                         low_cell_flag=bool(g.loc[p, ("n", ct)] <= LOW_N) if not np.isnan(g.loc[p, ("n", ct)]) else np.nan,
                         in_paired_set=p in paired))
pd.DataFrame(rows).to_csv(SRC + "/Fig1_B_patient_source.csv", index=False)
pd.DataFrame([dict(panel="Fig1B", measure=v, n_paired=S[v]["n"], fib_gt_mal=S[v]["hi"], tie=S[v]["eq"],
                   fib_lt_mal=S[v]["lo"], test="exact two-sided binomial sign test (ties dropped)",
                   p=S[v]["p"], median_fibroblast=S[v]["medF"], n_fibroblast=S[v]["nF"],
                   median_malignant=S[v]["medM"], n_malignant=S[v]["nM"]) for v in S]
             ).to_csv(SRC + "/Fig1_B_stats_source.csv", index=False)
rk.reset_index().assign(panel="Fig1B").rename(columns={"within_dataset_detection_rank": "det_rank",
                                                       "n_ct": "n_cell_types"}
                                              ).to_csv(SRC + "/Fig1_B_rank_source.csv", index=False)

# ── 几何（mm）──────────────────────────────────────────────────────
# v1 右侧的 "Fibroblast rank within cohort" 排名格（5 个队列 × Expr./Det.）在 8 pt、81 mm 宽度下放不下；
# 其内容与新 Fig 1A 的 Fibroblast 行完全重复（A 中 4/5 队列检出率 rank 1 黑框、5/5 队列颜色 = 队列最大值），
# 所以本版不画，数值仍写入 Fig1_B_rank_source.csv（如需恢复，见报告）。
W, H = 79.0, 54.1             # 内容区；save_panel 各边加 0.8 mm → 约 81 × 55 mm
ROW = 2.49
NR = len(order)
Y0 = 7.7                      # 点图下端（下方：刻度 + 单行 x 轴标题）
PH = NR * ROW + 0.6
XA, WA = 7.4, 23.0            # 表达
XB, WB = XA + WA + 3.6, 19.0  # 检出
XL = XB + WB + 3.2            # 图例列左端

fig = plt.figure(figsize=(W * MM, H * MM))
def add_ax(x, y, w, h):
    return fig.add_axes([x / W, y / H, w / W, h / H])
ypos = {p: PH - 0.3 - (i + 0.5) * ROW for i, p in enumerate(order)}

def dumbbell(ax, v, xmax, xticks):
    ax.set_xlim(-0.028 * xmax, xmax); ax.set_ylim(0, PH)
    for p in order:
        y = ypos[p]; f = g.loc[p, (v, FIB)]; m = g.loc[p, (v, MAL)]
        ax.plot([-0.028 * xmax, xmax], [y, y], color="#EFEFEF", lw=0.4, zorder=0)
        if not np.isnan(m):
            ax.plot([m, f], [y, y], color="#A6A6A6", lw=0.8, zorder=1, solid_capstyle="butt")
            if v == "det" and f <= m:
                ax.text(min(f, m) - 0.045 * xmax, y, "tie" if f == m else "Fib < Mal", ha="right",
                        va="center_baseline", color=DARK)
        for val, ct, col in [(m, MAL, C_MAL), (f, FIB, C_FIB)]:
            if np.isnan(val):
                continue
            low = g.loc[p, ("n", ct)] <= LOW_N
            ax.scatter([val], [y], s=10, marker="o", facecolors="none" if low else col,
                       edgecolors=col if low else DARK, lw=0.8 if low else 0.35, zorder=3, clip_on=False)
    for ct, col in [(MAL, C_MAL), (FIB, C_FIB)]:
        med = S[v]["medM" if ct == MAL else "medF"]
        ax.plot([med, med], [0, PH], color=col, lw=0.9, ls=(0, (2.2, 1.4)), zorder=0.5)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks(xticks)
    ax.tick_params(axis="x", length=2, pad=1)

axA = add_ax(XA, Y0, WA, PH)
dumbbell(axA, "expr", 4.4, [0, 1, 2, 3, 4])
axA.set_xlabel("ENPP1 (log-norm.)", labelpad=1.0)
axB = add_ax(XB, Y0, WB, PH)
dumbbell(axB, "det", 1.04, [0, 0.5, 1])
axB.set_xticklabels(["0", "0.5", "1"])
axB.set_xlabel("Detection fraction", labelpad=1.0)

for p in order:
    lab = p + ("\u2020" if p not in paired else "")
    fig.text((XA - 0.5) / W, (Y0 + ypos[p]) / H, lab, ha="right", va="center_baseline")

# 面板头
LS = 2.75
Y_T1 = H - 1.4
def head(x, v):
    s = S[v]
    fig.text(x / W, Y_T1 / H, f"Fib > Mal {s['hi']}/{s['n']}", ha="left", va="center")
    fig.text(x / W, (Y_T1 - LS) / H, f"P = {s['p']:.1e}".replace("e-0", "e-"), ha="left", va="center")
head(XA + 0.3, "expr")
head(XB, "det")

# ── 图例 + 中位数小表（右列）────────────────────────────────────────
def marker(x, y, fc, ec, lw):
    fig.add_artist(Line2D([x / W], [y / H], transform=fig.transFigure, marker="o", ls="", ms=3.2,
                          mfc=fc, mec=ec, mew=lw))
for k, t in enumerate(["GSE103322", "Smart-seq2,", "per patient"]):
    fig.text(XL / W, (Y_T1 - k * LS) / H, t, ha="left", va="center", fontweight="bold")
yl = Y_T1 - 3 * LS - 1.0
marker(XL + 0.9, yl, C_MAL, DARK, 0.35)
fig.text((XL + 2.3) / W, yl / H, "Malignant", ha="left", va="center")
fig.text((XL + 2.3) / W, (yl - LS) / H, "epithelial", ha="left", va="center")
yy = yl - 2 * LS
marker(XL + 0.9, yy, C_FIB, DARK, 0.35)
fig.text((XL + 2.3) / W, yy / H, "Fibroblast", ha="left", va="center")
yy -= LS
marker(XL + 0.9, yy, "none", GREY, 0.8)
fig.text((XL + 2.3) / W, yy / H, "\u2264%d cells" % LOW_N, ha="left", va="center")
yy -= LS + 0.6
fig.add_artist(Line2D([XL / W, (XL + 1.9) / W], [yy / H] * 2, transform=fig.transFigure, color=GREY,
                      lw=0.9, ls=(0, (2.2, 1.4))))
fig.text((XL + 2.3) / W, yy / H, "Median", ha="left", va="center")
yy -= LS
XE, XD = XL + 11.6, XL + 19.4
fig.text(XE / W, yy / H, "Expr.", ha="center", va="center")
fig.text(XD / W, yy / H, "Det.", ha="center", va="center")
for k, (lab, col, key) in enumerate([("Mal", C_MAL, "medM"), ("Fib", C_FIB, "medF")]):
    y2 = yy - (k + 1) * LS
    marker(XL + 0.9, y2, col, DARK, 0.35)
    fig.text((XL + 2.3) / W, y2 / H, lab, ha="left", va="center")
    fig.text(XE / W, y2 / H, f"{S['expr'][key]:.3f}", ha="center", va="center")
    fig.text(XD / W, y2 / H, f"{S['det'][key]:.2f}", ha="center", va="center")
yy = yy - 3 * LS - 0.6
fig.text(XL / W, yy / H, "P, exact sign test", ha="left", va="center")
fig.text(XL / W, (yy - LS) / H, "\u2020 no malignant", ha="left", va="center")
fig.text((XL + 2.3) / W, (yy - 2 * LS) / H, "cells", ha="left", va="center")

paths = save_panel(fig, OUT, NAME)
print(paths, panel_size_mm(paths[0]))
pd.set_option("display.width", 250)
for v in S:
    print(v, S[v])
print(rk.to_string())
