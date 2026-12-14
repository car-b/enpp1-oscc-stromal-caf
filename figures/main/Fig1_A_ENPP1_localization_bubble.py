# -*- coding: utf-8 -*-
"""Fig1_A（新 Fig 1A，= v1 Fig1e / 单图 Fig1_c）人源 HNSCC/OSCC 单细胞队列中 ENPP1 细胞类型定位气泡矩阵。

2026-11-24 版：figstyle 改为 8 pt 后按最终印刷尺寸（目标约 94 × 55 mm，拼图不再缩小）重排版面。
**数据处理与 v1 脚本 `Fig1_c_ENPP1_localization_bubble.py` 逐行相同**，只改几何与图例位置：
  - 列头改为不带 "GSE" 前缀的编号（左侧标 "Cohort (GSE)"），以压缩高度；
  - v1 底部括号 "Stroma-containing cohorts / CD45+" 改为 GSE200996 列头的 † 脚注（"† CD45+ only"）；
  - 右侧边栏去掉 0–6 坐标轴（条末已标 k/m）；图例改为单列紧凑排布。
数值写入 source_data/Fig1_A_bubble_source.csv 与 Fig1_A_sidebar_source.csv，供与 v1 核对。

P13 结论号：Q05、Q13（措辞上限见 06_写作口径）。描述性结果，无检验、无星号。
"""
import os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

R01 = MOD + "/Module_R01_人源ENPP1来源定位/02_results"
F_CONS = R01 + "/01_overview/ENPP1_celltype_localization_consensus_by_cohort.tsv"
F_ELIG = R01 + "/02_composition/cohort_eligibility.tsv"
OUT = SOP + "/01_主图单图/Fig1"
SRC = OUT + "/source_data"
NAME = "Fig1_A_ENPP1_localization_bubble"

# ── 数据（与 v1 相同）──────────────────────────────────────────────
cons = pd.read_csv(F_CONS, sep="\t")
elig = pd.read_csv(F_ELIG, sep="\t")

def short_id(d):
    for tok in d.split("_"):
        if tok.startswith("GSE"):
            return tok
    return d

cons["cohort"] = cons["dataset_id"].map(short_id)
elig["cohort"] = elig["dataset_id"].map(short_id)
HARM = {"Dendritic": "Dendritic cell", "myocyte": "Myocyte"}
cons["ct"] = cons["cell_type"].replace(HARM)

STROMAL = ["GSE103322", "GSE140042", "GSE164690", "GSE172577", "GSE195832"]
CD45 = ["GSE200996"]
COHORTS = STROMAL + CD45
assert set(cons["cohort"]) == set(COHORTS)
n_pat = elig.set_index("cohort")["n_patients"].to_dict()

cons["expr_rel"] = cons["median_patient_mean_expression"] / cons.groupby("cohort")["median_patient_mean_expression"].transform("max")
cons["det"] = cons["median_patient_detection_fraction"]
cons["rank"] = cons["within_dataset_detection_rank"]

st = cons[cons["cohort"].isin(STROMAL)]
order_tab = st.groupby("ct").agg(mean_rank=("rank", "mean"), mean_rel=("expr_rel", "mean")).reset_index()
order_tab = order_tab.sort_values(["mean_rank", "mean_rel", "ct"], ascending=[True, False, True])
ROWS_MAIN = order_tab["ct"].tolist()
ROWS_CD45 = [c for c in cons.loc[cons["cohort"].isin(CD45), "ct"].unique() if c not in ROWS_MAIN]
ROWS_CD45 = sorted(ROWS_CD45, key=lambda c: cons[(cons.ct == c)]["rank"].min())
ROWS = ROWS_MAIN + ROWS_CD45
STROMA_ROWS = ["Fibroblast", "Endothelial", "Epithelial", "Malignant epithelial", "Myocyte"]

ROW_CHIP = {"Fibroblast": "CAF_fibroblast", "Dendritic cell": "Dendritic", "Endothelial": "Endothelial",
            "NK cell": "NK", "T cell": "T_cell_CD4_CD8", "Macrophage": "Macrophage_myeloid",
            "Epithelial": "Epithelial_malignant", "Malignant epithelial": "Epithelial_malignant",
            "Mast": "Mast", "Plasma cell": "B_plasma", "B cell": "B_plasma"}

side = []
for ct in ROWS:
    sub = cons[cons.ct == ct]
    side.append(dict(ct=ct, r1=int((sub["rank"] == 1).sum()), r2=int((sub["rank"] == 2).sum()),
                     m=int(sub["cohort"].nunique())))
side = pd.DataFrame(side).set_index("ct")

# ── source data ───────────────────────────────────────────────────
os.makedirs(SRC, exist_ok=True)
sd = cons[["cohort", "ct", "cell_type", "n_patients", "median_patient_detection_fraction",
           "median_patient_mean_expression", "expr_rel", "within_dataset_detection_rank"]].copy()
sd.insert(0, "panel", "Fig1A")
sd["row_order"] = sd["ct"].map({c: i + 1 for i, c in enumerate(ROWS)})
sd["col_order"] = sd["cohort"].map({c: i + 1 for i, c in enumerate(COHORTS)})
sd["cohort_patients_n"] = sd["cohort"].map(n_pat)
sd = sd.rename(columns={"ct": "cell_type_display", "cell_type": "cell_type_original",
                        "n_patients": "n_patients_with_celltype",
                        "expr_rel": "expr_rel_to_cohort_max"}).sort_values(["row_order", "col_order"])
sd.to_csv(SRC + "/Fig1_A_bubble_source.csv", index=False)
sb = side.reset_index().rename(columns={"ct": "cell_type_display", "r1": "n_cohorts_rank1",
                                        "r2": "n_cohorts_rank2", "m": "n_cohorts_annotated"})
sb = sb.merge(order_tab.rename(columns={"ct": "cell_type_display",
                                        "mean_rank": "mean_detection_rank_5_stromal",
                                        "mean_rel": "mean_expr_rel_5_stromal"}), how="left")
sb.insert(0, "panel", "Fig1A")
sb["row_order"] = range(1, len(sb) + 1)
sb.to_csv(SRC + "/Fig1_A_sidebar_source.csv", index=False)

# ── 几何（mm）──────────────────────────────────────────────────────
W, H = 92.0, 52.9             # 内容区；save_panel 再各加 0.8 mm 边距 → 约 93.6 × 55 mm
COL_W, ROW_H, GAP_C, GAP_R = 5.4, 2.5, 2.0, 0.6
X_LAB_END = 24.4              # 行名右端
X_CHIP = 24.8                 # 色块左端
X_MAT = 27.0                  # 矩阵左端
Y_BOT = 0.5                   # 矩阵下端
n_main, n_cd = len(ROWS_MAIN), len(ROWS_CD45)
MAT_H = (n_main + n_cd) * ROW_H + GAP_R
MAT_W = len(STROMAL) * COL_W + GAP_C + len(CD45) * COL_W
X_SIDE = X_MAT + MAT_W + 1.6
SIDE_W = 7.0                  # 5 个单位
X_LEG = X_SIDE + 12.3

col_x = {c: (i + 0.5) * COL_W for i, c in enumerate(STROMAL)}
col_x.update({c: len(STROMAL) * COL_W + GAP_C + (i + 0.5) * COL_W for i, c in enumerate(CD45)})
row_y = {}
for i, ct in enumerate(ROWS_MAIN):
    row_y[ct] = MAT_H - (i + 0.5) * ROW_H
for j, ct in enumerate(ROWS_CD45):
    row_y[ct] = MAT_H - (n_main + j + 0.5) * ROW_H - GAP_R

D1 = 2.6 / 25.4 * 72          # frac = 1 时直径 2.6 mm
S1 = D1 ** 2
def s_of(frac):
    return S1 * np.sqrt(frac)
S_ZERO = 1.8 ** 2

fig = plt.figure(figsize=(W * MM, H * MM))
def add_ax(x, y, w, h):
    return fig.add_axes([x / W, y / H, w / W, h / H])

ax = add_ax(X_MAT, Y_BOT, MAT_W, MAT_H)
ax.set_xlim(0, MAT_W); ax.set_ylim(0, MAT_H)
ax.axis("off")
ax.add_patch(Rectangle((0, row_y["Fibroblast"] - ROW_H / 2), MAT_W, ROW_H,
                       fc=CELLTYPE_COLOR["CAF_fibroblast"], alpha=0.13, ec="none", zorder=0))
for ct in ROWS:
    ax.plot([0, MAT_W], [row_y[ct], row_y[ct]], color=LIGHT, lw=0.35, zorder=0.5)
xs = len(STROMAL) * COL_W + GAP_C / 2
ax.plot([xs, xs], [0, MAT_H], color=GREY, lw=0.6, ls=(0, (2, 1.5)), zorder=1)
ys = MAT_H - n_main * ROW_H - GAP_R / 2
ax.plot([0, MAT_W], [ys, ys], color=GREY, lw=0.6, ls=(0, (2, 1.5)), zorder=1)

with mpl.rc_context({"hatch.linewidth": 0.45, "hatch.color": "#A6A6A6"}):
    for ct in STROMA_ROWS:
        for c in CD45:
            ax.add_patch(Rectangle((col_x[c] - COL_W * 0.42, row_y[ct] - ROW_H * 0.42), COL_W * 0.84, ROW_H * 0.84,
                                   fc="white", ec="#A6A6A6", lw=0, hatch="//////", zorder=1.2))

cmap = CMAP_EXPR
norm = mpl.colors.Normalize(0, 1)
for _, r in cons.iterrows():
    x, y = col_x[r.cohort], row_y[r.ct]
    if r.det > 0:
        ax.scatter([x], [y], s=s_of(r.det), c=[cmap(norm(r.expr_rel))], ec=DARK, lw=0.3, zorder=3)
    else:
        ax.scatter([x], [y], s=S_ZERO, facecolors="white", edgecolors=GREY, lw=0.5, zorder=3)
    if r["rank"] == 1:
        bw, bh = 3.2, ROW_H * 0.97
        ax.add_patch(Rectangle((x - bw / 2, y - bh / 2), bw, bh, fc="none", ec="black", lw=1.0, zorder=4))

for ct in ROWS:
    yy = Y_BOT + row_y[ct]
    fig.text(X_LAB_END / W, yy / H, ct, ha="right", va="center_baseline",
             fontweight="bold" if ct == "Fibroblast" else "normal")
    key = ROW_CHIP.get(ct)
    if key:
        fig.add_artist(Rectangle((X_CHIP / W, (yy - 0.75) / H), 1.5 / W, 1.5 / H, transform=fig.transFigure,
                                 fc=CELLTYPE_COLOR[key], ec="none"))

# 列头：患者数 + 旋转队列编号（去 GSE 前缀）
Y_N = Y_BOT + MAT_H + 1.3
fig.text(X_LAB_END / W, Y_N / H, "Patients (n)", ha="right", va="center", color=DARK)
Y_LAB = Y_N + 1.4
fig.text(X_LAB_END / W, (Y_LAB + 1.6) / H, "Cohort (GSE)", ha="right", va="center", color=DARK)
fig.text(0.0, H / H, "ENPP1, human" + chr(10) + "HNSCC/OSCC", ha="left", va="top", fontweight="bold",
         linespacing=1.05)
for c in COHORTS:
    xx = X_MAT + col_x[c]
    fig.text(xx / W, Y_N / H, f"{n_pat[c]}", ha="center", va="center")
    lab = c.replace("GSE", "") + ("*" if c == "GSE103322" else "") + ("\u2020" if c in CD45 else "")
    fig.text(xx / W, Y_LAB / H, lab, ha="center", va="bottom", rotation=90)

# ── 右侧边栏（无坐标轴；条末 k/m）────────────────────────────────────
axs = add_ax(X_SIDE, Y_BOT, SIDE_W, MAT_H)
axs.set_ylim(0, MAT_H); axs.set_xlim(0, 5)
axs.axis("off")
bh = ROW_H * 0.62
for ct in ROWS:
    y = row_y[ct]; r1, r2, m = side.loc[ct, ["r1", "r2", "m"]]
    if r1:
        axs.barh(y, r1, height=bh, color=DARK, lw=0)
    if r2:
        axs.barh(y, r2, left=r1, height=bh, color="#A6A6A6", lw=0)
    axs.text(r1 + r2 + 0.3, y, f"{r1 + r2}/{m}", ha="left", va="center_baseline", color=DARK if r1 + r2 else GREY)
axs.plot([0, 0], [0, MAT_H], color=DARK, lw=0.6, clip_on=False)
yt = Y_BOT + MAT_H
fig.text(X_SIDE / W, (yt + 8.3) / H, "Rank 1/2", ha="left", va="center")
for k, (lab, colr) in enumerate([("rank 1", DARK), ("rank 2", "#A6A6A6")]):
    yy = yt + 5.3 - k * 2.75
    fig.add_artist(Rectangle((X_SIDE / W, (yy - 0.7) / H), 1.4 / W, 1.4 / H, transform=fig.transFigure,
                             fc=colr, ec="none"))
    fig.text((X_SIDE + 2.0) / W, yy / H, lab, ha="left", va="center")

# ── 图例列 ────────────────────────────────────────────────────────
LS = 2.75
axl = add_ax(X_LEG, 0, W - X_LEG, H)
axl.set_xlim(0, W - X_LEG); axl.set_ylim(0, H); axl.axis("off")
y = H - 1.3
axl.text(0, y, "Detection", ha="left", va="center")
y -= LS
axl.text(0, y, "fraction", ha="left", va="center")
y -= LS + 0.2
for v in [1.0, 0.5, 0.1, 0.01]:
    axl.scatter([1.4], [y], s=s_of(v), c="#7F7F7F", ec=DARK, lw=0.3)
    axl.text(3.4, y, f"{v:g}", ha="left", va="center")
    y -= LS
axl.scatter([1.4], [y], s=S_ZERO, facecolors="white", edgecolors=GREY, lw=0.5)
axl.text(3.4, y, "0", ha="left", va="center")
y -= LS + 0.3
axl.add_patch(Rectangle((0.15, y - 1.2), 2.9, 2.4, fc="none", ec="black", lw=1.0, clip_on=False))
axl.text(3.4, y, "Rank 1", ha="left", va="center")
y -= LS + 0.3
with mpl.rc_context({"hatch.linewidth": 0.45, "hatch.color": "#A6A6A6"}):
    axl.add_patch(Rectangle((0.15, y - 1.2), 2.9, 2.4, fc="white", ec="#A6A6A6", lw=0, hatch="//////", clip_on=False))
axl.text(3.4, y, "Not", ha="left", va="center")
axl.text(3.4, y - LS, "profiled", ha="left", va="center")
y -= 2 * LS + 0.4
axl.text(0, y, "Expression", ha="left", va="center")
axl.text(0, y - LS, "(rel. to max)", ha="left", va="center")
y -= 2 * LS - 0.6
CB_TOP, CB_BOT = y - 1.4, 7.6
cb_ax = add_ax(X_LEG + 0.0, CB_BOT, 1.6, CB_TOP - CB_BOT)
cb = mpl.colorbar.ColorbarBase(cb_ax, cmap=cmap, norm=norm, orientation="vertical")
cb.set_ticks([0, 0.5, 1]); cb.set_ticklabels(["0", "0.5", "1"])
cb.ax.tick_params(length=1.5, width=0.6, pad=1)
cb.outline.set_linewidth(0.6)
axl.text(0, 4.6, "* Smart-seq2", ha="left", va="center", color=DARK)
axl.text(0, 1.75,"\u2020 CD45+ only", ha="left", va="center", color=DARK)

paths = save_panel(fig, OUT, NAME)
print(paths, panel_size_mm(paths[0]))
pd.set_option("display.width", 250)
print("Row order:", ROWS)
print(side.to_string())
