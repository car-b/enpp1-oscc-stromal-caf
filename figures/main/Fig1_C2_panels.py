# -*- coding: utf-8 -*-
"""Fig1_C2  新 Fig 1C 的三个备选面板（各约 82 × 45 mm，两图并排）。数值全部读自 Fig1_C1 的 source data。

右图三个方案相同：TCGA-HNSC 原发肿瘤 ENPP1 vs quanTIseq CD8+ T 细胞比例（事先指定的主指标）。
左图：
  optA  ENPP1 vs MCP-counter 成纤维评分（bulk 中 ENPP1 随基质走）
  optB  ENPP1 配对肿瘤 vs 癌旁正常（补充分析的"肿瘤 vs 正常"，真实结果）
  optC  ENPP1-high vs low 的抑制性检查点评分（事先指定的主评分，中位数二分）
图上 P < 1e-4 显示为 "P < 1e-4"，精确值见 source data（图注引用精确值）。
"""
import sys
import numpy as np
import pandas as pd
from statsmodels.nonparametric.smoothers_lowess import lowess

sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = SOP + "/01_主图单图/Fig1"
SRC = OUT + "/source_data"
V = pd.read_csv(SRC + "/Fig1_C_tcga_sample_values.csv", index_col=0)
A1 = pd.read_csv(SRC + "/Fig1_C_A1_tumor_vs_normal.csv")
A2 = pd.read_csv(SRC + "/Fig1_C_A2_ENPP1_vs_CD8.csv")
A3 = pd.read_csv(SRC + "/Fig1_C_A3_ENPP1_high_low.csv")
CX = pd.read_csv(SRC + "/Fig1_C_context_correlations.csv")
T = V[V.tissue == "Tumor"].copy()
T["oral"] = T["oral_strict"].astype(bool)
T["CD8pct"] = 100 * T["quanTIseq_CD8"]
ORAL, OTHER = "#C0504D", "#BDBDBD"
PCA_C, OSCC_C = "#5E5E5E", "#C0504D"
RHO, MINUS = "\u03c1", "\u2212"

def fmt_p(p):
    if p < 1e-4:
        return "< 1e-4"
    if p < 0.001:
        return "= " + f"{p:.1e}".replace("e-0", "e-")
    if p < 0.01:
        return "= " + f"{p:.2g}"
    return "= " + (f"{p:.3g}" if p < 0.1 else f"{p:.2f}")

def fmt_rho(r):
    return f"{r:.2f}".replace("-", MINUS)

W, H = 80.4, 43.4
AX_L = dict(x=10.2, y=8.2, w=27.2, h=25.6)
AX_R = dict(x=51.6, y=8.2, w=27.2, h=25.6)
X_STAT = {"L": 1.0, "R": 42.6}   # 统计文字左端（与各子图 y 轴标题左缘对齐）
Y_S1, Y_S2 = 38.4, 35.7          # 两行统计文字（轴上方）

def new_fig():
    fig = plt.figure(figsize=(W * MM, H * MM))
    def add(d):
        return fig.add_axes([d["x"] / W, d["y"] / H, d["w"] / W, d["h"] / H])
    return fig, add(AX_L), add(AX_R)

def scatter_two_groups(ax, x, y):
    o = T["oral"]
    ax.scatter(T.loc[~o, x], T.loc[~o, y], s=2.2, c=OTHER, lw=0, alpha=0.85, zorder=2, rasterized=True)
    ax.scatter(T.loc[o, x], T.loc[o, y], s=2.2, c=ORAL, lw=0, alpha=0.75, zorder=3, rasterized=True)
    lw_ = lowess(T[y], T[x], frac=0.6, return_sorted=True)
    ax.plot(lw_[:, 0], lw_[:, 1], color=DARK, lw=1.0, zorder=4)

def stat_lines(fig, ax_d, lines):
    x0 = X_STAT["L"] if ax_d is AX_L else X_STAT["R"]
    for (txt, col), yy in zip(lines, [Y_S1, Y_S2]):
        fig.text(x0 / W, yy / H, txt, ha="left", va="center", color=col)

def cd8_panel(fig, ax):
    scatter_two_groups(ax, "ENPP1", "CD8pct")
    ra = A2[(A2.cohort == "All HNSC") & (A2.analysis == "raw Spearman") & (A2.cd8_measure == "quanTIseq_CD8")].iloc[0]
    ro = A2[(A2.cohort == "Oral cavity") & (A2.analysis == "raw Spearman") & (A2.cd8_measure == "quanTIseq_CD8")].iloc[0]
    ax.set_xlim(-0.1, 5.7); ax.set_ylim(-0.6, 18.5)
    ax.set_xticks([0, 2, 4]); ax.set_yticks([0, 5, 10, 15])
    ax.set_xlabel("ENPP1, log2(TPM+1)", labelpad=1)
    ax.set_ylabel("CD8+ T cells (%)\nquanTIseq", labelpad=1, linespacing=1.0)
    stat_lines(fig, AX_R, [(f"All: {RHO} = {fmt_rho(ra.rho)}, P {fmt_p(ra.p)}", DARK),
                           (f"Oral: {RHO} = {fmt_rho(ro.rho)}, P {fmt_p(ro.p)}", ORAL)])
    return ra, ro

def group_legend(fig, label="TCGA-HNSC"):
    y_mm = H - 1.3
    n_or, n_ot = int(T["oral"].sum()), int((~T["oral"]).sum())
    fig.text(0.0, y_mm / H, label, ha="left", va="center", fontweight="bold")
    for x_mm, lab, col in [(19.0, f"Oral cavity (n = {n_or})", ORAL), (49.5, f"Other sites (n = {n_ot})", OTHER)]:
        fig.add_artist(Line2D([x_mm / W], [y_mm / H], transform=fig.transFigure, marker="o", ls="",
                              ms=3.0, mfc=col, mec="none"))
        fig.text((x_mm + 1.5) / W, y_mm / H, lab, ha="left", va="center")

ann = {}
# ── optA ───────────────────────────────────────────────────────────
fig, axL, axR = new_fig()
scatter_two_groups(axL, "ENPP1", "MCP_fibroblast")
ca = CX[(CX.cohort == "All HNSC") & (CX.x == "ENPP1") & (CX.y == "MCP_fibroblast")].iloc[0]
co = CX[(CX.cohort == "Oral cavity") & (CX.x == "ENPP1") & (CX.y == "MCP_fibroblast")].iloc[0]
axL.set_xlim(-0.1, 5.7); axL.set_ylim(1.8, 11.2)
axL.set_xticks([0, 2, 4]); axL.set_yticks([3, 6, 9])
axL.set_xlabel("ENPP1, log2(TPM+1)", labelpad=1)
axL.set_ylabel("Fibroblast score\nMCP-counter", labelpad=1, linespacing=1.0)
stat_lines(fig, AX_L, [(f"All: {RHO} = {fmt_rho(ca.rho)}, P {fmt_p(ca.p)}", DARK),
                       (f"Oral: {RHO} = {fmt_rho(co.rho)}, P {fmt_p(co.p)}", ORAL)])
ra, ro = cd8_panel(fig, axR)
group_legend(fig)
p = save_panel(fig, OUT, "Fig1_C_optA_ENPP1_stroma_and_CD8")
print(p, panel_size_mm(p[0]))
ann.update({"CD8 all rho": ra.rho, "CD8 all P": ra.p, "CD8 all n": ra.n, "CD8 oral rho": ro.rho,
            "CD8 oral P": ro.p, "CD8 oral n": ro.n, "optA fibroblast all rho": ca.rho, "optA fibroblast all P": ca.p,
            "optA fibroblast oral rho": co.rho, "optA fibroblast oral P": co.p})

# ── optB ───────────────────────────────────────────────────────────
fig, axL, axR = new_fig()
tum = V[V.tissue == "Tumor"].set_index("patient")
nor = V[V.tissue == "Normal"].set_index("patient")
pp = sorted(set(tum.index) & set(nor.index))
oral_p = [q for q in pp if bool(tum.loc[q, "oral_strict"])]
for q in pp:
    o = q in oral_p
    axL.plot([0, 1], [nor.loc[q, "ENPP1"], tum.loc[q, "ENPP1"]], color=ORAL if o else "#C8C8C8",
             lw=0.6, alpha=0.9, zorder=2 if o else 1)
for xi, df_ in [(0, nor.loc[pp]), (1, tum.loc[pp])]:
    cols = [ORAL if q in oral_p else "#A6A6A6" for q in df_.index]
    axL.scatter(np.full(len(df_), xi), df_["ENPP1"], s=5, c=cols, lw=0, zorder=3)
    med = df_["ENPP1"].median()
    axL.plot([xi - 0.24, xi + 0.24], [med, med], color="black", lw=1.4, zorder=4, solid_capstyle="butt")
rb = A1[(A1.variable == "ENPP1") & (A1.cohort == "All HNSC") & (A1.design == "paired")].iloc[0]
rbo = A1[(A1.variable == "ENPP1") & (A1.cohort == "Oral cavity") & (A1.design == "paired")].iloc[0]
axL.set_xlim(-0.45, 1.45); axL.set_ylim(-0.1, 4.6)
axL.set_xticks([0, 1]); axL.set_xticklabels(["Normal", "Tumour"])
axL.set_yticks([0, 2, 4])
axL.set_ylabel("ENPP1\nlog2(TPM+1)", labelpad=1, linespacing=1.0)
stat_lines(fig, AX_L, [(f"All: {int(rb.n_tumor)} pairs, P {fmt_p(rb.p)}", DARK),
                       (f"Oral: {int(rbo.n_tumor)} pairs, P {fmt_p(rbo.p)}", ORAL)])
cd8_panel(fig, axR)
group_legend(fig)
p = save_panel(fig, OUT, "Fig1_C_optB_tumour_vs_normal_and_CD8")
print(p, panel_size_mm(p[0]))
ann.update({"optB pairs all": rb.n_tumor, "optB P all": rb.p, "optB median diff all": rb.median_paired_diff,
            "optB pairs oral": rbo.n_tumor, "optB P oral": rbo.p, "optB median diff oral": rbo.median_paired_diff,
            "optB max ENPP1 plotted": max(nor.loc[pp, "ENPP1"].max(), tum.loc[pp, "ENPP1"].max())})

# ── optC ───────────────────────────────────────────────────────────
fig, axL, axR = new_fig()
rng = np.random.default_rng(1)
g = T["ENPP1_group_all"]
sc = "ICP_score_z_all"
for xi, lab in [(0, "Low"), (1, "High")]:
    v = T.loc[g == lab, sc].values
    col = np.where(T.loc[g == lab, "oral"].values, ORAL, OTHER)   # 点色 = 部位（与顶部图例一致）
    axL.boxplot([v], positions=[xi], widths=0.55, showfliers=False, patch_artist=True,
                medianprops=dict(color="black", lw=1.2), whiskerprops=dict(lw=0.8, color=DARK),
                capprops=dict(lw=0.8, color=DARK), boxprops=dict(lw=0.8, ec=DARK, fc="white"), zorder=2)
    jit = rng.uniform(-0.18, 0.18, len(v))
    axL.scatter(xi + jit, v, s=1.6, c=col, lw=0, alpha=0.75, zorder=3, rasterized=True)
r3 = A3[(A3.cohort == "All HNSC") & (A3.primary)].iloc[0]
r3o = A3[(A3.cohort == "Oral cavity") & (A3.primary)].iloc[0]
axL.set_xlim(-0.55, 1.55)
axL.set_xticks([0, 1]); axL.set_xticklabels(["Low", "High"])
axL.set_xlabel("ENPP1 (median split)", labelpad=1)
axL.set_ylabel("Inhibitory checkpoint\nscore (z)", labelpad=1, linespacing=1.0)
stat_lines(fig, AX_L, [(f"All: {int(r3.n_high)} vs {int(r3.n_low)}, P {fmt_p(r3.p)}", DARK),
                       (f"Oral: {int(r3o.n_high)} vs {int(r3o.n_low)}, P {fmt_p(r3o.p)}", ORAL)])
cd8_panel(fig, axR)
group_legend(fig)
p = save_panel(fig, OUT, "Fig1_C_optC_checkpoint_highlow_and_CD8")
print(p, panel_size_mm(p[0]))
ann.update({"optC n high all": r3.n_high, "optC n low all": r3.n_low, "optC P all": r3.p,
            "optC cliffs delta all": r3.cliffs_delta, "optC n high oral": r3o.n_high, "optC n low oral": r3o.n_low,
            "optC P oral": r3o.p, "optC cliffs delta oral": r3o.cliffs_delta,
            "optC score range": f"{T[sc].min():.3f} to {T[sc].max():.3f}"})

pd.DataFrame({"panel_value": list(ann.keys()), "value": list(ann.values())}).to_csv(
    SRC + "/Fig1_C_panel_annotations.csv", index=False)
