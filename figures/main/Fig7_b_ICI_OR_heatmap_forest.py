# -*- coding: utf-8 -*-
"""Fig7_b  bulk ICI 队列：冻结程序 × 队列 应答 OR 热图 + 右侧逐队列森林 + 覆盖率小条
（Litchfield et al., Cell 2021 图 2A 范式）。

P13 结论号：Q07（T/DC 程序 OR>1 方向一致；措辞上限 = 探索性疗效关联，无多重校正确证）、
            Q08（CAF 程序不能作为跨队列统一的 ICI 耐药方向；队列特异观察性关联）、
            Q16（癌种/应答定义分层后 k<2，meta 不可估计——本图不做合并，只并列两队列）。
数据（只读真实结果，Module_R07_ICI应答与临床边界/02_results/09_clinical_association/）：
  R07_A012__response_glm_by_cohort.tsv  列：dataset_id, signature_id, OR_per_1SD_NES, OR_CI95_low,
      OR_CI95_high, raw_p, BH_FDR_diagnostic, patients, responders, nonresponders
  R07_A013__coverage_recalculation.tsv  列：coverage_fraction, measured_gene_count, frozen_human_gene_count
      （与 A012 同名列逐值一致，脚本内断言）
统计单位：患者。GSE218989 NSCLC n=355（作者 responder 168 / non-responder 187）；
          GSE159067 HNSCC n=102（模板 03 DCB 25 / 非 DCB 77，靶向 panel）。逐队列 logistic GLM，OR 为每 1 SD NES。
程序选择规则（预先指定，不看 P 值）：四个机制谱系（CD8 T、混合 T、DC、CAF）的
  (i) 全部 P05 生物学适配 NMF 状态程序（CD8 BA_S01–S02、T BA_S01–S02、DC BA_S01–S03、CAF BA_S01–S02；9 个）；
  (ii) 全部 P06 CAF 状态 marker 程序（CAF_S01–S04；4 个）；
  (iii) CD8 T 与 DC 的 P03 受体应答程序中，对比向量含 PD-1 阻断主效应的 C2（αPD-1 vs Ctrl）、
        C3（Combo vs Ctrl）、C4（Combo vs Enpp1-In）（6 个；C1、C5、INT 不含 PD-1 项，未纳入，数值见 README）。
  共 19 个程序 × 2 队列 = 38 个 GLM，全部画出。
编码：格色 = log2(OR)（CMAP_DIV，±1 截断色阶，数值照写）；格内 = OR；95% CI 跨 1 的格降饱和 + 斜线。
      森林：形状 = 队列；95% CI 不含 1 着队列色，跨 1 用 NS_COLOR 灰；名义 CI，未做多重校正
      （全部 142 个 GLM 的最小 BH-FDR = 0.055）。森林右侧 = 逐队列原始 P（raw_p，名义 CI 不含 1 者加粗着队列色）；
      最右小条 = coverage_fraction（实测/冻结基因数）。
雕琢（2026-10-28）：按组图整行宽度重绘为 177 × 80 mm；行标签用全名（对比名取 figstyle.CONTRAST_LABEL，
      CAF 状态名取 CAF_LABEL，不再缩写/截断）；列头加应答/非应答人数；新增 raw P 文字列。数据与编码不变。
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
from matplotlib.colors import Normalize, to_rgb

R07 = MOD + "/Module_R07_ICI应答与临床边界/02_results/09_clinical_association"
F_GLM = R07 + "/R07_A012__response_glm_by_cohort.tsv"
F_COV = R07 + "/R07_A013__coverage_recalculation.tsv"
OUT = SOP + "/01_主图单图/Fig7"
NAME = "Fig7_b_ICI_OR_heatmap_forest"

glm = pd.read_csv(F_GLM, sep="\t")
cov = pd.read_csv(F_COV, sep="\t")
m = glm.merge(cov[["dataset_id", "signature_id", "coverage_fraction", "measured_gene_count"]],
              on=["dataset_id", "signature_id"], suffixes=("", "_A013"))
assert np.allclose(m["coverage_fraction"], m["coverage_fraction_A013"])
assert (m["measured_gene_count"] == m["measured_gene_count_A013"]).all()
assert len(glm) == 142
MIN_BH_ALL = glm["BH_FDR_diagnostic"].min()

COH = ["GSE218989", "GSE159067"]
COH_COLOR = {"GSE218989": "#3C3C3C", "GSE159067": "#9C755F"}
COH_MARK = {"GSE218989": "o", "GSE159067": "s"}
COH_SUB = {"GSE218989": "NSCLC", "GSE159067": "HNSCC"}

# (组名, CELLTYPE 色键, [(signature_id, 行标签)])
def CL(c):   # 对比行标签：C 号 + figstyle.CONTRAST_LABEL 全名
    return f"{c} {CONTRAST_LABEL[c]}"

ROWS = [
    ("CD8 T", "CD8_T", [
        ("P03__CD8_T__C2__positive_top20", CL("C2")),
        ("P03__CD8_T__C3__positive_top20", CL("C3")),
        ("P03__CD8_T__C4__positive_top20", CL("C4")),
        ("P05__CD8_T__BA_S01__orthogonal_top50", "BA_S01 growth-receptor"),
        ("P05__CD8_T__BA_S02__orthogonal_top50", "BA_S02 mitochondrial-proteostasis"),
    ]),
    ("T", "T_cell_CD4_CD8", [
        ("P05__T_cell_CD4_CD8__BA_S01__orthogonal_top50", "BA_S01 Tcf7/Lef1 memory-like"),
        ("P05__T_cell_CD4_CD8__BA_S02__orthogonal_top50", "BA_S02 Foxp3/Ctla4 Treg-like"),
    ]),
    ("DC", "Dendritic", [
        ("P03__Dendritic__C2__positive_top20", CL("C2")),
        ("P03__Dendritic__C3__positive_top20", CL("C3")),
        ("P03__Dendritic__C4__positive_top20", CL("C4")),
        ("P05__Dendritic__BA_S01__orthogonal_top50", "BA_S01 metabolic-quiescent"),
        ("P05__Dendritic__BA_S02__orthogonal_top50", "BA_S02 MHC-II/Xbp1"),
        ("P05__Dendritic__BA_S03__orthogonal_top50", "BA_S03 Fscn1+ migratory"),
    ]),
    ("CAF", "CAF_fibroblast", [
        ("P05__CAF_fibroblast__BA_S01__orthogonal_top50", "BA_S01 signalling-quiescent"),
        ("P05__CAF_fibroblast__BA_S02__orthogonal_top50", "BA_S02 contractile ECM"),
        ("P06__CAF_S01__positive_markers", CAF_LABEL["CAF_S01"]),
        ("P06__CAF_S02__positive_markers", CAF_LABEL["CAF_S02"]),
        ("P06__CAF_S03__positive_markers", CAF_LABEL["CAF_S03"]),
        ("P06__CAF_S04__positive_markers", CAF_LABEL["CAF_S04"]),
    ]),
]
GAP = 0.45
ypos, labels, sigs, groups_y = [], [], [], []
y = 0.0
for gi, (gname, gkey, items) in enumerate(ROWS):
    y0 = y
    for sid, lab in items:
        ypos.append(y); labels.append(lab); sigs.append(sid)
        y += 1
    groups_y.append((gname, gkey, y0, y - 1))
    y += GAP
NROW = len(sigs)
assert NROW == 19
YMAX = ypos[-1]

D = {(r.dataset_id, r.signature_id): r for r in m.itertuples()}
for c in COH:
    for s in sigs:
        assert (c, s) in D, (c, s)

def ci_spans1(r):
    return r.OR_CI95_low <= 1 <= r.OR_CI95_high

# ── 版面（单位 mm → figure 分数）2026-11-24 8 pt 重排：v1 175.4 × 80 → 177 × 90.5 mm ───────────
#    8 pt 下行标签最长 44 mm、列头 "168 R / 187 NR" 19.4 mm → 热图列加宽、森林 51→37 mm；行距 2.85 mm；
#    图注两行移到行标签列下方（换行），图例改 2 列。
FW, FH = 177.0, 90.5
fig = plt.figure(figsize=(FW * MM, FH * MM))
X_HM, W_HM = 50.5, 39.0          # 热图（2 列）
X_FO, W_FO = X_HM + W_HM + 2.5, 37.0   # 森林
X_P,  W_P  = X_FO + W_FO + 1.5, 20.5   # raw P 两列
X_CV, W_CV = X_P + W_P + 2.0, 12.0     # 覆盖率条（右侧另留 n/N 文字）
B_MM, T_MM = 16.5, FH - 12.5     # 行区下沿 / 上沿（自 figure 底部起）
B, T = B_MM / FH, T_MM / FH
def fx(xmm): return xmm / FW
ax_hm = fig.add_axes([fx(X_HM), B, fx(W_HM), T - B])
ax_fo = fig.add_axes([fx(X_FO), B, fx(W_FO), T - B])
ax_p  = fig.add_axes([fx(X_P),  B, fx(W_P),  T - B])
ax_cv = fig.add_axes([fx(X_CV), B, fx(W_CV), T - B])
for ax in (ax_hm, ax_fo, ax_p, ax_cv):
    ax.set_ylim(YMAX + 0.6, -0.6)
YH = -0.85   # 列头基线（数据坐标）

# ── 热图 ──────────────────────────────────────────────────────────
VL = 1.0
norm = Normalize(-VL, VL)
white = np.array([1, 1, 1])
mpl.rcParams["hatch.linewidth"] = 0.4   # 仅影响本图斜线粗细
for j, c in enumerate(COH):
    for yy, s in zip(ypos, sigs):
        r = D[(c, s)]
        l2 = np.log2(r.OR_per_1SD_NES)
        rgb = np.array(CMAP_DIV(norm(np.clip(l2, -VL, VL)))[:3])
        span = ci_spans1(r)
        if span:
            rgb = 0.45 * rgb + 0.55 * white
        ax_hm.add_patch(Rectangle((j - 0.5, yy - 0.5), 1, 1, facecolor=rgb, edgecolor="white", lw=0.6, zorder=1))
        if span:
            ax_hm.add_patch(Rectangle((j - 0.5 + 0.02, yy - 0.5 + 0.03), 0.96, 0.94, facecolor="none",
                                      edgecolor="#C8C8C8", lw=0, hatch="////", zorder=1.5))
        lum = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
        ax_hm.text(j, yy, f"{r.OR_per_1SD_NES:.2f}", ha="center", va="center",
                   color="white" if lum < 0.5 else DARK, fontsize=8,
                   fontweight="normal" if span else "bold", zorder=3)
ax_hm.set_xlim(-0.5, len(COH) - 0.5)
ax_hm.set_xticks([])
ax_hm.set_yticks(ypos)
ax_hm.set_yticklabels(labels)
ax_hm.tick_params(axis="y", length=0, pad=2)
for sp in ax_hm.spines.values():
    sp.set_visible(False)
for j, c in enumerate(COH):
    r0 = D[(c, sigs[0])]
    ax_hm.text(j, YH - 0.95, f"{c}\n{COH_SUB[c]}\nn = {int(r0.patients)}", ha="center", va="bottom",
               linespacing=1.05)
    ax_hm.text(j, YH, f"{int(r0.responders)} R / {int(r0.nonresponders)} NR", ha="center", va="bottom",
               fontsize=8, color=GREY)

# ── 森林 ─────────────────────────────────────────────────────────
OFF = {"GSE218989": -0.19, "GSE159067": 0.19}
ax_fo.axvline(1, color=GREY, lw=0.6, ls=(0, (3, 2)), zorder=0)
for axx in (ax_fo, ax_p):
    for i, yy in enumerate(ypos):
        if i % 2 == 0:
            axx.axhspan(yy - 0.5, yy + 0.5, color="#F3F3F3", zorder=-1, lw=0)
for c in COH:
    for yy, s in zip(ypos, sigs):
        r = D[(c, s)]
        span = ci_spans1(r)
        col = NS_COLOR if span else COH_COLOR[c]
        ecol = GREY if span else COH_COLOR[c]
        ax_fo.plot([r.OR_CI95_low, r.OR_CI95_high], [yy + OFF[c]] * 2, color=ecol, lw=0.8,
                   solid_capstyle="butt", zorder=2)
        ax_fo.scatter([r.OR_per_1SD_NES], [yy + OFF[c]], marker=COH_MARK[c], s=11 if c == "GSE218989" else 9,
                      facecolor=col, edgecolor=ecol if span else "white", linewidths=0.4, zorder=3)
ax_fo.set_xscale("log")
ax_fo.set_xlim(0.3, 3.0)
ax_fo.set_xticks([0.5, 1, 2])
ax_fo.set_xticklabels(["0.5", "1", "2"])
ax_fo.xaxis.set_minor_locator(mpl.ticker.NullLocator())
ax_fo.set_yticks([])
ax_fo.spines["left"].set_visible(False)
ax_fo.set_xlabel("OR per 1 SD NES (95% CI)")
ax_fo.text(0.31, YH, "← favours\nnon-response", ha="left", va="bottom", color=GREY, fontsize=8, linespacing=1.0)
ax_fo.text(2.9, YH, "favours\nresponse →", ha="right", va="bottom", color=GREY, fontsize=8, linespacing=1.0,
           multialignment="right")

# ── raw P 文字列（名义 P；CI 不含 1 者加粗着队列色） ─────────────────────
def pfmt(p):
    if p < 0.001:
        return f"{p:.1e}"
    return f"{p:.2g}" if p < 0.1 else f"{p:.2f}"
for j, c in enumerate(COH):
    for yy, s in zip(ypos, sigs):
        r = D[(c, s)]
        span = ci_spans1(r)
        ax_p.text(j, yy, pfmt(r.raw_p), ha="center", va="center", fontsize=8,
                  color=GREY if span else COH_COLOR[c], fontweight="normal" if span else "bold")
    ax_p.text(j, YH, COH_SUB[c], ha="center", va="bottom", fontsize=8, color=COH_COLOR[c])
ax_p.text(0.5, YH - 0.95, "Raw P", ha="center", va="bottom")
ax_p.set_xlim(-0.5, len(COH) - 0.5)
ax_p.axis("off")

# ── 覆盖率 ──────────────────────────────────────────────────────
BH = 0.3
for c, off in [("GSE218989", -0.17), ("GSE159067", 0.17)]:
    for yy, s in zip(ypos, sigs):
        r = D[(c, s)]
        ax_cv.barh(yy + off, r.coverage_fraction, height=BH, color=COH_COLOR[c], lw=0, zorder=2)
        if c == "GSE159067":
            ax_cv.text(1.08, yy, f"{int(r.measured_gene_count)}/{int(r.frozen_human_gene_count)}",
                       ha="left", va="center", fontsize=8, color=COH_COLOR[c])
ax_cv.set_xlim(0, 1.0)
ax_cv.set_xticks([0, 0.5, 1])
ax_cv.set_xticklabels(["0", "0.5", "1"])
ax_cv.set_yticks([])
ax_cv.spines["left"].set_visible(False)
ax_cv.set_xlabel("Fraction")
ax_cv.text(0.5, YH - 0.95, "Gene coverage", ha="center", va="bottom")
ax_cv.text(1.08 + 9.9 / W_CV, YH, "n/N HNSCC", ha="right", va="bottom", color=COH_COLOR["GSE159067"],
           fontsize=8)   # 8 pt：右对齐到 n/N 数值列右缘（数值列宽 9.9 mm）
for t in ax_cv.texts:
    t.set_clip_on(False)

# ── 谱系分组色带（行标签左侧） ─────────────────────────────────────
fig.canvas.draw()
rend = fig.canvas.get_renderer()
inv = fig.transFigure.inverted()
xmin_lab = min(inv.transform(t.get_window_extent(rend))[0, 0] for t in ax_hm.get_yticklabels())
bx = xmin_lab - fx(1.5)
for gname, gkey, y0, y1 in groups_y:
    ytop = inv.transform(ax_hm.transData.transform((0, y0 - 0.42)))[1]
    ybot = inv.transform(ax_hm.transData.transform((0, y1 + 0.42)))[1]
    fig.add_artist(Rectangle((bx, ybot), fx(0.9), ytop - ybot, transform=fig.transFigure,
                             color=CELLTYPE_COLOR[gkey], lw=0))
    fig.text(bx - fx(0.8), (ytop + ybot) / 2, gname, rotation=90, ha="right", va="center",
             fontweight="bold")

# ── 图例与色标 ───────────────────────────────────────────────────
cax = fig.add_axes([fx(X_HM + 3.5), (B_MM - 11.0) / FH, fx(W_HM - 7.0), 2.0 / FH])
cb = mpl.colorbar.ColorbarBase(cax, cmap=CMAP_DIV, norm=norm, orientation="horizontal")
cb.set_ticks([-1, 0, 1])
cb.set_ticklabels(["≤0.5", "1", "≥2"])
cb.outline.set_linewidth(0.5)
cax.tick_params(width=0.5, length=2, pad=1)
cax.set_title("OR (log2 colour)", fontsize=8, pad=2)   # 2026-11-25：下标改普通文本

hs = [Line2D([0], [0], marker=COH_MARK[c], ls="-", color=COH_COLOR[c], mfc=COH_COLOR[c], mec="white",
             mew=0.4, ms=4, lw=0.8, label=f"{c} ({COH_SUB[c]})") for c in COH]
hs.append(Line2D([0], [0], marker="o", ls="-", color=GREY, mfc=NS_COLOR, mec=GREY, mew=0.4, ms=4, lw=0.8,
                 label="95% CI spans 1"))
fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(fx(X_FO - 1.0), (B_MM - 7.6) / FH),
           ncol=2, frameon=False, handlelength=1.2, columnspacing=1.0, borderaxespad=0)
fig.text(fx(0.6), (B_MM - 0.4) / FH,          # 8 pt：移到行标签列下方，按 ≤ 48 mm 换行（文字不变）
         "Pale hatched cell / grey point / grey P:\n95% CI spans 1\n"
         f"Nominal CIs and P, no multiplicity\ncorrection; min BH-FDR {MIN_BH_ALL:.3f}\nacross 142 GLMs",
         ha="left", va="top", color=GREY, fontsize=8, linespacing=1.0)

p = save_panel(fig, OUT, NAME)
print(p, panel_size_mm(p[0]))
