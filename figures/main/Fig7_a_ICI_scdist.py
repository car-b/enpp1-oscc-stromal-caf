# -*- coding: utf-8 -*-
"""Fig7_a  GSE200996 (HNSCC, 新辅助 ICI, CD45+) 单细胞 scDist：谱系 × 阶段（Pre-Tx / Post-Tx）
High vs Low pathologic response 的扰动距离点–须图。

P13 结论号：Q07（ICI 应答更一致地关联增殖性 CD8/T 与 DC 程序；措辞上限 = 探索性疗效关联，
            无多重校正确证，不宣称人群级预测器）、Q14（pre-Tx High 仅 1 位患者，基线预测不稳定）。
数据（只读真实结果）：
  结果章节标准化模块/Module_R07_ICI应答与临床边界/02_results/09_clinical_association/R07_A005__scdist_results_all.tsv
  列：stage, cell_type_l2, distance_posterior_median, distance_ci95_low, distance_ci95_high,
      monte_carlo_p, BH_FDR_diagnostic, low_patients, high_patients
统计单位：患者（Pre-Tx 1 High vs 3 Low；Post-Tx 4 High vs 8 Low；Medium 排除）。scDist 距离无方向。
编码：点 = 后验中位距离；须 = 95% CI（照实画，下界为 0 的不做处理）；颜色 = −log10(Monte Carlo P)，
      色标固定 0–1（P = 1 → 0.1），不随数据拉伸；全部 55 个谱系-阶段结果均画出，无筛选。
"""
import os, sys
import numpy as np
import pandas as pd

sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa

import matplotlib as _mpl
_mpl.rcParams["font.family"] = ["Arial", "Segoe UI"]   # 2026-11-25：上下标改用 8 pt Unicode 字符；Arial 缺 ⁺ ⁻ 两个字形，仅这两个回退到 Segoe UI
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize

R07 = MOD + "/Module_R07_ICI应答与临床边界/02_results/09_clinical_association"
F = R07 + "/R07_A005__scdist_results_all.tsv"
OUT = SOP + "/01_主图单图/Fig7"
NAME = "Fig7_a_ICI_scdist"

d = pd.read_csv(F, sep="\t")
assert len(d) == 55

# 谱系顺序（按免疫区室分组；组内按生物学顺序，不按结果排序）
GROUPS = [
    ("CD8 T", "CD8_T", ["CD8 Naive", "CD8 TCM", "CD8 TEM", "CD8 Proliferating"]),
    ("CD4 & other T", "T_cell_CD4_CD8", ["CD4 TCM", "CD4 TEM", "CD4 Proliferating", "Treg", "MAIT", "gdT", "dnT"]),
    ("NK/ILC", "NK", ["NK", "NK_CD56bright", "NK Proliferating", "ILC"]),
    ("B", "B_plasma", ["B naive", "B intermediate", "B memory", "Plasmablast"]),
    ("Mono", "Macrophage_myeloid", ["CD14 Mono", "CD16 Mono"]),
    ("DC", "Dendritic", ["cDC1", "cDC2", "pDC", "ASDC"]),
    ("Other", None, ["HSPC", "Platelet", "Eryth"]),
]
ORDER = [c for _, _, cs in GROUPS for c in cs]
assert set(ORDER) == set(d["cell_type_l2"]), set(d["cell_type_l2"]) ^ set(ORDER)
xpos = {c: i for i, c in enumerate(ORDER)}
HIGHLIGHT = ["CD8 Proliferating", "pDC"]
LABEL = {"NK_CD56bright": "NK CD56bright", "gdT": "γδT"}

norm = Normalize(0, 1)
cmap = CMAP_SEQ

# 2026-11-24 8 pt 重排：v1 87 × 61 mm（组图缩放 0.94）→ 97.5 × 94.6 mm（与右侧两张纵排 KM 等高，合排一行）
FW, FH = 97.5, 94.6
TOP, BOT, GAPV = 10.5, 26.0, 3.0                 # 顶部（总标题 + 区室名）、底部（旋转标签）、两条带间距（mm）
AXH = (FH - TOP - BOT - GAPV) / 2
fig = plt.figure(figsize=(FW * MM, FH * MM))
gs = fig.add_gridspec(2, 1, height_ratios=[1, 1],
                      left=11.8 / FW, right=1 - 0.6 / FW, top=1 - TOP / FH, bottom=BOT / FH, hspace=GAPV / AXH)
axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])]

stages = [("Pre-Tx", 54), ("Post-Tx", 23.5)]
for k, (ax, (stage, ymax)) in enumerate(zip(axes, stages)):
    s = d[d["stage"] == stage].copy()
    s["x"] = s["cell_type_l2"].map(xpos)
    # 高亮列底色
    for c in HIGHLIGHT:
        ax.axvspan(xpos[c] - 0.5, xpos[c] + 0.5, color="#FFF1C9", zorder=0, lw=0)
    # 组间分隔
    edge = 0
    for _, _, cs in GROUPS[:-1]:
        edge += len(cs)
        ax.axvline(edge - 0.5, color=LIGHT, lw=0.5, zorder=0.5)
    # 未检出谱系（HSPC 在 Pre-Tx 无可估计结果）
    for c in ORDER:
        if c not in set(s["cell_type_l2"]):
            ax.text(xpos[c], ymax * 0.04, "n.e.", rotation=90, ha="center", va="bottom",
                    color=GREY, fontsize=8)
    s = s.sort_values("x")
    lo = s["distance_posterior_median"] - s["distance_ci95_low"]
    hi = s["distance_ci95_high"] - s["distance_posterior_median"]
    ax.errorbar(s["x"], s["distance_posterior_median"], yerr=[lo, hi], fmt="none",
                ecolor=DARK, elinewidth=0.75, capsize=0, zorder=2)
    nlp = -np.log10(s["monte_carlo_p"].clip(lower=1e-12))
    ax.scatter(s["x"], s["distance_posterior_median"], c=nlp, cmap=cmap, norm=norm, s=13,
               edgecolors=DARK, linewidths=0.5, zorder=3)
    ax.set_xlim(-0.6, len(ORDER) - 0.4)
    ax.set_ylim(-ymax * 0.03, ymax)
    ax.set_xticks(range(len(ORDER)))
    lh, ll = int(s["high_patients"].iloc[0]), int(s["low_patients"].iloc[0])
    fdr_min = s["BH_FDR_diagnostic"].min()
    ax.text(0.008, 0.99, f"{stage} · High {lh} vs Low {ll} patients", transform=ax.transAxes,
            ha="left", va="top", fontweight="bold")
    ax.text(0.995, 0.99, f"min BH-FDR {fdr_min:.2f}", transform=ax.transAxes, ha="right", va="top",
            color=GREY)
    if k == 0:
        ax.set_xticklabels([])
        ax.set_yticks([0, 20, 40])
    else:
        ax.set_xticklabels([LABEL.get(c, c) for c in ORDER], rotation=90)
        ax.set_yticks([0, 5, 10, 15])
        for t in ax.get_xticklabels():
            if t.get_text() in HIGHLIGHT:
                t.set_fontweight("bold")
        # Post-Tx 高亮数值
        for c, dx, dy in [("CD8 Proliferating", 0.0, 0.0), ("pDC", 0.0, 0.0)]:
            r = s[s["cell_type_l2"] == c].iloc[0]
            txt = (f"{r['distance_posterior_median']:.2f} "
                   f"[{r['distance_ci95_low']:.0f}–{r['distance_ci95_high']:.2f}]\n"
                   f"{p_label(r['monte_carlo_p'])}")
            ax.annotate(txt, (r["x"], r["distance_ci95_high"]), xytext=(r["x"] + dx, 11.0 + dy),
                        ha="center", va="bottom", fontsize=8, linespacing=1.05,
                        arrowprops=dict(arrowstyle="-", lw=0.5, color=GREY, shrinkA=0, shrinkB=1.5))

axes[1].set_ylabel("scDist distance\n(posterior median, 95% CI)")
axes[1].yaxis.set_label_coords(-8.0 / (FW - 12.4), 1 + GAPV / 2 / AXH)

# 顶部区室色带与组名
ax0 = axes[0]
edge = -0.5
for name, ct, cs in GROUPS:
    col = CELLTYPE_COLOR[ct] if ct else GREY
    ax0.add_patch(Rectangle((edge + 0.08, 1.015), len(cs) - 0.16, 0.045, transform=ax0.get_xaxis_transform(),
                            color=col, clip_on=False, lw=0))
    ax0.text(edge + len(cs) / 2, 1.09, name, transform=ax0.get_xaxis_transform(), ha="center",
             va="bottom")
    edge += len(cs)

# 色标放在右下角（短刻度标签下方的空白处）
fig.canvas.draw()
bb = axes[1].get_position()
x0 = bb.x0 + bb.width * (xpos["cDC2"] + 0.6) / len(ORDER)
x1 = bb.x0 + bb.width * (len(ORDER) - 0.5) / len(ORDER)
cax = fig.add_axes([x0, 4.0 / FH, x1 - x0, 1.6 / FH])
cb = mpl.colorbar.ColorbarBase(cax, cmap=cmap, norm=norm, orientation="horizontal")
cb.set_ticks([0, 0.5, 1])
cb.set_ticklabels(["0", "0.5", "1"])
cb.outline.set_linewidth(0.5)
cax.tick_params(width=0.5, length=2, pad=1)
cax.set_title("−log10 P", fontsize=8, pad=3)   # 2026-11-25：下标改普通文本

fig.text(9.0 / FW, 1 - 1.8 / FH, "GSE200996 · High vs Low pathologic response (CD45⁺ scRNA)", ha="left", va="center")   # 2026-11-25：⁺ 改 8 pt Unicode；标题上移 0.6 mm 保持原生高 95.4 mm（与 7B 同行等高）

p = save_panel(fig, OUT, NAME)
print(p)
