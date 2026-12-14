# -*- coding: utf-8 -*-
"""Fig3_c  恶性上皮比例 vs T 细胞比例的文库级状态散点 + 对照→各臂质心箭头 + 联合组线性加和预期

数据源（真实结果，只读）：
    计算分析结果_严格模板复现版/P02_composition/sample_by_main_type_proportions.tsv
        列：Epithelial_malignant、T_cell_CD4_CD8（主口径）、CD8_T（合并口径仅写入 README，不画）
    核对：计算分析结果_严格模板复现版/P02_composition/composition_direction_summary.tsv 中 contrast_id == INT
        的 reference_mean_proportion（= 加和预期）与 target_mean_proportion（= 联合组观测）
加和预期（描述性代数，基于臂均值）：Exp = Ctrl + (Enpp1-In − Ctrl) + (αPD-1 − Ctrl) = Enpp1-In + αPD-1 − Ctrl
P13 结论号：Q01（措辞上限：样本或混样池层组成关联；相对组成 ≠ 绝对浸润；INT 不是协同检验）
统计单位：文库/混样池（每臂 2 个）；不做检验。
运行：python scripts/main/Fig3_c_epi_T_state.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

OUT = SOP + "/01_主图单图/Fig3"
P02 = RES + "/P02_composition"
prop = pd.read_csv(P02 + "/sample_by_main_type_proportions.tsv", sep="\t", index_col=0) * 100   # %
summ = pd.read_csv(P02 + "/composition_direction_summary.tsv", sep="\t")

XC, YC = "Epithelial_malignant", "T_cell_CD4_CD8"
lib = prop.loc[LIB_ORDER, [XC, YC, "CD8_T"]].copy()
lib["arm"] = [LIB_ARM[l] for l in lib.index]
cen = lib.groupby("arm")[[XC, YC, "CD8_T"]].mean()
exp = cen.loc["ENPP1i"] + cen.loc["anti-PD-1"] - cen.loc["Control"]
obs = cen.loc["Combination"]
# 与 P02 INT 行核对（reference_mean_proportion = 加和预期；target_mean_proportion = 联合组观测）
intr = summ[(summ["contrast_id"] == "INT") & (summ["analysis_level"] == "main_type")].set_index("category")
for c in (XC, YC, "CD8_T"):
    assert abs(intr.loc[c, "reference_mean_proportion"] * 100 - exp[c]) < 1e-6
    assert abs(intr.loc[c, "target_mean_proportion"] * 100 - obs[c]) < 1e-6

# ── 绘图 ────────────────────────────────────────────────────────
# 2026-11-24（8 pt 合规重出）：新 Fig 3C，与 3B 同行，目标原生约 56 × 63 mm。轴区缩小后，
# 图例移到轴下方（两列），“obs − exp” 注释移到轴上方；全部文字 8 pt。数据、坐标范围、刻度不变。
FW, FH = 55.6, 61.7
AX_L, AX_B, AX_T, AX_R = 9.6, 18.6, 7.0, 0.6
fig = plt.figure(figsize=(FW * MM, FH * MM))
ax = fig.add_axes([AX_L / FW, AX_B / FH, (FW - AX_L - AX_R) / FW, (FH - AX_B - AX_T) / FH])
ax.set_xlim(37, 97.5)
ax.set_ylim(-0.8, 22.5)
ax.set_xlabel("Malignant epithelial (% of cells)")
ax.set_ylabel("T cell, CD4/CD8 (% of cells)")
ax.set_xticks([40, 50, 60, 70, 80, 90])
ax.set_yticks([0, 5, 10, 15, 20])

# 对照质心 → 各臂质心箭头（先画，压在点下面）
c0 = cen.loc["Control"]
# 三条位移几乎共线（闭合约束下 Epi↓ 与 T↑ 同轴），用不同弧度把箭头扇开以免互相遮盖；箭头起止点即质心
RAD = {"anti-PD-1": 0.15, "ENPP1i": 0.45, "Combination": 0.50}
for arm in ["anti-PD-1", "ENPP1i", "Combination"]:
    c1 = cen.loc[arm]
    ax.annotate("", xy=(c1[XC], c1[YC]), xytext=(c0[XC], c0[YC]), zorder=1,
                arrowprops=dict(arrowstyle="-|>", lw=1.0, color=ARM_EDGE[arm], mutation_scale=7,
                                shrinkA=2.5, shrinkB=3.5, connectionstyle=f"arc3,rad={RAD[arm]}"))
# 同臂两文库连线 + 文库点 + 臂质心（小菱形）
for arm in ARMS:
    s = lib[lib["arm"] == arm]
    ax.plot(s[XC], s[YC], color=ARM_EDGE[arm], lw=0.75, ls=(0, (2, 1)), zorder=2)
    ax.scatter(s[XC], s[YC], s=26, c=ARM_COLOR[arm], edgecolors=ARM_EDGE[arm], linewidths=0.75, zorder=4)
    ax.scatter(cen.loc[arm, XC], cen.loc[arm, YC], s=14, marker="D", c="white", edgecolors=ARM_EDGE[arm],
               linewidths=0.75, zorder=6)
# 文库标签（点偏移，单位 pt）
# 8 pt 重出：轴区缩小，M19 标签移到点上方（原下方会压到 x 轴），M8_9 标签右移以避开 “Additive expectation”
OFF = {"M19": (1, 7, "center"), "M96": (-3, -6, "right"), "M2": (-4, -5, "right"), "M6": (-4, -5, "right"),
       "M10": (-4, -6, "right"), "M18": (4, -5, "left"), "M8_9": (10, -3, "left"), "M93_81": (2, 5, "left")}
for l, r in lib.iterrows():
    dx, dy, ha = OFF[l]
    ax.annotate(l, (r[XC], r[YC]), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                fontsize=8, color=DARK, zorder=5)
# 线性加和预期十字 + 指向观测质心的虚线
ax.scatter(exp[XC], exp[YC], s=40, marker="+", c=DARK, linewidths=1.0, zorder=5)
ax.plot([exp[XC], obs[XC]], [exp[YC], obs[YC]], ls=(0, (1.5, 1.2)), lw=0.75, color=DARK, zorder=3)
ax.annotate("Additive\nexpectation", (exp[XC], exp[YC]), xytext=(2, -7), textcoords="offset points",
            ha="left", va="top", fontsize=8, color=DARK, linespacing=1.0)
d_epi, d_t = obs[XC] - exp[XC], obs[YC] - exp[YC]
fig.text(AX_L / FW, 1 - 0.2 / FH, f"αPD-1+Enpp1-In, obs − exp:\nEpi {d_epi:+.1f} pp; T {d_t:+.1f} pp",
         ha="left", va="top", fontsize=8, color=DARK, linespacing=1.1)
# 图例：四臂 + 质心 + 预期
h = arm_handles(ms=4.5)
h += [Line2D([0], [0], marker="D", ls="", mfc="white", mec=GREY, ms=3.2, label="Arm mean"),
      Line2D([0], [0], marker="+", ls="", color=DARK, ms=5, mew=1.0, label="Additive exp.")]
fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 0.0), ncol=2, frameon=False, handletextpad=0.3,
           borderaxespad=0.1, columnspacing=1.0)

save_panel(fig, OUT, "Fig3_c_epi_T_state")

pd.set_option("display.width", 200)
print(lib.round(3).to_string())
print(cen.round(3).to_string())
print("expected", exp.round(3).to_dict())
print("observed", obs.round(3).to_dict())
print("obs-exp", (obs - exp).round(3).to_dict())
# 合并口径 T_cell_CD4_CD8 + CD8_T
lib["T_plus_CD8"] = lib[YC] + lib["CD8_T"]
cm = lib.groupby("arm")["T_plus_CD8"].mean()
e2 = cm["ENPP1i"] + cm["anti-PD-1"] - cm["Control"]
print("merged lib", lib["T_plus_CD8"].round(3).to_dict())
print("merged arm", cm.round(3).to_dict(), "exp", round(e2, 3), "obs-exp", round(cm["Combination"] - e2, 3))
