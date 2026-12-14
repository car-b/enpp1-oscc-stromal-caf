# -*- coding: utf-8 -*-
"""Fig4_d  治疗拆解（描述性，每臂 2 文库）：
    列 1  各 CAF 状态在 CAF 内比例的臂均值差（C1–C5，百分点）
    列 2  对照：总 CAF 占全部细胞比例的臂均值 log2 比（P02 描述性组成对比）
    列 3  状态内 Enpp1 平均表达（log-normalized）的臂均值差
    列 4  语境：CAF 整体 Enpp1 伪 bulk log2FC ± 95% Wald CI（P03，全部 FDR ≥ 0.99，灰色）
S03 红色突出，其余状态灰色；空心 = 参照臂只有 1 个文库含该状态细胞。
右上角注："S03 decline also with αPD-1 alone (C2)"——C2（αPD-1 vs Ctrl）行的 S03 下降必须保留可见。

数据源（真实结果，只读）：
    结果章节标准化模块/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results/02_composition/
        R04_A010__P06__caf_state_abundance_contrasts_descriptive.tsv   列：caf_state, contrast, mean_a, mean_b, difference, n_a, n_b
        R04_A011__P06__enpp1_state_contrasts_descriptive.tsv           列：同上（metric = enpp1_mean_log_normalized）
    结果章节标准化模块/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results/03_differential/
        R04_A020__P03_P06__p03_caf_enpp1_contrast_context.tsv          列：contrast, log_fc, lfcSE, p_value, adj_p_value
    计算分析结果_严格模板复现版/P02_composition/descriptive_composition_contrasts.tsv
        行：analysis_level = main_type, category = CAF_fibroblast；列：target_mean_proportion, reference_mean_proportion,
        descriptive_proportion_coefficient, descriptive_log2_fold_change（= sample_by_main_type_proportions.tsv 的臂均值）
    计算分析结果_严格模板复现版/P02_composition/composition_direction_summary.tsv（scCODA credible 标记，仅写入 README）
注意：R04_A020 是 Enpp1 表达（伪 bulk），不是丰度，只放在 Enpp1 一侧作语境，不与比例混用。
P13 结论号：Q03（措辞上限：小鼠文库层描述性干预关联；不升级为 ENPP1 酶活性或谱系转化因果）
统计单位：文库/混样池，每臂 n = 2；全部为描述性臂均值差，不加星号。
雕琢（2026-10-28）：按版面目标 177 × 62 mm 重绘（各列放宽、行高 7.2 → 8.3 mm、点放大），新增 C2 角注；数据与数值不变。
运行：python scripts/main/Fig4_d_treatment_decomposition.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import os
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

OUT = SOP + "/01_主图单图/Fig4"
SRC = OUT + "/source_data"
R04 = MOD + "/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results"
F_A10 = R04 + "/02_composition/R04_A010__P06__caf_state_abundance_contrasts_descriptive.tsv"
F_A11 = R04 + "/02_composition/R04_A011__P06__enpp1_state_contrasts_descriptive.tsv"
F_A20 = R04 + "/03_differential/R04_A020__P03_P06__p03_caf_enpp1_contrast_context.tsv"
F_P02 = RES + "/P02_composition/descriptive_composition_contrasts.tsv"
F_P02S = RES + "/P02_composition/composition_direction_summary.tsv"
F_PROP = RES + "/P02_composition/sample_by_main_type_proportions.tsv"
STATES = ["CAF_S01", "CAF_S02", "CAF_S03", "CAF_S04"]
CONTR = ["C1", "C2", "C3", "C4", "C5"]
CDEF = {"C1": ("ENPP1i", "Control"), "C2": ("anti-PD-1", "Control"), "C3": ("Combination", "Control"),
        "C4": ("Combination", "ENPP1i"), "C5": ("Combination", "anti-PD-1")}

a10 = pd.read_csv(F_A10, sep="\t")
a11 = pd.read_csv(F_A11, sep="\t")
a20 = pd.read_csv(F_A20, sep="\t").set_index("contrast").reindex(CONTR)
p02 = pd.read_csv(F_P02, sep="\t")
caf = p02[(p02["analysis_level"] == "main_type") & (p02["category"] == "CAF_fibroblast")].set_index("contrast_id").reindex(CONTR)
p02s = pd.read_csv(F_P02S, sep="\t")
cred = (p02s[(p02s["analysis_level"] == "main_type") & (p02s["category"] == "CAF_fibroblast")]
        .set_index("contrast_id").reindex(CONTR)[["credible_at_package_default_fdr_0.05", "posterior_log2_fold_change"]])

# 核对：P02 总 CAF 臂均值 = sample_by_main_type_proportions.tsv 按臂平均
prop = pd.read_csv(F_PROP, sep="\t").set_index("sample_id")["CAF_fibroblast"]
arm_mean = prop.groupby(prop.index.map(LIB_ARM)).mean()
for c in CONTR:
    t, r = CDEF[c]
    assert abs(arm_mean[t] - caf.loc[c, "target_mean_proportion"]) < 1e-12
    assert abs(arm_mean[r] - caf.loc[c, "reference_mean_proportion"]) < 1e-12
    assert abs(np.log2(arm_mean[t] / arm_mean[r]) - caf.loc[c, "descriptive_log2_fold_change"]) < 1e-9

D_frac = a10.pivot(index="contrast", columns="caf_state", values="difference").reindex(CONTR)[STATES]
D_enp = a11.pivot(index="contrast", columns="caf_state", values="difference").reindex(CONTR)[STATES]
NB_enp = a11.pivot(index="contrast", columns="caf_state", values="n_b").reindex(CONTR)[STATES]
NA_enp = a11.pivot(index="contrast", columns="caf_state", values="n_a").reindex(CONTR)[STATES]
NB_frac = a10.pivot(index="contrast", columns="caf_state", values="n_b").reindex(CONTR)[STATES]
assert (NB_frac == 2).all().all() and (NA_enp == 2).all().all()
ci_lo = a20["log_fc"] - 1.96 * a20["lfcSE"]
ci_hi = a20["log_fc"] + 1.96 * a20["lfcSE"]

os.makedirs(SRC, exist_ok=True)
src = (D_frac.add_prefix("dFrac_").join(D_enp.add_prefix("dEnpp1_")).join(NB_enp.add_prefix("nRef_enpp1_"))
       .join(caf[["target_mean_proportion", "reference_mean_proportion", "descriptive_log2_fold_change"]]
             .add_prefix("totalCAF_"))
       .join(cred.add_prefix("totalCAF_scCODA_"))
       .join(a20[["log_fc", "lfcSE", "p_value", "adj_p_value"]].add_prefix("allCAF_pb_Enpp1_"))
       .assign(allCAF_pb_ci_lo=ci_lo, allCAF_pb_ci_hi=ci_hi))
src.to_csv(SRC + "/Fig4_d_treatment_contrasts.tsv", sep="\t")

# ── 布局（mm） ───────────────────────────────────────────────────
W, H = 185, 66   # 2026-11-24：8 pt 版，列宽收窄以使自然宽 ≤ 176 mm
fig = plt.figure(figsize=(W * MM, H * MM))
def ax_mm(x, y, w, h, **kw):
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)
RH = 8.0
nr = len(CONTR)
X0, Y0 = 20.0, 9.0
hA = nr * RH
wA, wB, wC, wD = 46.5, 21.5, 44.5, 26.5
xA = X0; xB = xA + wA + 3.0; xC = xB + wB + 4.0; xD = xC + wC + 3.0
axA = ax_mm(xA, Y0, wA, hA); axB = ax_mm(xB, Y0, wB, hA, sharey=axA)
axC = ax_mm(xC, Y0, wC, hA, sharey=axA); axD = ax_mm(xD, Y0, wD, hA, sharey=axA)
yrow = {c: nr - 1 - i for i, c in enumerate(CONTR)}            # C1 在最上
SOFF = {"CAF_S01": 0.27, "CAF_S02": 0.09, "CAF_S03": -0.09, "CAF_S04": -0.27}
SMK = {"CAF_S01": "o", "CAF_S02": "s", "CAF_S03": "o", "CAF_S04": "^"}
S3C, S3E = CAF_COLOR["CAF_S03"], "#7A1012"

def base(ax, xlim, title, xlabel, ticks, ticklabels=None):
    ax.set_xlim(*xlim); ax.set_ylim(-0.5, nr - 0.5)
    for k in range(nr):                                      # 行间隔带（交替浅底）
        if k % 2 == 1:
            ax.axhspan(k - 0.5, k + 0.5, color="#F4F4F4", lw=0, zorder=0)
    ax.axhline(1.5, color=GREY, lw=0.5, ls=(0, (2, 2)), zorder=1)    # C1–C3 vs C4–C5 分隔
    ax.axvline(0, color=DARK, lw=0.5, zorder=1)
    ax.set_xticks(ticks)
    if ticklabels is not None:
        ax.set_xticklabels(ticklabels)
    ax.set_xlabel(xlabel)
    ax.set_title(title, fontsize=FONT_PT, pad=2, linespacing=1.1)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False)

def lolli(ax, D, scale, openmask=None, lab_x=None, fmt="{:+.1f}"):
    for c in CONTR:
        for st in STATES:
            v = D.loc[c, st] * scale; yy = yrow[c] + SOFF[st]
            op = openmask is not None and openmask.loc[c, st]
            if st == "CAF_S03":
                ax.plot([0, v], [yy, yy], color=S3C, lw=1.0, solid_capstyle="butt", zorder=3)
                ax.plot(v, yy, marker="o", ls="", ms=4.6, mfc=S3C, mec=S3E, mew=0.5, zorder=5)
                if lab_x is not None:
                    ax.text(lab_x, yy, fmt.format(v).replace("-", "−"), ha="right", va="center", fontsize=FONT_PT,
                            color=S3C, fontweight="bold", zorder=6)
            else:
                ax.plot([0, v], [yy, yy], color=LIGHT, lw=0.6, solid_capstyle="butt", zorder=2)
                ax.plot(v, yy, marker=SMK[st], ls="", ms=3.3, mfc="white" if op else GREY, mec=GREY, mew=0.6,
                        zorder=4)

# 列 1：CAF 内状态比例差（百分点）
base(axA, (-27, 34), "CAF-state share\n(within CAFs)", "Δ percentage points", [-20, 0, 20],
     ["−20", "0", "20"])
lolli(axA, D_frac, 100, lab_x=33.5, fmt="{:+.1f}")
axA.spines["bottom"].set_bounds(-20, 20)
axA.set_yticks([yrow[c] for c in CONTR])
axA.set_yticklabels([f"{ARM_LABEL[CDEF[c][0]]}\nvs {ARM_LABEL[CDEF[c][1]]} ({c})" for c in CONTR],
                    linespacing=1.05)
axA.tick_params(axis="y", left=False, pad=2)

# 列 2：总 CAF 占全部细胞比例（臂均值 log2 比）
base(axB, (0, 3.6), "Total CAF\n(of all cells)", "log2 ratio", [0, 1, 2])
for c in CONTR:
    v = caf.loc[c, "descriptive_log2_fold_change"]; yy = yrow[c]
    axB.barh(yy, v, height=0.40, color=CELLTYPE_COLOR["CAF_fibroblast"], lw=0, zorder=3)
    axB.text(v + 0.10, yy, f"×{2 ** v:.1f}", ha="left", va="center", fontsize=FONT_PT, color=DARK)
axB.spines["bottom"].set_bounds(0, 2)
axB.tick_params(axis="y", labelleft=False)

# 列 3：状态内 Enpp1 差
openm = NB_enp < 2
base(axC, (-0.42, 0.37), "Enpp1 expression\n(within state)", "Δ mean log-norm.", [-0.4, -0.2, 0, 0.2],
     ["−0.4", "−0.2", "0", "0.2"])
lolli(axC, D_enp, 1.0, openmask=openm, lab_x=0.365, fmt="{:+.2f}")
axC.spines["bottom"].set_bounds(-0.4, 0.2)
axC.tick_params(axis="y", labelleft=False)

# 列 4：CAF 整体 Enpp1 伪 bulk（语境）
base(axD, (-1.85, 0.85), "All-CAF Enpp1\n(FDR ≥ 0.99)", "log2FC ± 95% CI", [-1, 0], ["−1", "0"])
axD.spines["bottom"].set_bounds(-1.5, 0.5)
for c in CONTR:
    yy = yrow[c]
    axD.plot([ci_lo[c], ci_hi[c]], [yy, yy], color=NS_COLOR, lw=1.0, solid_capstyle="butt", zorder=3)
    axD.plot(a20.loc[c, "log_fc"], yy, marker="o", ls="", ms=3.8, mfc=NS_COLOR, mec=GREY, mew=0.5, zorder=4)
axD.tick_params(axis="y", labelleft=False)

# 顶部图例
hs = [Line2D([0], [0], marker="o", ls="-", lw=1.0, color=S3C, ms=4.6, mfc=S3C, mec=S3E, mew=0.5, label="S03"),
      Line2D([0], [0], marker="o", ls="", ms=3.3, mfc=GREY, mec=GREY, label="S01"),
      Line2D([0], [0], marker="s", ls="", ms=3.3, mfc=GREY, mec=GREY, label="S02"),
      Line2D([0], [0], marker="^", ls="", ms=3.3, mfc=GREY, mec=GREY, label="S04"),
      Line2D([0], [0], marker="o", ls="", ms=3.3, mfc="white", mec=GREY, mew=0.6, label="reference arm: 1 library"),
      ]
yLg = Y0 + hA + 7.4
fig.legend(handles=hs, ncol=5, loc="lower left", bbox_to_anchor=(xA / W, yLg / H), frameon=False,
           handletextpad=0.3, columnspacing=1.2, borderaxespad=0, handlelength=1.4)
fig.text((X0 - 1.5) / W, (yLg + 0.2) / H, "n = 2 libraries/arm\ndescriptive", ha="right", va="bottom",
         fontsize=FONT_PT, color=GREY, linespacing=1.05)
# 角注：C2（αPD-1 单药 vs Ctrl）同样出现 S03 下降——不是 ENPP1i 特异
fig.text((xD + wD) / W, (yLg + 1.0) / H, "S03 decline also with αPD-1 alone (C2)", ha="right", va="bottom",
         fontsize=FONT_PT, color=S3C, fontstyle="italic")

# matplotlib 的 tight bbox 计算会把轴标签宽度压缩到中心点；最右列标签比轴宽，改成同位置的普通文本以免被裁边
fig.canvas.draw()
lab = axD.xaxis.label
ext = lab.get_window_extent(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
fig.text((ext.x0 + ext.x1) / 2, (ext.y0 + ext.y1) / 2, lab.get_text(), ha="center", va="center", fontsize=FONT_PT)
lab.set_visible(False)

save_panel(fig, OUT, "Fig4_d_treatment_decomposition")
print("size (mm):", panel_size_mm(OUT + "/Fig4_d_treatment_decomposition.pdf"))
pd.set_option("display.width", 220)
print((D_frac * 100).round(1)); print(D_enp.round(3)); print(NB_enp)
print(caf[["target_mean_proportion", "reference_mean_proportion", "descriptive_log2_fold_change"]])
print(cred)
print(pd.DataFrame({"lfc": a20["log_fc"], "lo": ci_lo, "hi": ci_hi, "padj": a20["adj_p_value"]}).round(3))
