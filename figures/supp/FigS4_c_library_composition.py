# -*- coding: utf-8 -*-
"""FigS4_c  8 个文库的 CAF 状态组成（100% 堆叠条）+ 顶部每文库 CAF 细胞数

数据源（只读真实结果，结果章节标准化模块/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results/01_overview/）：
    R04_A002__P06__caf_state_cell_metadata.tsv.gz   列：cell_id, sample_id, treatment_label, caf_state（376 行）
    R04_A003__P06__caf_state_counts.tsv             列：caf_state, n_cells（合计核对）
    R04_A004__P06__caf_input_library_counts.tsv     列：sample_id, n_caf_cells（每文库核对）
变换：每文库状态比例 = 该文库某状态细胞数 / 该文库 CAF 细胞数；"All" = 376 个细胞合并。
      格内数字为百分比（仅当比例 ≥ 10% 时标注）。文库按臂排序（figstyle.LIB_ORDER）。
P13 结论号：Q03（CAF_S03 可重复、非单一文库驱动；治疗方向为描述性，每臂 n=2 个文库）。
统计单位：文库/混样池；本面板为描述性组成，不做检验；低 CAF 文库（M19=6、M96=13）照实保留。
输出：02_附图单图/FigS4/FigS4_c_library_composition.{pdf,png} + _values.tsv
"""
import sys, os
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle

R04 = MOD + "/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results/01_overview"
OUT = SOP + "/02_附图单图/FigS4"
NAME = "FigS4_c_library_composition"
STATES = ["CAF_S01", "CAF_S02", "CAF_S03", "CAF_S04"]

meta = pd.read_csv(R04 + "/R04_A002__P06__caf_state_cell_metadata.tsv.gz", sep="\t")
a3 = pd.read_csv(R04 + "/R04_A003__P06__caf_state_counts.tsv", sep="\t").set_index("caf_state")["n_cells"]
a4 = pd.read_csv(R04 + "/R04_A004__P06__caf_input_library_counts.tsv", sep="\t").set_index("sample_id")["n_caf_cells"]
ct = pd.crosstab(meta.sample_id, meta.caf_state).reindex(index=LIB_ORDER, columns=STATES, fill_value=0)
assert (ct.sum(1) == a4.reindex(LIB_ORDER)).all(), "A002 与 A004 每文库细胞数不一致"
assert (ct.sum(0) == a3.reindex(STATES)).all(), "A002 与 A003 状态细胞数不一致"
arm_chk = meta.groupby("sample_id").treatment_label.first().map(ARM_KEY)
assert all(arm_chk[l] == LIB_ARM[l] for l in LIB_ORDER)
frac = ct.div(ct.sum(1), axis=0)
ct_all = ct.sum(0); frac_all = ct_all / ct_all.sum()

out = ct.add_prefix("n_").join(frac.add_prefix("frac_"))
out.insert(0, "arm", [LIB_ARM[l] for l in out.index]); out.insert(1, "n_caf", ct.sum(1))
out.loc["All"] = ["pooled", ct_all.sum()] + list(ct_all) + list(frac_all)
os.makedirs(OUT, exist_ok=True)
out.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t")
print(out.round(3).to_string())

# ════════════════════════ 绘图 ════════════════════════
# 2026-11-24 8 pt 重排：文字 7→8 pt；画布 80×57 → 78.4×50.4（输出 80×52，与 S4b 同行等高）；标题移到左上单行；
#   顶部细胞数轴 9→9 mm、主轴 29.5→21.4 mm；图例列按 8 pt 最长臂名（αPD-1+Enpp1-In）留宽，内容全部收在画布内。
W, H = 78.4, 50.4
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
def axmm(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])

labels = LIB_ORDER + ["All"]
xpos = np.r_[np.arange(8), 8.75]
bw = 0.74
AX_X, AX_W = 9.8, 41.8
ax = axmm(AX_X, 13.6, AX_W, 21.4)
axt = axmm(AX_X, 37.8, AX_W, 8.0)
for i, lab in enumerate(labels):
    f = frac_all if lab == "All" else frac.loc[lab]
    bottom = 0.0
    for s in STATES:
        ax.bar(xpos[i], f[s], bottom=bottom, width=bw, color=CAF_COLOR[s], ec="white", lw=0.5)
        if f[s] >= 0.10:
            ax.text(xpos[i], bottom + f[s] / 2, "%d" % round(100 * f[s]), ha="center", va="center",
                    fontsize=8, color="white" if s in ("CAF_S01", "CAF_S03") else DARK)
        bottom += f[s]
ax.set_xlim(-0.6, xpos[-1] + 0.6); ax.set_ylim(0, 1)
ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "50", "100"])
ax.set_ylabel("CAF state (%)")
ax.set_xticks(xpos); ax.set_xticklabels(labels, rotation=90)
ax.tick_params(axis="x", length=0, pad=2)
ax.spines["bottom"].set_visible(False)

# 顶部：每文库 CAF 细胞数
n = list(ct.sum(1)) + [int(ct_all.sum())]
cols = [ARM_COLOR[LIB_ARM[l]] for l in LIB_ORDER] + [LIGHT]
edges = [ARM_EDGE[LIB_ARM[l]] for l in LIB_ORDER] + [GREY]
axt.bar(xpos[:8], n[:8], width=bw, color=cols[:8], ec=edges[:8], lw=0.6)
for i in range(8):
    axt.text(xpos[i], n[i] + 3, "%d" % n[i], ha="center", va="bottom", fontsize=8)
axt.set_xlim(ax.get_xlim()); axt.set_ylim(0, 140)
axt.set_yticks([0, 100]); axt.set_xticks([])
axt.spines["bottom"].set_visible(True)
axt.set_ylabel("CAF cells", labelpad=2.0)   # 2026-11-24：与主轴 ylabel 对齐（原 4.5 pt 越出画布）
axt.text(xpos[-1], 6, "n = %d" % n[-1], ha="center", va="bottom", fontsize=8)

# 臂色带（紧贴条形下方，x 标签在色带之下）
for arm in ARMS:
    idx = [LIB_ORDER.index(l) for l in LIB_ORDER if LIB_ARM[l] == arm]
    x_a, x_b = xpos[idx[0]] - bw / 2, xpos[idx[-1]] + bw / 2
    ax.add_patch(Rectangle((x_a, -0.075), x_b - x_a, 0.045, fc=ARM_COLOR[arm], ec=ARM_EDGE[arm], lw=0.5,
                           clip_on=False, transform=ax.transData))
ax.tick_params(axis="x", pad=8.5)

# 图例：状态 + 臂
lx = AX_X + AX_W + 2.0
cv.text(lx, 32.0, "CAF state", ha="left", va="bottom", fontsize=8, fontweight="bold")
for k, s in enumerate(STATES):
    yy = 28.7 - k * 3.2
    cv.add_patch(Rectangle((lx, yy), 2.2, 2.2, fc=CAF_COLOR[s], ec="none"))
    cv.text(lx + 3.0, yy + 1.1, s.replace("CAF_", ""), ha="left", va="center", fontsize=8)
cv.text(lx, 15.3, "Arm", ha="left", va="bottom", fontsize=8, fontweight="bold")
for k, arm in enumerate(ARMS):
    yy = 12.0 - k * 3.2
    cv.add_patch(Rectangle((lx, yy), 2.2, 2.2, fc=ARM_COLOR[arm], ec=ARM_EDGE[arm], lw=0.5))
    cv.text(lx + 3.0, yy + 1.1, ARM_LABEL[arm], ha="left", va="center", fontsize=8)
cv.text(AX_X, H - 0.3, "CAF state composition per library", ha="left", va="top", fontsize=8,
        fontweight="bold")

save_panel(fig, OUT, NAME)
