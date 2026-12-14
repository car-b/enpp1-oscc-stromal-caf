# -*- coding: utf-8 -*-
"""Fig4_c  Enpp1 按 CAF 状态 × 文库：点 = 文库（臂色），竖线 = 文库平衡均值；右侧 Enpp1+ 细胞比例小条 + 检出文库数

数据源（真实结果，只读）：
    结果章节标准化模块/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results/02_composition/
        R04_A007__P06__enpp1_by_library_caf_state.tsv
            列：sample_id, caf_state, n_cells, enpp1_positive_cells, enpp1_mean_log_normalized
        R04_A008__P06__enpp1_state_support.tsv
            列：caf_state, n_cells, eligible_libraries_ge3cells, detected_libraries, detected_eligible_libraries,
                library_balanced_mean_log, enpp1_highest_state
口径：library_balanced_mean_log = 该状态 ≥3 个细胞的文库（eligible）的文库均值再取平均（脚本内复算核对）；
      <3 个细胞的文库画空心点、不进均值；该状态 0 个细胞的文库不画。
      右侧条 = 合并细胞后 Enpp1 > 0 的细胞比例（Σ enpp1_positive_cells / Σ n_cells）。
P13 结论号：Q03（Enpp1 状态定位；描述性，不做检验）
统计单位：文库/混样池（8 个，每臂 2 个）；细胞不作重复。
运行：python scripts/main/Fig4_c_enpp1_by_state_library.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import os
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

OUT = SOP + "/01_主图单图/Fig4"
SRC = OUT + "/source_data"
R04 = MOD + "/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results"
F_A7 = R04 + "/02_composition/R04_A007__P06__enpp1_by_library_caf_state.tsv"
F_A8 = R04 + "/02_composition/R04_A008__P06__enpp1_state_support.tsv"
STATES = ["CAF_S01", "CAF_S02", "CAF_S03", "CAF_S04"]
MIN_CELLS = 3

a7 = pd.read_csv(F_A7, sep="\t")
a8 = pd.read_csv(F_A8, sep="\t").set_index("caf_state").reindex(STATES)
a7["arm"] = a7["sample_id"].map(LIB_ARM)
assert (a7["treatment_label"].map(ARM_KEY) == a7["arm"]).all()

# 复算核对 A008
summ = {}
for st in STATES:
    s = a7[a7["caf_state"] == st]
    el = s[s["n_cells"] >= MIN_CELLS]
    m = el["enpp1_mean_log_normalized"].mean()
    assert abs(m - a8.loc[st, "library_balanced_mean_log"]) < 1e-9
    assert len(el) == a8.loc[st, "eligible_libraries_ge3cells"]
    assert (el["enpp1_positive_cells"] > 0).sum() == a8.loc[st, "detected_eligible_libraries"]
    summ[st] = dict(mean=m, n_elig=len(el), n_det_elig=int((el["enpp1_positive_cells"] > 0).sum()),
                    n_det_any=int((s["enpp1_positive_cells"] > 0).sum()), n_lib_any=int((s["n_cells"] > 0).sum()),
                    pos=int(s["enpp1_positive_cells"].sum()), n=int(s["n_cells"].sum()))
    assert summ[st]["n"] == a8.loc[st, "n_cells"]
summ = pd.DataFrame(summ).T
summ["frac_pos"] = summ["pos"] / summ["n"]
os.makedirs(SRC, exist_ok=True)
a7.to_csv(SRC + "/Fig4_c_library_state_enpp1.tsv", sep="\t", index=False)
summ.to_csv(SRC + "/Fig4_c_state_summary.tsv", sep="\t")

# ── 布局（mm） ───────────────────────────────────────────────────
W, H = 74, 60   # 2026-11-24：8 pt 版（v1 为 74 × 56 @ 7 pt）
fig = plt.figure(figsize=(W * MM, H * MM))
def ax_mm(x, y, w, h, **kw):
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)
RH = 9.2
ny = len(STATES)
X0, Y0 = 7.5, 8.0
wM = 36.0
axM = ax_mm(X0, Y0, wM, ny * RH)
xB0 = X0 + wM + 2.5
wB = 12.5
axB = ax_mm(xB0, Y0, wB, ny * RH, sharey=axM)
ypos = {st: ny - 1 - i for i, st in enumerate(STATES)}
offs = dict(zip(LIB_ORDER, np.linspace(0.31, -0.31, len(LIB_ORDER))))

for ax_, xl in ((axM, (-0.04, 1.08)), (axB, (0, 1.0))):
    ax_.add_patch(Rectangle((xl[0], ypos["CAF_S03"] - 0.5), xl[1] - xl[0], 1, fc=CAF_COLOR["CAF_S03"],
                            alpha=0.10, lw=0, zorder=0))
for k in range(1, ny):
    axM.axhline(k - 0.5, color=LIGHT, lw=0.5, zorder=1)

# 主图：文库点 + 文库平衡均值
for _, r in a7.iterrows():
    if r["n_cells"] <= 0:
        continue
    yy = ypos[r["caf_state"]] + offs[r["sample_id"]]
    full = r["n_cells"] >= MIN_CELLS
    axM.plot(r["enpp1_mean_log_normalized"], yy, marker="o", ls="", ms=3.6, mew=0.7,
             mfc=ARM_COLOR[r["arm"]] if full else "white", mec=ARM_EDGE[r["arm"]], zorder=4)
for st in STATES:
    m = summ.loc[st, "mean"]; yy = ypos[st]
    col = CAF_COLOR["CAF_S03"] if st == "CAF_S03" else DARK
    axM.plot([m, m], [yy - 0.40, yy + 0.40], color=col, lw=1.4, solid_capstyle="butt", zorder=3)
    axM.text(1.07, yy, f"{m:.2f}", ha="right", va="center", fontsize=FONT_PT, color=col,
             fontweight="bold" if st == "CAF_S03" else "normal")
axM.text(1.07, ny - 0.5 + 0.06, "Mean", ha="right", va="bottom", fontsize=FONT_PT, color=DARK)
axM.set_xlim(-0.04, 1.08); axM.set_ylim(-0.5, ny - 0.5)
axM.set_xticks([0, 0.25, 0.5, 0.75]); axM.set_xticklabels(["0", "0.25", "0.50", "0.75"])
axM.spines["right"].set_visible(False); axM.spines["top"].set_visible(False)
axM.spines["left"].set_visible(False)
axM.set_yticks([ypos[s] for s in STATES]); axM.set_yticklabels([s.replace("CAF_", "") for s in STATES])
for t, s in zip(axM.get_yticklabels(), STATES):
    t.set_color(CAF_COLOR[s]); t.set_fontweight("bold")
axM.tick_params(axis="y", length=0, pad=2)
axM.set_xlabel("Enpp1 per library (log-norm.)")
axM.xaxis.set_label_coords((0.375 + 0.04) / 1.12, -0.12)
axM.spines["bottom"].set_bounds(0, 0.75)

# 右：Enpp1+ 细胞比例条 + 检出文库
for st in STATES:
    f = summ.loc[st, "frac_pos"]; yy = ypos[st]
    col = CAF_COLOR["CAF_S03"] if st == "CAF_S03" else NS_COLOR
    axB.barh(yy, f, height=0.5, color=col, lw=0, zorder=3)
    axB.text(f + 0.03, yy + 0.02, f"{int(summ.loc[st, 'pos'])}/{int(summ.loc[st, 'n'])}", ha="left",
             va="center", fontsize=FONT_PT, color=DARK)
    axB.text(1.0 + 0.86, yy, f"{int(summ.loc[st, 'n_det_elig'])}/{int(summ.loc[st, 'n_elig'])}",
             ha="right", va="center", fontsize=FONT_PT, color=DARK, clip_on=False)
axB.text(1.0 + 0.86, ny - 0.5 + 0.06, "Libs+", ha="right", va="bottom", fontsize=FONT_PT, color=DARK, clip_on=False)
axB.set_xlim(0, 1.0)
axB.set_xticks([0, 0.5, 1.0]); axB.set_xticklabels(["0", "50", "100"])
axB.tick_params(axis="y", left=False, labelleft=False)
for sp in ("left", "top", "right"):
    axB.spines[sp].set_visible(False)
axB.set_xlabel("Enpp1+ cells (%)")
axB.xaxis.set_label_coords(0.5, -0.12)

# 图例（顶部两行）
h1 = arm_handles(ms=3.6)
lg1 = fig.legend(handles=h1, ncol=4, loc="lower left", bbox_to_anchor=((X0 - 6.5) / W, (Y0 + ny * RH + 7.4) / H),
                 frameon=False, handletextpad=0.2, columnspacing=0.9, borderaxespad=0)
h2 = [Line2D([0], [0], marker="o", ls="", ms=3.6, mfc="white", mec=GREY, mew=0.7,
             label=f"<{MIN_CELLS} cells (not in mean)"),
      Line2D([0], [0], color=DARK, lw=1.4, label="library-balanced mean")]
lg2 = fig.legend(handles=h2, ncol=2, loc="lower left", bbox_to_anchor=((X0 - 6.5) / W, (Y0 + ny * RH + 3.8) / H),
                 frameon=False, handletextpad=0.3, columnspacing=0.9, borderaxespad=0)

save_panel(fig, OUT, "Fig4_c_enpp1_by_state_library")
pd.set_option("display.width", 200)
print(summ)
piv = a7.pivot(index="sample_id", columns="caf_state", values="enpp1_mean_log_normalized").reindex(LIB_ORDER)
print(piv.round(3))
print("top state per library:", piv.idxmax(axis=1).to_dict())
