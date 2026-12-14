# -*- coding: utf-8 -*-
"""Fig2_a_design  四臂 2×2 析因设计信息图（只用方块、箭头、文字）。

P13 结论号：设计面板本身不承载结论；为 Q01（组成关联）与 Q09（不支持非加和协同）提供设计背景。
数据（只读真实结果）：
  Module_R02_四臂治疗效应与协同边界/02_results/01_overview/R02_A003__P00__mouse_design_frozen.tsv
    - ENPP1_inhibition × PD1_blockade 编码 → 四臂；
    - include_in_main_inference=True 的 8 个文库/池（每臂 2 个）；
    - pooled_before_capture == "yes_irreversible" 的入组文库标 ‡；
    - include_in_main_inference=False 的文库列为排除。
  肿瘤模型 = tumor_model 列（MOC2_OSCC_from_project_documentation）；10x = R02 模块信息。
不编造剂量、给药时间、小鼠数（冻结设计中 sampling_timepoint / batch / pool_size 均为 NA_not_available）。
"""
import sys
import pandas as pd

sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

F = MOD + "/Module_R02_四臂治疗效应与协同边界/02_results/01_overview/R02_A003__P00__mouse_design_frozen.tsv"
OUT = SOP + "/01_主图单图/Fig2"
NAME = "Fig2_a_design_factorial"

dz = pd.read_csv(F, sep="\t", encoding="utf-8-sig")
dz["include"] = dz["include_in_main_inference"].astype(str).str.lower() == "true"
inc = dz[dz["include"]].copy()
inc["arm"] = inc["treatment_label"].map(ARM_KEY)
# 一致性检查：析因编码 ↔ 臂
code = {("Control"): (0, 0), ("anti-PD-1"): (0, 1), ("ENPP1i"): (1, 0), ("Combination"): (1, 1)}
for _, r in inc.iterrows():
    assert (int(float(r.ENPP1_inhibition)), int(float(r.PD1_blockade))) == code[r.arm], r.library_id
    assert LIB_ARM[r.library_id] == r.arm, r.library_id
libs = {a: [l for l in LIB_ORDER if l in set(inc.loc[inc.arm == a, "library_id"])] for a in ARMS}
pooled = set(inc.loc[inc["pooled_before_capture"] == "yes_irreversible", "library_id"])
excluded = dz.loc[~dz["include"], "library_id"].tolist()
model = inc["tumor_model"].unique()
assert len(model) == 1 and model[0].startswith("MOC2_OSCC")
assert all(len(v) == 2 for v in libs.values())

# ── 画布（mm 坐标）────────────────────────────────────────────────
# 2026-11-24（8 pt 合规重出）：本面板移为新 Fig 3A（单细胞图谱设计面板），改为整行宽矮条带（177 × ≈22 mm）：
#   左 = 标题 + 注释；中 = 2×2 析因网格；右 = 箭头 → 8 个文库（按析因网格同位排成 2×2）。
#   文字内容、文库/排除信息与 v1 完全相同，只改版面；全部文字 8 pt（figstyle 默认）。
W, H = 174.4, 21.0
fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

def box(x, y, w, h, fc, ec, lw=1.0, r=0.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))

def arrow(x0, y0, x1, y1, lw=1.0, col=DARK):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>,head_length=1.6,head_width=0.9",
                                 mutation_scale=1.0, lw=lw, color=col, shrinkA=0, shrinkB=0))

# 左：标题 + 注释
LP = 3.35                              # 行距（mm）
ax.text(0.2, H - 0.2, "MOC2 OSCC, 2×2 factorial design", ha="left", va="top", fontweight="bold")
# 2026-11-25（Codex 组图复核 #15）：删去 "(PC-1)" 别名；设计格对照组名统一用 ARM_LABEL（"Ctrl"）
ax.text(0.2, H - 0.2 - LP, "Enpp1-In = ENPP1 inhibitor", ha="left", va="top", color=DARK)

# 中：2×2 网格
GX, GW, GG = 64.0, 23.4, 0.8          # 网格左端、格宽、格间距
TH, TG = 6.6, 0.8                     # 格高、行间距
Y_BOT = 0.3
rows = [Y_BOT + TH + TG, Y_BOT]       # 上排（Enpp1-In −）、下排（Enpp1-In +）
Y_TOP = rows[0] + TH
cols = [GX, GX + GW + GG]
grid = {(0, 0): "Control", (0, 1): "anti-PD-1", (1, 0): "ENPP1i", (1, 1): "Combination"}
for (e, p), arm in grid.items():
    x, y = cols[p], rows[e]
    box(x, y, GW, TH, ARM_COLOR[arm], ARM_EDGE[arm], lw=1.0)
    ax.text(x + GW / 2, y + TH / 2, ARM_LABEL[arm],
            ha="center", va="center", fontweight="bold", color=DARK)

# 列因子：anti-PD-1（→）
xa0, xa1 = cols[0] + GW / 2, cols[1] + GW / 2
ya = Y_TOP + 4.5
arrow(xa0, ya, xa1 + 5.0, ya)
ax.text(xa0 - 1.0, ya, "anti-PD-1", ha="right", va="center")
for p, s in enumerate(["−", "+"]):
    ax.text(cols[p] + GW / 2, Y_TOP + 0.4, s, ha="center", va="bottom", fontweight="bold")
# 行因子：Enpp1-In（↓）
yr0, yr1 = rows[0] + TH / 2, rows[1] + TH / 2
xr = GX - 4.6
arrow(xr, yr0 + 3.0, xr, yr1 - 3.0)
ax.text(xr - 0.7, (yr0 + yr1) / 2, "Enpp1-In", ha="right", va="center", rotation=90)
for e, s in enumerate(["−", "+"]):
    ax.text(GX - 1.0, rows[e] + TH / 2, s, ha="right", va="center", fontweight="bold")

# 右：箭头 → scRNA-seq 文库
CW, CG = 14.2, 0.8
xl0 = W - 0.2 - (2 * CW + CG)          # 文库块左端
ym = (rows[1] + rows[0] + TH) / 2
xg1 = cols[1] + GW
arrow(xg1 + 1.5, ym, xl0 - 1.5, ym)
xm = (xg1 + xl0) / 2
ax.text(xm, ym + 1.1, "Tumor scRNA-seq (10x)", ha="center", va="bottom")
ax.text(xm, ym - 1.1, "8 libraries", ha="center", va="top")

# 文库方块：4 臂 × 2 文库，按析因网格同位排成 2×2
pos_arm = {"Control": (0, 0), "anti-PD-1": (0, 1), "ENPP1i": (1, 0), "Combination": (1, 1)}
for arm in ARMS:
    e, p = pos_arm[arm]
    x, y = xl0 + p * (CW + CG), rows[e]
    box(x, y, CW, TH, ARM_COLOR[arm], ARM_EDGE[arm], lw=0.8, r=0.5)
    for k, lib in enumerate(libs[arm]):
        ax.text(x + CW / 2, y + TH * (0.74 - 0.48 * k), lib + ("‡" if lib in pooled else ""),
                ha="center", va="center", color=DARK)

# 注释（左下，与网格下缘对齐）
notes = ["Unit = library/pool, n = 2 per arm",
         "‡ pooled before capture",
         "Excluded: " + ", ".join(excluded) + " (arm unassigned)"]
for k, t in enumerate(notes):
    ax.text(0.2, Y_BOT + (2 - k) * LP, t, ha="left", va="bottom", color=DARK)

paths = save_panel(fig, OUT, NAME)
print(libs, "pooled:", sorted(pooled), "excluded:", excluded)
print(paths)
