# -*- coding: utf-8 -*-
"""Fig3_b  8 文库主谱系组成堆叠柱 + scCODA 后验 log2FC 点矩阵（细胞类型 × C1–C5）

数据源（真实结果，只读）：
    计算分析结果_严格模板复现版/P02_composition/sample_by_main_type_proportions.tsv  （8 文库 × 13 主谱系比例）
    计算分析结果_严格模板复现版/P02_composition/sample_by_main_type_counts.tsv       （文库总细胞数 = 行和）
    计算分析结果_严格模板复现版/P02_composition/composition_direction_summary.tsv   （analysis_level == main_type,
        model_class == scCODA；列 contrast_id, category, posterior_log2_fold_change,
        credible_at_package_default_fdr_0.05, HDI 3%, HDI 97%, Inclusion probability）
    计算分析结果_严格模板复现版/P02_composition/model_run_summary.tsv               （reference_cell_type）
    对比定义：结果章节标准化模块/Module_R02_四臂治疗效应与协同边界/02_results/02_composition/R02_A008__P02__contrast_registry.tsv
P13 结论号：Q01（措辞上限：样本或混样池层组成关联；相对组成 ≠ 绝对浸润）
统计单位：文库/混样池（每臂 2 个）；scCODA 两臂模型，每模型 4 个单位。
运行：python scripts/main/Fig3_b_composition_sccoda.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.colors import TwoSlopeNorm
from matplotlib.cm import ScalarMappable

OUT = SOP + "/01_主图单图/Fig3"
P02 = RES + "/P02_composition"
prop = pd.read_csv(P02 + "/sample_by_main_type_proportions.tsv", sep="\t", index_col=0)
cnt = pd.read_csv(P02 + "/sample_by_main_type_counts.tsv", sep="\t", index_col=0)
summ = pd.read_csv(P02 + "/composition_direction_summary.tsv", sep="\t")
runs = pd.read_csv(P02 + "/model_run_summary.tsv", sep="\t")
reg = pd.read_csv(MOD + "/Module_R02_四臂治疗效应与协同边界/02_results/02_composition/R02_A008__P02__contrast_registry.tsv",
                  sep="\t")

# 谱系顺序（Fig3 全图统一）：自上而下
ORDER = ["Epithelial_malignant", "T_cell_CD4_CD8", "CD8_T", "NK", "B_plasma", "Dendritic",
         "Macrophage_myeloid", "Neutrophil_myeloid", "Osteoclast_like_myeloid", "Mast",
         "CAF_fibroblast", "Endothelial", "Perivascular"]
CONTRASTS = ["C1", "C2", "C3", "C4", "C5"]
GROUP2ARM = {"PC-1/ENPP1 inhibitor": "ENPP1i", "anti-PD-1": "anti-PD-1", "Combination": "Combination",
             "Control": "Control"}

assert set(prop.columns) == set(ORDER) and len(prop) == 8
assert np.allclose(prop.sum(axis=1), 1.0)
ntot = cnt.sum(axis=1)
assert ntot.sum() == 46976
sc = summ[(summ["analysis_level"] == "main_type") & (summ["model_class"] == "scCODA")].copy()
assert len(sc) == 65
sc["credible"] = sc["credible_at_package_default_fdr_0.05"].astype(str).str.lower().eq("true")
assert sc["credible"].sum() == 6
ref_ct = runs[runs["analysis_level"] == "main_type"].set_index("contrast_id")["reference_cell_type"]
reg = reg.set_index("contrast_id")

# ── 版式（mm）────────────────────────────────────────────────────
# 雕琢（2026-10-28）：按组图整行宽度 177 mm × 62 mm 重排（save_panel 为 bbox tight + 0.8 mm 边距，
# 画布 W、H 经迭代使 PDF 实际尺寸落在目标 ±3 mm 内）。
# 2026-11-24（8 pt 合规重出，新 Fig 3D）：全部文字 8 pt；点矩阵行高 2.85→3.25 mm、列宽 9.4→12.2 mm、点位 2.3→2.9 mm（容纳 8 pt 数值、与行标签留距）；
# 列标题由旋转 90° 改为水平多行（Cn / 对比定义，在 “+”/“vs” 处换行，底对齐），压低面板高度；
# 柱顶文库细胞数改为竖排（8 pt 横排会互相重叠），臂色带与臂名相应上移。数据、颜色、点大小编码不变。
W, H = 174.4, 60.0
fig = plt.figure(figsize=(W * MM, H * MM))
def add_ax(l, b, w, h):
    return fig.add_axes([l / W, b / H, w / W, h / H])

# ── 左：堆叠柱 ──────────────────────────────────────────────────
bar_l, bar_w = 9.6, 47.9
bar_b, bar_h = 11.6, 32.0
axb = add_ax(bar_l, bar_b, bar_w, bar_h)
xs, gap = [], 0.45
for i, lib in enumerate(LIB_ORDER):
    xs.append(i + gap * (i // 2))
xs = np.array(xs)
bw = 0.8
stack = ORDER[::-1]   # 自下而上：Perivascular … Epithelial（与右侧点矩阵自上而下顺序一致）
bottom = np.zeros(len(LIB_ORDER))
for ct in stack:
    v = prop.loc[LIB_ORDER, ct].to_numpy() * 100
    axb.bar(xs, v, bottom=bottom, width=bw, color=CELLTYPE_COLOR[ct], edgecolor="white", linewidth=0.25)
    bottom += v
axb.set_xlim(xs[0] - 0.6, xs[-1] + 0.6)
axb.set_ylim(0, 100)
axb.set_yticks([0, 25, 50, 75, 100])
axb.set_ylabel("Proportion of cells (%)")
axb.set_xticks(xs)
axb.set_xticklabels(LIB_ORDER, rotation=90)
axb.tick_params(axis="x", length=0, pad=2)
axb.spines["bottom"].set_visible(False)
U = 100 / bar_h                       # 1 mm 对应的 y 数据单位（%）
# 柱顶：文库总细胞数（竖排）
for xi, lib in zip(xs, LIB_ORDER):
    axb.text(xi, 101.2, f"{int(ntot[lib])}", ha="center", va="bottom", fontsize=8, color=DARK, clip_on=False,
             rotation=90)
# 顶部臂色带 + 臂名
band_y0, band_hh = 101.2 + 7.0 * U, 1.6 * U   # 数据坐标（%），位于轴外、竖排细胞数之上
for arm in ARMS:
    idx = [i for i, l in enumerate(LIB_ORDER) if LIB_ARM[l] == arm]
    x0, x1 = xs[idx[0]] - bw / 2, xs[idx[-1]] + bw / 2
    axb.add_patch(Rectangle((x0, band_y0), x1 - x0, band_hh, facecolor=ARM_COLOR[arm], edgecolor=ARM_EDGE[arm],
                            linewidth=0.5, clip_on=False))
    lab = "αPD-1+\nEnpp1-In" if arm == "Combination" else ARM_LABEL[arm]
    axb.text((x0 + x1) / 2, band_y0 + band_hh + 0.5 * U, lab, ha="center", va="bottom", fontsize=8,
             color=ARM_EDGE[arm], linespacing=1.0, clip_on=False)
axb.text(xs[0] - 0.6, 101.2, "n", ha="right", va="bottom", fontsize=8, color=GREY, clip_on=False,
         fontstyle="italic")

# ── 右：scCODA 点矩阵 ────────────────────────────────────────────
row_h, col_w = 3.25, 12.2
n_r, n_c = len(ORDER), len(CONTRASTS)
lab_w = 32.2
mx_l = bar_l + bar_w + 2.4 + lab_w     # 点矩阵左边界（mm）
mx_b = 0.6
ANCHOR = 2.9                            # 点在格内的 x 位置（距格左缘 mm）；右侧留给可信效应数值
axm = add_ax(mx_l, mx_b, n_c * col_w, n_r * row_h)
axm.set_xlim(0, n_c * col_w)            # 点矩阵轴用 mm 坐标
axm.set_ylim(n_r - 0.5, -0.5)
axm.set_xticks([]); axm.set_yticks([])
for s_ in axm.spines.values():
    s_.set_visible(False)
for r in range(n_r):
    if r % 2 == 0:
        axm.add_patch(Rectangle((0, r - 0.5), n_c * col_w, 1, facecolor="#F4F4F4", edgecolor="none", zorder=0))
# 颜色范围 ±2（T 细胞 C1=2.70、C3=3.46 超出上限，颜色截到端点、色条带三角；精确值写在点右侧）
VMAX = 2.0
norm = TwoSlopeNorm(vmin=-VMAX, vcenter=0, vmax=VMAX)
def size_of(v):   # 可信效应：点面积 ∝ |posterior log2FC|（pt²）
    return 3.0 + 13.0 * abs(v)
def radius_mm(s):  # scatter 面积 s（pt²）→ 半径（mm）
    return np.sqrt(s) / 2 * 25.4 / 72
NS_SIZE = 4.0     # 不可信：scCODA 效应参数 = 0，其 log2FC 仅为闭合（重归一化）位移、同一对比内所有不可信类型取同一值，
                  # 故不按大小编码，统一用固定小号灰色空心圈（数值见 README）
def fmt(v):
    return f"{v:+.2f}".replace("-", "−")
rows_out = []
for j, cid in enumerate(CONTRASTS):
    sub = sc[sc["contrast_id"] == cid].set_index("category")
    xa = j * col_w + ANCHOR
    for i, ct in enumerate(ORDER):
        r = sub.loc[ct]
        lfc = float(r["posterior_log2_fold_change"])
        if ct == ref_ct[cid]:
            axm.text(xa, i, "ref", ha="center", va="center", fontsize=8, color=GREY)
        elif r["credible"]:
            s_ = size_of(lfc)
            axm.scatter(xa, i, s=s_, c=[CMAP_DIV(norm(lfc))], edgecolors=DARK, linewidths=0.5, zorder=3)
            axm.text(xa + max(radius_mm(s_), 0.9) + 0.35, i, fmt(lfc), ha="left", va="center", fontsize=8,
                     color=DARK, zorder=4)
        else:
            axm.scatter(xa, i, s=NS_SIZE, facecolors="none", edgecolors=NS_COLOR, linewidths=0.75, zorder=2)
        rows_out.append((cid, ct, lfc, bool(r["credible"]), r["HDI 3%"], r["HDI 97%"],
                         r["Inclusion probability"], ct == ref_ct[cid]))
# 行标签 + 颜色方块（兼作堆叠柱图例）
for i, ct in enumerate(ORDER):
    yy = mx_b + (n_r - i - 0.5) * row_h
    fig.patches.append(Rectangle(((mx_l - lab_w) / W, (yy - 1.0) / H), 2.0 / W, 2.0 / H, transform=fig.transFigure,
                                 facecolor=CELLTYPE_COLOR[ct], edgecolor="none"))
    fig.text((mx_l - lab_w + 2.8) / W, yy / H, CELLTYPE_LABEL[ct], ha="left", va="center", fontsize=8, color=DARK)
# 列标题（水平、居中于列、底对齐）：“Cn target / vs reference”（CONTRAST_LABEL），在 Cn 后、“+” 后与 “vs” 处换行
top_m = mx_b + n_r * row_h
for j, cid in enumerate(CONTRASTS):
    tg, rf = CONTRAST_LABEL[cid].split(" vs ")
    tg_w = tg.replace("+", "+@")
    rf_w = f"vs@{rf}" if rf != "Ctrl" else f"vs {rf}"     # C4/C5：“vs Enpp1-In” 宽于列宽，“vs” 单独成行（C5 同式）
    xx = mx_l + j * col_w + col_w / 2
    fig.text(xx / W, (top_m + 0.5) / H, f"{cid}@{tg_w}@{rf_w}".replace("@", chr(10)), ha="center", va="bottom",
             fontsize=8, color=DARK, linespacing=1.0, multialignment="center")
# 标题（行标签列上方空白）
fig.text((mx_l - lab_w) / W, (H - 0.2) / H, "scCODA, main lineages", ha="left", va="top",
         fontsize=8, fontweight="bold", color=DARK)
fig.text((mx_l - lab_w) / W, (H - 0.2 - 3.4) / H, "n = 2 vs 2 libraries\nper contrast; FDR 0.05",
         ha="left", va="top", fontsize=8, color=DARK, linespacing=1.05)

# ── 图例：颜色条 + 点大小 + 符号说明 ────────────────────────────
lg_l = mx_l + n_c * col_w + 1.6
cb_b, cb_h = 34.6, 16.0
cax = add_ax(lg_l, cb_b, 2.2, cb_h)
cb = fig.colorbar(ScalarMappable(norm=norm, cmap=CMAP_DIV), cax=cax, ticks=[-2, -1, 0, 1, 2], extend="both",
                  extendfrac=0.12)
cb.ax.set_yticklabels(["−2", "−1", "0", "1", "2"])
cb.outline.set_linewidth(0.5)
cb.ax.tick_params(width=0.5, length=1.5, pad=1)
fig.text(lg_l / W, (cb_b + cb_h + 2.4) / H, "Posterior\nlog2FC", ha="left", va="bottom", fontsize=8,
         linespacing=1.0)
# 点大小图例（mm 坐标轴）
sz_w, sz_h = W - lg_l, 31.0
sz_ax = add_ax(lg_l, 0.6, sz_w, sz_h)
sz_ax.set_xlim(0, sz_w); sz_ax.set_ylim(0, sz_h); sz_ax.axis("off")
SX, TX, LP = 2.0, 4.6, 3.25
sz_ax.text(0, sz_h, "|log2FC|", ha="left", va="top", fontsize=8)
for k, v in enumerate([0.5, 1, 2, 3]):
    yy = sz_h - 4.6 - k * LP
    sz_ax.scatter(SX, yy, s=size_of(v), c=LIGHT, edgecolors=DARK, linewidths=0.5)
    sz_ax.text(TX, yy, f"{v:g}", ha="left", va="center", fontsize=8)
y_cr = sz_h - 4.6 - 4 * LP - 0.6
sz_ax.scatter(SX, y_cr, s=size_of(1.0), c=[CMAP_DIV(norm(1.2))], edgecolors=DARK, linewidths=0.5)
sz_ax.text(TX, y_cr, "credible", ha="left", va="center", fontsize=8)
sz_ax.scatter(SX, y_cr - LP, s=NS_SIZE, facecolors="none", edgecolors=NS_COLOR, linewidths=0.75)
sz_ax.text(TX, y_cr - LP, "not credible", ha="left", va="center", fontsize=8)
sz_ax.text(SX, y_cr - 2 * LP, "ref", ha="center", va="center", fontsize=8, color=GREY)
sz_ax.text(TX, y_cr - 2 * LP, "reference", ha="left", va="center", fontsize=8)

pdf, _ = save_panel(fig, OUT, "Fig3_b_composition_sccoda")
print("panel size (mm):", panel_size_mm(pdf), "target 177 x 62")

out = pd.DataFrame(rows_out, columns=["contrast", "cell_type", "posterior_log2FC", "credible", "HDI3", "HDI97",
                                      "inclusion_prob", "is_reference"])
pd.set_option("display.width", 200)
print(out[out.credible].to_string())
print(ref_ct.to_dict())
print((prop.loc[LIB_ORDER] * 100).round(2).to_string())
print(ntot.loc[LIB_ORDER].to_dict())
