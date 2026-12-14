# -*- coding: utf-8 -*-
"""FigS2_a  每文库 QC：QC 前后细胞数（按剔除原因分段）+ nCount / nFeature / percent_mt 分裂小提琴（上半 QC 前、下半 QC 后）

数据源（真实结果，只读）：
    计算分析结果_严格模板复现版/P01_mouse_qc_annotation/qc_cell_ledger.tsv.gz
        列：cell_id, sample_id, nCount_RNA, nFeature_RNA, percent_mt, qc_pass, qc_reason, analysis_selected
    计算分析结果_严格模板复现版/P01_mouse_qc_annotation/p01_frozen_parameters.tsv   （min_features / max_features / max_percent_mt）
    计算分析结果_严格模板复现版/P01_mouse_qc_annotation/qc_summary_by_sample.tsv     （核对 raw / retained）
    计算分析结果_严格模板复现版/P00_data_contract/mouse_matrix_validation.tsv        （M13_14、M90 原始 barcode 数；
        二者在 P00 永久排除，未进入 QC 账本，只画原始条、灰色 "excluded"）
P13 结论号：无直接结论（数据质量背景；Q01 的上游）；描述性，无检验。
统计单位：文库/混样池（细胞分布仅作 QC 描述）。
运行：python scripts/supp/FigS2_a_qc_per_library.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
from matplotlib.patches import Rectangle, Polygon
from matplotlib.lines import Line2D

OUT = SOP + "/02_附图单图/FigS2"
P01 = RES + "/P01_mouse_qc_annotation"

led = pd.read_csv(P01 + "/qc_cell_ledger.tsv.gz", sep="\t")
par = pd.read_csv(P01 + "/p01_frozen_parameters.tsv", sep="\t").set_index("parameter")["value"]
qsum = pd.read_csv(P01 + "/qc_summary_by_sample.tsv", sep="\t").set_index("sample_id")
mval = pd.read_csv(RES + "/P00_data_contract/mouse_matrix_validation.tsv", sep="\t", encoding="utf-8-sig"
                   ).set_index("sample_id")
MINF, MAXF, MAXMT = float(par["min_features"]), float(par["max_features"]), float(par["max_percent_mt"])
assert (MINF, MAXF, MAXMT) == (500, 6000, 20)

# ── 核对 ─────────────────────────────────────────────────────────
assert len(led) == 71011 and led["qc_pass"].sum() == 46976
assert (led["qc_pass"] == led["analysis_selected"]).all()
assert set(led["sample_id"]) == set(LIB_ORDER)              # 账本中没有 M13_14 / M90
EXCL = [s for s in ["M13_14", "M90"] if s not in set(led["sample_id"])]
cnt = led.groupby(["sample_id", "qc_reason"]).size().unstack(fill_value=0)
raw = led.groupby("sample_id").size()
ret = led[led["qc_pass"]].groupby("sample_id").size()
assert (raw == qsum["raw_cells"]).all() and (ret == qsum["retained_qc"]).all()
# 阈值与账本一致（独立重算 qc_pass）
rec = (led["nFeature_RNA"] >= MINF) & (led["nFeature_RNA"] <= MAXF) & (led["percent_mt"] <= MAXMT)
assert (rec == led["qc_pass"]).all()
raw_excl = {s: int(mval.loc[s, "matrix_n_barcodes"]) for s in EXCL}

REASONS = [("retained", None, "Retained"),
           ("nFeature_RNA<500", "#6E6E6E", "Genes < 500"),
           ("nFeature_RNA<500;percent.mt>20", "#3A3A3A", "Genes < 500 & mt > 20%"),
           ("nFeature_RNA>6000", "#A8A8A8", "Genes > 6,000"),
           ("percent.mt>20", "#D4D4D4", "mt > 20%")]
assert set(cnt.columns) == {r[0] for r in REASONS}

# ── 版式（mm）────────────────────────────────────────────────────
# 2026-11-24 8 pt 重排：全部文字 8 pt；内容宽 175 mm（tight bbox + 0.8 mm 边距 ≈ 176.6 mm，组图整行 scale ≥ 1.0）
W, H = 175, 62.6
fig = plt.figure(figsize=(W * MM, H * MM))
def add_ax(l, b, w, h):
    return fig.add_axes([l / W, b / H, w / W, h / H])
_rend = fig.canvas.get_renderer()
def tw(t, **kw):                                # 文字宽度（mm）
    x = fig.text(0, 0, t, fontsize=8, **kw); w = x.get_window_extent(_rend).width / fig.dpi * 25.4; x.remove()
    return w

ROWS = LIB_ORDER + EXCL
GAP = 0.7                                      # 分析文库与排除文库之间的行距（行单位）
ypos = {s: i for i, s in enumerate(LIB_ORDER)}
for k, s in enumerate(EXCL):
    ypos[s] = len(LIB_ORDER) + GAP + k
nrow = len(LIB_ORDER) + GAP + len(EXCL)
ax_b, ax_h = 12.2, 39.0                        # 数据区底边（下方：刻度 + 两行轴名）/ 高度
ylim = (nrow - 0.5, -0.5)
lab_w = 13.5
bar_l, bar_w = lab_w + 1.0, 44.0
vio_w, vio_gap = 34.6, 3.4
vio_l0 = bar_l + bar_w + 4.4

# ── 行标签（文库名，臂色；排除文库灰色）+ 臂色竖条 ────────────────
axl = add_ax(0, ax_b, lab_w, ax_h)
axl.set_xlim(0, 1); axl.set_ylim(*ylim); axl.axis("off")
for s in ROWS:
    y = ypos[s]
    col = ARM_EDGE[LIB_ARM[s]] if s in LIB_ARM else GREY
    axl.text(0.80, y, s, ha="right", va="center", fontsize=8, color=col)
for arm in ARMS:
    ys = [ypos[s] for s in LIB_ORDER if LIB_ARM[s] == arm]
    axl.add_patch(Rectangle((0.87, min(ys) - 0.42), 0.13, max(ys) - min(ys) + 0.84, facecolor=ARM_COLOR[arm],
                            edgecolor=ARM_EDGE[arm], linewidth=0.5))

# ── 条形：每文库 QC 后保留（臂色段）+ 按剔除原因分段（灰阶），总长 = QC 前 barcode 数 ─────
axb = add_ax(bar_l, ax_b, bar_w, ax_h)
for s in LIB_ORDER:
    y, left = ypos[s], 0.0
    for key, col, _ in REASONS:
        v = cnt.loc[s, key] / 1000
        if v == 0:
            continue
        fc = ARM_COLOR[LIB_ARM[s]] if key == "retained" else col
        ec = ARM_EDGE[LIB_ARM[s]] if key == "retained" else "white"
        axb.barh(y, v, left=left, height=0.72, color=fc, edgecolor=ec, linewidth=0.6 if key == "retained" else 0.3)
        left += v
    axb.text(left + 0.3, y, f"{ret[s]:,} ({100 * ret[s] / raw[s]:.0f}%)", ha="left", va="center",
             fontsize=8, color=DARK)
for s in EXCL:
    y = ypos[s]
    axb.barh(y, raw_excl[s] / 1000, height=0.72, color="white", edgecolor=GREY, linewidth=0.6, hatch="//////")
    axb.text(raw_excl[s] / 2000, y, "excluded", ha="center", va="center", fontsize=8, color=GREY,
             bbox=dict(boxstyle="square,pad=0.08", facecolor="white", edgecolor="none"))
    axb.text(raw_excl[s] / 1000 + 0.3, y, f"{raw_excl[s]:,} raw", ha="left", va="center", fontsize=8, color=GREY)
axb.set_ylim(*ylim)
axb.set_yticks([])
axb.spines["left"].set_visible(False)
axb.set_xlim(0, 24.5)
axb.set_xticks([0, 5, 10, 15, 20])
axb.set_xlabel("Cells per library (×1,000)")
axb.axhline(len(LIB_ORDER) - 0.5 + GAP / 2, color=LIGHT, lw=0.5, ls="-", xmax=0.98)

# ── 分裂小提琴（水平）────────────────────────────────────────────
# 显示变换：nCount、nFeature 用 log10；percent_mt 用 sqrt（0 值可显示）。KDE（Scott 带宽 × 0.12 因子）在变换后的尺度上计算，
# 每个半边按自身最大密度缩放到相同半高（width 缩放），竖线 = 中位数。
def fwd_log(v): return np.log10(v)
def fwd_sqrt(v): return np.sqrt(v)
METRICS = [
    ("nCount_RNA", "UMIs per cell", fwd_log, [1000, 1e4, 1e5], ["1k", "10k", "100k"], []),   # 8 pt：去掉 500 刻度（与 1k 相碰）
    ("nFeature_RNA", "Genes per cell", fwd_log, [100, 500, 1000, 6000], ["100", "500", "1k", "6k"], [MINF, MAXF]),
    ("percent_mt", "Mitochondrial UMIs (%)", fwd_sqrt, [0, 1, 5, 20, 50, 90], ["0", "1", "5", "20", "50", "90"],
     [MAXMT]),
]
HALF = 0.40
med_rows = []
for m, (col, title, f, ticks, tlabs, thr) in enumerate(METRICS):
    ax = add_ax(vio_l0 + m * (vio_w + vio_gap), ax_b, vio_w, ax_h)
    allv = f(led[col].to_numpy(dtype=float))
    lo, hi = allv.min(), allv.max()
    pad = 0.03 * (hi - lo)
    grid = np.linspace(lo - pad, hi + pad, 400)
    for s in LIB_ORDER:
        y = ypos[s]
        arm = LIB_ARM[s]
        sub = led[led["sample_id"] == s]
        for half, mask, fc, sign in (("pre", np.ones(len(sub), bool), "white", -1),
                                     ("post", sub["qc_pass"].to_numpy(), ARM_COLOR[arm], +1)):
            v = f(sub.loc[mask, col].to_numpy(dtype=float))
            k = gaussian_kde(v, bw_method=0.12)
            dens = k(grid)
            dens = dens / dens.max() * HALF
            keep = dens > 0.004
            gx = grid[keep]; gd = dens[keep]
            xy = np.column_stack([np.r_[gx, gx[::-1]], np.r_[y + sign * gd, np.full(len(gx), y)]])
            ax.add_patch(Polygon(xy, closed=True, facecolor=fc, edgecolor=ARM_EDGE[arm], linewidth=0.5, zorder=2))
            md = np.median(v)
            ax.plot([md, md], [y, y + sign * HALF * 0.85], color=DARK, lw=0.8, zorder=3,
                    solid_capstyle="butt")
            med_rows.append((col, s, half, float(np.median(sub.loc[mask, col]))))
    for t in thr:
        ax.vlines(f(t), -0.5, len(LIB_ORDER) - 0.5, color="#B2182B", lw=0.75, ls=(0, (3, 2)), zorder=1)
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_ylim(*ylim)
    ax.set_xticks([f(t) for t in ticks]); ax.set_xticklabels(tlabs)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    for yy in range(len(LIB_ORDER) - 1):
        ax.axhline(yy + 0.5, color="#EFEFEF", lw=0.5, zorder=0)
    ax.set_xlabel(title + ("\n(log scale)" if f is fwd_log else "\n(sqrt scale)"), linespacing=1.0)
    if EXCL:
        ax.text((lo + hi) / 2, (ypos[EXCL[0]] + ypos[EXCL[-1]]) / 2, "not in QC ledger",
                ha="center", va="center", fontsize=8, color=GREY, fontstyle="italic")

# ── 顶部图例（3 行）──────────────────────────────────────────────
hdr_b, hdr_h = ax_b + ax_h + 0.6, 10.8
lg = add_ax(0, hdr_b, W, hdr_h)
lg.set_xlim(0, W); lg.set_ylim(0, hdr_h); lg.axis("off")
R = [9.1, 5.55, 2.0]                   # 三行的 y（mm）
SQ = 2.3
def sq(x, y, fc, ec="none"):
    lg.add_patch(Rectangle((x, y - SQ / 2), SQ, SQ, facecolor=fc, edgecolor=ec, linewidth=0.5))
# 左块：臂色（保留细胞）+ 剔除原因
x = 0.5
for a in ARMS:
    sq(x, R[0], ARM_COLOR[a], ARM_EDGE[a])
    t = lg.text(x + SQ + 0.6, R[0], ARM_LABEL[a], ha="left", va="center", fontsize=8, color=ARM_EDGE[a])
    x += SQ + 0.6 + tw(ARM_LABEL[a]) + 1.2
arm_leg_end = x - 1.2
xc2 = 0.5 + SQ + 0.6 + max(tw("Removed: genes < 500"), tw("genes < 500 & mt > 20%")) + 2.0
for (lab, col), (x0, y0) in zip([("Removed: genes < 500", "#6E6E6E"), ("genes > 6,000", "#A8A8A8"),
                                  ("genes < 500 & mt > 20%", "#3A3A3A"), ("mt > 20%", "#D4D4D4")],
                                 [(0.5, R[1]), (xc2, R[1]), (0.5, R[2]), (xc2, R[2])]):
    sq(x0, y0, col)
    lg.text(x0 + SQ + 0.6, y0, lab, ha="left", va="center", fontsize=8)
# 右块：小提琴说明
xv = vio_l0
def half_glyph(x0, yb, up, fc):
    xs = np.linspace(0, 1, 30)
    hh = 1.25 * np.exp(-((xs - 0.5) ** 2) / 0.05)
    pts = np.column_stack([np.r_[x0 + 4.5 * xs, x0 + 4.5 * xs[::-1]],
                           np.r_[yb + (hh if up else -hh), np.full(30, yb)]])
    lg.add_patch(Polygon(pts, closed=True, facecolor=fc, edgecolor=ARM_EDGE["ENPP1i"], linewidth=0.5))
half_glyph(xv, R[1] - 0.9, True, "white")
half_glyph(xv, R[2] + 0.6, False, ARM_COLOR["ENPP1i"])
lg.text(xv + 5.4, R[1], "upper half: all barcodes (pre-QC)", ha="left", va="center", fontsize=8)
lg.text(xv + 5.4, R[2], "lower half: retained cells (post-QC)", ha="left", va="center", fontsize=8)
xr = xv + 5.4 + max(tw("upper half: all barcodes (pre-QC)"), tw("lower half: retained cells (post-QC)")) + 1.8
lg.plot([xr, xr + 4.5], [R[1], R[1]], color="#B2182B", lw=0.75, ls=(0, (3, 2)))
lg.text(xr + 5.4, R[1], "QC thresholds (genes 500–6,000; mt ≤ 20%)", ha="left", va="center", fontsize=8)
lg.plot([xr + 2.25, xr + 2.25], [R[2] - 1.0, R[2] + 1.0], color=DARK, lw=0.8)
lg.text(xr + 5.4, R[2], "median", ha="left", va="center", fontsize=8)
lg.text(xv, R[0], "Per-cell QC metrics (71,011 barcodes → 46,976 cells)",
        ha="left", va="center", fontsize=8, fontweight="bold")

save_panel(fig, OUT, "FigS2_a_qc_per_library")

# ── 关键数值 ─────────────────────────────────────────────────────
pd.set_option("display.width", 200)
tab = pd.DataFrame({"raw": raw, "retained": ret, "pct": (100 * ret / raw).round(1)}).loc[LIB_ORDER]
print(tab.to_string()); print("excluded raw:", raw_excl)
print(cnt.loc[LIB_ORDER].to_string())
md = pd.DataFrame(med_rows, columns=["metric", "lib", "half", "median"]).pivot_table(
    index=["lib"], columns=["metric", "half"], values="median").loc[LIB_ORDER]
print(md.round(2).to_string())
