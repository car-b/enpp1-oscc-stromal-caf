# -*- coding: utf-8 -*-
"""FigS5_b  Visium（GSE181300，2 名患者 × 4 张切片）：ENPP1 单基因的 spot 检出率 vs 冻结 CAF_S03 程序的可评分率，
解释为何空间分析以 CAF_S03 程序而非 ENPP1 单基因为锚点；右侧 1 张代表切片的 ENPP1 检出点图与 CAF_S03 得分图。

P13 结论号：Q05（E017 空间基质定位；以程序为锚）、Q06（选择性组织，见主图 Fig6c/d）。
数据：
  计算分析结果_严格模板复现版/P11_spatial_validation/visium/spot_scores_and_abundance.tsv.gz
      列 slide_id, patient_id, sample_title, tumor_site, spot_id, ENPP1_raw_UMI, ENPP1_measured, SIG_070
  P11_spatial_validation/visium/signature_coverage_by_slide.tsv
      列 slide_id, signature_id(=P06__CAF_S03__positive_markers), frozen_genes, observed_genes, coverage_fraction
  P11_spatial_validation/visium/signature_score_column_map.tsv（SIG_070 = P06__CAF_S03__positive_markers，断言）
  P11_spatial_validation/interpretation/P11_biological_findings.tsv（B06：187/7317 = 2.56%，脚本内断言一致）
  结果章节标准化模块/Module_R06/02_results/07_spatial/R06_A031__P11_derived_coordinates__visium_spatial_coordinates.tsv.gz
      列 slide_id, spot_id, spatial_x, spatial_y
定义：ENPP1 检出 spot = ENPP1_raw_UMI > 0（分母 = 该切片全部 spot）；ENPP1_measured = False 的 3 张切片
      ENPP1 未保留在作者交集 H5AD 中 → 不可估计（白底 NE），不是生物学 0。
      CAF_S03 可评分 spot = SIG_070 非缺失；同时注记 CAF_S03 基因覆盖（observed/frozen）。
统计单位：spot 只是记录单位（嵌套于切片、患者），本面板为描述性比例，不做检验。
代表切片选择规则（雕琢 2026-10-28 预先指定，单张）：ENPP1 可测的 5 张切片中检出率居中位数者（= UPN1 T07，1.94%）；
      条形图中该切片标签加粗。
显示变换：CAF_S03 得分颜色截断到该切片 1st–99th 百分位；y 轴按图像坐标翻转；比例尺按相邻 spot 中心距 = 100 µm。
版面（雕琢 2026-10-28）：87 × 52 mm，与 S5e 同行；2026-11-24 8 pt 重排为整行 177 × 55.6 mm（见版面段注释）。
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts/supp")
from figS5_common import *  # noqa
import numpy as np
import pandas as pd
import matplotlib as mpl
from scipy.spatial import cKDTree

NAME = "FigS5_b_Visium_ENPP1_sparsity"
P11 = RES + "/P11_spatial_validation"
d = pd.read_csv(P11 + "/visium/spot_scores_and_abundance.tsv.gz", sep="\t",
                usecols=["slide_id", "patient_id", "sample_title", "tumor_site", "spot_id", "ENPP1_raw_UMI",
                         "ENPP1_measured", "SIG_070"])
cmap_ = pd.read_csv(P11 + "/visium/signature_score_column_map.tsv", sep="\t")
assert cmap_.set_index("score_column").loc["SIG_070", "signature_id"] == "P06__CAF_S03__positive_markers"
cov = pd.read_csv(P11 + "/visium/signature_coverage_by_slide.tsv", sep="\t")
cov = cov[cov.signature_id == "P06__CAF_S03__positive_markers"].set_index("slide_id")
fnd = pd.read_csv(P11 + "/interpretation/P11_biological_findings.tsv", sep="\t", header=None)
coords = pd.read_csv(R06 + "/07_spatial/R06_A031__P11_derived_coordinates__visium_spatial_coordinates.tsv.gz",
                     sep="\t")

g = d.groupby("slide_id").agg(patient=("patient_id", "first"), title=("sample_title", "first"),
                              site=("tumor_site", "first"), n=("spot_id", "size"),
                              measured=("ENPP1_measured", "all"), any_meas=("ENPP1_measured", "any"),
                              det=("ENPP1_raw_UMI", lambda x: int((x > 0).sum())),
                              scorable=("SIG_070", lambda x: int(x.notna().sum())))
assert (g.measured == g.any_meas).all()          # 切片内一致
g["det_frac"] = np.where(g.measured, g.det / g.n, np.nan)
g["score_frac"] = g.scorable / g.n
g["cov_obs"] = cov.loc[g.index, "observed_genes"]
g["cov_frz"] = cov.loc[g.index, "frozen_genes"]
g["cov_frac"] = cov.loc[g.index, "coverage_fraction"]
pooled_n = int(g.loc[g.measured, "n"].sum()); pooled_det = int(g.loc[g.measured, "det"].sum())
assert (pooled_det, pooled_n) == (187, 7317)
assert fnd.apply(lambda r: r.astype(str).str.contains("187/7317").any(), axis=1).any()
g = g.sort_values(["patient", "title"], key=lambda s: s.map(lambda v: (len(v), v)) if s.name == "title" else s)
order = list(g.index)
short = {sid: g.loc[sid, "title"].replace("HNSCC201125", "").replace("P210325", "") for sid in order}
site2 = {sid: "IF" if "Invasive" in g.loc[sid, "site"] else "IS" for sid in order}

# 代表切片：ENPP1 可测切片中检出率居中位数者（5 张 → 第 3 张）
meas = g[g.measured].sort_values("det_frac")
assert len(meas) % 2 == 1
rep = meas.index[len(meas) // 2]

# ── 版面（mm；输出 = W×H + 2×0.8 mm = 177 × 57.6）─────────────────────────
# 2026-11-24 8 pt 重排（Frontiers 成品字号 ≥ 8 pt）：全部文字 5.5–7 pt → 8 pt；面板由 87 × 52（与 S5e 同行）
#   改为整行 177 × 57.6：左 = 每切片成对横条（加宽），中 = 代表切片两张图，右 = 合计注记（按 8 pt 重新断行）。
#   成对横条变细（0.42 → 0.36 行）、ENPP1 注记略上移，避免 8 pt 字压到下方条；CAF_S03 的 "100%" 由条内白字
#   改为条外右侧深色字（8 pt 字高大于条高，白字会被截）。NE 框加高到 0.5 行。
#   数据、颜色、文字内容不变（注记只改换行位置）。
import textwrap
W, H = 175.4, 56.0
fig = plt.figure(figsize=(W * MM, H * MM))
ov = mm_overlay(fig, W, H)
C_ENPP1, C_ENPP1_1, C_S03 = "#3D0A3F", "#A0418F", CAF_COLOR["CAF_S03"]
ov.text(0.0, 0.0, "Visium GSE181300 · ENPP1 vs CAF_S03 program", ha="left", va="top", fontsize=8,
        fontweight="bold")

# 左：每切片成对横条（上 = ENPP1 检出；下 = CAF_S03 可评分）
LX, LW, LTOP = 16.5, 50.0, 9.0
LH = H - LTOP - 7.6
legend_row(fig, ov, 0.4, 5.3, [dict(kind="patch", color=C_ENPP1, w=2.4, h=1.6, label="ENPP1 detected (UMI > 0)"),
                               dict(kind="patch", color=C_S03, w=2.4, h=1.6, label="CAF_S03 scorable")], gap=2.4)
ax = ax_mm(fig, LX, LTOP, LW, LH, W, H)
GAPP = 0.5
ys, y, prev = [], 0.0, None
for sid in order:
    if prev is not None and g.loc[sid, "patient"] != prev:
        y += GAPP
    ys.append(y); y += 1; prev = g.loc[sid, "patient"]
ys = np.array(ys)
NU = ys[-1] + 1
ax.set_ylim(NU - 0.5, -0.5)
ax.set_xlim(0, 100)
bh = 0.36
for sid, yy in zip(order, ys):
    r = g.loc[sid]
    ax.barh(yy + 0.20, 100 * r.score_frac, height=bh, color=C_S03, lw=0, zorder=2)
    ax.text(100 * r.score_frac + 1.5, yy + 0.20, f"{100 * r.score_frac:.0f}%", ha="left", va="center", fontsize=8,
            color=DARK, zorder=3, clip_on=False)
    if r.measured:
        ax.barh(yy - 0.22, 100 * r.det_frac, height=bh, color=C_ENPP1, lw=0, zorder=2)
        ax.text(100 * r.det_frac + 1.5, yy - 0.26, f"{100 * r.det_frac:.2f}% ({r.det}/{r.n:,})", ha="left",
                va="center", fontsize=8, color=DARK)
    else:
        ne_cell(ax, 0.4, yy - 0.26 - 0.25, 12.5, 0.5, text="", lw=0.5)
        ax.text(6.65, yy - 0.26, "NE", ha="center", va="center", fontsize=8, color=GREY)
        ax.text(14.5, yy - 0.26, "ENPP1 not in object", ha="left", va="center", fontsize=8, color=GREY)
ax.set_yticks(ys)
ax.set_yticklabels([f"{short[sid]} · {site2[sid]}" for sid in order], fontsize=8)
for tl, sid in zip(ax.get_yticklabels(), order):
    if sid == rep:
        tl.set_fontweight("bold")
ax.tick_params(axis="y", length=0, pad=1.2)
ax.tick_params(axis="x", labelsize=8, length=1.8, pad=0.8)
ax.set_xticks([0, 50, 100])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Spots per slide (%)", fontsize=8, labelpad=1.0)
bx = ax_mm(fig, 0.3, LTOP, 3.4, LH, W, H)
bx.axis("off"); bx.set_xlim(0, 1); bx.set_ylim(NU - 0.5, -0.5)
for pt in ["UPN1", "UPN2"]:
    yy = ys[[g.loc[s, "patient"] == pt for s in order]]
    bx.plot([0.95, 0.95], [yy.min() - 0.4, yy.max() + 0.4], color=DARK, lw=0.8)
    bx.text(0.4, yy.mean(), pt, rotation=90, ha="center", va="center", fontsize=8, fontweight="bold")

# 中：代表切片
RX = LX + LW + 9.5
MW, MG = 31.0, 3.0
r = g.loc[rep]
sd = d[d.slide_id == rep].merge(coords[coords.slide_id == rep], on=["slide_id", "spot_id"], how="inner")
assert len(sd) == r.n
x = sd.spatial_x.values.astype(float); yv = sd.spatial_y.values.astype(float)
nn = np.median(cKDTree(np.c_[x, yv]).query(np.c_[x, yv], k=2)[0][:, 1])   # px / 100 µm
pad = nn * 0.8
xl, xh, yl, yh = x.min() - pad, x.max() + pad, yv.min() - pad, yv.max() + pad
MH = MW * (yh - yl) / (xh - xl)
site = "invasive front" if "Invasive" in r.site else "inner site"
ov.text(RX + MW + MG / 2, 4.2, f"{r.patient} · {short[rep]} · {site}", ha="center", va="top", fontsize=8,
        fontweight="bold")
MTOP = 13.6
for j in range(2):
    axm = ax_mm(fig, RX + j * (MW + MG), MTOP, MW, MH, W, H)
    axm.patch.set_alpha(0)
    axm.set_xlim(xl, xh); axm.set_ylim(yh, yl)
    axm.set_aspect("equal", adjustable="box", anchor="N")
    fig.canvas.draw()
    p0 = axm.transData.transform((xl, yl)); p1 = axm.transData.transform((xl + nn, yl))
    dpt = abs(p1[0] - p0[0]) * 72 / fig.dpi
    s_sz = (0.95 * dpt) ** 2
    if j == 0:
        umi = sd.ENPP1_raw_UMI.values
        det = umi > 0
        axm.scatter(x[~det], yv[~det], s=s_sz, c=LIGHT, marker="h", lw=0, rasterized=True)
        axm.scatter(x[det], yv[det], s=s_sz * 1.15, c=np.where(umi[det] > 1, C_ENPP1, C_ENPP1_1), marker="h", lw=0,
                    rasterized=True, zorder=3)
        ttl, sub = "ENPP1 UMI > 0", f"{r.det}/{r.n:,} ({100 * r.det_frac:.2f}%)"
    else:
        v = sd.SIG_070.values.astype(float)
        lo, hi = np.percentile(v, [1, 99])
        o = np.argsort(v)
        sc = axm.scatter(x[o], yv[o], s=s_sz, c=np.clip(v[o], lo, hi), cmap=CMAP_EXPR, vmin=lo, vmax=hi,
                         marker="h", lw=0, rasterized=True)
        ttl, sub = "CAF_S03 score", f"{r.scorable / r.n:.0%} scorable"
    for sp in axm.spines.values():
        sp.set_visible(False)
    axm.set_xticks([]); axm.set_yticks([])
    cx = RX + j * (MW + MG) + MW / 2
    ov.text(cx, MTOP - 3.4, ttl, ha="center", va="bottom", fontsize=8)
    ov.text(cx, MTOP - 0.4, sub, ha="center", va="bottom", fontsize=8, color=GREY)
    if j == 0:
        xb0 = xl + pad * 0.2; xb1 = xb0 + 5 * nn; yb = yh - pad * 0.15
        axm.plot([xb0, xb1], [yb, yb], color=DARK, lw=1.0, solid_capstyle="butt", clip_on=False)
        axm.text(xb0, yb - nn * 0.5, "500 µm", ha="left", va="bottom", fontsize=8)
    else:
        cax = ax_mm(fig, RX + MW + MG + MW * 0.12, MTOP + MH + 1.4, MW * 0.76, 1.2, W, H)
        cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
        cb.outline.set_linewidth(0.4)
        cb.set_ticks([lo, hi]); cb.set_ticklabels([f"{lo:.2f}", f"{hi:.2f}"])
        cb.ax.tick_params(labelsize=8, length=1.2, width=0.4, pad=0.8)
# ENPP1 点图图例（ENPP1 图下方；只列该切片出现的 UMI 取值）
umi_present = sorted(set(sd.ENPP1_raw_UMI[sd.ENPP1_raw_UMI > 0].astype(int)))
items = [dict(kind="marker", marker="h", mfc=C_ENPP1_1 if u == 1 else C_ENPP1, ms=4.0, w=1.8, label=f"{u} UMI")
         for u in umi_present] + [dict(kind="marker", marker="h", mfc=LIGHT, ms=4.0, w=1.8, label="0 UMI")]
legend_row(fig, ov, RX + 0.2, MTOP + MH + 2.2, items, gap=2.0)

# 合计（右列；同一段文字按 8 pt 列宽重新断行）
NX0 = RX + 2 * MW + MG + 4.0
note = (f"Pooled ENPP1: {pooled_det}/{pooled_n:,} measured\nspots ({100 * pooled_det / pooled_n:.2f}%); "
        f"{int(g.measured.sum())}/8 slides measured\n"
        f"CAF_S03 genes {g.cov_obs.min()}–{g.cov_obs.max()}/{int(g.cov_frz.iloc[0])} per slide\n"
        f"({g.cov_frac.min():.2f}–{g.cov_frac.max():.2f}); IF/IS = invasive front / inner site")
note = textwrap.fill(note.replace("\n", " "), width=21, break_on_hyphens=False, break_long_words=False)
tn = ov.text(NX0, MTOP - 3.4, note, ha="left", va="top", fontsize=8, color=DARK, linespacing=1.12)
assert NX0 + text_w(fig, tn) <= W + 0.05, text_w(fig, tn)

print(g[["patient", "title", "site", "n", "measured", "det", "det_frac", "scorable", "score_frac", "cov_obs",
         "cov_frz", "cov_frac"]].to_string())
print("pooled:", pooled_det, pooled_n, round(pooled_det / pooled_n, 4), "rep:", rep, "map h mm:", round(MH, 1))
print("UMI value counts (measured):", d.loc[d.ENPP1_raw_UMI > 0, "ENPP1_raw_UMI"].value_counts().to_dict())
pdf, png = save_panel(fig, OUT, NAME)
print(pdf, panel_size_mm(pdf))
