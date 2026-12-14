# -*- coding: utf-8 -*-
"""FigS2_b  UMAP 按文库着色 + 按臂着色（样本/批次混合）+ 8 个文库各自的 UMAP 2D 密度小图（列 = 臂，行 = 臂内文库）

数据源（真实结果，只读）：
    结果章节标准化模块/Module_R03_小鼠全生态状态重塑/02_results/01_overview/R03_A003__P01__mouse_atlas_umap.tsv.gz
        列：cell_id, sample_id, treatment_label, parent_cell_type, UMAP_1, UMAP_2
    计算分析结果_严格模板复现版/P01_mouse_qc_annotation/p01_frozen_parameters.tsv（batch_integration = none）
注意：P01 冻结参数 batch_integration = none —— 该 UMAP 是未做批次整合的合并对象（20 PCs），不是"整合 UMAP"。
P13 结论号：无直接结论（Q01 的数据背景）；纯描述，无检验。
统计单位：细胞仅用于可视化；统计单位为文库/混样池（每臂 2 个）。
运行：python scripts/supp/FigS2_b_umap_library_arm.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
from matplotlib.lines import Line2D

OUT = SOP + "/02_附图单图/FigS2"
F_UMAP = MOD + "/Module_R03_小鼠全生态状态重塑/02_results/01_overview/R03_A003__P01__mouse_atlas_umap.tsv.gz"
par = pd.read_csv(RES + "/P01_mouse_qc_annotation/p01_frozen_parameters.tsv", sep="\t").set_index("parameter")["value"]
assert par["batch_integration"] == "none"

d = pd.read_csv(F_UMAP, sep="\t", usecols=["cell_id", "UMAP_1", "UMAP_2", "parent_cell_type", "sample_id",
                                            "treatment_label"])
d["arm"] = d["treatment_label"].map(ARM_KEY)
assert d["arm"].notna().all() and len(d) == 46976
assert (d["sample_id"].map(LIB_ARM) == d["arm"]).all()
assert set(d["sample_id"]) == set(LIB_ORDER)

# 文库色（本图自定义；figstyle 未定义文库色）：每臂两文库取同一色相族的深/浅两档，臂间色相分开
LIB_COLOR = {"M19": "#1F5FA8", "M96": "#5FB4E6",      # Ctrl：蓝
             "M2": "#7B4FB0", "M6": "#C39BE0",        # αPD-1：紫
             "M10": "#C8661A", "M18": "#F6A04D",      # Enpp1-In：橙
             "M8_9": "#5E8A1E", "M93_81": "#B5CF5A"}  # Combination：黄绿

d = d.iloc[np.random.default_rng(1).permutation(len(d))].reset_index(drop=True)
x, y = d["UMAP_1"].to_numpy(), d["UMAP_2"].to_numpy()
XL = (-10.55, 8.95)
YL = (-10.45, 8.0)
assert x.min() > XL[0] and x.max() < XL[1] and y.min() > YL[0] and y.max() < YL[1]
xr, yr = XL[1] - XL[0], YL[1] - YL[0]

# ── 版式（mm）────────────────────────────────────────────────────
# 2026-11-24 8 pt 重排：全部文字 8 pt；内容宽 175.2 mm（tight bbox + 0.8 mm 边距 ≈ 176.8 mm）
uw = 49.3                                    # 标题行 "Coloured by arm" + "no batch integration"（8 pt）需 ≥ 47.7 mm
uh = uw * yr / xr
ub = 0.3
hdr = 10.8                                   # UMAP 上方：标题行 + 两行图例
W, H = 175.2, ub + uh + hdr
fig = plt.figure(figsize=(W * MM, H * MM))
def add_ax(l, b, w, h):
    return fig.add_axes([l / W, b / H, w / W, h / H])
def clean(a, frame=False):
    a.set_xlim(XL); a.set_ylim(YL); a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values():
        s.set_visible(frame)
        if frame:
            s.set_linewidth(0.5); s.set_color(LIGHT)
TITLE_Y = H - 1.7                            # 标题行中线（mm）
LEG_Y = [H - 5.2, H - 8.6]                   # 两行图例中线（mm）
def ftext(xmm, ymm, t, **kw):
    kw.setdefault("fontsize", 8)
    return fig.text(xmm / W, ymm / H, t, **kw)
def fdot(xmm, ymm, fc, ec="none"):
    fig.add_artist(Line2D([xmm / W], [ymm / H], transform=fig.transFigure, marker="o", ls="", ms=3.6,
                            mfc=fc, mec=ec, mew=0.5))
def axes_arrows(a):
    ox, oy, L = XL[0] + 0.3, YL[0] + 0.3, 2.6          # 8 pt：箭头加长，UMAP1 / UMAP2 两行文字不相碰
    for dx, dy in ((L, 0), (0, L)):
        a.annotate("", xy=(ox + dx, oy + dy), xytext=(ox, oy),
                   arrowprops=dict(arrowstyle="-|>", lw=0.8, color=DARK, mutation_scale=5, shrinkA=0, shrinkB=0))
    a.text(ox + 0.35, oy + 0.3, "UMAP1", ha="left", va="bottom", fontsize=8)
    a.text(ox + 0.4, oy + L, "UMAP2", ha="left", va="top", fontsize=8)

# ── 1) 按文库 ────────────────────────────────────────────────────
x1 = 0.0
a1 = add_ax(x1, ub, uw, uh)
a1.scatter(x, y, s=0.2, c=d["sample_id"].map(LIB_COLOR).to_numpy(), lw=0, rasterized=True)
clean(a1)
axes_arrows(a1)
ftext(x1 + 0.5, TITLE_Y, "Coloured by library", ha="left", va="center", fontweight="bold")
ftext(x1 + uw, TITLE_Y, f"{len(d):,} cells", ha="right", va="center", color=GREY)
for k, lib in enumerate(LIB_ORDER):
    xx = x1 + 1.5 + (k % 4) * 11.75
    yy = LEG_Y[k // 4]
    fdot(xx, yy, LIB_COLOR[lib])
    ftext(xx + 1.4, yy, lib, ha="left", va="center")

# ── 2) 按臂 ──────────────────────────────────────────────────────
x2 = uw + 1.5
a2 = add_ax(x2, ub, uw, uh)
a2.scatter(x, y, s=0.2, c=d["arm"].map(ARM_COLOR).to_numpy(), lw=0, rasterized=True)
clean(a2)
ftext(x2 + 0.5, TITLE_Y, "Coloured by arm", ha="left", va="center", fontweight="bold")
ftext(x2 + uw, TITLE_Y, "no batch integration", ha="right", va="center", color=GREY)
for k, arm in enumerate(ARMS):
    xx = x2 + 1.5 + (k % 2) * 17.0
    yy = LEG_Y[k // 2]
    fdot(xx, yy, ARM_COLOR[arm], ARM_EDGE[arm])
    ftext(xx + 1.4, yy, ARM_LABEL[arm], ha="left", va="center")

# ── 3) 每文库 2D 密度（列 = 臂，行 = 臂内两个文库）─────────────────
# 灰底 = 全部细胞；彩色点 = 该文库细胞；等高线 = 该文库细胞 2D 高斯 KDE（bw factor 0.15，最多随机抽 5,000 个细胞）的
# 50% / 90% 最高密度区域（阈值取该文库细胞处密度的 50% / 10% 分位数）。
gx0 = x2 + uw + 2.0
cg = 1.0
mw = (W - gx0 - 3 * cg) / 4                  # ≈ 17.5 mm（"M93_81" + "6,111" 8 pt 共 16.8 mm）
mh = mw * yr / xr
lib_t = 3.2                                  # 每个小图上方的"文库 · n"行高
row_b = [ub + mh + lib_t + 0.6, ub]
gxs = np.linspace(*XL, 150); gys = np.linspace(*YL, 150)
GX, GY = np.meshgrid(gxs, gys)
grid = np.vstack([GX.ravel(), GY.ravel()])
ftext(gx0, TITLE_Y, "Per-library density (50/90% HDR)", ha="left", va="center", fontweight="bold")
dens_stats = {}
for j, arm in enumerate(ARMS):
    libs = [l for l in LIB_ORDER if LIB_ARM[l] == arm]
    xm = gx0 + j * (mw + cg)
    for i, lib in enumerate(libs):
        a = add_ax(xm, row_b[i], mw, mh)
        sub = d[d["sample_id"] == lib]
        a.scatter(x, y, s=0.03, c="#E3E3E3", lw=0, rasterized=True)
        a.scatter(sub["UMAP_1"], sub["UMAP_2"], s=0.06, c=LIB_COLOR[lib], lw=0, rasterized=True)
        xy = sub[["UMAP_1", "UMAP_2"]].to_numpy().T
        rs = np.random.default_rng(2).choice(xy.shape[1], size=min(5000, xy.shape[1]), replace=False)
        k = gaussian_kde(xy[:, rs], bw_method=0.15)
        Z = k(grid).reshape(GX.shape)
        lv = np.sort(np.quantile(k(xy[:, rs]), [0.10, 0.50]))
        a.contour(GX, GY, Z, levels=lv, colors=DARK, linewidths=0.5)
        clean(a, frame=True)
        ftext(xm, row_b[i] + mh + 0.4, lib, ha="left", va="bottom", color=LIB_COLOR[lib], fontweight="bold")
        ftext(xm + mw, row_b[i] + mh + 0.4, f"{len(sub):,}", ha="right", va="bottom", color=DARK)
        dens_stats[lib] = len(sub)
    ftext(xm, row_b[0] + mh + lib_t + 0.4, "αPD-1+\nEnpp1-In" if arm == "Combination" else ARM_LABEL[arm],
          ha="left", va="bottom", fontweight="bold", color=ARM_EDGE[arm], linespacing=1.0)

save_panel(fig, OUT, "FigS2_b_umap_library_arm")
print(dens_stats)
print(d.groupby("arm").size().to_dict())
