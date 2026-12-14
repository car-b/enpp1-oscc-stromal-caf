# -*- coding: utf-8 -*-
"""Fig3_a  四臂小鼠单细胞图谱 UMAP：13 主谱系 + 2x2 四臂分面（灰底全体细胞 + 该臂细胞 + 2D 密度 HDR 等高线）

数据源（真实结果，只读）：
    结果章节标准化模块/Module_R03_小鼠全生态状态重塑/02_results/01_overview/R03_A003__P01__mouse_atlas_umap.tsv.gz
    列：cell_id, UMAP_1, UMAP_2, parent_cell_type, sample_id, treatment_label
P13 结论号：Q01（背景图谱；本面板纯描述，不含检验）
统计单位：细胞仅用于可视化；统计单位为文库/混样池（每臂 2 个）。
运行：python scripts/main/Fig3_a_umap_atlas.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
import matplotlib.patheffects as pe
from scipy.stats import gaussian_kde

OUT = SOP + "/01_主图单图/Fig3"
F_UMAP = MOD + "/Module_R03_小鼠全生态状态重塑/02_results/01_overview/R03_A003__P01__mouse_atlas_umap.tsv.gz"

d = pd.read_csv(F_UMAP, sep="\t", usecols=["cell_id", "UMAP_1", "UMAP_2", "parent_cell_type",
                                            "sample_id", "treatment_label"])
d["arm"] = d["treatment_label"].map(ARM_KEY)
assert d["arm"].notna().all() and len(d) == 46976 and d["parent_cell_type"].nunique() == 13
assert (d["sample_id"].map(LIB_ARM) == d["arm"]).all()   # 文库→臂映射与 figstyle 一致

# 随机打乱绘制顺序，避免某一类型整体压在最上层
d = d.iloc[np.random.default_rng(1).permutation(len(d))].reset_index(drop=True)
x, y = d["UMAP_1"].to_numpy(), d["UMAP_2"].to_numpy()
XL = (-10.55, 8.95)
YL = (-10.45, 8.0)
assert x.min() > XL[0] and x.max() < XL[1] and y.min() > YL[0] and y.max() < YL[1]   # 不裁掉任何细胞
xr, yr = XL[1] - XL[0], YL[1] - YL[0]

# ── 版式（mm，按印刷尺寸）────────────────────────────────────────
# 2026-11-24（8 pt 合规重出）：新 Fig 3B，与 3C 同行；目标原生约 117 × 63 mm（成品 scale ≥ 1.0）。
# 全部文字 8 pt；分面标题两行（臂名 / n · 文库），αPD-1+Enpp1-In 的 “n · 文库” 在 “·” 后换行（第二排标题区相应加高）。
fw = 24.0
fh = fw * yr / xr
title_h, title_h2, fgap = 6.4, 9.3, 4.4   # 上排标题区、下排标题区（容纳三行）、分面列间距
H = title_h + fh + 0.5 + title_h2 + fh
main_w = 58.0
main_h = main_w * yr / xr
x0f = main_w + 2.0
W = x0f + 2 * fw + fgap + 1.5
fig = plt.figure(figsize=(W * MM, H * MM))
def add_ax(l, b, w, h):
    return fig.add_axes([l / W, b / H, w / W, h / H])
ax = add_ax(0, (H - main_h) / 2, main_w, main_h)
pos = {"Control": (x0f, H - title_h - fh), "anti-PD-1": (x0f + fw + fgap, H - title_h - fh),
       "ENPP1i": (x0f, 0.0), "Combination": (x0f + fw + fgap, 0.0)}

def clean(a):
    a.set_xlim(XL); a.set_ylim(YL); a.set_xticks([]); a.set_yticks([])

# ── 主 UMAP ──────────────────────────────────────────────────────
ax.scatter(x, y, s=0.22, c=d["parent_cell_type"].map(CELLTYPE_COLOR).to_numpy(), lw=0, rasterized=True)
clean(ax)
for s in ax.spines.values():
    s.set_visible(False)

# 标签锚点 = 该谱系细胞的 2D KDE 密度峰（落在细胞上的"质心"）；
# 用中位数时，非凸/多团谱系（如 Endothelial 环绕 CAF）的质心会落在别的谱系上。
anchors = {}
for ct, g in d.groupby("parent_cell_type"):
    pts = g[["UMAP_1", "UMAP_2"]].to_numpy().T
    if pts.shape[1] > 3000:
        pts = pts[:, np.random.default_rng(3).choice(pts.shape[1], 3000, replace=False)]
    k = gaussian_kde(pts)
    anchors[ct] = pts[:, int(np.argmax(k(pts)))]
med = pd.DataFrame(anchors, index=["UMAP_1", "UMAP_2"]).T
# 标签位置（UMAP 坐标）；None 表示直接放在质心（中位数）上，其余用引线连到质心。只移动文字，不动数据。
LAB = {   # (标签 x, 标签 y, 文本, 是否画引线)；锚点在大团内部的谱系直接把标签放在团内、不画引线
    "Epithelial_malignant": (-1.2, 3.7, "Malignant epithelial", False),
    "Macrophage_myeloid": (3.7, -2.7, "Macrophage", False),
    "T_cell_CD4_CD8": (-8.4, -4.4, "T cell\n(CD4/CD8)", True),
    "CD8_T": (-5.3, -9.75, "Cycling CD8 T", True),
    "NK": (-0.6, -9.75, "NK", True),
    "Mast": (-1.2, -2.35, "Mast", True),
    "Osteoclast_like_myeloid": (-7.9, -1.55, "Osteoclast-like\nmyeloid", True),
    "B_plasma": (1.45, -8.55, "B/plasma", True),
    "Dendritic": (3.05, -6.3, "Dendritic", True),
    "Neutrophil_myeloid": (7.1, -0.55, "Neutrophil", True),
    "Endothelial": (6.95, 0.4, "Endothelial", True),
    "CAF_fibroblast": (4.5, 5.2, "CAF", True),
    "Perivascular": (6.9, 6.6, "Perivascular", True),
}
halo = [pe.withStroke(linewidth=1.5, foreground="white")]
for ct, (mx, my) in med.iterrows():
    tx, ty, lab, lead = LAB[ct]
    ax.annotate(lab, xy=(mx, my), xytext=(tx, ty), ha="center", va="center", fontsize=8, color=DARK,
                linespacing=1.0, path_effects=halo, zorder=6,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=DARK, shrinkA=1.5, shrinkB=0.5) if lead else None)
# UMAP 方向箭头
# 8 pt 重出：方向箭头移到左上（“8 libraries” 下方空白），避免与底部 “Cycling CD8 T” 标签重叠
ox, oy, L = XL[0] + 0.35, 2.6, 2.3
for dx, dy in ((L, 0), (0, L)):
    ax.annotate("", xy=(ox + dx, oy + dy), xytext=(ox, oy),
                arrowprops=dict(arrowstyle="-|>", lw=0.8, color=DARK, mutation_scale=5, shrinkA=0, shrinkB=0))
ax.text(ox + 0.35, oy + 0.45, "UMAP1", ha="left", va="bottom", fontsize=8)
ax.text(ox + 0.4, oy + L, "UMAP2", ha="left", va="top", fontsize=8)
ax.text(XL[0] + 0.15, YL[1] - 0.15, f"{len(d):,} cells\n8 libraries", ha="left", va="top",
        fontsize=8, color=DARK, linespacing=1.05)

# ── 2×2 四臂分面：灰底全体 + 该臂细胞（臂色）+ HDR 等高线（臂边色）──────
# HDR：对该臂细胞（随机抽 6,000 个）做 2D 高斯 KDE（bw factor 0.12），
# 阈值取该臂细胞处密度的 10% / 50% 分位数 → 分别包住约 90% / 50% 的该臂细胞。
gx = np.linspace(*XL, 180); gy = np.linspace(*YL, 180)
GX, GY = np.meshgrid(gx, gy)
grid = np.vstack([GX.ravel(), GY.ravel()])
stats = {}
for arm in ARMS:
    l, b = pos[arm]
    a = add_ax(l, b, fw, fh)
    sub = d[d["arm"] == arm]
    a.scatter(x, y, s=0.04, c="#E6E6E6", lw=0, rasterized=True)
    a.scatter(sub["UMAP_1"], sub["UMAP_2"], s=0.08, c=ARM_COLOR[arm], lw=0, rasterized=True)
    xy = sub[["UMAP_1", "UMAP_2"]].to_numpy().T
    rs = np.random.default_rng(2).choice(xy.shape[1], size=min(6000, xy.shape[1]), replace=False)
    kde = gaussian_kde(xy[:, rs], bw_method=0.12)
    Z = kde(grid).reshape(GX.shape)
    lv = np.sort(np.quantile(kde(xy[:, rs]), [0.10, 0.50]))
    a.contour(GX, GY, Z, levels=lv, colors=ARM_EDGE[arm], linewidths=0.5)
    clean(a)
    for s in a.spines.values():
        s.set_visible(True); s.set_linewidth(0.5); s.set_color(LIGHT)
    libs = [k for k in LIB_ORDER if LIB_ARM[k] == arm]
    nlib = sub["sample_id"].value_counts()
    wrap = arm == "Combination"            # 该臂 “n · 文库” 过长：在 “·” 后换行（文字不变）
    a.text(0, 1.0 + (6.4 if wrap else 3.4) / fh, ARM_LABEL[arm], transform=a.transAxes, ha="left", va="bottom",
           fontsize=8, fontweight="bold", color=ARM_EDGE[arm])
    a.text(0, 1.0 + 0.5 / fh, f"n={len(sub):,} ·" + ("\n" if wrap else " ") + ", ".join(libs), transform=a.transAxes,
           ha="left", va="bottom", fontsize=8, color=DARK, linespacing=1.1)
    stats[arm] = (len(sub), {k: int(nlib[k]) for k in libs})
# 等高线图例（放在第一张分面右上角留白处）
fig.text((pos["anti-PD-1"][0] + fw + 1.5) / W, (pos["anti-PD-1"][1] + fh + 3.4) / H, "50/90% HDR",
         ha="right", va="bottom", fontsize=8, color=GREY)

save_panel(fig, OUT, "Fig3_a_umap_atlas")
print(stats)
