# -*- coding: utf-8 -*-
"""Fig6_c  Visium 代表切片五联空间图：CAF_S03 程序得分、desmoplastic 成纤维、C1QC+ 巨噬、CD8+ T、中性粒（同一坐标）。
2026-10-28 雕琢：按版面目标 177 × 48 mm 重绘；新增第 5 幅 C1QC+ macrophage（C2L_02，同一切片）。

P13 结论号：Q05（E017 空间定位）、Q06（E019/E021 选择性组织）。
统计单位：spot 仅为绘图记录（spot 不是重复）；图中 r 为该切片内 spot 级 Pearson（与 A024 一致，描述性）。
数据源（结果章节标准化模块/Module_R06/02_results/07_spatial/）：
  R06_A021__P11__spot_scores_and_abundance__subset.tsv.gz   列 slide_id, spot_id, SIG_070, C2L_11, C2L_02, C2L_05, C2L_26
  R06_A031__P11_derived_coordinates__visium_spatial_coordinates.tsv.gz   列 slide_id, spot_id, spatial_x, spatial_y
  R06_A022（SIG_070 = P06__CAF_S03__positive_markers）；R06_A023（C2L_11 = Desmoplastic fibroblast，
  C2L_02 = C1QC+ macrophage，C2L_05 = CD8+ T-cell，C2L_26 = Neutrophil）；R06_A024（逐切片 r，用于选片与角标）；R06_A020（患者/部位）。
选片规则：8 张切片中 CAF_S03 vs Desmoplastic fibroblast 的切片级 Pearson r 最高者（A024）。
显示变换：每层颜色范围截断到该切片的 1st–99th 百分位（仅影响着色，不影响 r）；y 轴按图像坐标翻转。
比例尺：Visium spot 中心距 100 µm；该切片相邻 spot 中位距离 = 200 px，故 500 µm = 1000 px。
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

R06 = MOD + "/Module_R06_跨物种人源单细胞_bulk_空间验证/02_results/07_spatial"
OUT = SOP + "/01_主图单图/Fig6"
ANCHOR = "P06__CAF_S03__positive_markers"
LAYERS = [  # (列, 标题, A024 target, 色条标签)
    ("SIG_070", "CAF_S03 program", None, "Signature score"),
    ("C2L_11", "Desmoplastic fibroblast", "Desmoplastic fibroblast", "Abundance (c2l)"),
    ("C2L_02", "C1QC+ macrophage", "C1QC+ macrophage", "Abundance (c2l)"),
    ("C2L_05", "CD8+ T cell", "CD8+ T-cell", "Abundance (c2l)"),
    ("C2L_26", "Neutrophil", "Neutrophil", "Abundance (c2l)"),
]


def load():
    a21 = pd.read_csv(R06 + "/R06_A021__P11__spot_scores_and_abundance__subset.tsv.gz", sep="\t")
    a31 = pd.read_csv(R06 + "/R06_A031__P11_derived_coordinates__visium_spatial_coordinates.tsv.gz", sep="\t")
    a22 = pd.read_csv(R06 + "/R06_A022__P11__signature_score_column_map.tsv", sep="\t")
    a23 = pd.read_csv(R06 + "/R06_A023__P11__cell2location_factor_column_map.tsv", sep="\t")
    a24 = pd.read_csv(R06 + "/R06_A024__P11__spotwise_pearson_by_slide.tsv", sep="\t")
    a20 = pd.read_csv(R06 + "/R06_A020__P11__spatial_sample_contract.tsv", sep="\t")
    # 列映射断言
    assert a22.set_index("score_column").loc["SIG_070", "signature_id"] == ANCHOR
    c2l = a23.set_index("abundance_column").factor_name
    for col, _, tgt, _ in LAYERS[1:]:
        assert c2l[col] == tgt, (col, c2l[col])
    s = a24[(a24.anchor == ANCHOR)]
    desmo = s[s.target == "Desmoplastic fibroblast"].sort_values("pearson_r", ascending=False)
    slide = desmo.slide_id.iloc[0]
    d = a21[a21.slide_id == slide].drop(columns=["spatial_x", "spatial_y"]).merge(
        a31[a31.slide_id == slide], on=["slide_id", "spot_id"], how="inner")
    assert len(d) == (a21.slide_id == slide).sum()
    rs = s[s.slide_id == slide].set_index("target").pearson_r
    for col, _, tgt, _ in LAYERS[1:]:   # 副标题 r：A021 逐 spot 重算须与 A024 一致
        assert abs(np.corrcoef(d.SIG_070.values, d[col].values)[0, 1] - rs[tgt]) < 1e-8, (col, rs[tgt])
    meta = a20.set_index("slide_id").loc[slide]
    return d, rs, slide, meta, desmo


def main():
    d, rs, slide, meta, desmo = load()
    x = d.spatial_x.values.astype(float)
    y = d.spatial_y.values.astype(float)
    nn = np.median(cKDTree(np.c_[x, y]).query(np.c_[x, y], k=2)[0][:, 1])   # px / 100 µm
    pad = nn * 0.8
    xl, xh, yl, yh = x.min() - pad, x.max() + pad, y.min() - pad, y.max() + pad
    # 2026-11-24 8 pt 重排：v1 画布 182 × 50 mm → 182 × 55 mm（标题/色条字号 8 pt 需更多上下留白）
    W, H = 182.0, 55.0                       # 画布（mm）；bbox tight 后约 177 × 53
    fig = plt.figure(figsize=(W * MM, H * MM))
    X0, PITCH, MW = 8.0, 34.55, 30.2          # 地图框（mm）：左缘、间距、宽
    Y0, MH = 10.2, 34.0                       # 地图框底、高（等比例，实际按 y 跨度占满高度）
    CB_Y, CB_H = 6.9, 1.0                     # 色条底、高（mm）
    for k, (col, title, tgt, cbl) in enumerate(LAYERS):
        ax = fig.add_axes([(X0 + k * PITCH) / W, Y0 / H, MW / W, MH / H])
        v = d[col].values.astype(float)
        lo, hi = np.percentile(v, [1, 99])
        o = np.argsort(v)
        ax.set_xlim(xl, xh); ax.set_ylim(yh, yl)
        ax.set_aspect("equal", adjustable="box", anchor="C")
        # spot 直径 ≈ 0.92 × 中心距（按数据→点换算）
        fig.canvas.draw()
        p0 = ax.transData.transform((xl, yl)); p1 = ax.transData.transform((xl + nn, yl))
        dpt = abs(p1[0] - p0[0]) * 72 / fig.dpi
        sc = ax.scatter(x[o], y[o], c=np.clip(v[o], lo, hi), cmap=CMAP_EXPR, vmin=lo, vmax=hi,
                        s=(0.95 * dpt) ** 2, marker="h", lw=0, rasterized=True)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_xticks([]); ax.set_yticks([])
        sub = "" if tgt is None else f"r = {rs[tgt]:.2f} vs CAF_S03"
        ax.set_title(title, fontsize=8, pad=10.5)
        ax.text(0.5, 1.005, sub if sub else "mouse-derived CAF program", transform=ax.transAxes, ha="center",
                va="bottom", fontsize=8, color=(DARK if sub else GREY), fontstyle=("normal" if sub else "italic"))
        # 色条
        pos = ax.get_position()
        cw = pos.width * 0.62
        cax = fig.add_axes([pos.x0 + (pos.width - cw) / 2, CB_Y / H, cw, CB_H / H])
        cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
        cb.outline.set_linewidth(0.5)
        cb.set_ticks([lo, hi])
        cb.set_ticklabels([f"{lo:.2f}", f"{hi:.2f}"])
        cb.ax.tick_params(labelsize=8, length=1.5, width=0.5, pad=1)
        cax.set_xlabel(cbl, fontsize=8, labelpad=1)
        cax.xaxis.set_label_position("bottom")
        if k == 0:
            # 比例尺 500 µm
            xb1 = xh - pad * 0.3; xb0 = xb1 - 5 * nn; yb = yh - pad * 0.25
            ax.plot([xb0, xb1], [yb, yb], color=DARK, lw=1.2, solid_capstyle="butt")
            ax.text((xb0 + xb1) / 2, yb - nn * 0.35, "500 µm", ha="center", va="bottom", fontsize=8)
    site = "invasive front" if "Invasive" in meta.tumor_site else "inner site"
    lab = f"{meta.patient_id} · {slide.split('_')[1]}\n{site} · {len(d)} spots"
    fig.text(3.4 / W, (Y0 + MH / 2) / H, lab, rotation=90, ha="center", va="center", fontsize=8, color=GREY,
             linespacing=1.2)
    print("slide:", slide, "r(desmo) ranking:", desmo[["slide_id", "pearson_r"]].round(3).values.tolist())
    print({t: round(rs[t], 3) for _, _, t, _ in LAYERS if t})
    paths = save_panel(fig, OUT, "Fig6_c_Visium_maps")
    print("size mm:", panel_size_mm(paths[0]))
    return paths


if __name__ == "__main__":
    print(main())
