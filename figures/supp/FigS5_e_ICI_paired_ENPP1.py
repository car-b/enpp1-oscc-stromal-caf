# -*- coding: utf-8 -*-
"""FigS5_e  GSE200996（HNSCC 新辅助 ICI，CD45⁺ scRNA）6 名配对患者 pre→post 的 ENPP1：免疫谱系小多图（3 × 2）。

P13 结论号：Q13（树突/髓系可能构成次级 ENPP1 来源并随 ICI 变化——不确定；人源单细胞描述性关联，
            不可替代 CAF 主定位，亦非 ENPP1 抑制实验）。
数据（Module_R07_ICI应答与临床边界/02_results/09_clinical_association/）：
  R07_A018__paired_prepost_ENPP1_deltas.tsv.gz  列 analysis_scope(=primary_cell_type), patient_id, treatment,
      response, cell_type, pre-Tx, post-Tx, post_minus_pre（值 = 患者×谱系 ENPP1 平均表达，
      normalize_total 1e4 + log1p，见 P09 脚本）
  R07_A019__ICI_ENPP1_paired_direction_summary.tsv  列 cell_type, n_paired_patients, median_post_minus_pre,
      patients_increased, patients_decreased（脚本内由 A018 重算并断言一致）
统计单位：患者（n = 6 配对）。描述性，不做检验、不加星号。
编码：线色 = 作者应答分组（High/Medium/Low）；点形 = 治疗（Combo 圆 / Mono 三角）；
      每格角标 ↓下降 / ↑上升 / = 不变 患者数与中位 Δ；Mast 6/6 患者 pre 与 post 均为 0 →
      空集编码（浅灰斜纹 + "∅ valid"）。仅画 primary_cell_type 层（作者细分状态层见 README）。
版面（雕琢 2026-10-28）：87 × 52 mm，与 S5b 同行；6 个谱系 3 × 2 小多图，Pre/Post 刻度标签只在下排，
      图例两行置底。2026-11-24 8 pt 重排为整行 177 × 39.6 mm 的 1 × 6 小多图（见版面段注释）。
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts/supp")
from figS5_common import *  # noqa
import numpy as np
import pandas as pd
import matplotlib as mpl
from matplotlib.ticker import MaxNLocator

NAME = "FigS5_e_ICI_paired_ENPP1"
d = pd.read_csv(R07 + "/R07_A018__paired_prepost_ENPP1_deltas.tsv.gz", sep="\t")
sm = pd.read_csv(R07 + "/R07_A019__ICI_ENPP1_paired_direction_summary.tsv", sep="\t").set_index("cell_type")
p = d[d.analysis_scope == "primary_cell_type"].copy()
assert p.patient_id.nunique() == 6 and len(p) == 36
# 由 A018 重算 A019 并断言
for ct, g in p.groupby("cell_type"):
    assert len(g) == sm.loc[ct, "n_paired_patients"]
    assert np.isclose(g.post_minus_pre.median(), sm.loc[ct, "median_post_minus_pre"])
    assert (g.post_minus_pre > 0).sum() == sm.loc[ct, "patients_increased"]
    assert (g.post_minus_pre < 0).sum() == sm.loc[ct, "patients_decreased"]

ORDER = ["Myeloid", "NK cell", "T cell", "B cell", "Cycling", "Mast"]
CT_COLOR = {"Myeloid": CELLTYPE_COLOR["Macrophage_myeloid"], "NK cell": CELLTYPE_COLOR["NK"],
            "T cell": CELLTYPE_COLOR["T_cell_CD4_CD8"], "B cell": CELLTYPE_COLOR["B_plasma"],
            "Cycling": GREY, "Mast": CELLTYPE_COLOR["Mast"]}
RESP_COLOR = {"High": "#08306B", "Medium": "#3F78B5", "Low": "#8DB4DC"}
TRT_MARK = {"Combo": "o", "Mono": "^"}
pts = p.drop_duplicates("patient_id").set_index("patient_id")[["treatment", "response"]].sort_index()


def fmt_delta(md):
    if md == 0:
        return "0"
    if abs(md) >= 1e-3:
        return f"{md:.2g}".replace("-", "−")
    # 2026-11-24：原为 a×10^e（mathtext 上标指数仅约 5.6 pt），改为等值的两位有效数字小数
    e = int(np.floor(np.log10(abs(md))))
    old = f"{md / 10 ** e:.2g}"
    new = np.format_float_positional(md, precision=2, unique=False, fractional=False, trim="-")
    assert float(new) == float(old) * 10 ** e or abs(float(new) - float(old) * 10 ** e) < 1e-12, (old, new)
    return new.replace("-", "−")


# ── 版面（mm；输出 = W×H + 2×0.8 mm 边 = 177 × 39.6）────────────────────────
# 2026-11-24 8 pt 重排（Frontiers 成品字号 ≥ 8 pt）：全部文字 5.5–7 pt → 8 pt；面板由 87 × 52（3 × 2 小多图，
#   与 S5b 同行）改为整行 177 × 39.6 的 1 × 6 小多图；图例两行移到标题右侧；y 轴标题分三行；
#   每格谱系名左移到刻度标签上方、色条随之延长；Pre/Post 刻度标签每格都标。数据、颜色、文字内容不变
#   （唯一例外：T cell 中位 Δ 原写作 −8.5×10⁻⁵，上标指数仅约 5.6 pt，改为等值小数 −0.000085，见 fmt_delta）。
W, H = 175.4, 38.0
fig = plt.figure(figsize=(W * MM, H * MM))
ov = mm_overlay(fig, W, H)
ov.text(0.0, 0.0, "GSE200996 CD45" + PLUS + " scRNA · 6 paired patients", ha="left", va="top", fontsize=8,
        fontweight="bold")

X0, TICK_W = 9.6, 9.8                 # 第一格起点（左侧留给 y 轴标题）；格内 y 刻度标签宽
SW = (W - X0) / 6                     # 每格宽
PW = SW - TICK_W - 1.2                # 轴宽
TITLE_H, HDR = 7.4, 3.9               # 总标题 + 图例两行高；格头（谱系名 + 计数 + 色条）高
PH = 20.0                             # 轴高
ROW_BOT = 6.5                         # 轴下：Pre/Post + 中位 Δ
top0 = TITLE_H + HDR

for i, ct in enumerate(ORDER):
    c_ = i
    ax = ax_mm(fig, X0 + c_ * SW + TICK_W, top0, PW, PH, W, H)
    g = p[p.cell_type == ct].set_index("patient_id").loc[pts.index]
    allzero = (g["pre-Tx"] == 0).all() and (g["post-Tx"] == 0).all()
    ymax = max(g["pre-Tx"].max(), g["post-Tx"].max())
    top = ymax * 1.15 if ymax > 0 else 1.0
    ax.set_xlim(-0.3, 1.3)
    ax.set_ylim(-0.05 * top, top)
    if allzero:
        empty_cell(ax, -0.3, -0.05 * top, 1.6, 1.05 * top, text="", lw=0)
        ax.text(0.5, 0.56 * top, "ENPP1 = 0 in\nall 6 patients,\npre and post", ha="center", va="center",
                fontsize=8, color=GREY, linespacing=1.05, bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    for k, (pid, r) in enumerate(g.iterrows()):
        info = pts.loc[pid]
        c = RESP_COLOR[info.response]
        jx = (k - 2.5) * 0.035
        ax.plot([0 + jx, 1 + jx], [r["pre-Tx"], r["post-Tx"]], color=c, lw=0.8, zorder=3, alpha=0.95)
        for xx, yy in ((0 + jx, r["pre-Tx"]), (1 + jx, r["post-Tx"])):
            ax.plot(xx, yy, marker=TRT_MARK[info.treatment], ms=2.4, mfc=c, mec="white", mew=0.3, ls="", zorder=4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Pre", "Post"])
    ax.tick_params(axis="x", labelsize=8, length=1.8, pad=1)
    ax.tick_params(axis="y", labelsize=8, length=1.8, pad=0.8)
    ax.yaxis.set_major_locator(MaxNLocator(3, min_n_ticks=2))
    if allzero:
        ax.set_yticks([0])
    ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: "0" if v == 0 else f"{v:g}"))
    # 格头：谱系名（左，伸到刻度标签上方）+ 方向计数（右）+ 谱系色条
    s = sm.loc[ct]
    n_eq = int(s.n_paired_patients - s.patients_increased - s.patients_decreased)
    xl_ = -(TICK_W - 0.6) / PW                       # 格头左端（轴坐标）
    ax.text(xl_, 1.0 + 1.25 / PH, ct, transform=ax.transAxes, ha="left", va="bottom", fontsize=8,
            fontweight="bold")
    ax.text(1.0, 1.0 + 1.25 / PH, f"↓{int(s.patients_decreased)} ↑{int(s.patients_increased)} ={n_eq}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8, color=DARK)
    ax.add_patch(Rectangle((xl_, 1.0 + 0.45 / PH), 1.0 - xl_, 0.55 / PH, transform=ax.transAxes,
                           facecolor=CT_COLOR[ct], lw=0, clip_on=False))
    ax.text(0.5, -(ROW_BOT - 0.15) / PH, f"median Δ {fmt_delta(s.median_post_minus_pre)}", transform=ax.transAxes,
            ha="center", va="baseline", fontsize=8, color=GREY)

# y 轴标题（三行）
ov.text(4.3, top0 + PH / 2, "ENPP1 mean\nexpression\n(log1p CP10k)", rotation=90, ha="center",
        va="center", fontsize=8, linespacing=1.0)

# 图例（两行，标题右侧）
LGX = 78.0
y1, y2 = 1.5, 4.9
legend_row(fig, ov, LGX, y1,
           [dict(kind="title", label="Response", fs=8)] +
           [dict(kind="line", color=RESP_COLOR[r], lw=1.0, label=f"{r} ({', '.join(pts.index[pts.response == r])})")
            for r in ["High", "Medium", "Low"]], gap=2.2, hw=2.6)
legend_row(fig, ov, LGX, y2,
           [dict(kind="title", label="Treatment", fs=8)] +
           [dict(kind="marker", marker=TRT_MARK[t], mfc=DARK, mec="white", ms=3.2, w=1.8,
                 label=f"{t} ({', '.join(pts.index[pts.treatment == t])})") for t in ["Combo", "Mono"]], gap=2.2)

print(sm.to_string())
print(pts.to_string())
pdf, png = save_panel(fig, OUT, NAME)
print(pdf, panel_size_mm(pdf))
