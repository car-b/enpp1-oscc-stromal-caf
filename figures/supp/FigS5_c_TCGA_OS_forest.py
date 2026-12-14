# -*- coding: utf-8 -*-
"""FigS5_c  TCGA-HNSC 总生存：冻结程序中位数二分的 Cox HR 森林（主文相关谱系，分两栏并排）+ 右侧全部 71 个程序的火山概览。

P13 结论号：Q15（不同 CAF 亚状态的预后方向不一致，不能把 ENPP1-high CAF 定义为稳定预后标志物；
            措辞上限 = 观察性次级生存关联）。TCGA-HNSC 不是 ICI 队列。
数据：计算分析结果_严格模板复现版/P10_tcga_hnsc_projection/survival/os_survival_results.tsv
  列 signature_id, signature_family, n_survival_complete, n_depleted, n_enriched, n_median_tie_excluded,
     events_depleted, events_enriched, cox_HR_enriched_vs_depleted, cox_HR_95CI_low, cox_HR_95CI_high,
     cox_p, cox_BH, logrank_p
统计单位：患者（519 名有 OS；每个程序按中位数二分 259 vs 259，1 名中位数并列排除）。HR = enriched vs depleted。
筛选规则（预先指定、不看 P 值）：森林只画主文机制相关的四个谱系——CAF（P06 CAF_S01–S04 + P05 CAF BA_S01–S02）、
  CD8 T（P03 C1–C5/INT + P05 BA_S01–S02）、混合 T（P05 BA_S01–S02）、DC（P03 C1–C5/INT + P05 BA_S01–S03），
  共 25/71 个；全部 71 个在右侧火山图中画出（角标写明）。ENPP1 单基因不在该生存表中（未做单基因 OS）。
编码：BH-FDR（71 个程序内 BH）< 0.05 用谱系/CAF 状态色，其余 NS_COLOR 灰；名义 95% CI。
版面（雕琢 2026-10-28；2026-11-24 8 pt 重排为 177 × 96 mm 单栏森林，见版面段注释）：原 177 × 55 mm 整行；森林分两栏并排（左栏 CAF + CD8 T 14 行，右栏 T + DC 11 行），
  右栏下方放族形状 / 颜色规则图例；火山图保留在最右。
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts/supp")
from figS5_common import *  # noqa
import numpy as np
import pandas as pd
import matplotlib as mpl
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

NAME = "FigS5_c_TCGA_OS_forest"
S = pd.read_csv(RES + "/P10_tcga_hnsc_projection/survival/os_survival_results.tsv", sep="\t")
assert len(S) == 71 and S.signature_id.is_unique
S = S.set_index("signature_id")

GROUPS = [  # (lineage key, title, [signature ids])
    ("CAF_fibroblast", "CAF", ["P06__CAF_S01__positive_markers", "P06__CAF_S02__positive_markers",
                               "P06__CAF_S03__positive_markers", "P06__CAF_S04__positive_markers",
                               "P05__CAF_fibroblast__BA_S01__orthogonal_top50",
                               "P05__CAF_fibroblast__BA_S02__orthogonal_top50"]),
    ("CD8_T", "CD8 T", [f"P03__CD8_T__{c}__positive_top20" for c in ["C1", "C2", "C3", "C4", "C5", "INT"]] +
     [f"P05__CD8_T__BA_S0{i}__orthogonal_top50" for i in (1, 2)]),
    ("T_cell_CD4_CD8", "T", [f"P05__T_cell_CD4_CD8__BA_S0{i}__orthogonal_top50" for i in (1, 2)]),
    ("Dendritic", "DC", [f"P03__Dendritic__{c}__positive_top20" for c in ["C1", "C2", "C3", "C4", "C5", "INT"]] +
     [f"P05__Dendritic__BA_S0{i}__orthogonal_top50" for i in (1, 2, 3)]),
]
COLS = [GROUPS]                          # 2026-11-24：8 pt 下改为单栏（原两栏：CAF + CD8 T | T + DC）
shown = [s for _, _, ss in GROUPS for s in ss]
assert len(shown) == 25 and all(s in S.index for s in shown)
FAM_MARK = {"P03": "o", "P05": "D", "P06": "s"}
XL = (0.5, 2.2)
assert all(XL[0] < S.loc[s, "cox_HR_95CI_low"] and S.loc[s, "cox_HR_95CI_high"] < XL[1] for s in shown)


def label(s):
    fam, lin, code, lab = parse_sig(s)
    if fam == "P05":
        return f"{code} " + P05_LABEL[f"{lin}__{code}"]
    return lab


GAP = 0.5


def col_layout(groups):
    ys, grp_y, y = [], [], 0.0
    for lin, title, ss in groups:
        y0 = y
        for s in ss:
            ys.append((s, y)); y += 1
        grp_y.append((lin, title, y0, y - 1))
        y += GAP
    return ys, grp_y, y - GAP          # 行单位总数


LAYOUT = [col_layout(gs) for gs in COLS]
NU = max(L[2] for L in LAYOUT)

# ── 版面（mm；输出 = W×H + 2×0.8 mm = 177 × 96）────────────────────────
# 2026-11-24 8 pt 重排（Frontiers 成品字号 ≥ 8 pt）：全部文字 5.5–7 pt → 8 pt；177 × 55 → 177 × 96。
#   森林由两栏并排改为单栏（8 pt 行标签 + HR 文字两栏放不下），25 行按 CAF → CD8 T → T → DC 自上而下；
#   副标题移到第二行；火山图与全部图例（BH 谱系、族形状、颜色规则——后者在 "; " 后换行）放在右侧一列。
#   数据、颜色、文字内容不变。
W, H = 175.4, 94.4
fig = plt.figure(figsize=(W * MM, H * MM))
ov = mm_overlay(fig, W, H)
FS_LAB, FS_NUM = 8, 8


def str_w(txt, fs, **kw):
    t = ov.text(0, 0, txt, fontsize=fs, **kw)
    w = text_w(fig, t); t.remove()
    return w


LAB_W = [max(str_w(label(s), FS_LAB) for s, _ in L[0]) + 0.4 for L in LAYOUT]
TX_W = max(str_w(f"{S.loc[s, 'cox_HR_enriched_vs_depleted']:.2f} ({S.loc[s, 'cox_HR_95CI_low']:.2f}–"
                 f"{S.loc[s, 'cox_HR_95CI_high']:.2f})", FS_NUM) for s in shown) + 0.8
BH_W = str_w("0.000", FS_NUM, fontweight="bold") + 0.2
BAND_W, G1, G2, CGAP = 3.0, 0.5, 1.0, 4.0
V_X_W = 55.0                                # 右列：火山图（含 y 轴标题与刻度）+ 图例
FO_W = (W - V_X_W - CGAP - sum(BAND_W + G1 + lw + G2 + TX_W + BH_W for lw in LAB_W))
TOP = 10.4
PITCH = (H - TOP - 8.0) / NU
print("label widths", [round(v, 1) for v in LAB_W], "TX_W", round(TX_W, 1), "FO_W", round(FO_W, 1),
      "PITCH", round(PITCH, 2))

# 标题行（副标题第二行）
t = ov.text(0.0, 0.0, "TCGA-HNSC overall survival · mouse-derived programs", ha="left", va="top", fontsize=8,
            fontweight="bold")
r0 = S.iloc[0]
ev = (S.events_depleted + S.events_enriched)
ov.text(0.0, 3.4,
        f"n = {r0.n_depleted + r0.n_enriched} ({r0.n_depleted} vs {r0.n_enriched}, median split; "
        f"{ev.min()}–{ev.max()} deaths) · forest shows {len(shown)}/{len(S)} programs", ha="left", va="top",
        fontsize=8, color=DARK)

n_bh_shown = 0
x = 0.0
col_x = []
for ci, ((ys, grp_y, nu), lw) in enumerate(zip(LAYOUT, LAB_W)):
    RH = nu * PITCH
    x_band, x_lab = x, x + BAND_W + 0.3
    x_fo = x + BAND_W + G1 + lw
    x_tx = x_fo + FO_W + G2
    col_x.append(x)
    ax_b = ax_mm(fig, x_band, TOP, BAND_W, RH, W, H)
    ax_f = ax_mm(fig, x_fo, TOP, FO_W, RH, W, H)
    for a in (ax_b, ax_f):
        a.set_ylim(nu - 0.5, -0.5)
    ax_b.axis("off"); ax_b.set_xlim(0, 1)
    yrow = lambda yy: TOP + (yy + 0.5) * PITCH          # 行中线（mm）
    for lin, title, y0, y1 in grp_y:
        c = CELLTYPE_COLOR[lin]
        ax_b.add_patch(Rectangle((0.05, y0 - 0.44), 0.9, y1 - y0 + 0.88, facecolor=c, lw=0))
        ax_b.text(0.5, (y0 + y1) / 2, title, rotation=90 if len(title) > 1 else 0, ha="center", va="center",
                  fontsize=8,
                  color="white" if lum(mpl.colors.to_rgb(c)) < 0.55 else DARK)
    ax_f.set_xscale("log"); ax_f.set_xlim(*XL)
    ax_f.axvline(1, color=GREY, lw=0.6, ls=(0, (2, 1.5)), zorder=0)
    for s, yy in ys:
        r = S.loc[s]
        fam = parse_sig(s)[0]
        sig = r.cox_BH < 0.05
        n_bh_shown += int(sig)
        col = sig_color(s) if sig else NS_COLOR
        ov.text(x_fo - 0.4, yrow(yy), label(s), ha="right", va="center", fontsize=FS_LAB, color=DARK)
        ax_f.plot([r.cox_HR_95CI_low, r.cox_HR_95CI_high], [yy, yy], color=col, lw=0.9, solid_capstyle="butt",
                  zorder=2)
        ax_f.plot([r.cox_HR_enriched_vs_depleted], [yy], marker=FAM_MARK[fam], ms=2.8 if fam != "P05" else 2.4,
                  mfc=col, mec="white" if sig else GREY, mew=0.3, ls="", zorder=3)
        tc = DARK if sig else GREY
        ov.text(x_tx, yrow(yy), f"{r.cox_HR_enriched_vs_depleted:.2f} ({r.cox_HR_95CI_low:.2f}–"
                                f"{r.cox_HR_95CI_high:.2f})", ha="left", va="center", fontsize=FS_NUM, color=tc)
        ov.text(x_tx + TX_W + BH_W, yrow(yy), f"{r.cox_BH:.3f}", ha="right", va="center", fontsize=FS_NUM,
                color=tc, fontweight="bold" if sig else "normal")
    for sp in ("top", "right", "left"):
        ax_f.spines[sp].set_visible(False)
    ax_f.set_yticks([])
    ax_f.xaxis.set_major_locator(FixedLocator([0.5, 1, 2]))
    ax_f.xaxis.set_major_formatter(FixedFormatter(["0.5", "1", "2"]))
    ax_f.xaxis.set_minor_locator(NullLocator())
    ax_f.tick_params(axis="x", labelsize=8, length=2, pad=1)
    ax_f.set_xlabel("Cox HR, enriched vs depleted", fontsize=8, labelpad=1.2)
    # 列头
    yh = TOP - 0.5
    ov.text(x_fo + 0.2, yh, "← better", ha="left", va="bottom", fontsize=8, color=GREY)
    ov.text(x_fo + FO_W, yh, "worse →", ha="right", va="bottom", fontsize=8, color=GREY)
    ov.text(x_tx, yh, "HR (95% CI)", ha="left", va="bottom", fontsize=8, fontweight="bold")
    ov.text(x_tx + TX_W + BH_W, yh, "BH", ha="right", va="bottom", fontsize=8, fontweight="bold")
    x = x_tx + TX_W + BH_W + CGAP
X_V0 = x                                   # 右列左缘

# ── 右列：全部 71 个程序火山 ─────────────────────────────────────────
VX = X_V0 + 9.0
V_W = W - VX - 0.4
V_TOP, V_H = TOP + 1.4, 38.0
ax_v = ax_mm(fig, VX, V_TOP, V_W, V_H, W, H)
S2 = S.copy()
S2["mlp"] = -np.log10(S2.cox_p)
S2["bh"] = S2.cox_BH < 0.05
for s, r in S2.sort_values("bh").iterrows():
    fam = parse_sig(s)[0]
    if r.bh:
        ax_v.plot(r.cox_HR_enriched_vs_depleted, r.mlp, marker=FAM_MARK[fam], ms=3.4 if fam != "P05" else 2.9,
                  mfc=sig_color(s), mec="white", mew=0.4, ls="", zorder=3)
    else:
        ax_v.plot(r.cox_HR_enriched_vs_depleted, r.mlp, marker=FAM_MARK[fam], ms=2.8 if fam != "P05" else 2.4,
                  mfc=NS_COLOR, mec="white", mew=0.3, ls="", zorder=2, alpha=0.9)
    if s in shown:
        ax_v.plot(r.cox_HR_enriched_vs_depleted, r.mlp, marker=FAM_MARK[fam], ms=4.2 if fam != "P05" else 3.7,
                  mfc="none", mec=DARK, mew=0.45, ls="", zorder=4)
ax_v.set_xscale("log")
ax_v.set_xlim(0.6, 1.8)
ax_v.xaxis.set_major_locator(FixedLocator([0.67, 1, 1.5]))
ax_v.xaxis.set_major_formatter(FixedFormatter(["0.67", "1", "1.5"]))
ax_v.xaxis.set_minor_locator(NullLocator())
ax_v.axvline(1, color=GREY, lw=0.6, ls=(0, (2, 1.5)), zorder=0)
ax_v.axhline(-np.log10(0.05), color=GREY, lw=0.6, ls=(0, (1, 1.5)), zorder=0)
ax_v.text(1.78, -np.log10(0.05) - 0.06, "P = 0.05", ha="right", va="top", fontsize=8, color=GREY)
ax_v.set_ylim(0, S2.mlp.max() * 1.1)
ax_v.set_xlabel("Cox HR", fontsize=8, labelpad=1.0)
ax_v.set_ylabel("−log10 Cox P", fontsize=8, labelpad=1.2)
ax_v.tick_params(labelsize=8, length=2, pad=1)
n_bh = int(S2.bh.sum())
ov.text(W - 0.1, TOP - 0.5, f"All {len(S2)} programs · BH < 0.05: {n_bh}/{len(S2)}", ha="right",
        va="bottom", fontsize=8, fontweight="bold")
# BH<0.05 点的谱系图例（只列实际出现的；两列）
hit = S2[S2.bh]
ent, seen = [], []
for s in hit.sort_values("cox_p").index:
    fam, lin, code, _ = parse_sig(s)
    key = code if fam == "P06" else lin
    if key in seen:
        continue
    seen.append(key)
    nm = f"CAF_{code[-3:]} state" if fam == "P06" else {"Osteoclast_like_myeloid": "OC-like myeloid",
                                                          "Epithelial_malignant": "Malignant epi.",
                                                          "CD8_T": "CD8 T"}.get(lin, CELLTYPE_LABEL[lin])
    cnt = sum(1 for u in hit.index if (parse_sig(u)[2] if parse_sig(u)[0] == "P06" else parse_sig(u)[1]) == key)
    ent.append(dict(kind="marker", marker="o", ms=3.0, mfc=sig_color(s), mec="white", w=1.6, label=f"{nm} ({cnt})"))
ent.sort(key=lambda e: -str_w(e["label"], 8))      # 长标签放第一列，避免右缘越界
ent.append(dict(kind="marker", marker="o", ms=3.6, mfc="none", mec=DARK, mew=0.45, w=1.6, label="in forest"))
LG_X = X_V0 + 0.5
LG_Y0, LG_DY = V_TOP + V_H + 10.6, 3.1
nrow = int(np.ceil(len(ent) / 2))
c2x = LG_X + max(str_w(e["label"], 8) for e in ent[:nrow]) + 1.6 + 0.6 + 2.4
xe_max = 0
for k, e in enumerate(ent):
    cc, rr = divmod(k, nrow)
    xe_max = max(xe_max, legend_row(fig, ov, LG_X if cc == 0 else c2x, LG_Y0 + rr * LG_DY, [e]))
# 族形状与颜色规则（火山图例之下）
yb = LG_Y0 + nrow * LG_DY + 1.2
fam_items = [dict(kind="marker", marker=mk, ms=2.8 if mk != "D" else 2.4, mfc=NS_COLOR, mec=GREY, w=1.6, label=lab)
             for mk, lab in [("o", "Response program"), ("D", "NMF state"), ("s", "CAF state")]]
xe_max = max(xe_max, legend_row(fig, ov, LG_X, yb, fam_items[:2], gap=2.4))
xe_max = max(xe_max, legend_row(fig, ov, LG_X, yb + LG_DY, fam_items[2:], gap=2.4))
tr = ov.text(LG_X, yb + 2 * LG_DY - 1.3, "colour = lineage / CAF state if BH < 0.05;\ngrey = BH ≥ 0.05", ha="left",
             va="top", fontsize=8, color=DARK, linespacing=1.1)
xe_max = max(xe_max, LG_X + text_w(fig, tr))
assert xe_max <= W + 0.05, xe_max

print("BH<0.05 shown:", n_bh_shown, "/", len(shown), "| overall:", n_bh, "/", len(S2))
print(hit.sort_values("cox_p")[["cox_HR_enriched_vs_depleted", "cox_HR_95CI_low", "cox_HR_95CI_high", "cox_p",
                                "cox_BH"]].round(4).to_string())
pdf, png = save_panel(fig, OUT, NAME)
print(pdf, panel_size_mm(pdf))
