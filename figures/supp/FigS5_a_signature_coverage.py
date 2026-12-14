# -*- coding: utf-8 -*-
"""FigS5_a  71 个冻结跨物种签名在 13 个人源数据对象中的基因覆盖率 tile + 人源单细胞队列资格（含基质 vs CD45⁺）。

P13 结论号：Q05（人源定位的前提：签名可在各平台测量）、Q13（GSE200996 仅 CD45⁺，无法估计 CAF 来源 ENPP1）、
            Q08（ICI bulk 队列 GSE159067 为靶向 panel，覆盖低，需按平台覆盖解释）。
数据：
  结果章节标准化模块/Module_R06/02_results/01_overview/R06_A004__P08__signature_coverage_by_platform.tsv
      列 dataset_id, modality, signature_family, signature_id, one_to_one_human_genes, measured_intersection_genes,
         coverage_fraction, coverage_status, method_gate（tile 主体，13 × 71 = 923 格）
  Module_R06/02_results/01_overview/R06_A018__P10__signature_coverage.tsv（TCGA P10 复算：signature_id,
      coverage_fraction）→ 右侧 "Recheck"（与 A004 的最大 |Δ|）
  Module_R07/02_results/09_clinical_association/R07_A013__coverage_recalculation.tsv（ICI bulk 复算）→ 同上
  Module_R06/02_results/10_multiomics/R06_A007__P09__cohort_eligibility.tsv
      列 dataset_id, n_cells, n_patients, annotation_gate, ici_direction_eligible
  计算分析结果_严格模板复现版/P09_human_scrna_localization/combined/patient_celltype_ENPP1.tsv.gz
      列 dataset_id, cell_type, n_cells → 区室组成（Stromal = Fibroblast + Endothelial + myocyte；
      Epithelial = Epithelial + Malignant epithelial；Immune = 其余），总数与 A007 n_cells 断言一致
筛选：无——71 个签名全部画出（按 签名家族 → 来源谱系 → 对比/状态 排列，与源表顺序一致；P06 按状态号排序）。
编码：颜色 = coverage_fraction（实测/冻结人源 1:1 同源基因数）；黑点 = coverage < 0.5；
      白底黑框 = method_gate UNAVAILABLE（0 个基因可测，不可估计 NE）。
      P03 每个谱系内列顺序 C1 Enpp1-In vs Ctrl、C2 αPD-1 vs Ctrl、C3 Combo vs Ctrl、C4 Combo vs Enpp1-In、
      C5 Combo vs αPD-1、INT；P05 每个谱系内 BA_S01…；P06 S01–S04。
版面（雕琢 2026-10-28；2026-11-24 8 pt 重排为 177 × 73 mm，见版面段注释）：原 177 × 55 mm 整行。原下方的"人源单细胞队列资格"表并到 tile 右侧：scRNA 6 行在汇总列之后
      接 患者数 / 细胞数 / 区室组成小条 + stroma % / 注释闸门 / ICI 方向资格；bulk 3 行在同一区域写复算核对
      （Recheck）；spatial 4 行该区域留空。色条、点/NE 图例与区室图例放在汇总列下方。
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts/supp")
from figS5_common import *  # noqa
import numpy as np
import pandas as pd
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap, Normalize

NAME = "FigS5_a_signature_coverage"
A4 = pd.read_csv(R06 + "/01_overview/R06_A004__P08__signature_coverage_by_platform.tsv", sep="\t")
A18 = pd.read_csv(R06 + "/01_overview/R06_A018__P10__signature_coverage.tsv", sep="\t")
A13 = pd.read_csv(R07 + "/R07_A013__coverage_recalculation.tsv", sep="\t")
A7 = pd.read_csv(R06 + "/10_multiomics/R06_A007__P09__cohort_eligibility.tsv", sep="\t")
CT = pd.read_csv(RES + "/P09_human_scrna_localization/combined/patient_celltype_ENPP1.tsv.gz", sep="\t")
assert len(A4) == 923 and A4.groupby("dataset_id").size().eq(71).all()

ROWS = [  # (dataset_id, label, group)
    ("GSE103322", "GSE103322 · Smart-seq2", "scRNA"),
    ("Zenodo10651059_GSE140042_HNSCC_scRNA", "GSE140042 · HNSCC", "scRNA"),
    ("Zenodo10651059_GSE164690_HNSCC_scRNA", "GSE164690 · HNSCC", "scRNA"),
    ("Zenodo10651059_GSE172577_OSCC_scRNA", "GSE172577 · OSCC", "scRNA"),
    ("Zenodo10651059_GSE195832_scRNA", "GSE195832", "scRNA"),
    ("GSE200996", "GSE200996 · CD45" + PLUS + " ICI", "scRNA"),
    ("TCGA-HNSC", "TCGA-HNSC · FPKM-UQ", "bulk"),
    ("GSE218989", "GSE218989 · ICI NSCLC", "bulk"),
    ("GSE159067", "GSE159067 · ICI HTG panel", "bulk"),
    ("Zenodo10651059_GSE181300_spatial", "GSE181300 · Visium", "spatial"),
    ("GSE226134_CK", "GSE226134 · GeoMx CK" + PLUS, "spatial"),
    ("GSE226134_CD45", "GSE226134 · GeoMx CD45" + PLUS, "spatial"),
    ("GSE226134_CD68", "GSE226134 · GeoMx CD68" + PLUS, "spatial"),
]
assert set(r[0] for r in ROWS) == set(A4.dataset_id)

# 列顺序与位置（列单位）
sigs = list(dict.fromkeys(A4.signature_id))
p06 = sorted([s for s in sigs if s.startswith("P06")], key=lambda s: parse_sig(s)[2])
sigs = [s for s in sigs if not s.startswith("P06")] + p06
GAP_L, GAP_F = 0.35, 0.9
xs, groups, x, prev = [], [], 0.0, None
for s in sigs:
    fam, lin, code, _ = parse_sig(s)
    key = (fam, lin)
    if prev is not None and key != prev:
        x += GAP_F if fam != prev[0] else GAP_L
    if not groups or groups[-1][0] != key:
        groups.append([key, x, x])
    groups[-1][2] = x
    xs.append(x); x += 1; prev = key
xs = np.array(xs); NX = xs[-1] + 1
COL = dict(zip(sigs, xs))

cov = A4.pivot(index="dataset_id", columns="signature_id", values="coverage_fraction")
gate = A4.pivot(index="dataset_id", columns="signature_id", values="method_gate")

# 复算核对
t = A4[A4.dataset_id == "TCGA-HNSC"].merge(A18, on="signature_id", suffixes=("", "_P10"))
d_tcga = (t.coverage_fraction - t.coverage_fraction_P10).abs().max()
n_tcga_diff = int((t.coverage_fraction != t.coverage_fraction_P10).sum())
u = A4.merge(A13, on=["dataset_id", "signature_id"], suffixes=("", "_P12"))
assert len(u) == 142
d_ici = (u.coverage_fraction - u.coverage_fraction_P12).abs().groupby(u.dataset_id).max()
RECHECK = {"TCGA-HNSC": f"P10 max|Δ| {d_tcga:.2f} ({n_tcga_diff}/71 differ)",
           "GSE218989": "P12 identical" if d_ici["GSE218989"] == 0 else f"P12 max|Δ| {d_ici['GSE218989']:.2f}",
           "GSE159067": "P12 identical" if d_ici["GSE159067"] == 0 else f"P12 max|Δ| {d_ici['GSE159067']:.2f}"}

# 人源单细胞队列资格（区室组成）
SC = [r for r in ROWS if r[2] == "scRNA"]
A7i = A7.set_index("dataset_id")
comp = CT.groupby(["dataset_id", "cell_type"]).n_cells.sum().unstack(fill_value=0)
STROMA = ["Fibroblast", "Endothelial", "myocyte"]
EPI = ["Epithelial", "Malignant epithelial"]
cs = pd.DataFrame({"Stromal": comp[[c for c in STROMA if c in comp]].sum(1),
                   "Epithelial": comp[[c for c in EPI if c in comp]].sum(1)})
cs["Immune"] = comp.sum(1) - cs.Stromal - cs.Epithelial
for ds, *_ in SC:
    assert comp.loc[ds].sum() == A7i.loc[ds, "n_cells"], ds
fr = cs.div(cs.sum(1), axis=0)
CCOL = {"Stromal": CELLTYPE_COLOR["CAF_fibroblast"], "Epithelial": CELLTYPE_COLOR["Epithelial_malignant"],
        "Immune": CELLTYPE_COLOR["T_cell_CD4_CD8"]}

# ── 版面（mm；输出 = W×H + 2×0.8 mm = 177 × 75.6）────────────────────────
# 2026-11-24 8 pt 重排（Frontiers 成品字号 ≥ 8 pt）：全部文字 5.5–7 pt → 8 pt；画布高 53.4 → 74.0 mm。
#   · 行高 2.93 → 3.2 mm；右侧汇总/资格列表头改为竖排（列宽只由数值决定），区室条 11.4 → 15.6 mm；
#   · 家族括号标签分两行（在 "(" 前换行）；底部谱系短标签 8 pt 下相邻窄组会互相压字 → 自动错层（第二层下移）；
#   · 色标/点/NE 图例与区室图例移到 tile 左下（行标签列 + P03 区下方），不再挤在右侧汇总列下。
#   数据、颜色、文字内容不变。
W, H = 175.4, 74.0
fig = plt.figure(figsize=(W * MM, H * MM))
ov = mm_overlay(fig, W, H)
FS_ROW, FS_NUM, FS_HD = 8, 8, 8


def str_w(txt, fs, **kw):
    t_ = ov.text(0, 0, txt, fontsize=fs, **kw)
    w_ = text_w(fig, t_); t_.remove()
    return w_


GRP_W = 3.4
LAB_W = max(str_w(lab, FS_ROW) for _, lab, _ in ROWS) + 0.4
TX0 = GRP_W + 0.4 + LAB_W + 0.4                  # tile 左缘
# 右侧列（宽度 mm，依次排开）；表头竖排，列宽按 8 pt 数值宽度
RC = [("med", 7.0), ("lt", 5.0), ("ne", 4.2), ("sep", 1.2), ("pat", 4.6), ("cell", 8.0), ("bar", 15.6),
      ("st", 6.0), ("ann", 6.6), ("ici", 6.6)]   # 区室条加宽到 15.6 mm：8 pt 的 "CD45⁺ only" 仍放在条内
RW = sum(w for _, w in RC)
X_R0 = W - RW                                    # 右侧列左缘
TW = X_R0 - 1.0 - TX0                            # tile 宽
TTOP = 17.5                                      # tile 上沿
RH = 3.2
TH = RH * len(ROWS)
cx = {}
xx_ = X_R0
for k, w in RC:
    cx[k] = (xx_, xx_ + w); xx_ += w
mid = {k: (a + b) / 2 for k, (a, b) in cx.items()}
yrow = lambda i: TTOP + (i + 0.5) * RH
print("LAB_W", round(LAB_W, 1), "TW", round(TW, 1), "col mm", round(TW / NX, 2), "RH", round(RH, 2))

# tile
ax = ax_mm(fig, TX0, TTOP, TW, TH, W, H)
ax.set_xlim(-0.5, NX - 0.5); ax.set_ylim(len(ROWS) - 0.5, -0.5)
ax.axis("off")
cm = LinearSegmentedColormap.from_list("covseq", [CMAP_SEQ(v) for v in np.linspace(0, 0.82, 64)])
norm = Normalize(0, 1)
n_lt, n_ne = {}, {}
for i, (ds, lab, grp) in enumerate(ROWS):
    for s in sigs:
        v = cov.loc[ds, s]; gt = gate.loc[ds, s]; xx = COL[s]
        if gt != "PASS":
            ax.add_patch(Rectangle((xx - 0.5, i - 0.5), 1, 1, facecolor="white", edgecolor=DARK, lw=0.5, zorder=3))
            continue
        ax.add_patch(Rectangle((xx - 0.5, i - 0.5), 1, 1, facecolor=cm(norm(v)), edgecolor="white", lw=0.25,
                               zorder=1))
        if v < 0.5:
            ax.plot(xx, i, marker="o", ms=0.9, mfc=DARK, mec="none", ls="", zorder=2)
    row = cov.loc[ds, sigs]
    n_lt[ds] = int(((row < 0.5) & (gate.loc[ds, sigs] == "PASS")).sum())
    n_ne[ds] = int((gate.loc[ds, sigs] != "PASS").sum())

# 标题行
t0 = ov.text(0.0, 0.0, "Mouse-derived signature gene coverage", ha="left", va="top", fontsize=8, fontweight="bold")
ov.text(text_w(fig, t0) + 1.8, 0.0, f"{len(sigs)} signatures × {len(ROWS)} human data objects", ha="left",
        va="top", fontsize=8, color=GREY)

# 行标签与平台分组
for i, (ds, lab, grp) in enumerate(ROWS):
    ov.text(TX0 - 0.4, yrow(i), lab, ha="right", va="center", fontsize=FS_ROW)
GCOL = {"scRNA": "#7F7F7F", "bulk": "#A6A6A6", "spatial": "#C8C8C8"}
for grp in ["scRNA", "bulk", "spatial"]:
    idx = [i for i, r in enumerate(ROWS) if r[2] == grp]
    y0, y1 = TTOP + min(idx) * RH + 0.15, TTOP + (max(idx) + 1) * RH - 0.15
    ov.add_patch(Rectangle((0.1, y0), GRP_W - 0.3, y1 - y0, facecolor=GCOL[grp], lw=0))
    ov.text(0.1 + (GRP_W - 0.3) / 2, (y0 + y1) / 2, grp, rotation=90, ha="center", va="center", fontsize=8,
            color="white" if grp == "scRNA" else DARK)

# 家族括号（上，标签两行）与谱系色带 + 标签（下）
ux = lambda v: TX0 + (v + 0.5) / NX * TW          # 列单位 → mm
YB_LINE = TTOP - 1.3
FAM = [("P03", "Receiver response (top 20)"), ("P05", "NMF state (orth. top 50)"), ("P06", "CAF")]
fam_txt = []
for fam_code, fam_name in FAM:
    xx = [COL[s] for s in sigs if s.startswith(fam_code)]
    x0m, x1m = ux(min(xx) - 0.42), ux(max(xx) + 0.42)
    ov.plot([x0m, x1m], [YB_LINE, YB_LINE], color=DARK, lw=0.8, solid_capstyle="butt")
    fam_txt.append([f"{fam_name} · {len(xx)}".replace(" (", "\n("), x0m, x1m])
# 标签位置：居中；P06 很窄 → 右对齐 tile 右缘；与左邻至少留 3.0 mm（8 pt 下 1.2 mm 读起来像连在一起），否则左邻让位
wts = [str_w(t_, 8, fontweight="bold") for t_, _, _ in fam_txt]
pos = [((a + b) / 2 - w / 2) for (_, a, b), w in zip(fam_txt, wts)]
pos[2] = fam_txt[2][2] - wts[2]
for k in (1, 0):
    if pos[k] + wts[k] > pos[k + 1] - 3.0:
        pos[k] = pos[k + 1] - 3.0 - wts[k]
for (t_, a, b), x_, w in zip(fam_txt, pos, wts):
    assert x_ >= TX0 - 0.5, t_
    ov.text(x_, YB_LINE - 0.45, t_, ha="left", va="bottom", fontsize=8, fontweight="bold", linespacing=1.05)
yb = TTOP + TH + 0.45
LV_DY = max(str_w(t_, 8) for t_ in list(LIN_TINY.values()) + ["CAF"]) + 0.8   # 错层下移量
placed = []                                        # [(x0, x1, level)]


def lin_label(xc, txt):
    """竖排谱系短标签；与同层已放标签水平重叠（8 pt 字高 > 窄组宽）时下移一层。"""
    hw = 0.5 * 0.93 * 8 / 72 * 25.4 + 0.1          # 竖排文字半宽 ≈ 半个行高
    lv = 0
    while any(lv == l_ and not (xc + hw <= a_ or xc - hw >= b_) for a_, b_, l_ in placed):
        lv += 1
    placed.append((xc - hw, xc + hw, lv))
    if lv:
        ov.plot([xc, xc], [yb + 0.75, yb + 0.95 + lv * LV_DY - 0.3], color=GREY, lw=0.4)
    ov.text(xc, yb + 0.95 + lv * LV_DY, txt, rotation=90, ha="center", va="top", fontsize=8)


for (fam, lin), x0, x1 in groups:
    if fam == "P06":
        for s in p06:
            ov.add_patch(Rectangle((ux(COL[s] - 0.45), yb), ux(COL[s] + 0.45) - ux(COL[s] - 0.45), 0.6,
                                   facecolor=CAF_COLOR[parse_sig(s)[2]], lw=0))
        lin_label((ux(x0) + ux(x1)) / 2, "CAF")
        continue
    ov.add_patch(Rectangle((ux(x0 - 0.45), yb), ux(x1 + 0.45) - ux(x0 - 0.45), 0.6, facecolor=CELLTYPE_COLOR[lin],
                           lw=0))
    lin_label((ux(x0) + ux(x1)) / 2, LIN_TINY[lin])

# 右侧：覆盖汇总 + scRNA 队列资格（表头竖排）
HY = TTOP - 0.4
for k, t_ in [("med", "Median"), ("lt", "<0.5"), ("ne", "NE"), ("pat", "Pts"), ("cell", "Cells"),
              ("ann", "Annot."), ("ici", "ICI")]:
    ov.text(mid[k], HY, t_, ha="center", va="bottom", fontsize=FS_HD, fontweight="bold", rotation=90)
ov.text((cx["bar"][0] + cx["st"][1]) / 2, HY, "Str / Epi / Imm", ha="center", va="bottom", fontsize=FS_HD,
        fontweight="bold")
hdr_top = HY - max(str_w(t_, FS_HD, fontweight="bold") for t_ in ["Median", "Annot.", "Cells"]) - 0.6
# 资格组括号
ex0, ex1 = cx["pat"][0] + 0.2, cx["ici"][1] - 0.1
ov.plot([ex0, ex1], [hdr_top, hdr_top], color=DARK, lw=0.8, solid_capstyle="butt")
ov.text((ex0 + ex1) / 2, hdr_top - 0.45, "scRNA cohort eligibility", ha="center", va="bottom", fontsize=8,
        fontweight="bold")
ov.text((cx["med"][0] + cx["ne"][1]) / 2, hdr_top - 0.45, "Per object", ha="center", va="bottom", fontsize=8,
        fontweight="bold")
ov.plot([cx["med"][0] + 0.3, cx["ne"][1] - 0.2], [hdr_top, hdr_top], color=DARK, lw=0.8,
        solid_capstyle="butt")
# 分组分隔细线（scRNA | bulk | spatial）
for i_sep in (6, 9):
    ov.plot([cx["med"][0] + 0.3, cx["ici"][1] - 0.1], [TTOP + i_sep * RH] * 2, color=LIGHT, lw=0.5, zorder=0.5)   # 压在区室条之下
for i, (ds, lab, grp) in enumerate(ROWS):
    yy = yrow(i)
    med = cov.loc[ds, sigs].median()
    ov.text(mid["med"], yy, f"{med:.2f}", ha="center", va="center", fontsize=FS_NUM)
    ov.text(mid["lt"], yy, f"{n_lt[ds]}", ha="center", va="center", fontsize=FS_NUM, color=DARK if n_lt[ds] else GREY)
    ov.text(mid["ne"], yy, f"{n_ne[ds]}", ha="center", va="center", fontsize=FS_NUM, color=DARK if n_ne[ds] else GREY)
    if grp == "scRNA":
        r = A7i.loc[ds]
        ov.text(mid["pat"], yy, f"{r.n_patients}", ha="center", va="center", fontsize=FS_NUM)
        ov.text(cx["cell"][1] - 0.6, yy, f"{r.n_cells / 1000:.1f}k", ha="right", va="center", fontsize=FS_NUM)
        bx0, bw, bh = cx["bar"][0] + 0.2, cx["bar"][1] - cx["bar"][0] - 0.4, RH - 0.3   # 8 pt 白字（含上标）需更高的条
        by0, bhh = yy - bh / 2, bh
        if fr.loc[ds, "Stromal"] == 0:
            # 该行（scRNA 最后一行，下方为空）条内写 8 pt 白字 "CD45⁺ only"：上标顶到基线下沿共约 3.9 mm，
            # 条上沿与其他行对齐、向下加高到 4.1 mm（伸入下方空白），白字整体落在条内
            bhh = 4.1
        left = 0.0
        for k in ["Stromal", "Epithelial", "Immune"]:
            v = fr.loc[ds, k]
            if v > 0:
                ov.add_patch(Rectangle((bx0 + left * bw, by0), v * bw, bhh, facecolor=CCOL[k],
                                       edgecolor="white", lw=0.3))
            left += v
        st = fr.loc[ds, "Stromal"]
        if st > 0:
            ov.text(cx["st"][0] + 0.3, yy, f"{st:.0%}", ha="left", va="center", fontsize=FS_NUM)
        else:
            ov.text(bx0 + bw / 2, by0 + 3.4, "CD45" + PLUS + " only", ha="center",
                    va="baseline", fontsize=8, color="white")   # 基线距条上沿 3.4 mm（上标顶约 3.2 mm）
            ov.text(cx["st"][0] + 0.3, yy, "0%", ha="left", va="center", fontsize=FS_NUM)
        ov.text(mid["ann"], yy, "YES" if r.annotation_gate == "PASS" else "NO", ha="center", va="center",
                fontsize=FS_NUM)
        yes = r.ici_direction_eligible == "YES"
        ov.text(mid["ici"], yy, "YES" if yes else "NO", ha="center", va="center", fontsize=FS_NUM,
                color=DARK if yes else GREY, fontweight="bold" if yes else "normal")

# 图例（左下：行标签列 + P03 区下方两行；P03 谱系标签只有第一层）
LY1 = yb + 0.95 + LV_DY + 0.9
LY2 = LY1 + 3.1
lx = 0.3
t_ = ov.text(lx, LY1, "Coverage", ha="left", va="center", fontsize=8)
lx += text_w(fig, t_) + 0.8
t_ = ov.text(lx, LY1, "0", ha="left", va="center", fontsize=8)
lx += text_w(fig, t_) + 0.5
CBW = 14.0
cax = ax_mm(fig, lx, LY1 - 0.75, CBW, 1.5, W, H)
cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cm), cax=cax, orientation="horizontal")
cb.outline.set_linewidth(0.4); cb.set_ticks([])
lx += CBW + 0.5
t_ = ov.text(lx, LY1, "1", ha="left", va="center", fontsize=8)
lx += text_w(fig, t_) + 2.6
ov.add_patch(Rectangle((lx, LY1 - 0.9), 1.8, 1.8, facecolor=cm(0.2), edgecolor="white", lw=0.25))
ov.plot(lx + 0.9, LY1, marker="o", ms=0.9, mfc=DARK, mec="none")
t_ = ov.text(lx + 2.4, LY1, "< 0.5", ha="left", va="center", fontsize=8)
lx += 2.4 + text_w(fig, t_) + 2.6
ov.add_patch(Rectangle((lx, LY1 - 0.9), 1.8, 1.8, facecolor="white", edgecolor=DARK, lw=0.5))
t_ = ov.text(lx + 2.4, LY1, "NE (0 genes)", ha="left", va="center", fontsize=8)
lx_end1 = lx + 2.4 + text_w(fig, t_)
lx_end2 = legend_row(fig, ov, 0.3, LY2,
                     [dict(kind="patch", color=CCOL["Stromal"], w=2.4, h=1.6, label="Stromal (fib./endo.)"),
                      dict(kind="patch", color=CCOL["Epithelial"], w=2.4, h=1.6, label="Epithelial"),
                      dict(kind="patch", color=CCOL["Immune"], w=2.4, h=1.6, label="Immune")], gap=2.0)
lv1_x = min([a_ for a_, b_, l_ in placed if l_ > 0], default=W)
assert max(lx_end1, lx_end2) < lv1_x - 0.5, (lx_end1, lx_end2, lv1_x)   # 图例不压错层标签
print("legend ends", round(lx_end1, 1), round(lx_end2, 1), "canvas", W)

print({ds: (round(cov.loc[ds, sigs].median(), 3), n_lt[ds], n_ne[ds]) for ds, *_ in ROWS})
print("recheck:", RECHECK)
print(fr.round(3).to_string()); print(A7.to_string())
pdf, png = save_panel(fig, OUT, NAME)
print(pdf, panel_size_mm(pdf))
