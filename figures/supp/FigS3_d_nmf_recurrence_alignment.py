# -*- coding: utf-8 -*-
"""FigS3_d  NMF 生物学程序（31 个）的跨文库复现诊断 + 程序分数差方向与 P03 伪 bulk 方向的一致性

数据源（真实结果，只读）：计算分析结果_严格模板复现版/P05_nmf_states/biology_adapted/
    state_recurrence_diagnostics.tsv
        列 parent_cell_type, state_id, modules, libraries, library_ids, maximum_library_module_fraction, orthogonal_genes
    lineages/<lineage>/module_to_biology_adapted_state.tsv.gz
        列 module_id, sample_id, biology_adapted_state → 每个程序 × 文库 贡献的 NMF 模块数（已核对：行和 = modules，
        非零文库数 = libraries，max/sum = maximum_library_module_fraction）
    state_biological_annotation.tsv（列 state_id, biological_label, confidence）
    state_p03_direction_alignment.tsv
        列 state_id, contrast(C1–C5), p03_median_log_fc（该程序 50 个正交基因在同谱系 P03 伪 bulk 中的 log2FC 中位数）,
           state_score_difference（目标臂 − 参照臂的文库均值程序分数差）, direction_alignment
        一致性判定（已核对，155/155 吻合）：sign(state_score_difference) == sign(p03_median_log_fc)
P13 结论号：Q02（状态层探索性扰动，方向混合）、Q03（CAF 程序方向，描述性）
统计：P05 为描述性（no_FDR_gate）；本图不做任何检验，不报告 P 值或相关检验。
运行：python scripts/supp/FigS3_d_nmf_recurrence_alignment.py
"""
import sys, os, glob
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
import matplotlib.colorbar as mcb

OUT = SOP + "/02_附图单图/FigS3"
NAME = "FigS3_d_nmf_recurrence_alignment"
B = RES + "/P05_nmf_states/biology_adapted"
rec = pd.read_csv(B + "/state_recurrence_diagnostics.tsv", sep="\t")
ann = pd.read_csv(B + "/state_biological_annotation.tsv", sep="\t").set_index("state_id")
ali = pd.read_csv(B + "/state_p03_direction_alignment.tsv", sep="\t")
mods = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob(B + "/lineages/*/module_to_biology_adapted_state.tsv.gz")])
cnt = (mods.dropna(subset=["biology_adapted_state"]).groupby(["biology_adapted_state", "sample_id"]).size()
       .unstack(fill_value=0).reindex(columns=LIB_ORDER, fill_value=0))

# ── 核对 ──
r_ = rec.set_index("state_id")
assert len(rec) == 31 and len(ali) == 155
assert (cnt.sum(1).reindex(r_.index) == r_.modules).all()
assert ((cnt > 0).sum(1).reindex(r_.index) == r_.libraries).all()
assert np.allclose((cnt.max(1) / cnt.sum(1)).reindex(r_.index), r_.maximum_library_module_fraction)
conc = np.sign(ali.state_score_difference) == np.sign(ali.p03_median_log_fc)
assert (conc == (ali.direction_alignment == "concordant")).all()

ORDER = ["Epithelial_malignant", "T_cell_CD4_CD8", "CD8_T", "NK", "B_plasma", "Dendritic",
         "Macrophage_myeloid", "Neutrophil_myeloid", "Osteoclast_like_myeloid", "CAF_fibroblast", "Endothelial"]
SHORT = {"Epithelial_malignant": "Malig. epi.", "T_cell_CD4_CD8": "T CD4/CD8", "CD8_T": "Cyc. CD8 T",
         "NK": "NK", "B_plasma": "B/plasma", "Dendritic": "Dendritic", "Macrophage_myeloid": "Macrophage",
         "Neutrophil_myeloid": "Neutrophil", "Osteoclast_like_myeloid": "Osteoclast", "CAF_fibroblast": "CAF",
         "Endothelial": "Endothelial"}
assert set(rec.parent_cell_type) == set(ORDER)
states = []
for ct in ORDER:
    states += sorted(rec[rec.parent_cell_type == ct].state_id)
CONTRASTS = ["C1", "C2", "C3", "C4", "C5"]
CONC_C, DISC_C = "#3A3A3A", "#C51B7D"
CONF_C = {"high": "#262626", "moderate-high": "#636363", "moderate": "#A6A6A6", "low": "#E3E3E3"}

# ── 版式（mm）────────────────────────────────────────────────────
# 2026-11-24 8 pt 重排：v1 为 89 × 62 mm（与 S3b 同行，字号 6.5 / 6 / 5.5 pt）；8 pt 下 31 行需行高 ≥ 2.9 mm，
# 改为整行宽面板（≈ 175 × 112 mm）：左 = 程序矩阵，右 = 散点 + 一致比例条 + 图例。全部文字 8 pt。
# 转置：行 = 31 个程序（按谱系分组，与 S3b 的谱系行一致），列 = 8 文库 | 4 复现注释 | C1–C5 方向一致性
FS_ROW, FS_CELL, FS_HDR, FS_COL = 8, 8, 8, 8   # FS_COL = 旋转列名
rh = 3.0                                  # 程序行高
gg = 0.3                                  # 谱系组间距
hdr_m = 15.6                              # 矩阵上方：旋转列名（"Orth. genes" 8 pt ≈ 14.7 mm）
W = 175.0
H = 0.3 + len(states) * rh + gg * (len(ORDER) - 1) + hdr_m
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
x0 = 21.6
cwl, cwa = 3.2, 3.2                       # 文库列宽、一致性列宽
ANN = [("Libraries", "lib", 3.6), ("Max frac.", "frac", 4.0), ("Orth. genes", "orth", 4.2),
       ("Confidence", "conf", 3.4)]
gb = 1.0                                  # 列块间距
y_m = H - hdr_m                           # 矩阵顶边
ys = {}
y = y_m; prev = None
for s in states:
    ct = r_.loc[s, "parent_cell_type"]
    if prev is not None and ct != prev:
        y -= gg
    y -= rh; ys[s] = y; prev = ct
y_bot = y

# 列位置
xl = {lib: x0 + i * cwl for i, lib in enumerate(LIB_ORDER)}
xa = {}; x = x0 + 8 * cwl + gb
for lab, key, w in ANN:
    xa[key] = (x, w); x += w
xc = {}; x += gb
for c in CONTRASTS:
    xc[c] = x; x += cwa
x_end = x

# 标题（左上角）
cv.text(0.3, H - 0.1, "NMF programs\nrecurrence", ha="left", va="top", fontweight="bold",
        linespacing=1.05)

# 左侧：谱系色条 + 名称 + 程序编号
for ct in ORDER:
    ss = [s for s in states if r_.loc[s, "parent_cell_type"] == ct]
    ya, yb = ys[ss[-1]], ys[ss[0]] + rh
    cv.add_patch(Rectangle((0.3, ya + 0.15), 1.2, yb - ya - 0.3, fc=CELLTYPE_COLOR[ct], ec="none"))
    cv.text(2.0, (ya + yb) / 2, SHORT[ct], ha="left", va="center", fontsize=FS_ROW, color=DARK)
for s in states:
    cv.text(x0 - 0.5, ys[s] + rh / 2, str(int(s[-2:])), ha="right", va="center", fontsize=FS_CELL, color=GREY)

# 1) 文库 × 程序 模块数热图
VM = int(cnt.values.max())
norm = Normalize(0, VM)
for lib in LIB_ORDER:
    a_ = LIB_ARM[lib]
    cv.add_patch(Rectangle((xl[lib] + 0.3, y_m + 0.35), cwl - 0.6, 1.3, fc=ARM_COLOR[a_], ec=ARM_EDGE[a_], lw=0.4))
    cv.text(xl[lib] + cwl / 2, y_m + 1.9, lib, rotation=90, ha="center", va="bottom", fontsize=FS_COL)
    for s in states:
        n = int(cnt.loc[s, lib])
        fc = "white" if n == 0 else CMAP_SEQ(0.12 + 0.88 * norm(n))
        cv.add_patch(Rectangle((xl[lib], ys[s]), cwl, rh, fc=fc, ec=LIGHT if n == 0 else "white", lw=0.4))

# 2) 复现注释列
for lab, key, w in ANN:
    xk, wk = xa[key]
    cv.text(xk + wk / 2, y_m + 0.3, lab, rotation=90, ha="center", va="bottom", fontsize=FS_COL)
    for s in states:
        r = r_.loc[s]; yy = ys[s]
        if key == "lib":
            n = int(r.libraries)
            cv.add_patch(Rectangle((xk, yy), wk, rh, fc=plt.cm.Greys(0.04 + 0.30 * (n - 3) / 5), ec="none"))
            cv.text(xk + wk / 2, yy + rh / 2, str(n), ha="center", va="center", fontsize=FS_CELL, color=DARK)
        elif key == "frac":
            f = float(r.maximum_library_module_fraction)
            cv.add_patch(Rectangle((xk, yy), wk, rh, fc="#F4F4F4", ec="white", lw=0.4))
            cv.add_patch(Rectangle((xk + 0.2, yy + 0.3), (wk - 0.4) * f / 0.5, rh - 0.6, fc=GREY, ec="none"))
        elif key == "orth":
            n = int(r.orthogonal_genes)
            cv.add_patch(Rectangle((xk, yy), wk, rh, fc="#F4F4F4" if n == 50 else "#FDD9A0", ec="none"))
            cv.text(xk + wk / 2, yy + rh / 2, str(n), ha="center", va="center", fontsize=FS_CELL,
                    color=GREY if n == 50 else DARK, fontweight="normal" if n == 50 else "bold")
        else:
            c = ann.loc[s, "confidence"]
            cv.add_patch(Rectangle((xk, yy), wk, rh, fc=CONF_C[c], ec="white", lw=0.4))

# 3) C1–C5 方向一致性（▲/▼ = 程序分数差符号，用 marker 绘制）
A = ali.set_index(["state_id", "contrast"])
for c in CONTRASTS:
    cv.text(xc[c] + cwa / 2, y_m + 0.3, c, rotation=90, ha="center", va="bottom", fontsize=FS_COL)
    for s in states:
        r = A.loc[(s, c)]
        ok = r.direction_alignment == "concordant"
        cv.add_patch(Rectangle((xc[c], ys[s]), cwa, rh, fc=CONC_C if ok else DISC_C, ec="white", lw=0.4))
        cv.plot(xc[c] + cwa / 2, ys[s] + rh / 2, marker="^" if r.state_score_difference > 0 else "v", ms=2.3,
                mfc="white", mec="none", ls="")
cv.text((xc["C1"] + x_end) / 2, y_m + 4.2, "Direction", ha="center", va="bottom", fontsize=FS_HDR,
        linespacing=1.0)

# ── 右块：散点（上左）+ 一致比例条（上右）+ 图例（下）──────────────────
xr0 = x_end + 11.0                        # 散点左边（左侧留 y 轴刻度与轴名）
sw = 48.0
def axmm(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])
def text_w(t): return t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi / MM
cv.text(x_end + 2.0, H - 0.1, "155 program × contrast pairs", ha="left", va="top", fontsize=FS_HDR)
s_top = H - 4.6; s_h = 46.0
sa = axmm(xr0, s_top - s_h, sw, s_h)
X, Y = ali.state_score_difference.values, ali.p03_median_log_fc.values
xl_ = (-0.29, 0.53); yl_ = (-3.2, 4.8)   # 下限留出角标空间，避免 "n = 47" 压点
sa.add_patch(Rectangle((0, 0), xl_[1], yl_[1], fc="#F0F0F0", ec="none", zorder=0))
sa.add_patch(Rectangle((xl_[0], yl_[0]), -xl_[0], -yl_[0], fc="#F0F0F0", ec="none", zorder=0))
sa.axhline(0, color=GREY, lw=0.5, zorder=1); sa.axvline(0, color=GREY, lw=0.5, zorder=1)
cols = np.where(conc, CONC_C, DISC_C)
sa.scatter(X, Y, s=4.5, c=cols, lw=0.25, edgecolors="white", zorder=3)
caf = (ali.parent_cell_type == "CAF_fibroblast").values
sa.scatter(X[caf], Y[caf], s=12, facecolors="none", edgecolors=CELLTYPE_COLOR["CAF_fibroblast"], lw=0.6, zorder=4)
sa.set_xlim(*xl_); sa.set_ylim(*yl_)
sa.set_xticks([-0.2, 0, 0.2, 0.4]); sa.set_xticklabels(["-0.2", "0", "0.2", "0.4"])
sa.set_yticks([-2, 0, 2, 4])                 # 与 v1 相同的 y 刻度（轴加高后自动刻度会变密）
sa.set_xlabel("Δ program score", labelpad=1.0)
sa.set_ylabel("Median log2FC", labelpad=1.0)
q = {"++": int(((X > 0) & (Y > 0)).sum()), "-+": int(((X < 0) & (Y > 0)).sum()),
     "--": int(((X < 0) & (Y < 0)).sum()), "+-": int(((X > 0) & (Y < 0)).sum())}
kw = dict(fontsize=FS_HDR, transform=sa.transAxes)
sa.text(0.97, 0.97, f"n = {q['++']}", ha="right", va="top", color=CONC_C, **kw)
sa.text(0.03, 0.03, f"n = {q['--']}", ha="left", va="bottom", color=CONC_C, **kw)
sa.text(0.03, 0.97, f"n = {q['-+']}", ha="left", va="top", color=DISC_C, **kw)
sa.text(0.97, 0.03, f"n = {q['+-']}", ha="right", va="bottom", color=DISC_C, **kw)

# 一致 / 不一致 图例（兼作左侧方向格与右侧比例条的图例；两行）
xb0 = xr0 + sw + 3.0                      # 右侧比例条块左边（含 C1–C5 刻度标签）
for k, (lab, col) in enumerate([("concordant", CONC_C), ("discordant", DISC_C)]):
    yl = s_top - 1.4 - k * 3.4
    cv.add_patch(Rectangle((xb0, yl - 0.65), 1.6, 1.3, fc=col, ec="none"))
    cv.text(xb0 + 2.0, yl, lab, ha="left", va="center", fontsize=FS_HDR)

# 每个对比的一致比例条（无 x 轴；条内 = 一致程序数 / 31）
ba = axmm(xb0 + 4.4, s_top - 8.6 - 19.0, W - (xb0 + 4.4) - 0.3, 19.0)
fr = ali.assign(ok=conc).groupby("contrast").ok.agg(["sum", "size"]).reindex(CONTRASTS)
for i, c in enumerate(CONTRASTS):
    k, n = int(fr.loc[c, "sum"]), int(fr.loc[c, "size"])
    ba.barh(i, k / n, color=CONC_C, height=0.78)
    ba.barh(i, (n - k) / n, left=k / n, color=DISC_C, height=0.78)
    ba.text(k / n - 0.02, i, f"{k}/{n}", ha="right", va="center", fontsize=FS_CELL, color="white")
ba.set_yticks(range(5)); ba.set_yticklabels(CONTRASTS, fontsize=FS_HDR); ba.invert_yaxis()
ba.set_xlim(0, 1); ba.set_ylim(4.5, -0.5)
ba.set_xticks([])
for sp in ("left", "bottom"):
    ba.spines[sp].set_visible(False)
ba.tick_params(axis="y", length=0, pad=1.0)

# 底部图例：模块数色标、置信度、▲/▼、CAF 圈（散点下方）
xg = x_end + 2.0
yc1 = 44.0
t = cv.text(xg, yc1 + 0.6, "modules", ha="left", va="center", fontsize=FS_HDR)
cax = axmm(xg + text_w(t) + 0.8, yc1, 16.0, 1.2)
cb = mcb.ColorbarBase(cax, cmap=CMAP_SEQ, norm=Normalize(0, VM), orientation="horizontal", ticks=[0, 5, 10, 15])
cb.outline.set_linewidth(0.5); cax.tick_params(length=1.2, width=0.5, pad=0.6, labelsize=FS_CELL)
yc2 = 34.4
cv.text(xg, yc2, "Conf.", ha="left", va="center", fontsize=FS_HDR)
for k, (lab, key) in enumerate([("high", "high"), ("mod.-high", "moderate-high"), ("moderate", "moderate"),
                                ("low", "low")]):
    xk = xg + 8.6 + (k % 2) * 17.0; yk = yc2 - (k // 2) * 3.4
    cv.add_patch(Rectangle((xk, yk - 0.65), 1.6, 1.3, fc=CONF_C[key], ec=GREY if key == "low" else "none", lw=0.3))
    cv.text(xk + 2.0, yk, lab, ha="left", va="center", fontsize=FS_HDR)
yc3 = 23.4
cv.plot(xg + 0.5, yc3 + 0.05, marker="^", ms=2.6, mfc=DARK, mec="none", ls="")
cv.plot(xg + 1.9, yc3 + 0.05, marker="v", ms=2.6, mfc=DARK, mec="none", ls="")
cv.text(xg + 2.8, yc3, "Δ score sign", ha="left", va="center", fontsize=FS_HDR)
cv.plot(xg + 25.6, yc3, marker="o", ms=3.2, mfc="none", mec=CELLTYPE_COLOR["CAF_fibroblast"], mew=0.6, ls="")
cv.text(xg + 26.6, yc3, "CAF", ha="left", va="center", fontsize=FS_HDR)
print("rh =", round(rh, 3), "x_end =", round(x_end, 1), "scatter w =", round(sw, 1))

save_panel(fig, OUT, NAME)
out = rec.drop(columns=["top10_genes"]).merge(ann[["biological_label", "confidence"]], left_on="state_id",
                                                right_index=True)
out = out.merge(cnt.add_prefix("modules_"), left_on="state_id", right_index=True)
al = ali.pivot(index="state_id", columns="contrast", values="direction_alignment").add_prefix("align_")
out = out.merge(al, left_on="state_id", right_index=True)
out["program_no"] = out.state_id.str[-2:].astype(int)
out.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250)
print(fr, "\nquadrants", q, "\ntotal concordant", int(conc.sum()), "/", len(conc))
print("libraries dist", rec.libraries.value_counts().sort_index().to_dict(),
      "max frac range", rec.maximum_library_module_fraction.min(), rec.maximum_library_module_fraction.max())
print("conf", ann.confidence.value_counts().to_dict())
print("per-state concordant", ali.assign(ok=conc).groupby("state_id").ok.sum().value_counts().sort_index().to_dict())
print("library module totals", cnt.sum(0).to_dict(), "states with module from lib", (cnt > 0).sum(0).to_dict())
