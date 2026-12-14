# -*- coding: utf-8 -*-
"""FigS4_e  全部 431 条完整三层候选的配体 × 接收者汇总热图（格内 = 链接数，颜色 = 最大 ligand–target weight）

数据源（只读真实结果，结果章节标准化模块/Module_R05_CAF_髓系通讯与较弱CD8分支/02_results/）：
    05_communication/R05_A005__caf_immune_three_layer_evidence.tsv.gz
        列：ligand, receptor, target, weight（NicheNet ligand–target 调控潜能）, pearson（ligand activity）,
            context, receiver, contrast, sender_ligand_pct_expressed, three_layer_complete（全 TRUE）
    05_communication/R05_A009__context_receiver_contrast_summary.tsv   其余 4 个接收者的 EMPTY_VALID 核对
    01_overview/R05_A001__p07_frozen_input_parameters.tsv              冻结 receiver 列表
汇总规则：格 = 某 sender context × receiver × ligand 下的完整三层链接行数（跨 C1–C5/INT 合计；同一 L–R–target 在不同
          对比中重复出现时分别计数，与 A005 行数一致，合计 431）；颜色 = 该格内最大 ligand–target weight（对数色标）；
          空格（0 条）= 浅灰斜纹。顶部 = 发送端配体表达细胞比例（sender_ligand_pct_expressed，> 10% 才进入分析；
          某 context 无该配体链接时该点缺失）。右侧 = 每行链接合计。
配体顺序：先列出同时连到 Cycling CD8 T 的配体，再列仅连到 Osteoclast-like 的配体；组内按链接合计降序。
版式说明：29 个配体 × 2 个有链接的接收者，为把高度控制在 ≤ 80 mm，配体放横轴、接收者按行分组（与计划"按接收者分列"转置）。
P13 结论号：Q04（主：完整通讯线索集中于破骨样髓系，CD8 闭环较弱）、Q10（不得写成 ENPP1–cGAMP 直接通讯）。
统计单位：候选链接不是独立生物学重复，链接数不是效应量；CAF_S03 是 CAF_all 的嵌套子集，两行不可当独立组比较。
输出：02_附图单图/FigS4/FigS4_e_ligand_receiver_heatmap.{pdf,png} + _values.tsv
"""
import sys, os
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.colors import LogNorm, LinearSegmentedColormap
import matplotlib.colorbar as mcb

R05 = MOD + "/Module_R05_CAF_髓系通讯与较弱CD8分支/02_results"
OUT = SOP + "/02_附图单图/FigS4"
NAME = "FigS4_e_ligand_receiver_heatmap"
EMPTY = r"$\emptyset$"

a5 = pd.read_csv(R05 + "/05_communication/R05_A005__caf_immune_three_layer_evidence.tsv.gz", sep="\t")
a9 = pd.read_csv(R05 + "/05_communication/R05_A009__context_receiver_contrast_summary.tsv", sep="\t")
a1 = pd.read_csv(R05 + "/01_overview/R05_A001__p07_frozen_input_parameters.tsv", sep="\t").set_index("parameter")["value"]
assert len(a5) == 431 and a5["three_layer_complete"].all()
CTX = ["CAF_all", "CAF_S03"]
RECV_DATA = ["Osteoclast_like_myeloid", "CD8_T"]
RECV_ALL = a1["receivers"].split(";")
RECV_EMPTY = [r for r in ["Macrophage_myeloid", "Dendritic", "NK", "Neutrophil_myeloid"] if r in RECV_ALL]
assert sorted(a5.receiver.unique()) == sorted(RECV_DATA)
emp = a9[a9.receiver.isin(RECV_EMPTY)]
assert (emp.status == "EMPTY_VALID").all(); n_emp = len(emp)

ROWS = [(r, c) for r in RECV_DATA for c in CTX]
cnt = a5.groupby(["receiver", "context", "ligand"]).size().unstack("ligand", fill_value=0)
wmax = a5.groupby(["receiver", "context", "ligand"])["weight"].max().unstack("ligand")
pmax = a5.groupby(["receiver", "context", "ligand"])["pearson"].max().unstack("ligand")
cnt = cnt.reindex(ROWS, fill_value=0); wmax = wmax.reindex(ROWS); pmax = pmax.reindex(ROWS)
tot = cnt.sum(0)
cd8_lig = [l for l in cnt.columns if cnt.loc[("CD8_T", slice(None)), l].sum() > 0]
ost_only = [l for l in cnt.columns if l not in cd8_lig]
LIG = sorted(cd8_lig, key=lambda l: (-tot[l], l)) + sorted(ost_only, key=lambda l: (-tot[l], l))
cnt, wmax, pmax = cnt[LIG], wmax[LIG], pmax[LIG]
pct = a5.groupby(["context", "ligand"])["sender_ligand_pct_expressed"].first().unstack("ligand").reindex(columns=LIG)
assert int(cnt.values.sum()) == 431

long = (cnt.stack().rename("n_links").to_frame().join(wmax.stack().rename("max_ligand_target_weight"))
        .join(pmax.stack().rename("max_ligand_activity_pearson")).reset_index())
long = long.merge(pct.stack().rename("sender_ligand_pct_expressed").reset_index(), on=["context", "ligand"], how="left")
os.makedirs(OUT, exist_ok=True)
long.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)
print(cnt.to_string()); print("row totals", cnt.sum(1).to_dict())
print("weight range", np.nanmin(wmax.values), np.nanmax(wmax.values))

# ════════════════════════ 绘图 ════════════════════════
# 2026-11-24 8 pt 重排：文字 7→8 pt；画布 174×60 → 175.4×59.4（输出 177 宽）；网格左缘 X0 34.5→39（8 pt 行标签），
#   列宽 3.95→3.85 mm；网格上移（ytop 36→38）给 8 pt 竖排配体名留位；"CD8 T & Osteo." 改为右对齐到分隔线左侧。
W, H = 175.4, 59.4
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
def axmm(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])

nl = len(LIG); cw, rh = 3.85, 4.4
X0 = 39.0
ytop = 38.0
cmap = LinearSegmentedColormap.from_list("w", CMAP_SEQ(np.linspace(0.16, 1.0, 256)))
wnorm = LogNorm(5e-4, 2e-2)
HATCH_FC, HATCH_EC = "#EFEFEF", "#C4C4C4"

for i, (rec, ctx) in enumerate(ROWS):
    y = ytop - (i + 1) * rh
    for j, l in enumerate(LIG):
        x = X0 + j * cw
        n = int(cnt.loc[(rec, ctx), l])
        if n > 0:
            c = cmap(wnorm(wmax.loc[(rec, ctx), l]))
            cv.add_patch(Rectangle((x, y), cw, rh, fc=c, ec="white", lw=0.5))
            lum = np.dot(c[:3], [0.299, 0.587, 0.114])
            cv.text(x + cw / 2, y + rh / 2, "%d" % n, ha="center", va="center", fontsize=8,
                    color="white" if lum < 0.5 else DARK)
        else:
            cv.add_patch(Rectangle((x, y), cw, rh, fc=HATCH_FC, ec="white", lw=0.5))
            cv.add_patch(Rectangle((x + 0.25, y + 0.25), cw - 0.5, rh - 0.5, fc="none", ec=HATCH_EC, lw=0,
                                   hatch="////"))
    # 行标签
    cv.text(X0 - 1.2, y + rh / 2, "all CAF" if ctx == "CAF_all" else "CAF_S03", ha="right", va="center",
            fontsize=8, color=DARK if ctx == "CAF_all" else CAF_COLOR["CAF_S03"])
    # 行合计
    cv.text(X0 + nl * cw + 1.2, y + rh / 2, "%d" % cnt.loc[(rec, ctx)].sum(), ha="left", va="center", fontsize=8)
for k, rec in enumerate(RECV_DATA):
    yc = ytop - (2 * k + 1) * rh
    cv.add_patch(Rectangle((1.0, yc - 1.1), 2.2, 2.2, fc=CELLTYPE_COLOR[rec], ec="none"))
    name = "Osteoclast-like" if rec == "Osteoclast_like_myeloid" else CELLTYPE_LABEL[rec]
    cv.text(4.0, yc, name, ha="left", va="center", fontsize=8, fontweight="bold")
    if k: cv.plot([1.0, X0 + nl * cw], [ytop - 2 * k * rh] * 2, color=DARK, lw=0.6)
cv.add_patch(Rectangle((X0, ytop - 4 * rh), nl * cw, 4 * rh, fc="none", ec=DARK, lw=0.6))
cv.text(X0 + nl * cw + 1.2, ytop + 0.4, "\u03a3", ha="left", va="bottom", fontsize=8, fontweight="bold")
# 合并空行：其余 4 个接收者
ye = ytop - 4 * rh - 0.8 - rh
cv.add_patch(Rectangle((X0, ye), nl * cw, rh, fc=HATCH_FC, ec=GREY, lw=0.5))
cv.add_patch(Rectangle((X0, ye), nl * cw, rh, fc="none", ec=HATCH_EC, lw=0, hatch="////"))
cv.text(X0 + nl * cw / 2, ye + rh / 2, "No complete links in %d/%d context \u00d7 contrast combinations"
        % (n_emp, n_emp), ha="center", va="center", fontsize=8, color=DARK,
        bbox=dict(boxstyle="square,pad=0.15", fc=HATCH_FC, ec="none"))
cv.text(X0 + nl * cw + 1.2, ye + rh / 2, "0", ha="left", va="center", fontsize=8, color=GREY)
cv.text(X0 - 1.2, ye + rh / 2, "Mac \u00b7 DC \u00b7 NK \u00b7 Neu", ha="right", va="center", fontsize=8, color=GREY)
# 配体名（底部，竖排）
for j, l in enumerate(LIG):
    cv.text(X0 + (j + 0.5) * cw, ye - 0.8, l, ha="center", va="top", rotation=90, fontsize=8)
# 组分隔
xs = X0 + len(cd8_lig) * cw
cv.plot([xs, xs], [ytop - 4 * rh, ytop + 3.6], color=DARK, lw=0.8)
cv.text(xs - 0.8, ytop + 0.5, "CD8 T & Osteo.", ha="right", va="bottom", fontsize=8)
cv.text(xs + len(ost_only) * cw / 2, ytop + 0.5, "Osteoclast-like only", ha="center", va="bottom",
        fontsize=8)

# 顶部：发送端配体表达比例
axp = axmm(X0, ytop + 4.2, nl * cw, 15.0)
xx = np.arange(nl) + 0.5
for ctx, col, mk in (("CAF_all", GREY, "o"), ("CAF_S03", CAF_COLOR["CAF_S03"], "o")):
    v = pct.loc[ctx].values * 100
    axp.plot(xx, v, ls="", marker=mk, ms=3.0, mfc=col, mec="white" if ctx == "CAF_all" else DARK, mew=0.3,
             zorder=3 if ctx == "CAF_S03" else 2)
for j in range(nl):
    v = pct[LIG[j]].values * 100
    if np.isfinite(v).sum() == 2:
        axp.plot([xx[j]] * 2, v, color=LIGHT, lw=0.8, zorder=1)
axp.axhline(10, color=GREY, lw=0.5, ls=(0, (2, 2)))
axp.set_xlim(0, nl); axp.set_ylim(0, 100); axp.set_yticks([0, 50, 100])
axp.set_xticks([]); axp.spines["bottom"].set_visible(False)
axp.set_ylabel("ligand-expr.\nsenders (%)", linespacing=1.15)
axp.plot([nl + 0.6], [88], marker="o", ms=3.0, mfc=GREY, mec="white", mew=0.3, ls="", clip_on=False)
axp.text(nl + 1.1, 88, "all CAF", ha="left", va="center", fontsize=8)
axp.plot([nl + 0.6], [62], marker="o", ms=3.0, mfc=CAF_COLOR["CAF_S03"], mec=DARK, mew=0.3, ls="", clip_on=False)
axp.text(nl + 1.1, 62, "CAF_S03", ha="left", va="center", fontsize=8)
axp.text(nl + 0.4, 10, "10% cut-off", ha="left", va="center", fontsize=8, color=GREY)

# 色标
cax = axmm(X0 + nl * cw + 8.5, ytop - 4 * rh, 1.5, 4 * rh)
cb = mcb.ColorbarBase(cax, cmap=cmap, norm=wnorm)
cb.set_ticks([1e-3, 1e-2]); cb.set_ticklabels(["0.001", "0.01"])   # 2026-11-24：原 10^-3 上标仅约 5.6 pt，改为等值小数
cb.outline.set_linewidth(0.5); cax.tick_params(length=1.5, width=0.5, pad=1, which="both")
cax.tick_params(which="minor", length=1.0)
cb.set_label("max ligand\u2013target\nweight", fontsize=8, labelpad=2, linespacing=0.95)
cv.text(1.0, H - 0.5, "All %d complete\nthree-layer links" % len(a5), ha="left", va="top", fontsize=8,
        fontweight="bold", linespacing=1.0)
cv.text(1.0, H - 7.6, "cell = n links\n(C1\u2013INT pooled)\ncolor = max weight", ha="left", va="top",
        fontsize=8, color=GREY, linespacing=1.0)

save_panel(fig, OUT, NAME)
