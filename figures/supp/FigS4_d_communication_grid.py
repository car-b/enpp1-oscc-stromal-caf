# -*- coding: utf-8 -*-
"""FigS4_d  预设三层通讯网格（锚点）：sender context × receiver × contrast 的 72 个组合状态

数据源（只读真实结果，结果章节标准化模块/Module_R05_CAF_髓系通讯与较弱CD8分支/02_results/）：
    05_communication/R05_A009__context_receiver_contrast_summary.tsv
        列：context, receiver, contrast, mapped_expressed_targets, cpdb_nichenet_expressed_lr_edges,
            potential_ligands, status (PASS / EMPTY_VALID), reason
    05_communication/R05_A005__caf_immune_three_layer_evidence.tsv.gz   完整三层链接（431 行）→ PASS 格内链接数
    05_communication/R05_A008__nichenet_weighted_ligand_target_links.tsv.gz  配体–靶链接（核对 PASS ⇔ 有链接）
    01_overview/R05_A001__p07_frozen_input_parameters.tsv   冻结的 sender / receiver / 表达阈值
    01_overview/R05_A002__cell_coverage_summary.tsv         sender / receiver 细胞数
    （对比定义核对）计算分析结果_严格模板复现版/P03_pseudobulk_factorial/contrast_matrix.tsv
格子编码（附图统一规则）：PASS = 色块 + 完整三层链接数；EMPTY_VALID = 浅灰斜纹 + "∅ valid"；不可估计 = 白底 + "NE"
      （本网格 72 格中 NE = 0，图例照列）。g = 接收者 P03 前 20 个正向响应基因中可映射且表达的靶基因数（A009
      mapped_expressed_targets）；L–R = CPDB ∩ NicheNet 的表达 L–R 边数（A009 cpdb_nichenet_expressed_lr_edges）。
P13 结论号：Q04（完整通讯线索集中于破骨样髓系，CD8 闭环较弱）、Q09（C5/INT 全部 EMPTY_VALID，不支持通讯层协同）、
            Q10（不写成 ENPP1–cGAMP 直接通讯）。
统计单位：链接/候选边不是独立生物学重复，链接数不是效应量；靶基因层来自文库级伪 bulk（每臂 n=2）。
输出：02_附图单图/FigS4/FigS4_d_communication_grid.{pdf,png} + _values.tsv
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
NAME = "FigS4_d_communication_grid"
EMPTY = r"$\emptyset$"

a9 = pd.read_csv(R05 + "/05_communication/R05_A009__context_receiver_contrast_summary.tsv", sep="\t")
a5 = pd.read_csv(R05 + "/05_communication/R05_A005__caf_immune_three_layer_evidence.tsv.gz", sep="\t")
a8 = pd.read_csv(R05 + "/05_communication/R05_A008__nichenet_weighted_ligand_target_links.tsv.gz", sep="\t")
a1 = pd.read_csv(R05 + "/01_overview/R05_A001__p07_frozen_input_parameters.tsv", sep="\t").set_index("parameter")["value"]
a2 = pd.read_csv(R05 + "/01_overview/R05_A002__cell_coverage_summary.tsv", sep="\t")
cm = pd.read_csv(RES + "/P03_pseudobulk_factorial/contrast_matrix.tsv", sep="\t").set_index("contrast")

CTX = a1["sender_contexts"].split(";")                      # CAF_all; CAF_S03
RECV_ALL = a1["receivers"].split(";")
RECV = ["Osteoclast_like_myeloid", "CD8_T", "Macrophage_myeloid", "Dendritic", "NK", "Neutrophil_myeloid"]
assert sorted(RECV) == sorted(RECV_ALL)
CONTR = ["C1", "C2", "C3", "C4", "C5", "INT"]
assert len(a9) == len(CTX) * len(RECV) * len(CONTR) == 72
assert set(a9.status) <= {"PASS", "EMPTY_VALID", "NE", "NOT_ESTIMABLE"}
# 对比定义与 P03 对比矩阵一致
CDEF = {"C1": "Enpp1-In vs Ctrl", "C2": "\u03b1PD-1 vs Ctrl", "C3": "Combo vs Ctrl",
        "C4": "Combo vs Enpp1-In", "C5": "Combo vs \u03b1PD-1", "INT": "interaction (non-additive)"}
exp = {"C1": [1, 0, 0], "C2": [0, 1, 0], "C3": [1, 1, 1], "C4": [0, 1, 1], "C5": [1, 0, 1], "INT": [0, 0, 1]}
for c, v in exp.items():
    assert list(cm.loc[c, ["ENPP1_inhibition", "PD1_blockade", "ENPP1_inhibition:PD1_blockade"]].astype(int)) == v

n3 = a5.groupby(["context", "receiver", "contrast"]).size().rename("three_layer_links")
nlt = a8.groupby(["context", "receiver", "contrast"]).size().rename("ligand_target_links")
nlig = a5.groupby(["context", "receiver", "contrast"])["ligand"].nunique().rename("n_ligands")
g = a9.set_index(["context", "receiver", "contrast"]).join(n3).join(nlt).join(nlig).fillna(
    {"three_layer_links": 0, "ligand_target_links": 0, "n_ligands": 0}).reset_index()
# PASS ⇔ 有完整三层链接
assert ((g.status == "PASS") == (g.three_layer_links > 0)).all()
assert ((g.status == "PASS") == (g.ligand_target_links > 0)).all()
assert g.three_layer_links.sum() == len(a5) == 431
ncell = a2.drop_duplicates("cell_type").set_index("cell_type")["n_cells"]
os.makedirs(OUT, exist_ok=True)
g.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)
cnt = g.status.value_counts()
print(cnt.to_string())
print(g[g.status == "PASS"][["context", "receiver", "contrast", "three_layer_links", "ligand_target_links",
                             "n_ligands", "mapped_expressed_targets"]].to_string())

# ════════════════════════ 绘图 ════════════════════════
# 2026-11-24 8 pt 重排：文字 7→8 pt；画布 178×74 → 175.4×77.4（输出 177 宽，不再缩放）；行标签区 XL 27.5→31；
#   block 标题与统计分两行；底部图例按 8 pt 字宽重排，脚注第一条在 "pairs;" 后换行。
W, H = 175.4, 77.4
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
def axmm(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])

cw, rh = 10.2, 7.2
XL = 31.0                                   # 网格起点
LRW = 7.0                                    # 每个 block 右侧 L–R 列宽
GAP = 3.0
ytop = H - 14.3
nr = len(RECV)
ybot = ytop - nr * rh
bx = {CTX[0]: XL, CTX[1]: XL + 6 * cw + LRW + GAP}
cmap_pass = LinearSegmentedColormap.from_list("pass", CMAP_SEQ(np.linspace(0.22, 0.9, 256)))
pnorm = LogNorm(5, 100)
HATCH_FC, HATCH_EC = "#EFEFEF", "#B5B5B5"

def cell(x, y, row):
    st = row.status
    if st == "PASS":
        v = row.three_layer_links
        c = cmap_pass(pnorm(v))
        cv.add_patch(Rectangle((x, y), cw, rh, fc=c, ec="white", lw=0.8))
        lum = np.dot(c[:3], [0.299, 0.587, 0.114])
        tc = "white" if lum < 0.55 else DARK
        cv.text(x + cw / 2, y + rh * 0.63, "%d" % v, ha="center", va="center", fontsize=8, fontweight="bold",
                color=tc)
        cv.text(x + cw / 2, y + rh * 0.27, "g=%d" % row.mapped_expressed_targets, ha="center", va="center",
                fontsize=8, color=tc)
    elif st == "EMPTY_VALID":
        cv.add_patch(Rectangle((x, y), cw, rh, fc=HATCH_FC, ec="white", lw=0.8))
        cv.add_patch(Rectangle((x + 0.4, y + 0.4), cw - 0.8, rh - 0.8, fc="none", ec=HATCH_EC, lw=0, hatch="////"))
        cv.text(x + cw / 2, y + rh * 0.63, EMPTY, ha="center", va="center", fontsize=8, color=DARK,
                bbox=dict(boxstyle="square,pad=0.05", fc=HATCH_FC, ec="none"))
        cv.text(x + cw / 2, y + rh * 0.27, "g=%d" % row.mapped_expressed_targets, ha="center", va="center",
                fontsize=8, color=GREY, bbox=dict(boxstyle="square,pad=0.05", fc=HATCH_FC, ec="none"))
    else:  # 不可估计
        cv.add_patch(Rectangle((x, y), cw, rh, fc="white", ec=GREY, lw=0.5))
        cv.text(x + cw / 2, y + rh / 2, "NE", ha="center", va="center", fontsize=8, color=DARK)

for ctx in CTX:
    x0 = bx[ctx]
    sub = g[g.context == ctx].set_index(["receiver", "contrast"])
    for i, rec in enumerate(RECV):
        y = ytop - (i + 1) * rh
        for j, c in enumerate(CONTR):
            cell(x0 + j * cw, y, sub.loc[(rec, c)])
        lr = int(sub.loc[(rec, "C1"), "cpdb_nichenet_expressed_lr_edges"])
        assert sub.loc[rec, "cpdb_nichenet_expressed_lr_edges"].nunique() == 1
        cv.text(x0 + 6 * cw + LRW / 2, y + rh / 2, "%d" % lr, ha="center", va="center", fontsize=8, color=GREY)
    cv.add_patch(Rectangle((x0, ybot), 6 * cw, nr * rh, fc="none", ec=DARK, lw=0.6))
    # 列头 + 每列 PASS 数
    for j, c in enumerate(CONTR):
        k = int((sub.xs(c, level="contrast").status == "PASS").sum())
        cv.text(x0 + (j + 0.5) * cw, ytop + 3.3, c, ha="center", va="bottom", fontsize=8, fontweight="bold")
        cv.text(x0 + (j + 0.5) * cw, ytop + 0.5, "%d/6" % k, ha="center", va="bottom", fontsize=8,
                color=DARK if k else GREY)
    cv.text(x0 + 6 * cw + LRW / 2, ytop + 3.3, "L\u2013R", ha="center", va="bottom", fontsize=8, color=GREY)
    # block 标题
    npass = int((sub.status == "PASS").sum()); nlink = int(sub.three_layer_links.sum())
    lab = "Sender: all CAF" if ctx == "CAF_all" else "Sender: CAF_S03"
    col = DARK if ctx == "CAF_all" else CAF_COLOR["CAF_S03"]
    cv.text(x0, H - 0.6, lab, ha="left", va="top", fontsize=8, fontweight="bold", color=col)
    cv.text(x0, H - 3.7, "%d cells \u00b7 %d/36 with links \u00b7 %d links" % (ncell[ctx], npass, nlink),
            ha="left", va="top", fontsize=8, color=DARK)
    cv.plot([x0, x0 + 6 * cw + LRW], [H - 7.3] * 2, color=col, lw=1.0)
cv.text(XL - 1.5, ytop + 0.5, "with links", ha="right", va="bottom", fontsize=8, color=GREY)

# 行标签：接收者
for i, rec in enumerate(RECV):
    y = ytop - (i + 0.5) * rh
    cv.add_patch(Rectangle((1.0, y - 1.1), 2.2, 2.2, fc=CELLTYPE_COLOR[rec], ec="none"))
    name = "Osteoclast-like" if rec == "Osteoclast_like_myeloid" else CELLTYPE_LABEL[rec]
    cv.text(4.0, y + 0.15, name, ha="left", va="bottom", fontsize=8)
    cv.text(4.0, y - 0.15, "%d cells" % ncell[rec], ha="left", va="top", fontsize=8, color=GREY)
    k = int((g[g.receiver == rec].status == "PASS").sum())
    cv.text(XL - 1.5, y, "%d/12" % k, ha="right", va="center", fontsize=8,
            color=DARK if k else GREY, fontweight="bold" if k else "normal")
cv.text(1.0, ytop + 3.3, "Receiver", ha="left", va="bottom", fontsize=8, fontweight="bold")

# ---------- 图例（底部） ----------
ly = ybot - 4.4
# PASS 色标
cax = axmm(XL + 8.6, ly - 1.0, 20.0, 1.6)
cb = mcb.ColorbarBase(cax, cmap=cmap_pass, norm=pnorm, orientation="horizontal")
cb.set_ticks([5, 10, 30, 100]); cb.set_ticklabels(["5", "10", "30", "100"])
cb.ax.minorticks_off()
cb.outline.set_linewidth(0.5); cax.tick_params(length=1.5, width=0.5, pad=1)
cv.text(XL + 7.6, ly - 0.2, "Links", ha="right", va="center", fontsize=8)
# EMPTY 与 NE 样例
ex = XL + 33.0
cv.add_patch(Rectangle((ex, ly - 1.4), 5.0, 2.8, fc=HATCH_FC, ec="white"))
cv.add_patch(Rectangle((ex, ly - 1.4), 5.0, 2.8, fc="none", ec=HATCH_EC, lw=0, hatch="////"))
cv.text(ex + 6.0, ly, EMPTY + " no complete links", ha="left", va="center", fontsize=8)
ex2 = ex + 36.0
cv.add_patch(Rectangle((ex2, ly - 1.4), 5.0, 2.8, fc="white", ec=GREY, lw=0.5))
cv.text(ex2 + 2.5, ly, "NE", ha="center", va="center", fontsize=8)
cv.text(ex2 + 6.0, ly, "not estimable", ha="left", va="center", fontsize=8)
cv.text(ex2 + 25.0, ly, "with links %d \u00b7 %s %d \u00b7 NE %d (of 72)" % (cnt.get("PASS", 0), EMPTY,
        cnt.get("EMPTY_VALID", 0), int(cnt.drop(["PASS", "EMPTY_VALID"], errors="ignore").sum())),
        ha="left", va="center", fontsize=8, color=DARK)
# g / L–R / 对比定义
ly2 = ly - 4.9
cv.text(1.0, ly2, "g = mapped, expressed receiver response genes (top 20); "
        "L\u2013R = CPDB \u2229 NicheNet ligand\u2013receptor pairs;\nlinks = complete ligand\u2013receptor\u2013target chains",
        ha="left", va="top", fontsize=8, color=GREY, linespacing=1.15)
ly3 = ly2 - 6.65
cv.text(1.0, ly3, "   ".join("%s %s" % (c, CDEF[c]) for c in CONTR), ha="left", va="top", fontsize=8,
        color=GREY)

save_panel(fig, OUT, NAME)
