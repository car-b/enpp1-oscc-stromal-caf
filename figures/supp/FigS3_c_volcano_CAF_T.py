# -*- coding: utf-8 -*-
"""FigS3_c  CAF_fibroblast 与 T_cell_CD4_CD8 的伪 bulk 火山图：C1（ENPP1 抑制主效应，= Enpp1-In vs Ctrl）与 INT（2×2 交互项）

数据源（真实结果，只读）：
    计算分析结果_严格模板复现版/P03_pseudobulk_factorial/models/{CAF_fibroblast,T_cell_CD4_CD8}/contrast_results.tsv.gz
        列 variable(基因), baseMean, log_fc(log2FC), lfcSE, p_value, adj_p_value(BH), contrast
    contrast_matrix.tsv：C1 = 系数 ENPP1_inhibition（处理编码下即 PD-1 未阻断时的 ENPP1 抑制效应 = Enpp1-In vs Ctrl）；
                         INT = 系数 ENPP1_inhibition:PD1_blockade =（Combo − Enpp1-In）−（αPD-1 − Ctrl）
作图规则：
    y = −log10(P)（原始 Wald P）；水平虚线 = BH-FDR 0.05 边界（取 adj_p_value<0.05 中最大的原始 P；
        若无基因通过则不画线，角标写 "0 genes at FDR<0.05"）；竖虚线 = |log2FC| = 1。
    颜色：FDR<0.05 且 log2FC>0 红 / <0 蓝；其余 NS_COLOR 灰（含 |log2FC|>1 但 FDR≥0.05 者）。
    标注：预设关注基因 Enpp1, Cxcl12, Mdk, Nfkbia, Cxcl10（黑圈，全部存在）+ 全部 FDR<0.05 基因。
    x 轴四图共享、不截断（含 baseMean 很低的极端 log2FC 基因）。
P13 结论号：Q03（CAF Enpp1 方向，小鼠文库层描述性）、Q09（INT 不支持非加和协同）
统计单位：文库/混样池（每臂 n=2，残差 df=4）。本脚本不做新检验。
运行：python scripts/supp/FigS3_c_volcano_CAF_T.py
"""
import sys, os
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from adjustText import adjust_text

OUT = SOP + "/02_附图单图/FigS3"
NAME = "FigS3_c_volcano_CAF_T"
P03 = RES + "/P03_pseudobulk_factorial"
KEY = ["Enpp1", "Cxcl12", "Mdk", "Nfkbia", "Cxcl10"]
LINEAGES = ["CAF_fibroblast", "T_cell_CD4_CD8"]
PANELS = [(ct, c) for ct in LINEAGES for c in ["C1", "INT"]]
SUB = {"C1": "C1  Enpp1-In vs Ctrl", "INT": "INT  2×2 interaction"}
UPC, DNC = "#B2182B", "#2A5496"
# CAF C1 中 FDR<0.05 基因成簇 → 手动标签坐标（数据坐标），其余由 adjustText 自动避让
# 2026-11-24 8 pt：标签变大，按 8 pt 文字宽度重排手动坐标（左侧标签右端 ≥ −2.2，避免越过 y 轴；右下三基因避开 "FDR 0.05"）
MANUAL = {("CAF_fibroblast", "C1"): {"Mmp3": (5.2, 17.6), "Gpx3": (-3.0, 8.6), "Col23a1": (-2.15, 5.85),
                                     "Slit2": None, "Gem": None, "Bpgm": None, "Ugdh": None, "Gm47283": None,
                                     "Enpp1": (-2.9, 3.6), "Cxcl10": (-2.7, 1.9), "Nfkbia": (1.0, 2.25),
                                     "Mdk": (8.0, 2.4), "Cxcl12": (7.6, 0.8)}}
RIGHT_SLOTS = [(5.6, 12.6), (5.6, 10.85), (5.6, 9.1), (5.6, 7.35), (5.6, 5.6)]   # CAF C1 右侧上调簇的标签槽位（8 pt：间距 1.4 → 1.75）


def _cross(p1, p2, p3, p4):
    """两条线段是否相交（用于给标签槽位找无交叉的分配）。"""
    def o(a, b, c):
        return np.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
    return o(p1, p2, p3) != o(p1, p2, p4) and o(p3, p4, p1) != o(p3, p4, p2)


def assign_slots(pts, slots):
    """穷举排列，选引线互不相交且总长度最短的分配。pts: {gene: (x, y)}。"""
    from itertools import permutations
    genes = list(pts); best = None
    for perm in permutations(range(len(slots)), len(genes)):
        seg = [(pts[g], slots[k]) for g, k in zip(genes, perm)]
        if any(_cross(*seg[i], *seg[j]) for i in range(len(seg)) for j in range(i + 1, len(seg))):
            continue
        L = sum(np.hypot(a[0] - b[0], a[1] - b[1]) for a, b in seg)
        if best is None or L < best[0]:
            best = (L, {g: slots[k] for g, k in zip(genes, perm)})
    return best[1]


FDR_RIGHT = {("CAF_fibroblast", "C1")}     # 该面板 FDR 线标签放右侧，给左侧基因标签让位

data = {}
for ct in LINEAGES:
    d = pd.read_csv(f"{P03}/models/{ct}/contrast_results.tsv.gz", sep="\t")
    for c in ["C1", "INT"]:
        g = d[d.contrast == c].copy()
        assert g.p_value.notna().all() and g.adj_p_value.notna().all()
        g["mlog10p"] = -np.log10(g.p_value)
        g["sig"] = np.where(g.adj_p_value < 0.05, np.where(g.log_fc > 0, "up", "down"), "ns")
        data[(ct, c)] = g
XL = (min(g.log_fc.min() for g in data.values()) - 0.6, max(g.log_fc.max() for g in data.values()) + 0.6)

# 2026-11-24 8 pt 重排：全部文字 8 pt（v1 标注 / 角标 6 pt）；内容宽 175 mm
W, H = 175, 69.4
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off"); cv.set_zorder(-1)
ax_w, ax_h, bot = 36.2, 46.0, 13.6
lefts = [8.8, 8.8 + 36.2 + 5.8, 8.8 + 2 * 36.2 + 5.8 + 9.2, 8.8 + 3 * 36.2 + 2 * 5.8 + 9.2]
rows = []
for k, ((ct, c), xl) in enumerate(zip(PANELS, lefts)):
    g = data[(ct, c)]
    a = fig.add_axes([xl / W, bot / H, ax_w / W, ax_h / H])
    ns = g[g.sig == "ns"]
    a.scatter(ns.log_fc, ns.mlog10p, s=1.2, c=NS_COLOR, lw=0, rasterized=True, zorder=1)
    for s_, col in [("up", UPC), ("down", DNC)]:
        q = g[g.sig == s_]
        a.scatter(q.log_fc, q.mlog10p, s=7, c=col, lw=0.3, edgecolors="white", zorder=3)
    kk = g[g.variable.isin(KEY)]
    a.scatter(kk.log_fc, kk.mlog10p, s=9, facecolors=[UPC if s_ == "up" else DNC if s_ == "down" else "white"
                                                     for s_ in kk.sig], edgecolors=DARK, lw=0.6, zorder=4)
    ymax = g.mlog10p.max() * 1.30 + 0.3
    a.set_xlim(*XL); a.set_ylim(0, ymax)
    a.axvline(-1, color=GREY, lw=0.5, ls=(0, (2, 1.5)), zorder=0)
    a.axvline(1, color=GREY, lw=0.5, ls=(0, (2, 1.5)), zorder=0)
    a.axvline(0, color=LIGHT, lw=0.5, zorder=0)
    nsig = int((g.sig != "ns").sum()); nup = int((g.sig == "up").sum()); ndn = int((g.sig == "down").sum())
    if nsig:
        pthr = g.loc[g.adj_p_value < 0.05, "p_value"].max()
        a.axhline(-np.log10(pthr), color=DARK, lw=0.5, ls=(0, (3, 1.5)), zorder=0)
        right = (ct, c) in FDR_RIGHT
        fdr_t = a.text(XL[1] - 0.3 if right else XL[0] + 0.3, -np.log10(pthr) - 0.012 * ymax, "FDR 0.05",
                       ha="right" if right else "left", va="top", fontsize=8,
                       color=DARK)
        corner = f"FDR<0.05: {nup} up, {ndn} down"
    else:
        pthr = np.nan
        corner = "0 genes at FDR<0.05"
    t1 = a.text(0.98, 0.99, corner, transform=a.transAxes, ha="right", va="top", fontsize=8, color=DARK,
                bbox=dict(fc="white", ec="none", pad=0.3))
    t2 = a.text(0.98, 0.99 - 3.2 / ax_h, f"{len(g):,} genes tested", transform=a.transAxes, ha="right", va="top",
                fontsize=8, color=GREY, bbox=dict(fc="white", ec="none", pad=0.3))
    avoid = [t1, t2] + ([fdr_t] if nsig else [])
    a.set_xlabel("log2 fold change")
    if k in (0, 2):
        a.set_ylabel("−log10 P")
    a.set_title(SUB[c], fontsize=8, loc="left", pad=2)
    # 标注
    lab = pd.concat([g[g.sig != "ns"], kk]).drop_duplicates("variable")
    man = dict(MANUAL.get((ct, c), {}))
    pend = {k: tuple(lab.set_index("variable").loc[k, ["log_fc", "mlog10p"]]) for k, v in man.items() if v is None}
    if pend:
        man.update(assign_slots(pend, RIGHT_SLOTS))
    texts, tx, ty = [], [], []
    for _, r in lab.iterrows():
        key = r.variable in KEY
        kw = dict(fontsize=8, style="italic", fontweight="bold" if key else "normal",
                  color=DARK if key else (UPC if r.sig == "up" else DNC), zorder=5)
        if r.variable in man:          # 密集簇：手动放置 + 引线
            xt, yt = man[r.variable]
            lft = xt > r.log_fc
            t = a.annotate(r.variable, xy=(r.log_fc, r.mlog10p), xytext=(xt, yt), ha="left" if lft else "right",
                           va="center", arrowprops=dict(arrowstyle="-", color=GREY, lw=0.4, shrinkA=1.2, shrinkB=1.5, patchA=None,
                                                        relpos=(0, 0.5) if lft else (1, 0.5)), **kw)
            avoid.append(t)
        else:
            texts.append(a.text(r.log_fc, r.mlog10p, r.variable, **kw)); tx.append(r.log_fc); ty.append(r.mlog10p)
        rows.append(dict(cell_type=ct, contrast=c, gene=r.variable, key_gene=key, baseMean=r.baseMean,
                         log2FC=r.log_fc, lfcSE=r.lfcSE, p_value=r.p_value, BH_FDR=r.adj_p_value, call=r.sig))
    adjust_text(texts, x=[], y=[], ax=a, target_x=tx, target_y=ty,
                expand=(1.35, 1.7), force_text=(0.6, 0.9), force_static=(0.3, 0.5), iter_lim=2000,
                arrowprops=dict(arrowstyle="-", color=GREY, lw=0.4), min_arrow_len=2, objects=avoid,
                only_move={"text": "xy", "static": "xy", "explode": "xy", "pull": "xy"})
    rows.append(dict(cell_type=ct, contrast=c, gene="__summary__", n_genes=len(g), n_up=nup, n_down=ndn,
                     fdr_p_threshold=pthr, min_FDR=g.adj_p_value.min()))

# 谱系分组头
for i, ct in enumerate(LINEAGES):
    x1, x2 = lefts[2 * i], lefts[2 * i + 1] + ax_w
    cv.plot([x1, x2], [H - 4.4, H - 4.4], color=CELLTYPE_COLOR[ct], lw=2.0, solid_capstyle="butt")
    cv.text(x1, H - 3.7, {"CAF_fibroblast": "CAF", "T_cell_CD4_CD8": "T cell (CD4/CD8)"}[ct],
            ha="left", va="bottom", fontweight="bold", color=DARK)
h = [Line2D([0], [0], marker="o", ls="", mfc=UPC, mec="white", ms=3, label="FDR<0.05 up"),
     Line2D([0], [0], marker="o", ls="", mfc=DNC, mec="white", ms=3, label="FDR<0.05 down"),
     Line2D([0], [0], marker="o", ls="", mfc=NS_COLOR, mec=NS_COLOR, ms=2, label="n.s."),
     Line2D([0], [0], marker="o", ls="", mfc="white", mec=DARK, mew=0.6, ms=3, label="preselected gene")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, 0.2 / H), ncol=4, frameon=False,
           borderaxespad=0, handletextpad=0.2, columnspacing=0.9)

save_panel(fig, OUT, NAME)
vals = pd.DataFrame(rows)
vals.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250)
print(vals.round(4).to_string())
