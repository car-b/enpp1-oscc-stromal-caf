# -*- coding: utf-8 -*-
"""FigS4_a  SCENIC regulon 活性（CAF 状态 × regulon，行 z-score）+ Enpp1 调控证据分层

数据源（只读真实结果）：
    结果章节标准化模块/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results/08_regulatory_network/
        R04_A017__P06__regulon_activity_by_caf_state.tsv.gz   列：regulon, caf_state, n_cells, mean_auc, delta_state_vs_other
        R04_A018__P06__regulons_targeting_enpp1.tsv           列：regulon, target, n_targets（0 行 = 无 motif-pruned regulon 以 Enpp1 为靶）
    计算分析结果_严格模板复现版/P06_caf_state_regulon/scenic/（同一 SCENIC 运行的中间产物，用于证据分层）
        regulon_sizes_and_enpp1_membership.tsv   列：regulon, n_targets, targets_include_Enpp1（136 个 regulon，全 FALSE）
        genie3_link_list.tsv.gz                   列：TF, Target, weight（GENIE3 共表达权重）
        output/Step2_regulonTargetsInfo.tsv       列：TF, gene, highConfAnnot, coexModule（motif-pruned 靶基因；Enpp1 0 行）
        int/2.1_tfModules_forMotifEnrichmet.Rds   进入 RcisTarget 的共表达模块（top5perTarget；可选 R 核对）
选择规则：每个 regulon 归属于 delta_state_vs_other 最大的状态；每状态取 delta 最大的前 6 个 → 24 行。
          颜色 = mean_auc 在 4 个状态间的行 z-score（总体 SD, ddof=0）。
P13 结论号：Q03（Enpp1 集中于 CAF_S03；本面板只提供调控候选的上限）、Q10（未直接检验 ENPP1 生化机制）。
措辞上限：SCENIC AUC 为候选调控活性；Enpp1 无 motif-pruned 靶向 regulon 不等于生物学上无调控。
统计单位：AUC 按状态内细胞均值汇总（描述性，不做检验）。
输出：02_附图单图/FigS4/FigS4_a_regulon_activity.{pdf,png} + _values.tsv
"""
import sys, os, re, shutil, subprocess
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
import matplotlib.colorbar as mcb

R04 = MOD + "/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results"
SCN = RES + "/P06_caf_state_regulon/scenic"
OUT = SOP + "/02_附图单图/FigS4"
NAME = "FigS4_a_regulon_activity"
STATES = ["CAF_S01", "CAF_S02", "CAF_S03", "CAF_S04"]
TOPN = 6
EMPTY = r"$\emptyset$"   # Arial 无 ∅ 字形，用 mathtext 渲染

# ── 数据 ──
a17 = pd.read_csv(R04 + "/08_regulatory_network/R04_A017__P06__regulon_activity_by_caf_state.tsv.gz", sep="\t")
a18 = pd.read_csv(R04 + "/08_regulatory_network/R04_A018__P06__regulons_targeting_enpp1.tsv", sep="\t")
memb = pd.read_csv(SCN + "/regulon_sizes_and_enpp1_membership.tsv", sep="\t")
tinfo = pd.read_csv(SCN + "/output/Step2_regulonTargetsInfo.tsv", sep="\t")
g3 = pd.read_csv(SCN + "/genie3_link_list.tsv.gz", sep="\t")
assert len(a18) == 0, "R04_A018 不再是 0 行，需重新设计侧注"
assert (~memb["targets_include_Enpp1"].astype(str).str.upper().eq("TRUE")).all()
n_reg_all = len(memb)                                   # 136（AUCell 输入）
n_reg_rep = a17["regulon"].nunique()                    # 99（去重复后上报）
n_motif_enpp1 = int((tinfo["gene"] == "Enpp1").sum())   # motif-pruned 靶基因表中 Enpp1 行数
assert n_motif_enpp1 == 0

mean = a17.pivot(index="regulon", columns="caf_state", values="mean_auc")[STATES]
delta = a17.pivot(index="regulon", columns="caf_state", values="delta_state_vs_other")[STATES]
ncell = a17.groupby("caf_state")["n_cells"].first()[STATES]
z = mean.sub(mean.mean(1), axis=0).div(mean.std(1, ddof=0), axis=0)
best = delta.idxmax(1); bestd = delta.max(1)
rows = []
for s in STATES:
    r = bestd[best == s].sort_values(ascending=False).head(TOPN)
    rows += [(reg, s, r[reg]) for reg in r.index]
sel = pd.DataFrame(rows, columns=["regulon", "top_state", "delta_top_state"])

def parse(reg):
    m = re.match(r"^(.+?)(_extended)? \((\d+)g\)$", reg)
    return m.group(1), bool(m.group(2)), int(m.group(3))
sel[["TF", "extended", "n_genes"]] = pd.DataFrame([parse(r) for r in sel.regulon], index=sel.index)

# ── Enpp1 证据分层（GENIE3 → 共表达模块 → motif 修剪）──
e = g3[g3["Target"] == "Enpp1"].sort_values("weight", ascending=False)
n_g3 = len(e)                                  # weight > 0.001 的 GENIE3 regulator 数
top5 = e.head(5).reset_index(drop=True)        # top5perTarget：SCENIC 送入 RcisTarget 的模块定义
coexp_TF = top5["TF"].tolist()
rcheck = "R check skipped"
rs = shutil.which("Rscript") or r"C:/Program Files/R/R-4.6.1/bin/Rscript.exe"
if os.path.exists(rs):
    code = ('m<-readRDS("%s/int/2.1_tfModules_forMotifEnrichmet.Rds");'
            'cat(names(m)[sapply(m,function(g)"Enpp1"%%in%%g)],sep="\\n")' % SCN)
    try:
        o = subprocess.run([rs, "-e", code], capture_output=True, text=True, timeout=300).stdout.split()
        rds_tf = sorted(x.replace("_top5perTarget", "") for x in o if x.endswith("_top5perTarget"))
        assert rds_tf == sorted(coexp_TF), (rds_tf, coexp_TF)
        rcheck = "R check PASS: " + ",".join(rds_tf)
    except Exception as ex:  # 无 R 时保留 Python 推导
        rcheck = "R check failed: %r" % ex
print(rcheck)
rep_TF = {parse(r)[0]: r for r in a17.regulon.unique()}
top5["regulon_reported"] = top5["TF"].map(lambda t: rep_TF.get(t, ""))
sel["enpp1_coexpr_module"] = sel["TF"].isin(coexp_TF)

vals = sel.join(mean, on="regulon").join(z.add_prefix("z_"), on="regulon")
vals["max_mean_auc"] = mean.loc[sel.regulon].max(1).values
os.makedirs(OUT, exist_ok=True)
vals.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)
top5.assign(n_genie3_regulators=n_g3, n_regulons_auc=n_reg_all, n_regulons_reported=n_reg_rep,
            n_motif_pruned_enpp1=n_motif_enpp1, r_check=rcheck).to_csv(
    os.path.join(OUT, NAME + "_enpp1_evidence.tsv"), sep="\t", index=False)

# ════════════════════════ 绘图 ════════════════════════
# 雕琢 2026-10-28：目标 PDF 177 × 78 mm（整行）。左 = 放宽的热图 + 注释列；右 = 证据分层横向漏斗 + TF 权重条
# 2026-11-24 8 pt 重排：全部文字 7→8 pt；画布高 76.4→77.4（行距 2.59→2.63 mm）；热图左移留出 8 pt 行标签；
#   注释列间距按 8 pt 字宽加宽；证据分层三列向左收、TF 权重轴宽 52→45 mm，使注释不越出画布。
W, H = 175.4, 77.4                     # 画布；save_panel 四边各加 0.8 mm
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
def axmm(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])

nr = len(sel); cw = 7.5
x0, ytop = 22.0, H - 8.0
y0 = 6.3                                              # 热图底边
rh = (ytop - y0) / nr
VLIM = np.sqrt(3)                                     # 4 个值、ddof=0 时 |z| 上限
norm = Normalize(-VLIM, VLIM)

def ry(i): return ytop - (i + 1) * rh             # 第 i 行底边
for i, r in sel.iterrows():
    for j, s in enumerate(STATES):
        v = z.loc[r.regulon, s]
        cv.add_patch(Rectangle((x0 + j * cw, ry(i)), cw, rh, fc=CMAP_DIV(norm(v)), ec="white", lw=0.5))
    lab = r.TF + (" (ext)" if r.extended else "")
    cv.text(x0 - 2.0, ry(i) + rh / 2, lab, ha="right", va="center", fontsize=8,
            fontweight="bold" if r.enpp1_coexpr_module else "normal")
# 块分隔 + 左侧状态色条
for k, s in enumerate(STATES):
    i0, i1 = k * TOPN, (k + 1) * TOPN
    cv.add_patch(Rectangle((x0 - 1.4, ry(i1 - 1) + 0.15), 0.9, (i1 - i0) * rh - 0.3, fc=CAF_COLOR[s], ec="none"))
    if k: cv.plot([x0 - 1.4, x0 + 4 * cw], [ytop - i0 * rh] * 2, color=DARK, lw=0.6)
cv.add_patch(Rectangle((x0, y0), 4 * cw, nr * rh, fc="none", ec=DARK, lw=0.6))
# 顶部状态条
for j, s in enumerate(STATES):
    cv.add_patch(Rectangle((x0 + j * cw, ytop + 0.5), cw, 1.5, fc=CAF_COLOR[s], ec="white", lw=0.5))
    cv.text(x0 + (j + 0.5) * cw, ytop + 2.4, s.replace("CAF_", ""), ha="center", va="bottom", fontsize=8)
    cv.text(x0 + (j + 0.5) * cw, ytop + 5.2, "%d" % ncell[s], ha="center", va="bottom", fontsize=8, color=GREY)
cv.text(x0 - 2.0, ytop + 5.2, "cells", ha="right", va="bottom", fontsize=8, color=GREY)
cv.text(x0 - 2.0, ytop + 2.4, "Top-6 / state", ha="right", va="bottom", fontsize=8, fontweight="bold")

# 右侧注释列：基因数 | 最大 mean AUC 条 | Enpp1 motif 靶 | Enpp1 共表达模块
xg = x0 + 4 * cw + 3.8
xb = xg + 3.6; bw = 15.0; AMAX = 0.25
xm = xb + bw + 5.4; xc = xm + 10.0
for i, r in vals.iterrows():
    yc = ry(i) + rh / 2
    cv.text(xg, yc, "%d" % r.n_genes, ha="center", va="center", fontsize=8)
    cv.add_patch(Rectangle((xb, yc - 0.75), bw * r.max_mean_auc / AMAX, 1.5,
                           fc=CAF_COLOR[r.top_state], ec="none", alpha=0.85))
    if r.enpp1_coexpr_module:
        cv.plot(xc, yc, marker="o", ms=4.2, mfc=CAF_COLOR["CAF_S03"], mec=DARK, mew=0.6, ls="")
# motif-pruned 列：整列空集 → 浅灰斜纹 + ∅
cv.add_patch(Rectangle((xm - 1.5, y0), 3.0, nr * rh, fc="#EEEEEE", ec=GREY, lw=0.5, hatch="////"))
cv.text(xm, y0 + nr * rh / 2, EMPTY + "  0 / %d regulons" % n_reg_all, rotation=90, ha="center",
        va="center", fontsize=8, color=DARK, bbox=dict(boxstyle="square,pad=0.15", fc="#EEEEEE", ec="none"))
# co-expr. 列底纹
cv.add_patch(Rectangle((xc - 1.5, y0), 3.0, nr * rh, fc="none", ec=GREY, lw=0.5))
# 列头
hy = ytop + 0.6
cv.text(xg, hy, "genes", ha="center", va="bottom", fontsize=8, rotation=90)
cv.text(xb, hy, "max AUC", ha="left", va="bottom", fontsize=8)
cv.text(xm, hy, "motif", ha="center", va="bottom", fontsize=8)
cv.text(xc, hy, "co-expr.", ha="center", va="bottom", fontsize=8)
cv.text((xm + xc) / 2, hy + 3.4, "Enpp1 target", ha="center", va="bottom", fontsize=8, fontweight="bold")
cv.plot([xm - 3.0, xc + 4.6], [hy + 3.0] * 2, color=DARK, lw=0.6)
# AUC 刻度
for t in (0, 0.1, 0.2):
    xt = xb + bw * t / AMAX
    cv.plot([xt, xt], [y0 - 0.2, y0 - (0.9 if t != 0.1 else 0.6)], color=DARK, lw=0.6)
    cv.text(xt, y0 - 1.1, "%g" % t, ha="center", va="top", fontsize=8)
cv.plot([xb, xb + bw * 0.2 / AMAX], [y0 - 0.2] * 2, color=DARK, lw=0.6)

# z-score 色标（缩短色标、标签放其左侧，避免越出画布）
cax = axmm(x0 + 10.0, y0 - 2.8, 4 * cw - 10.0, 1.4)
cb = mcb.ColorbarBase(cax, cmap=CMAP_DIV, norm=norm, orientation="horizontal", ticks=[-1.5, 0, 1.5])
cb.outline.set_linewidth(0.5); cax.tick_params(length=1.5, width=0.5, pad=1)
cax.set_xticklabels(["-1.5", "0", "1.5"])
cv.text(x0 + 9.0, y0 - 2.1, "row z (mean AUC)", ha="right", va="center", fontsize=8)

# ── 右：Enpp1 证据分层（横向漏斗）──
xe = xc + 9.0
cv.text(xe, H - 0.1, "Enpp1 evidence tiers", ha="left", va="top", fontsize=8, fontweight="bold")
cv.text(xe + 30.0, H - 0.1, "(bar height = log10(n) + 1)", ha="left", va="top", fontsize=8, color=GREY)
tiers = [("GENIE3 link\n(w > 0.001)", n_g3, "regulators", "#9A9A9A"),
         ("Co-expr. module\n(top-5 / target)", len(coexp_TF), "TFs", CAF_COLOR["CAF_S03"]),
         ("Motif-pruned\nregulon target", n_motif_enpp1, "regulons", DARK)]
UNIT = 4.4                                     # mm / log10 单位
base = 52.4; colw = 9.0
xr_end = W - 0.4
tx = [xe + 10.0 + k * (xr_end - xe - 21.0) / 2 for k in range(3)]   # 三列中心
for k, (lab, v, unit, col) in enumerate(tiers):
    xk = tx[k]
    if v > 0:
        hgt = (np.log10(v) + 1) * UNIT
        cv.add_patch(Rectangle((xk - colw / 2, base), colw, hgt, fc=col, ec="none"))
        cv.text(xk, base + hgt + 0.6, "%d %s" % (v, unit), ha="center", va="bottom", fontsize=8)
    else:
        hgt = 1.0 * UNIT
        cv.add_patch(Rectangle((xk - colw / 2, base), colw, hgt, fc="#EEEEEE", ec=GREY, lw=0.5, hatch="////"))
        cv.text(xk, base + hgt + 0.6, EMPTY + " 0 / %d" % n_reg_all, ha="center", va="bottom", fontsize=8)
    cv.text(xk, base - 0.7, lab, ha="center", va="top", fontsize=8, linespacing=1.0)
cv.plot([tx[0] - colw / 2 - 2.0, tx[2] + colw / 2 + 2.0], [base, base], color=DARK, lw=0.6)
for k in range(2):                             # 层级箭头
    cv.annotate("", xy=(tx[k + 1] - colw / 2 - 1.6, base + 3.0), xytext=(tx[k] + colw / 2 + 1.6, base + 3.0),
                arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=6))

# TF → Enpp1 GENIE3 权重（共表达模块内 5 个 TF）
yt = 44.4
cv.text(xe, yt, "TFs with Enpp1 in co-expr. module (tier 2)", ha="left", va="top", fontsize=8, fontweight="bold")
axw = axmm(xe + 10.5, 10.0, 45.0, yt - 3.6 - 10.0)
yy = np.arange(len(top5))[::-1]
sel_rank = {r.regulon: (r.top_state, int((sel.top_state[:i + 1] == r.top_state).sum()))
            for i, r in sel.reset_index(drop=True).iterrows()}
for k, r in top5.iterrows():
    rep = bool(r.regulon_reported)
    axw.barh(yy[k], r.weight * 1e3, height=0.5, color=CAF_COLOR["CAF_S03"] if rep else "white",
             ec=CAF_COLOR["CAF_S03"] if rep else GREY, lw=0.8)
    if rep:
        _, ext, ng = parse(r.regulon_reported)
        info = "regulon: " + ("ext, " if ext else "") + "%d g" % ng
        if r.regulon_reported in sel_rank:
            st, rk = sel_rank[r.regulon_reported]
            info += ", %s rank %d" % (st.replace("CAF_", ""), rk)
        txt = info + "\nEnpp1 pruned"
    else:
        txt = "no regulon"
    axw.text(r.weight * 1e3 + 0.5, yy[k], txt, va="center", ha="left", fontsize=8, linespacing=1.0,
             color=DARK if rep else GREY, clip_on=False)
axw.set_yticks(yy); axw.set_yticklabels(top5["TF"])
axw.set_xlim(0, 18.5); axw.set_xticks([0, 5, 10, 15])
axw.set_ylim(-0.55, len(top5) - 0.45)
axw.set_xlabel("GENIE3 weight (× 0.001)", labelpad=1.5)   # 纯文本，避免 mathtext 上标 < 5.5 pt
axw.tick_params(axis="y", length=0)
axw.spines["left"].set_visible(False)
print("right edge of TF annotation ~", round(xe + 10.5 + 45.0 * (top5.weight.max() * 1e3 + 0.5) / 18.5 + 12, 1), "of", W)

save_panel(fig, OUT, NAME)
print(vals[["regulon", "top_state", "delta_top_state", "n_genes", "max_mean_auc", "enpp1_coexpr_module"]].to_string())
print(top5.to_string())
