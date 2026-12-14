# -*- coding: utf-8 -*-
"""Fig4_b  CAF 状态身份指纹：marker dot plot（每状态 top 6 + 参照基因）+ 顶部 log2FC 条 + 右侧 Hallmark GSEA NES 热条

数据源（真实结果，只读）：
    结果章节标准化模块/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results/
        03_differential/R04_A005__P06__caf_state_positive_markers.tsv.gz
            列：gene, avg_log2FC, pct.1, pct.2, p_val_adj, cluster（one-vs-rest，P06 Seurat FindAllMarkers）
        04_pathway/R04_A014__P06__hallmark_gsea_by_caf_state.tsv
            列：Description, NES, pvalue, p.adjust, caf_state（P06 只检验了 7 个 Hallmark 集合）
        01_overview/R04_A023__P06_derived_extract__CAF_fastMNN_embedding.tsv.gz   列：cell_id, caf_state
    计算分析结果_严格模板复现版/P05_nmf_states/normalized/p01_log_normalized.h5ad
        376 个 CAF × 选定基因的 log-normalized 表达 → 每状态 % 表达细胞（>0）与平均表达
    计算分析结果_严格模板复现版/P06_caf_state_regulon/core/caf_state_all_gene_differential.tsv.gz
        全基因 × 4 状态 one-vs-rest 表：参照基因的 S03 vs rest avg_log2FC / p_val_adj（顶部条带参照组）
marker 选择规则（写入 README）：每状态从 A005 取 p_val_adj < 0.05、avg_log2FC > 0、pct.1 ≥ 0.40、
    pct.1 − pct.2 ≥ 0.15；去除核糖体 Rps/Rpl、线粒体 mt-、血红蛋白 Hb[ab]-、未注释 Gm#### / *Rik；
    按 avg_log2FC 降序取前 6（已被前一状态选中的基因跳过）。另加预设参照基因 Acta2、Tagln、Postn（收缩/ECM）与 Enpp1（靶点），不参与排序。
顶部条带：各 marker 在其所属状态的 one-vs-rest avg_log2FC（A005，即排序依据）；参照组为 S03 vs rest（全基因表），
    p_val_adj ≥ 0.05 画灰色并标 n.s.（Enpp1：p_adj = 0.97）。
P13 结论号：Q03（状态身份注释；marker/Hallmark 为注释，不证明谱系独立）
统计单位：GSEA 与 marker 检验为 P06 细胞层面的注释性统计，不是文库层推断；图中不加星号。
雕琢（2026-10-28）：按版面目标 177 × 62 mm 重绘；marker 5 → 6；新增顶部 log2FC 条带、状态细胞数、NES 格内数值。
运行：python scripts/main/Fig4_b_identity_fingerprint.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import os, re
import numpy as np
import pandas as pd
import anndata as ad
import matplotlib as mpl
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize, to_rgb
from matplotlib.cm import ScalarMappable
from matplotlib.transforms import blended_transform_factory

mpl.rcParams["hatch.linewidth"] = 0.4

OUT = SOP + "/01_主图单图/Fig4"
SRC = OUT + "/source_data"
R04 = MOD + "/Module_R04_ENPP1_high_ECM_CAF核心状态/02_results"
F_MK = R04 + "/03_differential/R04_A005__P06__caf_state_positive_markers.tsv.gz"
F_GS = R04 + "/04_pathway/R04_A014__P06__hallmark_gsea_by_caf_state.tsv"
F_EMB = R04 + "/01_overview/R04_A023__P06_derived_extract__CAF_fastMNN_embedding.tsv.gz"
F_ALL = RES + "/P06_caf_state_regulon/core/caf_state_all_gene_differential.tsv.gz"
F_H5 = RES + "/P05_nmf_states/normalized/p01_log_normalized.h5ad"
STATES = ["CAF_S01", "CAF_S02", "CAF_S03", "CAF_S04"]
NTOP = 6
REF_GENES = ["Acta2", "Tagln", "Postn", "Enpp1"]
EXCL = re.compile(r"^(?:Rp[sl]\d|mt-|Hb[ab]-|Gm\d)|Rik$")
HALL = [("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "EMT"),
        ("HALLMARK_TGF_BETA_SIGNALING", "TGF-β"),
        ("HALLMARK_ANGIOGENESIS", "Angiogenesis"),
        ("HALLMARK_HYPOXIA", "Hypoxia"),
        ("HALLMARK_INFLAMMATORY_RESPONSE", "Inflammatory"),
        ("HALLMARK_INTERFERON_GAMMA_RESPONSE", "IFN-γ resp."),
        ("HALLMARK_INTERFERON_ALPHA_RESPONSE", "IFN-α resp.")]
FDR_NS = 0.25

# ── marker 选择 ───────────────────────────────────────────────────
mk = pd.read_csv(F_MK, sep="\t")
blocks, used, sel_rows = [], set(), []
for st in STATES:
    m = mk[(mk["cluster"] == st) & (mk["p_val_adj"] < 0.05) & (mk["avg_log2FC"] > 0)
           & (mk["pct.1"] >= 0.40) & ((mk["pct.1"] - mk["pct.2"]) >= 0.15)]
    m = m[~m["gene"].str.contains(EXCL)].sort_values("avg_log2FC", ascending=False)
    m = m[~m["gene"].isin(used) & ~m["gene"].isin(REF_GENES)].head(NTOP)
    assert len(m) == NTOP
    blocks.append((st, m["gene"].tolist())); used |= set(m["gene"])
    sel_rows.append(m.assign(block=st))
blocks.append(("REF", REF_GENES))
genes = [g for _, gs in blocks for g in gs]
sel = pd.concat(sel_rows)

# ── 每状态 % 表达与平均表达（h5ad，backed 只取 376 细胞 × 选定基因） ─────────
emb = pd.read_csv(F_EMB, sep="\t", usecols=["cell_id", "caf_state"])
n_state = emb["caf_state"].value_counts().reindex(STATES)
a = ad.read_h5ad(F_H5, backed="r")
idx = a.obs_names.get_indexer(emb["cell_id"]); assert (idx >= 0).all()
sub = a[np.sort(idx)].to_memory(); a.file.close()
X = sub[:, genes].X
X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
ex = pd.DataFrame(X, index=sub.obs_names, columns=genes).reindex(emb["cell_id"])
ex["caf_state"] = emb["caf_state"].to_numpy()
pct = ex.groupby("caf_state")[genes].agg(lambda v: (v > 0).mean()).reindex(STATES)
avg = ex.groupby("caf_state")[genes].mean().reindex(STATES)
z = (avg - avg.mean(0)) / avg.std(0, ddof=1)
# 交叉核对 % 表达与 A005 pct.1（四舍五入到 3 位）
for _, r in sel.iterrows():
    assert abs(pct.loc[r["cluster"], r["gene"]] - r["pct.1"]) < 0.0015, (r["gene"], r["cluster"])

allg = pd.read_csv(F_ALL, sep="\t")
ref_tab = allg[allg["gene"].isin(REF_GENES)].pivot(index="gene", columns="caf_state",
                                                    values=["avg_log2FC", "p_val_adj"])
# 交叉核对：A005 的 marker 统计量与全基因表一致
chk = sel.merge(allg, left_on=["gene", "cluster"], right_on=["gene", "caf_state"], suffixes=("", "_all"))
assert len(chk) == len(sel) and np.allclose(chk["avg_log2FC"], chk["avg_log2FC_all"])
# 顶部条带：marker = 所属状态 one-vs-rest log2FC；参照组 = S03 vs rest
ref03 = allg[(allg["caf_state"] == "CAF_S03") & allg["gene"].isin(REF_GENES)].set_index("gene").reindex(REF_GENES)
trk = [(r["gene"], r["avg_log2FC"], r["p_val_adj"], r["cluster"]) for _, r in sel.iterrows()]
trk += [(g, ref03.loc[g, "avg_log2FC"], ref03.loc[g, "p_val_adj"], "CAF_S03") for g in REF_GENES]
assert [t[0] for t in trk] == genes

gs = pd.read_csv(F_GS, sep="\t")
nes = gs.pivot(index="caf_state", columns="ID", values="NES").reindex(STATES)[[h for h, _ in HALL]]
fdr = gs.pivot(index="caf_state", columns="ID", values="p.adjust").reindex(STATES)[[h for h, _ in HALL]]
assert nes.notna().all().all()

os.makedirs(SRC, exist_ok=True)
long = (pct.stack().rename("pct_expressing").to_frame()
        .join(avg.stack().rename("mean_lognorm")).join(z.stack().rename("scaled_mean_z")))
long.index.names = ["caf_state", "gene"]
long.to_csv(SRC + "/Fig4_b_dotplot_values.tsv", sep="\t")
ref_rows = ref03.reset_index()[["gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"]].assign(block="REF_S03_vs_rest")
pd.concat([sel[["block", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"]],
           ref_rows[["block", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"]]]).to_csv(
    SRC + "/Fig4_b_selected_markers.tsv", sep="\t", index=False)
(nes.stack().rename("NES").to_frame().join(fdr.stack().rename("FDR"))
    .to_csv(SRC + "/Fig4_b_hallmark_nes.tsv", sep="\t"))

# ── 布局（全部以 mm 计；保存时 bbox tight 裁边） ───────────────────────
GAP = 0.7                         # 区块间隔（基因单位）
xpos, x = [], 0.0
bounds = []
for bi, (st, gl) in enumerate(blocks):
    x0 = x
    for g in gl:
        xpos.append(x); x += 1
    bounds.append((st, x0 - 0.5, x - 0.5))
    x += GAP
xmax_dot = xpos[-1] + 0.5
nH = len(HALL)
U = 3.37                          # 每个基因列宽 (mm)；2026-11-24 8 pt 版（v1 3.98 @ 7 pt）
UH = 8.2                          # 每个 Hallmark 列宽 (mm)（v1 6.0；8 pt 格内数值需更宽）
RH = 7.0                          # 每个状态行高 (mm)（v1 7.7）
TH = 8.5                          # 顶部 log2FC 条带高 (mm)（v1 7.4）
W, H = 190, 72                    # 画布 (mm)；保存时 bbox tight
fig = plt.figure(figsize=(W * MM, H * MM))
def ax_mm(x, y, w, h, **kw):
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)
ny = len(STATES)
xl_dot = (-0.6, xmax_dot + 0.1)
X0 = 10.0
yHdr = H - 5.0                    # 顶部区块标题色条底边
yT1 = yHdr - 0.9; yT0 = yT1 - TH  # 条带上下边
Y1 = yT0 - 1.0; Y0 = Y1 - ny * RH # dot plot 上下边
wD = (xl_dot[1] - xl_dot[0]) * U
axD = ax_mm(X0, Y0, wD, ny * RH)
axT = ax_mm(X0, yT0, wD, TH, sharex=axD)
xH0 = X0 + wD + 3.0
axH = ax_mm(xH0, Y0, nH * UH, ny * RH, sharey=axD)
ypos = {st: ny - 1 - i for i, st in enumerate(STATES)}     # S01 在最上
# S03 行淡红底带
axD.add_patch(Rectangle((xl_dot[0], ypos["CAF_S03"] - 0.5), xl_dot[1] - xl_dot[0], 1, fc=CAF_COLOR["CAF_S03"],
                        alpha=0.10, lw=0, zorder=0))

# dot plot
SMAX = 64.0                       # pct = 100% 时的 marker 面积 (pt^2)（v1 80；列宽收窄后防止相邻点相接，图例同步）
def s_of(p): return SMAX * p
norm_z = Normalize(-1.5, 1.5)
for gi, g in enumerate(genes):
    for st in STATES:
        p = pct.loc[st, g]
        if p <= 0:
            continue
        axD.scatter(xpos[gi], ypos[st], s=s_of(p), c=[CMAP_EXPR(norm_z(np.clip(z.loc[st, g], -1.5, 1.5)))],
                    edgecolors=DARK, linewidths=0.3, zorder=3)
axD.set_xlim(*xl_dot); axD.set_ylim(-0.5, ny - 0.5)
axD.set_xticks(xpos); axD.set_xticklabels(genes, rotation=90, fontstyle="italic")
for t in axD.get_xticklabels():
    if t.get_text() == "Enpp1":
        t.set_fontweight("bold")
axD.set_yticks([])
for st in STATES:                 # 状态名 + 细胞数
    axD.text(xl_dot[0] - 0.25, ypos[st] + 0.14, st.replace("CAF_", ""), ha="right", va="center", fontsize=FONT_PT,
             fontweight="bold", color=CAF_COLOR[st])
    axD.text(xl_dot[0] - 0.25, ypos[st] - 0.22, f"n={n_state[st]}", ha="right", va="center", fontsize=FONT_PT,
             color=GREY)
axD.tick_params(length=0, pad=1.5)
for sp in axD.spines.values():
    sp.set_visible(False)
for st, xa, xb in bounds[1:]:
    axD.axvline(xa - GAP / 2, color=LIGHT, lw=0.5, zorder=1)
    axT.axvline(xa - GAP / 2, color=LIGHT, lw=0.5, zorder=1)

# 顶部区块标题（x = 数据坐标，y = figure 坐标）
trD = blended_transform_factory(axD.transData, fig.transFigure)
for st, xa, xb in bounds:
    col = CAF_COLOR.get(st, GREY)
    lab = st.replace("CAF_", "") + " markers" if st != "REF" else "Reference"
    fig.add_artist(Rectangle((xa + 0.05, yHdr / H), xb - xa - 0.1, 0.6 / H, fc=col, lw=0, transform=trD))
    fig.text((xa + xb) / 2, (yHdr + 1.0) / H, lab, ha="center", va="bottom", fontsize=FONT_PT,
             color=col if st != "REF" else DARK, transform=trD)

# 顶部 log2FC 条带
for gi, (g, v, q, st) in enumerate(trk):
    col = CAF_COLOR[st] if q < 0.05 else NS_COLOR
    axT.bar(xpos[gi], v, width=0.62, color=col, lw=0, zorder=3)
    if q >= 0.05:
        axT.text(xpos[gi], v + 0.12, "n.s.", ha="center", va="bottom", fontsize=FONT_PT, color=GREY, zorder=4)
rx = (bounds[-1][1] + bounds[-1][2]) / 2
axT.text(rx, 2.95, "S03 vs rest", ha="center", va="top", fontsize=FONT_PT, color=GREY)
axT.set_ylim(0, 3.0); axT.set_yticks([0, 2])
axT.tick_params(axis="y", labelsize=FONT_PT, length=1.5, width=0.5, pad=1)
axT.tick_params(axis="x", bottom=False, labelbottom=False)
axT.axhline(0, color=DARK, lw=0.5, zorder=2)
for k in ("top", "right", "bottom"):
    axT.spines[k].set_visible(False)
axT.spines["left"].set_linewidth(0.5)
fig.text((X0 - 3.0) / W, (yT0 + TH / 2) / H, "log2FC\nvs rest", ha="right", va="center", fontsize=FONT_PT,
         linespacing=1.0, rotation=90, multialignment="center")

# Hallmark NES 热条（格内写 NES）
norm_n = Normalize(-2, 2)
for j, (hid, lab) in enumerate(HALL):
    for st in STATES:
        v, q = nes.loc[st, hid], fdr.loc[st, hid]
        txt = f"{v:.2f}".replace("-", "−")
        if q > FDR_NS:
            axH.add_patch(Rectangle((j - 0.5, ypos[st] - 0.5), 1, 1, fc=NS_COLOR, ec="white", lw=0.5,
                                    hatch="//////", zorder=2))
            axH.text(j, ypos[st], txt, ha="center", va="center", fontsize=FONT_PT, color=DARK, zorder=5,
                     bbox=dict(fc=NS_COLOR, ec="none", pad=0.3))
        else:
            fc = CMAP_DIV(norm_n(v))
            axH.add_patch(Rectangle((j - 0.5, ypos[st] - 0.5), 1, 1, fc=fc, ec="white", lw=0.5, zorder=2))
            lum = np.dot(to_rgb(fc), [0.299, 0.587, 0.114])
            axH.text(j, ypos[st], txt, ha="center", va="center", fontsize=FONT_PT,
                     color="white" if lum < 0.55 else DARK, zorder=5)
axH.add_patch(Rectangle((-0.5, ypos["CAF_S03"] - 0.5), nH, 1, fc="none", ec=CAF_COLOR["CAF_S03"], lw=0.8,
                        zorder=4, clip_on=False))
axH.set_xlim(-0.5, nH - 0.5)
axH.set_xticks(range(nH)); axH.set_xticklabels([l for _, l in HALL], rotation=90)
axH.tick_params(axis="x", length=0, pad=1.5)
axH.tick_params(axis="y", left=False, labelleft=False)
for sp in axH.spines.values():
    sp.set_visible(False)
trH = blended_transform_factory(axH.transData, fig.transFigure)
fig.add_artist(Rectangle((-0.45, yHdr / H), nH - 0.1, 0.6 / H, fc=DARK, lw=0, transform=trH))
fig.text((nH - 1) / 2, (yHdr + 1.0) / H, "Hallmark GSEA", ha="center", va="bottom", fontsize=FONT_PT, transform=trH)

# NES 色条与 FDR 斜线图例：放在热条正上方（条带高度内）
def hbar(x, y, w, cmap, norm, ticks, label, labw):
    cax = ax_mm(x, y, w, 1.4)
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.outline.set_linewidth(0.5); cb.set_ticks(ticks)
    cb.set_ticklabels([f"{t:g}".replace("-", "−") for t in ticks])
    cb.ax.tick_params(width=0.5, length=1.2, pad=0.8, labelsize=FONT_PT)
    fig.text((x - 1.0) / W, (y + 0.7) / H, label, ha="right", va="center", fontsize=FONT_PT)
    return cb
yNb = yT0 + 3.6
hbar(xH0 + 6.0, yNb, 14, CMAP_DIV, norm_n, [-2, 0, 2], "NES", 5)
hx = xH0 + 6.0 + 14 + 2.6
cax = ax_mm(hx, yNb - 0.4, 2.4, 2.2)
cax.add_patch(Rectangle((0, 0), 1, 1, fc=NS_COLOR, ec="white", lw=0.5, hatch="//////"))
cax.set_xlim(0, 1); cax.set_ylim(0, 1); cax.axis("off")
fig.text((hx + 3.0) / W, (yNb + 0.7) / H, f"FDR > {FDR_NS}", ha="left", va="center", fontsize=FONT_PT)

# ── 底部图例：放在基因标签正下方，单行（标题在左） ──────────────────────
fig.canvas.draw()
rdr = fig.canvas.get_renderer()
tb = axD.get_tightbbox(rdr).transformed(fig.dpi_scale_trans.inverted())   # inch
y_lab = tb.y0 / MM                                                       # 基因标签底部 (mm)
yc = y_lab - 3.0                                                         # 图例中线 (mm)
axL = ax_mm(X0, yc - 2.5, 60, 5.0); axL.axis("off")
axL.set_xlim(0, 60); axL.set_ylim(-2.5, 2.5)
axL.text(0, 0, "% expressing", ha="left", va="center", fontsize=FONT_PT)
px = 19.5
for p in (0.25, 0.5, 0.75, 1.0):
    r_mm = np.sqrt(s_of(p)) / 2 / 72 * 25.4
    axL.scatter(px + r_mm, 0, s=s_of(p), c="white", edgecolors=DARK, linewidths=0.4, clip_on=False)
    axL.text(px + 2 * r_mm + 0.6, 0, f"{int(p * 100)}", ha="left", va="center", fontsize=FONT_PT)
    px += 2 * r_mm + 0.6 + (3.6 if p < 1 else 4.9) + 1.6
hbar(X0 + 82.0, yc - 0.1, 16, CMAP_EXPR, norm_z, [-1.5, 0, 1.5], "Scaled expr. (z)", 0)

save_panel(fig, OUT, "Fig4_b_identity_fingerprint")
print("size (mm):", panel_size_mm(OUT + "/Fig4_b_identity_fingerprint.pdf"))

pd.set_option("display.width", 200)
print(sel[["block", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"]].to_string(index=False))
print((pct * 100).round(0).astype(int)[genes].T)
print(avg.round(3)[REF_GENES])
print(ref_tab.round(4))
print(n_state)
print(nes.round(2).T); print(fdr.T.map(lambda v: f"{v:.2g}"))
