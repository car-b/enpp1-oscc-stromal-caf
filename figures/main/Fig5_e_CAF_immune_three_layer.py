# -*- coding: utf-8 -*-
"""Fig5_e  CAF → 免疫接收者的三层通讯（CellPhoneDB × NicheNet × 伪 bulk 靶基因）

数据源（只读真实结果，结果章节标准化模块/Module_R05_CAF_髓系通讯与较弱CD8分支/02_results/）：
    05_communication/R05_A005__caf_immune_three_layer_evidence.tsv.gz  完整三层候选（431 行，three_layer_complete 全 TRUE）
    05_communication/R05_A006__six_priority_candidate_axes.tsv         6 条优先轴（target_FDR）
    05_communication/R05_A007__cpdb_nichenet_lr_intersection.tsv.gz    L–R 层（CPDB ∩ NicheNet 配体–受体）
    05_communication/R05_A008__nichenet_weighted_ligand_target_links.tsv.gz  配体–靶权重（核对用）
    05_communication/R05_A009__context_receiver_contrast_summary.tsv    各 context × receiver × contrast 的 PASS / EMPTY_VALID
    01_overview/R05_A002__cell_coverage_summary.tsv                     细胞数
P13 结论号：Q04（主：完整通讯线索集中于破骨样髓系，CD8 闭环较弱；上限=配体受体靶基因共变候选）、
            Q09（联合组相对对照效应不能代替交互项；C5/INT 全部 EMPTY_VALID）、Q10（不得写成 ENPP1–cGAMP 直接通讯）
统计单位：靶基因层来自 P03 文库级伪 bulk（每臂 n=2）；CPDB/NicheNet 为细胞层面的候选打分，不是重复检验。
输出：01_主图单图/Fig5/Fig5_e_CAF_immune_three_layer.{pdf,png} + _values.tsv
"""
import sys, os
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *
import numpy as np, pandas as pd
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D
import matplotlib.colorbar as mcb

R05 = MOD + "/Module_R05_CAF_髓系通讯与较弱CD8分支/02_results"
OUT = SOP + "/01_主图单图/Fig5"
NAME = "Fig5_e_CAF_immune_three_layer"

a5 = pd.read_csv(R05 + "/05_communication/R05_A005__caf_immune_three_layer_evidence.tsv.gz", sep="\t")
a6 = pd.read_csv(R05 + "/05_communication/R05_A006__six_priority_candidate_axes.tsv", sep="\t")
a7 = pd.read_csv(R05 + "/05_communication/R05_A007__cpdb_nichenet_lr_intersection.tsv.gz", sep="\t")
a8 = pd.read_csv(R05 + "/05_communication/R05_A008__nichenet_weighted_ligand_target_links.tsv.gz", sep="\t")
a9 = pd.read_csv(R05 + "/05_communication/R05_A009__context_receiver_contrast_summary.tsv", sep="\t")
a2 = pd.read_csv(R05 + "/01_overview/R05_A002__cell_coverage_summary.tsv", sep="\t")
assert a5["three_layer_complete"].all() and len(a5) == 431
# A005 的配体–靶权重应与 A008 一致
chk = a5.merge(a8, on=["ligand", "target", "context", "receiver", "contrast"], suffixes=("", "_a8"))
assert len(chk) == len(a5) and np.allclose(chk["weight"], chk["weight_a8"])

SENDER = "CAF_S03"
RECV = ["Osteoclast_like_myeloid", "CD8_T", "Macrophage_myeloid", "Dendritic", "NK", "Neutrophil_myeloid"]
RECV_SHORT = {"Osteoclast_like_myeloid": "Osteoclast-like", "CD8_T": "Cycling CD8 T", "Macrophage_myeloid": "Macrophage",
              "Dendritic": "Dendritic", "NK": "NK", "Neutrophil_myeloid": "Neutrophil"}
LR = [("SPP1", "CD44"), ("TGFB3", "TGFBR3"), ("CCL11", "CCR3"), ("MIF", "EGFR"),
      ("CCL19", "CCR7"), ("CXCL12", "CXCR4"), ("MDK", "LRP1")]
# 配体分组配色（validate_palette.js 通过：亮度带、彩度、相邻 CVD ΔE≥10.8、正常视觉 ΔE≥20.3）
LIG_GROUP = [("CXCL12", ["CXCL12"], "#C2185B"), ("CCL19", ["CCL19"], "#2C7FB8"),
             ("CCL11", ["CCL11"], "#C9A227"), ("TGFB3", ["TGFB3"], "#3B8B3A"),
             ("SPP1", ["SPP1"], "#8C6BB1"), ("MIF", ["MIF"], "#E07B39"),
             ("PROS1/GAS6", ["PROS1", "GAS6"], "#2A9D8F"), ("FGF1/2/7/18", ["FGF1", "FGF2", "FGF7", "FGF18"], "#9A5B1E")]
OTHER_C = LIGHT

def lig_group(l):
    for name, mem, _ in LIG_GROUP:
        if l in mem:
            return name
    return "other"

# ── 左：完整三层候选计数 ──
a5["lig_group"] = a5["ligand"].map(lig_group)
cnt = a5.groupby(["receiver", "context", "lig_group"]).size().unstack("lig_group", fill_value=0)
tot = a5.groupby(["receiver", "context"]).size()
uniq = a5.groupby(["receiver", "context"]).agg(n_LR=("interacting_pair", "nunique"), n_ligand=("ligand", "nunique"),
                                               n_target=("target", "nunique"),
                                               contrasts=("contrast", lambda s: ",".join(sorted(s.unique()))))
n_other_lig = a5.loc[a5.lig_group == "other", "ligand"].nunique()

# ── 右：代表轴点图 ──
s5 = a5[a5.context == SENDER]; s7 = a7[a7.context == SENDER]
ncell = a2[a2.context == SENDER].set_index("cell_type")["n_cells"]
npass = a9[a9.context == SENDER].groupby("receiver")["status"].apply(lambda s: (s == "PASS").sum())
nctr = a9[a9.context == SENDER].groupby("receiver").size()

def lead_link(sub, lig, rec, rcp):
    """A006 优先轴若存在则用之；否则取配体活性（pearson）最高的对比，再取该对比下 ligand–target weight 最高的靶。"""
    f = a6[(a6.sender_context == SENDER) & (a6.receiver == rec) & (a6.ligand == lig) & (a6.receptor == rcp)]
    if len(f):
        f = f.sort_values(["target_FDR", "ligand_target_weight"], ascending=[True, False]).iloc[0]
        return dict(target=f.target, contrast=f.contrast, FDR=f.target_FDR, raw_p=f.target_raw_p,
                    weight=f.ligand_target_weight, source="A006 " + f.finding_id)
    best_c = sub.sort_values("pearson", ascending=False).iloc[0]["contrast"]
    r = sub[sub.contrast == best_c].sort_values("weight", ascending=False).iloc[0]
    return dict(target=r.target, contrast=r.contrast, FDR=r.adj_p_value, raw_p=r.p_value, weight=r.weight,
                source="A005 (max-pearson contrast, max weight)")

dots = []
for i, (lig, rcp) in enumerate(LR):
    for j, rec in enumerate(RECV):
        sub = s5[(s5.ligand == lig) & (s5.receptor == rcp) & (s5.receiver == rec)]
        lr = s7[(s7.ligand == lig) & (s7.receptor == rcp) & (s7.receiver == rec)]
        if len(sub):
            top = sub.sort_values("pearson", ascending=False).iloc[0]
            d = dict(row=i, col=j, ligand=lig, receptor=rcp, receiver=rec, layer="three_layer",
                     cpdb_mean=sub.cpdb_mean.iloc[0], cpdb_p=sub.cpdb_p_value.iloc[0],
                     pearson_max=top.pearson, pearson_contrast=top.contrast,
                     n_links=len(sub), contrasts=",".join(sorted(sub.contrast.unique())),
                     targets=",".join(sorted(sub.target.unique())),
                     min_FDR=sub.adj_p_value.min(), min_raw_p=sub.p_value.min())
            d.update({"lead_" + k: v for k, v in lead_link(sub, lig, rec, rcp).items()})
            dots.append(d)
        elif len(lr):
            dots.append(dict(row=i, col=j, ligand=lig, receptor=rcp, receiver=rec, layer="LR_only",
                             cpdb_mean=lr.cpdb_mean.iloc[0], cpdb_p=lr.cpdb_p_value.iloc[0]))
dots = pd.DataFrame(dots)
os.makedirs(OUT, exist_ok=True)
dots.to_csv(os.path.join(OUT, NAME + "_values.tsv"), sep="\t", index=False)
summ = cnt.join(tot.rename("total")).join(uniq)
summ.to_csv(os.path.join(OUT, NAME + "_counts.tsv"), sep="\t")

# ════════════════════════ 绘图 ════════════════════════
# 雕琢（2026-10-28）：按组图整行宽度重绘，成品目标 177 × 58 mm。
# 画布 cv 覆盖整张 figure，save_panel(bbox tight, pad 0.8 mm) 四周各外延 0.8 mm → 画布取 175.4 × 56.4。
W, H = 174.0, 60.0   # 2026-11-24：8 pt 版（v1 175.4 × 56.4 @ 7/6 pt）
FS_S = FONT_PT  # 注释小字（2026-11-24 起统一 8 pt）
fig = plt.figure(figsize=(W * MM, H * MM))
cv = fig.add_axes([0, 0, 1, 1]); cv.set_xlim(0, W); cv.set_ylim(0, H); cv.axis("off")
def axmm(x, y, w, h): return fig.add_axes([x / W, y / H, w / W, h / H])

# ---------- 左：堆叠条 ----------
BX, BW = 13.5, 46.0                      # 条形图轴左缘与宽（mm）
XMAX = 240
axb = axmm(BX, 25.6, BW, 30.8)
bars = [("Osteoclast_like_myeloid", "CAF_S03", 4.55), ("Osteoclast_like_myeloid", "CAF_all", 3.65),
        ("CD8_T", "CAF_S03", 1.35), ("CD8_T", "CAF_all", 0.45)]
order = [g[0] for g in LIG_GROUP] + ["other"]
colors = {g[0]: g[2] for g in LIG_GROUP}; colors["other"] = OTHER_C
for rec, ctx, y in bars:
    left = 0
    for g in order:
        v = cnt.loc[(rec, ctx), g] if g in cnt.columns else 0
        if v > 0:
            axb.barh(y, v, left=left, height=0.66, color=colors[g], ec="white", lw=0.4)
            left += v
    axb.text(left + 3, y, str(int(tot.loc[(rec, ctx)])), va="center", ha="left")
xlab = -1.0 / BW * XMAX                  # 接收者标题左缘：轴左缘外 1 mm
for rec, y in [("Osteoclast_like_myeloid", 5.0), ("CD8_T", 1.8)]:
    sub = a5[a5.receiver == rec]
    s_, nt = len(sub), sub.target.nunique()
    tdesc = f"{nt} targets" if nt > 1 else f"1 target ({sub.target.iloc[0]})"
    axb.text(xlab, y + 0.62, "→ " + RECV_SHORT[rec], ha="left", va="bottom", fontweight="bold",
             color=CELLTYPE_COLOR[rec])
    axb.text(xlab, y + 0.0, f"Σ {s_} links; {tdesc}", ha="left", va="bottom", fontsize=FS_S, color=DARK)
axb.set_yticks([b[2] for b in bars]); axb.set_yticklabels(["CAF_S03", "all CAF"] * 2)
axb.set_ylim(0.0, 6.3); axb.set_xlim(0, XMAX)
axb.set_xticks([0, 50, 100, 150, 200]); axb.tick_params(axis="y", length=0)
axb.spines["left"].set_visible(False)
axb.set_xlabel("Complete three-layer links (n)")
cv.text(0.3, H - 0.3, "Complete three-layer links", ha="left", va="top", fontweight="bold")

# 配体图例（3 列）
hs = [Patch(fc=colors[g], ec="none", label=g) for g in order[:-1]] + \
     [Patch(fc=OTHER_C, ec="none", label=f"other ({n_other_lig} ligands)")]
fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(1.0 / W, 17.0 / H), ncol=3, frameon=False,
           handlelength=0.9, handleheight=0.7, columnspacing=1.0, labelspacing=0.3, borderaxespad=0, borderpad=0,
           title="Ligand", title_fontsize=FONT_PT, alignment="left")

# ---------- 右：代表轴点图 ----------
gx, gy, cw, rh = 91.5, 24.8, 7.2, 3.9     # 网格左下角、列宽、行高（mm）（v1 21.2 / 4.1）
nrow = len(LR)
axd = axmm(gx, gy, cw * len(RECV), rh * nrow)
axd.set_xlim(-0.5, len(RECV) - 0.5); axd.set_ylim(nrow - 0.5, -0.5); axd.axis("off")
cmap = LinearSegmentedColormap.from_list("seqtr", [CMAP_SEQ(x) for x in np.linspace(0.3, 1.0, 64)])
cnorm = LogNorm(1, 200)
PMAX, SMAX = 0.08, 100.0
def psize(p): return SMAX * p / PMAX
XR0 = 65.0                                 # 右半区左缘
# 行高亮 CXCL12–CXCR4
ih = [k for k, lr in enumerate(LR) if lr[0] == "CXCL12"][0]
cv.add_patch(Rectangle((XR0, gy + rh * (nrow - 1 - ih)), W - XR0 - 0.3, rh, fc="#FBE6EE", ec="none", zorder=0))
for k in range(nrow):
    for j in range(len(RECV)):
        axd.plot(j, k, marker="o", ms=1.0, color=LIGHT, zorder=0)
for _, d in dots.iterrows():
    c = cmap(cnorm(d.cpdb_mean))
    if d.layer == "three_layer":
        axd.scatter(d.col, d.row, s=psize(d.pearson_max), fc=c, ec=DARK, lw=0.5, zorder=3)
    else:
        axd.scatter(d.col, d.row, s=22, fc="white", ec=c, lw=1.2, zorder=3)
axd.axvline(1.5, color=GREY, lw=0.5, ls=(0, (2, 1.5)))
# 行标签（配体色块放在标签与网格之间）
for k, (lig, rcp) in enumerate(LR):
    yk = gy + rh * (nrow - 1 - k) + rh / 2
    cv.text(gx - 2.6, yk, f"{lig}–{rcp}", ha="right", va="center",
            fontweight="bold" if lig == "CXCL12" else "normal")
    cv.add_patch(Rectangle((gx - 2.0, yk - 0.9), 1.1, 1.8,
                           fc=colors.get(lig, "white"), ec="none" if lig in colors else GREY, lw=0.5))
# 顶部分组标注
ytop = gy + rh * nrow
cv.plot([gx + 0.4, gx + 2 * cw - 0.4], [ytop + 0.8] * 2, color=DARK, lw=0.75)
cv.text(gx + cw, ytop + 1.1, "3 layers", ha="center", va="bottom", fontsize=FS_S)
cv.plot([gx + 2 * cw + 0.4, gx + 6 * cw - 0.4], [ytop + 0.8] * 2, color=GREY, lw=0.75)
cv.text(gx + 4 * cw, ytop + 1.1, "target layer empty", ha="center", va="bottom", fontsize=FS_S, color=GREY)
cv.text(XR0 + 0.5, H - 0.3, "Representative axes, sender CAF_S03", ha="left", va="top", fontweight="bold")
# 底部信息行：细胞数、NicheNet PASS 对比数
for lab, yy, vals in [("cells", gy - 1.7, [str(int(ncell[r])) for r in RECV]),
                      ("with links", gy - 4.9, [f"{int(npass[r])}/{int(nctr[r])}" for r in RECV])]:
    cv.text(gx - 1.0, yy, lab, ha="right", va="center", fontsize=FS_S, color=GREY)
    for j, v in enumerate(vals):
        cv.text(gx + cw * (j + 0.5), yy, v, ha="center", va="center", fontsize=FS_S,
                color=DARK if (lab != "with links" or v[0] != "0") else GREY)
# 列标签（旋转 45°）+ 接收者色块
for j, rec in enumerate(RECV):
    xj = gx + cw * (j + 0.5)
    cv.add_patch(Rectangle((xj - 0.75, gy - 8.3), 1.5, 1.5, fc=CELLTYPE_COLOR[rec], ec="none"))
    cv.text(xj + 0.6, gy - 8.9, RECV_SHORT[rec], rotation=45, ha="right", va="top", rotation_mode="anchor")

# 右侧小字表：lead target · FDR
tx = gx + cw * len(RECV) + 2.0
TOFF = 17.0                                # 第二列（CD8 T）相对偏移
cv.text(tx, ytop + 3.5, "Lead target · FDR", ha="left", va="bottom", fontsize=FS_S, fontweight="bold")
cv.text(tx, ytop + 0.4, "Osteo.", ha="left", va="bottom", fontsize=FS_S, color=CELLTYPE_COLOR["Osteoclast_like_myeloid"])
cv.text(tx + TOFF, ytop + 0.4, "CD8 T", ha="left", va="bottom", fontsize=FS_S, color=CELLTYPE_COLOR["CD8_T"])
for k, (lig, rcp) in enumerate(LR):
    yk = gy + rh * (nrow - 1 - k) + rh / 2
    sub = dots[(dots.ligand == lig) & (dots.layer == "three_layer")]
    if len(sub) == 0:
        cv.text(tx, yk, "L–R layer only", ha="left", va="center", fontsize=FS_S, style="italic", color=DARK)
        continue
    for rec, off in [("Osteoclast_like_myeloid", 0.0), ("CD8_T", TOFF)]:
        r = sub[sub.receiver == rec]
        txt = f"{r.iloc[0].lead_target} {r.iloc[0].lead_FDR:.3f}" if len(r) else "–"
        cv.text(tx + off, yk, txt, ha="left", va="center", fontsize=FS_S, color=DARK)

# ---------- 图例（表下方）：颜色 + 实/空心（上行），大小（下行） ----------
# 2026-11-24 8 pt 版：图例改为 4 行（实/空心 → CPDB 色标 → 活性标题 → 大小），全部落在表格下方 37 mm 宽内
lx = tx
cv.scatter(lx + 1.3, 20.2, s=psize(0.04), fc=GREY, ec=DARK, lw=0.5)
cv.text(lx + 3.0, 20.2, "3 layers", ha="left", va="center", fontsize=FS_S)
cv.scatter(lx + 16.3, 20.2, s=22, fc="white", ec=GREY, lw=1.2)
cv.text(lx + 18.0, 20.2, "L–R layer only", ha="left", va="center", fontsize=FS_S)
cax = axmm(lx + 0.6, 13.6, 17.0, 1.3)
cb = mcb.ColorbarBase(cax, cmap=cmap, norm=cnorm, orientation="horizontal", ticks=[1, 10, 100])
cb.set_ticklabels(["1", "10", "100"]); cb.outline.set_linewidth(0.5)
cax.tick_params(length=1.5, width=0.5, pad=1, labelsize=FS_S); cax.minorticks_off()
cv.text(lx + 19.2, 14.25, "CPDB mean", ha="left", va="center", fontsize=FS_S)
cv.text(lx, 6.6, "NicheNet ligand activity (r)", ha="left", va="center", fontsize=FS_S)
xo = lx + 1.0
for p in (0.02, 0.04, 0.08):
    r_mm = np.sqrt(psize(p)) / 72 * 25.4 / 2
    cv.scatter(xo + r_mm, 2.6, s=psize(p), fc=LIGHT, ec=DARK, lw=0.5)
    cv.text(xo + 2 * r_mm + 0.6, 2.6, f"{p:g}", ha="left", va="center", fontsize=FS_S)
    xo += 2 * r_mm + 8.2

print(save_panel(fig, OUT, NAME))
print("panel size (mm):", panel_size_mm(os.path.join(OUT, NAME + ".pdf")))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(summ.to_string()); print(dots.to_string())
