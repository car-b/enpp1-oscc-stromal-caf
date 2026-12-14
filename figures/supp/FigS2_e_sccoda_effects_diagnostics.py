# -*- coding: utf-8 -*-
"""FigS2_e  scCODA 全部效应（13 主谱系 × C1–C5，效应参数 β 的后验 + HDI 3–97%，颜色 = 包含概率，可信者实心）
          + 采样诊断（10 个正式模型 + 1 次被拒绝的 rng0 运行：acceptance rate、divergence fraction）

数据源（真实结果，只读）：
    计算分析结果_严格模板复现版/P02_composition/composition_direction_summary.tsv
        筛选 analysis_level == main_type 且 model_class == scCODA（65 行 = 13 × 5）；
        列：contrast_id, category, Final Parameter, HDI 3%, HDI 97%, Inclusion probability,
            credible_at_package_default_fdr_0.05, posterior_log2_fold_change
    计算分析结果_严格模板复现版/P02_composition/contrast_registry.tsv（C1–C5 的 target / reference 组）
    计算分析结果_严格模板复现版/P02_composition/model_run_summary.tsv
        列：analysis_level, model_class, contrast_id, reference_cell_type, acceptance_rate, divergences,
            divergence_fraction, package_acceptance_warning, num_samples
    计算分析结果_严格模板复现版/P02_composition/diagnostics/nested_state_C1_rng_retry/rng_retry_registry.tsv
        （nested_state C1 首次 rng_key=0 运行被拒：acceptance 0.407、1,312 divergences、包警告；rng_key=42 被接受）
刻度说明：HDI 3%/97% 与 Final Parameter 均在 scCODA 效应参数 β（自然对数线性预测子）尺度上；
    posterior log2FC = β/ln2 + 该对比的闭合位移（同一对比内所有 β=0 的类型共享），故点–区间画在 β 尺度，
    log2FC 数值见 README。Final Parameter = 包含时的后验均值，不包含（低于 FDR 阈值）时为 0。
    参考类别（每模型 Pertpy automatic 选择）β 固定为 0，标 "ref"。
P13 结论号：Q01（措辞上限：样本或混样池层组成关联；相对组成 ≠ 绝对浸润）。
统计单位：文库/混样池；每个对比 2 vs 2 个单位。
运行：python scripts/supp/FigS2_e_sccoda_effects_diagnostics.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize, LinearSegmentedColormap
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D

OUT = SOP + "/02_附图单图/FigS2"
P02 = RES + "/P02_composition"
summ = pd.read_csv(P02 + "/composition_direction_summary.tsv", sep="\t")
reg = pd.read_csv(P02 + "/contrast_registry.tsv", sep="\t").set_index("contrast_id")
runs = pd.read_csv(P02 + "/model_run_summary.tsv", sep="\t")
retry = pd.read_csv(P02 + "/diagnostics/nested_state_C1_rng_retry/rng_retry_registry.tsv", sep="\t")

ORDER = ["Epithelial_malignant", "T_cell_CD4_CD8", "CD8_T", "NK", "B_plasma", "Dendritic",
         "Macrophage_myeloid", "Neutrophil_myeloid", "Osteoclast_like_myeloid", "Mast",
         "CAF_fibroblast", "Endothelial", "Perivascular"]
CON = ["C1", "C2", "C3", "C4", "C5"]
G2A = {"PC-1/ENPP1 inhibitor": "ENPP1i", "anti-PD-1": "anti-PD-1", "Combination": "Combination", "Control": "Control"}

sc = summ[(summ["analysis_level"] == "main_type") & (summ["model_class"] == "scCODA")].copy()
assert len(sc) == 65 and set(sc["category"]) == set(ORDER) and set(sc["contrast_id"]) == set(CON)
sc["cred"] = sc["credible_at_package_default_fdr_0.05"].astype(str).str.lower().eq("true")
assert sc["cred"].sum() == 6
ref = runs[runs["analysis_level"] == "main_type"].set_index("contrast_id")["reference_cell_type"]
# 核对：log2FC = β/ln2 + 对比内共享位移
for c in CON:
    s = sc[sc["contrast_id"] == c]
    shift = s.loc[s["Final Parameter"] == 0, "posterior_log2_fold_change"]
    assert np.allclose(shift, shift.iloc[0])
    assert np.allclose(s["posterior_log2_fold_change"], s["Final Parameter"] / np.log(2) + shift.iloc[0], atol=1e-6)
# 核对：参考类别 HDI = [0, 0]
for c in CON:
    r = sc[(sc["contrast_id"] == c) & (sc["category"] == ref[c])].iloc[0]
    assert r["HDI 3%"] == 0 and r["HDI 97%"] == 0 and r["Inclusion probability"] == 0

CM_INC = LinearSegmentedColormap.from_list("inc", [CMAP_SEQ(x) for x in np.linspace(0.22, 1.0, 64)])
NORM = Normalize(0, 1)

# ── 版式（mm）──────────────────────────────────────────────────────
# 2026-11-24 8 pt 重排：全部文字 8 pt（v1 为 7 / 6 / 5.5 pt，74 × 68 mm 与 S2d 同行）；改为整行宽面板：
# 左 = 65 个效应（13 谱系 × C1–C5），右 = 采样诊断（acceptance / divergence + 符号图例在下）
FS = 8
nr = len(ORDER)
W = 175.0
lab_w = 32.4                       # 色块 + 谱系名（8 pt）
fg = 1.6                           # facet 间隔（相邻 facet 的 "2" 与 "-2" 分开）
fw = 13.0                          # facet 宽
rh = 3.3
hdr = 9.6                          # 顶部：臂色图例行、C# 行、目标/参考臂色块行
fb = 10.8                          # facet 数据区底边（其下：刻度 + 轴名；行标签下方：效应编码图例）
top = fb + nr * rh
H = top + hdr
eff_r = lab_w + 5 * fw + 4 * fg    # 效应块右边（≈ 101.4 mm）
dx0 = eff_r + 4.0                  # 诊断块左边
db = 15.2                          # 诊断图数据区底边（其下：C1–C5 刻度 + 两列符号图例）
ttl = 3.6                          # 诊断图标题区
ph = H - db - ttl - 0.4            # 诊断图数据区高度
fig = plt.figure(figsize=(W * MM, H * MM))
ov = fig.add_axes([0, 0, 1, 1])    # 全图 mm 坐标叠加层（图例符号用）
ov.set_xlim(0, W); ov.set_ylim(0, H); ov.axis("off")
def add_ax(l, b, w, h):
    return fig.add_axes([l / W, b / H, w / W, h / H])
def ftext(xmm, ymm, t, **kw):
    kw.setdefault("fontsize", FS)
    return fig.text(xmm / W, ymm / H, t, **kw)
def arm_sq(xmm, ymm, arm, s=1.8):
    fig.patches.append(Rectangle((xmm / W, (ymm - s / 2) / H), s / W, s / H, transform=fig.transFigure,
                                 facecolor=ARM_COLOR[arm], edgecolor=ARM_EDGE[arm], linewidth=0.5))

XL = (-2.35, 2.55)                 # 两侧留白使相邻 facet 的 "2" 与 "-2" 刻度标签不相碰
for i, ct in enumerate(ORDER):                # 行标签
    yy = top - (i + 0.5) * rh
    fig.patches.append(Rectangle((0.3 / W, (yy - 0.8) / H), 1.6 / W, 1.6 / H, transform=fig.transFigure,
                                 facecolor=CELLTYPE_COLOR[ct], edgecolor="none"))
    ftext(2.3, yy, CELLTYPE_LABEL[ct], ha="left", va="center", color=DARK)

S_CRED, S_NC = 10, 8               # 点面积（pt²）
for j, c in enumerate(CON):
    xl = lab_w + j * (fw + fg)
    ax = add_ax(xl, fb, fw, nr * rh)
    ax.set_xlim(*XL); ax.set_ylim(nr - 0.5, -0.5)
    for i in range(nr):
        if i % 2 == 0:
            ax.add_patch(Rectangle((XL[0], i - 0.5), XL[1] - XL[0], 1, facecolor="#F4F4F4", edgecolor="none",
                                   zorder=0))
    ax.axvline(0, color=GREY, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
    sub = sc[sc["contrast_id"] == c].set_index("category")
    for i, ct in enumerate(ORDER):
        r = sub.loc[ct]
        if ct == ref[c]:
            ax.text(0, i, "ref", ha="center", va="center", fontsize=8, color=GREY,
                    bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none"), zorder=4)
            continue
        lo, hi, b, inc = r["HDI 3%"], r["HDI 97%"], r["Final Parameter"], r["Inclusion probability"]
        col = CM_INC(NORM(inc))
        ax.plot([lo, hi], [i, i], color=DARK if r["cred"] else NS_COLOR, lw=0.9 if r["cred"] else 0.8,
                solid_capstyle="butt", zorder=2)
        if r["cred"]:
            ax.scatter(b, i, s=S_CRED, c=[col], edgecolors=DARK, linewidths=0.45, zorder=3)
        else:
            ax.scatter(b, i, s=S_NC, facecolors="white", edgecolors=[col], linewidths=0.8, zorder=3)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xticks([-2, 0, 2]); ax.set_xticks([-1, 1], minor=True)
    ax.tick_params(axis="x", which="both", labelsize=FS, pad=0.8)
    ax.tick_params(axis="x", which="major", length=1.8)
    ax.tick_params(axis="x", which="minor", length=1.1, width=0.75)
    # 标题：C# + target 方块 vs reference 方块
    tg, rf = G2A[reg.loc[c, "target_group"]], G2A[reg.loc[c, "reference_group"]]
    cx = xl + fw / 2
    ftext(cx, top + 4.6, c, ha="center", va="center", fontsize=8, fontweight="bold")
    arm_sq(cx - 4.3, top + 1.5, tg)
    ftext(cx, top + 1.5, "vs", ha="center", va="center")
    arm_sq(cx + 2.5, top + 1.5, rf)
ftext(lab_w + (5 * fw + 4 * fg) / 2, fb - 7.3, "Effect β (posterior; bar = 94% HDI)", ha="center", va="center",
      fontsize=8)
ftext(0.3, top + 4.6, "scCODA, 13 lineages", ha="left", va="center", fontsize=8, fontweight="bold")
ftext(0.3, top + 1.5, "2 vs 2 libraries", ha="left", va="center", color=DARK)
# 效应编码图例（行标签下方）
L1, L2, L3 = fb - 1.7, fb - 5.0, fb - 8.3
ov.plot([0.3, 2.7], [L1, L1], color=DARK, lw=0.9, solid_capstyle="butt")
ov.scatter(1.5, L1, s=S_CRED, c=[CM_INC(NORM(0.98))], edgecolors=DARK, linewidths=0.45, zorder=3)
ftext(3.3, L1, "credible (FDR 0.05)", ha="left", va="center")
ov.plot([0.3, 2.7], [L2, L2], color=NS_COLOR, lw=0.8, solid_capstyle="butt")
ov.scatter(1.5, L2, s=S_NC, facecolors="white", edgecolors=[CM_INC(NORM(0.5))], linewidths=0.8, zorder=3)
ftext(3.3, L2, "not credible", ha="left", va="center")
ftext(0.3, L3, "Incl. prob.", ha="left", va="center")
ftext(15.4, L3, "0", ha="left", va="center")
cax = add_ax(17.6, L3 - 0.65, 8.0, 1.3)
cb = fig.colorbar(ScalarMappable(norm=NORM, cmap=CM_INC), cax=cax, orientation="horizontal", ticks=[])
cb.outline.set_linewidth(0.5)
ftext(26.2, L3, "1", ha="left", va="center")

# ── 诊断：acceptance rate / divergent draws（右块）────────────────
rs = runs.copy()
rs["x"] = rs["contrast_id"].map({c: k for k, c in enumerate(CON)})
rej = retry[retry["formal_status"].str.startswith("rejected")].iloc[0]
acc_ax = add_ax(dx0 + 7.6, db, 23.0, ph)
div_ax = add_ax(dx0 + 7.6 + 23.0 + 6.2, db, W - (dx0 + 7.6 + 23.0 + 6.2) - 0.3, ph)
OFF = {"main_type": -0.15, "nested_state": 0.15}
MS = 2.6
MK = {"main_type": dict(marker="o", mfc=DARK, mec=DARK), "nested_state": dict(marker="s", mfc="white", mec=DARK)}
for ax, col, t in ((acc_ax, "acceptance_rate", "Acceptance rate"), (div_ax, "divergence_fraction",
                                                                    "Divergent draws (%)")):
    k = 100 if col == "divergence_fraction" else 1
    for lvl in ("main_type", "nested_state"):
        s = rs[rs["analysis_level"] == lvl].sort_values("x")
        ax.plot(s["x"] + OFF[lvl], s[col] * k, ls="", ms=MS, mew=0.5, **MK[lvl], zorder=3)
    ax.set_xlim(-0.5, 4.5); ax.set_xticks(range(5)); ax.set_xticklabels(CON)
    ax.tick_params(labelsize=FS, pad=0.8, length=1.8)
    ax.set_title(t, fontsize=8, pad=1.5)
# acceptance：pertpy 警告界（< 0.6 或 > 0.95）；被拒 rng0
acc_ax.axhspan(0.6, 0.95, color="#EEF3EA", zorder=0)
for v in (0.6, 0.95):
    acc_ax.axhline(v, color=GREY, lw=0.5, ls=(0, (2, 1.5)), zorder=1)
acc_ax.plot(0 + OFF["nested_state"], rej["acceptance_rate"], ls="", marker="x", ms=3.0, mew=0.8, color="#B2182B",
            zorder=4)
acc_ax.set_ylim(0.3, 1.0); acc_ax.set_yticks([0.4, 0.6, 0.8, 0.95])
acc_ax.set_yticklabels(["0.4", "0.6", "0.8", "0.95"])
# divergence：被拒 rng0（13.1%）超出纵轴 → 断轴虚线以上的示意位置 + 数值
YBRK, YREJ = 2.5, 3.0
div_ax.set_ylim(-0.12, 3.45); div_ax.set_yticks([0, 1, 2])
div_ax.axhline(YBRK, color=GREY, lw=0.5, ls=(0, (1, 1.2)), zorder=1)
rej_frac = rej["divergences"] / 10000 * 100
div_ax.plot(0 + OFF["nested_state"], YREJ, ls="", marker="x", ms=3.0, mew=0.8, color="#B2182B", zorder=4)
div_ax.text(0 + OFF["nested_state"] + 0.25, YREJ, f"{rej_frac:.1f}% (off scale)", ha="left", va="center",
            fontsize=FS, color="#B2182B")
# 诊断符号图例（两图下方，两列）
dg = [(dict(marker="o", mfc=DARK, mec=DARK, ms=MS, mew=0.5), "scCODA, 13 lineages", 0, 0),
      (dict(marker="s", mfc="white", mec=DARK, ms=MS, mew=0.5), "tascCODA, 19 states", 0, 1),
      ("band", "no pertpy warning", 0, 2),
      (dict(marker="x", color="#B2182B", ms=3.0, mew=0.8), "rejected rng 0 run", 1, 0),
      (None, "(tascCODA C1)", 1, 1)]
LX = [dx0 + 0.3, dx0 + 37.0]
for kw, t, cc, rr in dg:
    lx0, yy = LX[cc], 8.0 - rr * 3.3
    if kw == "band":
        ov.add_patch(Rectangle((lx0 + 0.1, yy - 0.75), 2.0, 1.5, facecolor="#EEF3EA", edgecolor=GREY,
                               linewidth=0.5, ls=(0, (2, 1.5))))
    elif kw is not None:
        ov.plot([lx0 + 1.1], [yy], ls="", **kw)
    ftext(lx0 + 2.8, yy, t, ha="left", va="center", color=DARK)
# 臂色图例（顶行，均匀铺满 C1–C5 facet 宽度）
r_ = fig.canvas.get_renderer()
def _w(t):
    tx = fig.text(0, 0, t, fontsize=FS); w = tx.get_window_extent(r_).width / fig.dpi * 25.4; tx.remove(); return w
step = (eff_r - lab_w - sum(2.3 + _w(ARM_LABEL[a]) for a in ARMS)) / (len(ARMS) - 1)
xx = lab_w
for arm in ARMS:
    arm_sq(xx, top + 7.8, arm)
    ftext(xx + 2.3, top + 7.8, ARM_LABEL[arm], ha="left", va="center", color=DARK)
    xx += 2.3 + _w(ARM_LABEL[arm]) + step

save_panel(fig, OUT, "FigS2_e_sccoda_effects_diagnostics")

# ── 关键数值 ─────────────────────────────────────────────────────
pd.set_option("display.width", 250)
print(sc[sc["cred"]][["contrast_id", "category", "Final Parameter", "HDI 3%", "HDI 97%", "Inclusion probability",
                      "posterior_log2_fold_change"]].to_string())
print(ref.to_dict())
print(runs[["analysis_level", "contrast_id", "reference_cell_type", "acceptance_rate", "divergences",
            "divergence_fraction"]].to_string())
print(rej.to_dict())
hi_inc = sc[(~sc["cred"]) & (sc["Inclusion probability"] > 0.75)]
print("non-credible with inclusion > 0.75:\n", hi_inc[["contrast_id", "category", "HDI 3%", "HDI 97%",
                                                         "Inclusion probability"]].to_string())

print("panel size (mm):", panel_size_mm(OUT + "/FigS2_e_sccoda_effects_diagnostics.pdf"))
