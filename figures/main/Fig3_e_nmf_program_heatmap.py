# -*- coding: utf-8 -*-
"""Fig3_e  NMF 程序方向热图（C1–C5 × 31 个跨文库程序，转置宽矮版；颜色 = 文库层平均程序得分差，描述性）

数据源（真实结果，只读）：
    结果章节标准化模块/Module_R03_小鼠全生态状态重塑/02_results/08_regulatory_network/
        R03_A016__P05__state_score_contrasts_descriptive.tsv   （parent_cell_type, state_id, contrast, score_difference,
                                                                target_libraries, reference_libraries, inference）
        R03_A017__P05__state_biological_annotation.tsv         （biological_label, confidence, marker_basis → 行标签缩写依据）
        R03_A014__P05__state_biological_dossier.tsv            （C1–C5_score_difference 交叉核对）
P13 结论号：Q02（措辞上限：探索性状态扰动；联合治疗并未使所有 IFN / DC / CD8 相关程序一致增强）
统计单位：文库/混样池（每臂 2 个）；inference = descriptive_library_or_pool_level_no_new_test，不做检验、不加星号。
运行：python scripts/main/Fig3_e_nmf_program_heatmap.py
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.colors import TwoSlopeNorm
from matplotlib.cm import ScalarMappable

OUT = SOP + "/01_主图单图/Fig3"
D = MOD + "/Module_R03_小鼠全生态状态重塑/02_results/08_regulatory_network"
sc = pd.read_csv(D + "/R03_A016__P05__state_score_contrasts_descriptive.tsv", sep="\t")
ann = pd.read_csv(D + "/R03_A017__P05__state_biological_annotation.tsv", sep="\t").set_index("state_id")
dos = pd.read_csv(D + "/R03_A014__P05__state_biological_dossier.tsv", sep="\t").set_index("state_id")
reg = pd.read_csv(MOD + "/Module_R02_四臂治疗效应与协同边界/02_results/02_composition/R02_A008__P02__contrast_registry.tsv",
                  sep="\t").set_index("contrast_id")

CONTRASTS = ["C1", "C2", "C3", "C4", "C5"]
assert len(sc) == 155 and sc["state_id"].nunique() == 31
assert (sc["inference"] == "descriptive_library_or_pool_level_no_new_test").all()
assert ((sc["target_libraries"] == 2) & (sc["reference_libraries"] == 2)).all()
M = sc.pivot(index="state_id", columns="contrast", values="score_difference")[CONTRASTS]
for c in CONTRASTS:   # 与 dossier 交叉核对
    assert np.allclose(M[c], dos.loc[M.index, f"{c}_score_difference"])

GROUPS = ["Epithelial_malignant", "T_cell_CD4_CD8", "CD8_T", "NK", "B_plasma", "Dendritic",
          "Macrophage_myeloid", "Neutrophil_myeloid", "Osteoclast_like_myeloid", "CAF_fibroblast", "Endothelial"]
# 顶部谱系色带上方的谱系名（Osteoclast 组只有 1 列，缩写为 "Osteo."）
GLAB = {"Epithelial_malignant": "Epithelial", "T_cell_CD4_CD8": "T cell", "CD8_T": "Cycling CD8",
        "NK": "NK", "B_plasma": "B/plasma", "Dendritic": "Dendritic", "Macrophage_myeloid": "Macrophage",
        "Neutrophil_myeloid": "Neutrophil", "Osteoclast_like_myeloid": "Osteo.", "CAF_fibroblast": "CAF",
        "Endothelial": "Endothelial"}
# 程序（列）标签缩写：由 R03_A017 biological_label / marker_basis 缩写而来（对照表见 README）
SHORT = {
    "Epithelial_malignant__BA_S01": "Adhesion/TEAD", "Epithelial_malignant__BA_S02": "Hypoxia/ER stress",
    "Epithelial_malignant__BA_S03": "EMT-like", "Epithelial_malignant__BA_S04": "OXPHOS/proteasome",
    "Epithelial_malignant__BA_S05": "NF-κB/CD44 invasion",
    "T_cell_CD4_CD8__BA_S01": "Tcf7+ memory-like", "T_cell_CD4_CD8__BA_S02": "Foxp3+ Treg-like",
    "CD8_T__BA_S01": "Atypical Ghr/Esr1", "CD8_T__BA_S02": "Mito-proteostasis",
    "NK__BA_S01": "Proteostasis", "NK__BA_S02": "Il1r1/Il23r", "NK__BA_S03": "Eomes+ effector",
    "B_plasma__BA_S01": "Siglech+ innate-like", "B_plasma__BA_S02": "Stress-homeostasis",
    "B_plasma__BA_S03": "ECM-interaction", "B_plasma__BA_S04": "Mature B/MHC-II",
    "Dendritic__BA_S01": "Metabolic-quiescent", "Dendritic__BA_S02": "MHC-II/Xbp1 APC",
    "Dendritic__BA_S03": "Fscn1+ migratory",
    "Macrophage_myeloid__BA_S01": "Migration-signaling", "Macrophage_myeloid__BA_S02": "Folr2+ resident",
    "Macrophage_myeloid__BA_S03": "Ly6c2 IFN monocyte",
    "Neutrophil_myeloid__BA_S01": "Cell-cycle", "Neutrophil_myeloid__BA_S02": "Tlr4/Spi1 activated",
    "Neutrophil_myeloid__BA_S03": "Atf6 ER stress",
    "Osteoclast_like_myeloid__BA_S01": "Unclassified",
    "CAF_fibroblast__BA_S01": "Signaling-quiescent", "CAF_fibroblast__BA_S02": "Contractile ECM",
    "Endothelial__BA_S01": "Quiescent vascular", "Endothelial__BA_S02": "Plvap+ angiogenic",
    "Endothelial__BA_S03": "Prox1+ lymphatic",
}
# 计划中点名的 4 个程序（标签加粗 + 整列外框 + 格内数值）
NAMED = ["NK__BA_S03", "T_cell_CD4_CD8__BA_S01", "Macrophage_myeloid__BA_S03", "Dendritic__BA_S03"]
assert set(SHORT) == set(M.index) and set(NAMED) <= set(M.index)

cols = []
for g in GROUPS:
    ids = sorted([s_ for s_ in M.index if s_.startswith(g + "__")])
    cols.append((g, ids))
assert sum(len(i) for _, i in cols) == 31

# ── 版式（mm）────────────────────────────────────────────────────
# 雕琢（2026-10-28）：转置为"程序为列（按谱系分组）、对比 C1–C5 为行"的宽矮热图，目标 177 × 55 mm。
# 列标签（程序）旋转 90° 置于热图下方；顶部 = 谱系色带 + 谱系名；左下角空白放色条与图例。
# 画布 W、H 经迭代使 PDF 实际尺寸（bbox tight + 0.8 mm 边距）落在目标 ±3 mm 内。
# 2026-11-24（8 pt 合规重出，新 Fig 3F）：全部文字 8 pt（程序标签 6→8、格内数值 5.5→8）；
#   行标签改为单行 “Cn target vs reference”（原两行在 8 pt 下需行高 ≥ 6.6 mm），行高 4.9→4.0 mm；
#   点名程序列 6.0→7.9 mm（水平容纳 8 pt “−0.16”），其余列等宽（≈3.4 mm，8 pt 旋转标签仍不重叠）；
#   顶部谱系名：8 pt 下宽于所属色带且会与邻组相撞的 Cycling CD8 / Neutrophil / CAF 抬到上层；左下图例各项改为单行，色条右移 1.8 mm。
W = 174.4
LBL_FS, VAL_FS = 8, 8
row_h, gap_w, named_w = 4.0, 0.6, 7.9
probe = plt.figure(figsize=(3, 3)); rend = probe.canvas.get_renderer()
def tw(txt, fs=8, fw="normal"):   # 文字宽度（mm）
    t = probe.text(0, 0, txt, fontsize=fs, fontweight=fw); w = t.get_window_extent(rend).width / probe.dpi * 25.4
    t.remove(); return w
def plabel(sid):
    return "S" + sid.split("_S")[-1].lstrip("0") + " " + SHORT[sid]
lab_len = max(tw(plabel(sid), LBL_FS, "bold" if sid in NAMED else "normal") for _, ids in cols for sid in ids)
ROW_X = tw("C5", 8, "bold") + 0.7                       # 行标签文字起点（粗体 Cn 之后）
row_lab_w = max(tw(CONTRAST_LABEL[c], LBL_FS) for c in CONTRASTS)
plt.close(probe)
heat_l = ROW_X + row_lab_w + 1.2
heat_r_target = W - 1.9                                 # 右端留白给最后一组谱系名（“Endothelial” 宽于色带）
col_w = (heat_r_target - heat_l - (len(GROUPS) - 1) * gap_w - len(NAMED) * named_w) / (31 - len(NAMED))
heat_b = lab_len + 0.6            # 热图下缘（标签区在其下方）
heat_h = row_h * len(CONTRASTS)
band_b, band_h = heat_b + heat_h + 0.45, 1.3
TIER = 2.9                        # 谱系名两层的层高
UPPER = {"CD8_T", "Neutrophil_myeloid", "CAF_fibroblast"}   # 抬到上层的谱系名
H = band_b + band_h + 0.35 + 2 * TIER
fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")   # mm 坐标画布

VMAX = 0.5
norm = TwoSlopeNorm(vmin=-VMAX, vcenter=0, vmax=VMAX)
def fmt(v):
    return f"{v:.2f}".replace("-", "−")
x = heat_l
for gi, (g, ids) in enumerate(cols):
    x_g0 = x
    for sid in ids:
        named = sid in NAMED
        cw = named_w if named else col_w
        for i, c in enumerate(CONTRASTS):
            v = M.loc[sid, c]
            y = heat_b + heat_h - (i + 1) * row_h
            ax.add_patch(Rectangle((x, y), cw, row_h, facecolor=CMAP_DIV(norm(v)), edgecolor="white",
                                   linewidth=0.5))
            if named:
                ax.text(x + cw / 2, y + row_h / 2, fmt(v), ha="center", va="center",
                        fontsize=VAL_FS, color="white" if abs(v) > 0.3 else DARK)
        if named:
            ax.add_patch(Rectangle((x, heat_b), cw, heat_h, facecolor="none", edgecolor=DARK, linewidth=1.0,
                                   zorder=5))
        ax.text(x + cw / 2, heat_b - 0.6, plabel(sid), rotation=90, ha="center", va="top", fontsize=LBL_FS,
                color=DARK, fontweight="bold" if named else "normal")
        x += cw
    # 顶部谱系色带 + 谱系名（UPPER 中的放上层）
    ax.add_patch(Rectangle((x_g0, band_b), x - x_g0, band_h, facecolor=CELLTYPE_COLOR[g], edgecolor="none"))
    ax.text((x_g0 + x) / 2, band_b + band_h + 0.35 + (g in UPPER) * TIER, GLAB[g], ha="center", va="bottom",
            fontsize=LBL_FS, color=DARK)
    x += gap_w
heat_r = x - gap_w

# ── 行标签：粗体 Cn + CONTRAST_LABEL（单行：target vs reference）──────────
for i, c in enumerate(CONTRASTS):
    yc = heat_b + heat_h - (i + 0.5) * row_h
    tg, rf = CONTRAST_LABEL[c].split(" vs ")
    ax.text(0.0, yc, c, ha="left", va="center", fontsize=8, fontweight="bold", color=DARK)
    ax.text(ROW_X, yc, f"{tg} vs {rf}", ha="left", va="center", fontsize=LBL_FS, color=DARK)

# ── 左下角：色条 + 外框说明 + 描述性注释 ──────────────────────────
y_top = heat_b - 1.0
ax.text(0.0, y_top, "Score difference", ha="left", va="top", fontsize=8)
cb_y = y_top - 4.6
cax = fig.add_axes([3.2 / W, cb_y / H, 15.0 / W, 1.4 / H])
cb = fig.colorbar(ScalarMappable(norm=norm, cmap=CMAP_DIV), cax=cax, orientation="horizontal",
                  ticks=[-0.5, -0.25, 0, 0.25, 0.5])
cb.ax.set_xticklabels(["−0.5", "", "0", "", "0.5"])
cb.outline.set_linewidth(0.5)
cb.ax.tick_params(width=0.5, length=1.5, pad=1)
ax.text(0.0, cb_y - 3.9, "target − reference", ha="left", va="top", fontsize=LBL_FS, color=GREY)
box_y = cb_y - 10.0
ax.add_patch(Rectangle((0.3, box_y), 2.6, 2.6, facecolor="white", edgecolor=DARK, linewidth=1.0))
ax.text(3.6, box_y + 1.3, "named program", ha="left", va="center", fontsize=8)
ax.text(0.0, box_y - 1.4, "Descriptive; 2 vs 2 libraries", ha="left", va="top", fontsize=8)

pdf, _ = save_panel(fig, OUT, "Fig3_e_nmf_program_heatmap")
print("panel size (mm):", panel_size_mm(pdf), "target 177 x 55")
print("label depth", round(lab_len, 2), "heat right edge", round(heat_r, 2), "col_w", round(col_w, 3))

pd.set_option("display.width", 220)
print(M.loc[NAMED].round(3).to_string())
print("n pos/neg per contrast:", {c: (int((M[c] > 0).sum()), int((M[c] < 0).sum())) for c in CONTRASTS})
print("range", M.values.min().round(3), M.values.max().round(3))
print(M.stack().abs().sort_values(ascending=False).head(6).round(3).to_string())
