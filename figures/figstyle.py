# -*- coding: utf-8 -*-
"""ENPP1-OSCC 作图共用样式（Python / matplotlib）。

规范（作图提示词 2）：Arial 8 pt（2026-11-24 由 7 pt 上调，Frontiers 要求成品最小字 ≥ 8 pt）、线条 1 pt、单图模式、PNG + PDF 各一张、PDF 文本可在 Illustrator 中编辑。
用法：
    import sys; sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
    from figstyle import *
    fig, ax = new_panel(60, 50)          # 宽 × 高，单位 mm（按最终印刷尺寸设计）
    ...
    save_panel(fig, OUT_DIR, "Fig3_b_composition")   # 同时写 .pdf 与 .png
数据口径：只用真实计算结果（计算分析结果_严格模板复现版/ 与 结果章节标准化模块/），禁止读取任何 *_阳性数据 目录。
"""
import os
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

PROJECT = r"E:/项目/正在分析得项目/ENPP1新计算"
FONT_PT = 8   # 全局字号；成品面板缩放后不得 < 8 pt
RES = PROJECT + "/计算分析结果_严格模板复现版"
MOD = PROJECT + "/结果章节标准化模块"
WET = PROJECT + "/作图数据与代码/experimental_panels"
SOP = PROJECT + "/作图SOP_真实数据版"

# ── 全局 rcParams ────────────────────────────────────────────────
mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "legend.title_fontsize": 8, "figure.titlesize": 8,
    "axes.linewidth": 1.0, "lines.linewidth": 1.0, "patch.linewidth": 1.0,
    "xtick.major.width": 1.0, "ytick.major.width": 1.0,
    "xtick.minor.width": 0.75, "ytick.minor.width": 0.75,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
    "axes.labelpad": 2.0, "axes.titlepad": 3.0,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "legend.handlelength": 1.2, "legend.handletextpad": 0.4,
    "legend.borderaxespad": 0.2, "legend.columnspacing": 0.8, "legend.labelspacing": 0.25,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",   # 文本保持可编辑
    "savefig.dpi": 600, "figure.dpi": 150,
    "savefig.transparent": False, "axes.unicode_minus": False,
    "mathtext.default": "regular",
})

MM = 1 / 25.4  # mm → inch

def new_panel(w_mm, h_mm, nrows=1, ncols=1, **kw):
    """按最终印刷尺寸（mm）新建单图。"""
    return plt.subplots(nrows, ncols, figsize=(w_mm * MM, h_mm * MM), **kw)

def save_panel(fig, out_dir, name, pad_mm=0.8):
    """同时保存 PDF（可编辑文本）与 600 dpi PNG；返回两个路径。"""
    os.makedirs(out_dir, exist_ok=True)
    p_pdf = os.path.join(out_dir, name + ".pdf")
    p_png = os.path.join(out_dir, name + ".png")
    for p in (p_pdf, p_png):
        fig.savefig(p, bbox_inches="tight", pad_inches=pad_mm * MM)
    plt.close(fig)
    return p_pdf, p_png

# ── 配色 ────────────────────────────────────────────────────────
# 四臂：取自实验原图配色，干湿面板拼图时颜色一致
ARMS = ["Control", "anti-PD-1", "ENPP1i", "Combination"]
ARM_LABEL = {"Control": "Ctrl", "anti-PD-1": "αPD-1", "ENPP1i": "Enpp1-In", "Combination": "αPD-1+Enpp1-In"}
ARM_COLOR = {"Control": "#6696F6", "anti-PD-1": "#BAD2F6", "ENPP1i": "#FC9C3C", "Combination": "#F0D078"}
ARM_EDGE  = {"Control": "#2A5496", "anti-PD-1": "#5C7FBF", "ENPP1i": "#C8661A", "Combination": "#A88A2E"}
# 原始 treatment_label → 统一键
ARM_KEY = {"Control": "Control", "anti-PD-1": "anti-PD-1",
           "PC-1/ENPP1 inhibitor": "ENPP1i", "Combination": "Combination"}
LIB_ARM = {"M19": "Control", "M96": "Control", "M2": "anti-PD-1", "M6": "anti-PD-1",
           "M10": "ENPP1i", "M18": "ENPP1i", "M8_9": "Combination", "M93_81": "Combination"}
LIB_ORDER = ["M19", "M96", "M2", "M6", "M10", "M18", "M8_9", "M93_81"]

# 13 个主细胞类型（取自 科研绘图配色色号_8组.txt，第六/一/三组组合）
CELLTYPE_COLOR = {
    "Epithelial_malignant": "#CAB895", "Macrophage_myeloid": "#E15759", "T_cell_CD4_CD8": "#4E79A7",
    "CD8_T": "#00177D", "NK": "#845BF2", "Dendritic": "#59A14F", "B_plasma": "#C493C1",
    "Endothelial": "#91D1D2", "CAF_fibroblast": "#F28E2B", "Neutrophil_myeloid": "#D887B2",
    "Osteoclast_like_myeloid": "#885B7B", "Perivascular": "#42827D", "Mast": "#E5C31D",
}
CELLTYPE_LABEL = {
    "Epithelial_malignant": "Malignant epithelial", "Macrophage_myeloid": "Macrophage",
    "T_cell_CD4_CD8": "T cell (CD4/CD8)", "CD8_T": "Cycling CD8 T", "NK": "NK",
    "Dendritic": "Dendritic", "B_plasma": "B/plasma", "Endothelial": "Endothelial",
    "CAF_fibroblast": "CAF", "Neutrophil_myeloid": "Neutrophil",
    "Osteoclast_like_myeloid": "Osteoclast-like myeloid", "Perivascular": "Perivascular", "Mast": "Mast",
}
# 4 个 CAF 状态
CAF_COLOR = {"CAF_S01": "#4E79A7", "CAF_S02": "#59A14F", "CAF_S03": "#E15759", "CAF_S04": "#B181EA"}
CAF_LABEL = {"CAF_S01": "S01 Pi16/Dcn IFN-active", "CAF_S02": "S02 Has2/Cxcl5 inflammatory",
             "CAF_S03": "S03 Spp1/Postn contractile ECM", "CAF_S04": "S04 Ndufa4l2/Pgf hypoxic"}

# 连续色板
CMAP_DIV = LinearSegmentedColormap.from_list("div", ["#2A5496", "#9DB8E8", "#F7F7F7", "#F2A07B", "#B2182B"])
CMAP_SEQ = LinearSegmentedColormap.from_list("seq", ["#F7F7F7", "#FDD9A0", "#F28E2B", "#B2182B", "#5A0F1F"])
CMAP_EXPR = LinearSegmentedColormap.from_list("expr", ["#E6E6E6", "#FFE08A", "#FC9C3C", "#C2185B", "#3D0A3F"])
GREY = "#8C8C8C"; LIGHT = "#D9D9D9"; DARK = "#262626"
NS_COLOR = "#BDBDBD"   # 不显著 / 不可估计 的统一灰

def arm_handles(arms=ARMS, marker="o", ms=4):
    from matplotlib.lines import Line2D
    return [Line2D([0], [0], marker=marker, ls="", mfc=ARM_COLOR[a], mec=ARM_EDGE[a], ms=ms, label=ARM_LABEL[a])
            for a in arms]

def p_label(p):
    """p / FDR → 显示字符串（如实显示，不做“趋势化”改写）。"""
    if p is None or p != p:
        return "n.e."
    if p < 1e-4: return "P<1e-4"
    if p < 0.001: return f"P={p:.1e}"
    return f"P={p:.2g}" if p < 0.1 else f"P={p:.2f}"

def despine(ax, left=False, bottom=False):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    if left: ax.spines["left"].set_visible(False)
    if bottom: ax.spines["bottom"].set_visible(False)

# ── 雕琢阶段新增（2026-10-28）────────────────────────────────────
CONTRAST_LABEL = {"C1": "Enpp1-In vs Ctrl", "C2": "αPD-1 vs Ctrl", "C3": "αPD-1+Enpp1-In vs Ctrl",
                  "C4": "αPD-1+Enpp1-In vs Enpp1-In", "C5": "αPD-1+Enpp1-In vs αPD-1",
                  "INT": "Interaction (non-additive)"}
PATIENT_COLOR = {"UPN1": "#2A9D8F", "UPN2": "#7B5EA7"}   # Visium 两名患者（Fig6）

def panel_size_mm(path):
    """返回 PDF 面板的实际尺寸 (宽, 高) mm，用于核对是否达到目标尺寸。"""
    import fitz
    r = fitz.open(path)[0].rect
    return round(r.width / 72 * 25.4, 1), round(r.height / 72 * 25.4, 1)
