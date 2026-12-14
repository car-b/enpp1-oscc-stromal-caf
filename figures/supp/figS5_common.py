# -*- coding: utf-8 -*-
"""FigS5 共用：路径、签名短标签、谱系顺序与颜色、mm 坐标建轴、空结果格子编码。

只被 scripts/supp/FigS5_*.py 引用；不修改 figstyle。
签名短标签来源：
  P03 对比向量 = 计算分析结果_严格模板复现版/P03_pseudobulk_factorial/contrast_matrix.tsv
      （C1 = ENPP1_inhibition；C2 = PD1_blockade；C3 = 二者 + 交互；C4 = PD1 + 交互；C5 = ENPP1 + 交互；INT = 交互），
      按四臂设计翻译为 Enpp1-In vs Ctrl 等；
  P05 状态标签 = P05_nmf_states/biology_adapted/state_biological_annotation.tsv 的 biological_label（人工缩写，
      基因名按小鼠大小写，与主图 Fig7_b 一致）；
  P06 CAF 状态 = figstyle.CAF_LABEL（缩写）。
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
from matplotlib.patches import Rectangle

R06 = MOD + "/Module_R06_跨物种人源单细胞_bulk_空间验证/02_results"
R07 = MOD + "/Module_R07_ICI应答与临床边界/02_results/09_clinical_association"
OUT = SOP + "/02_附图单图/FigS5"
EMPTY = r"$\emptyset$"      # Arial 无 ∅ 字形，用 mathtext 渲染（与 FigS4 一致）
PLUS = "⁺"                  # 2026-11-25：上标 + 由 mathtext（约 5.6 pt）改为 8 pt Unicode 字符
import matplotlib as _mpl
_mpl.rcParams["font.family"] = ["Arial", "Segoe UI"]   # Arial 缺 ⁺ 字形，仅该字形回退到 Segoe UI

CONTRAST_LABEL = {
    "C1": "C1 Enpp1-In vs Ctrl", "C2": "C2 αPD-1 vs Ctrl", "C3": "C3 Combo vs Ctrl",
    "C4": "C4 Combo vs Enpp1-In", "C5": "C5 Combo vs αPD-1", "INT": "INT interaction",
}
P05_LABEL = {
    "B_plasma__BA_S01": "Siglech+ innate-like", "B_plasma__BA_S02": "stress-homeostasis",
    "B_plasma__BA_S03": "ECM-interaction-like", "B_plasma__BA_S04": "mature B / Ag-pres.",
    "CAF_fibroblast__BA_S01": "signalling-quiescent", "CAF_fibroblast__BA_S02": "contractile ECM",
    "CD8_T__BA_S01": "growth-receptor", "CD8_T__BA_S02": "mito-proteostasis",
    "Dendritic__BA_S01": "metabolic-quiescent", "Dendritic__BA_S02": "MHC-II/Xbp1",
    "Dendritic__BA_S03": "Fscn1+ migratory",
    "Endothelial__BA_S01": "quiescent vascular", "Endothelial__BA_S02": "Plvap/Emcn angiogenic",
    "Endothelial__BA_S03": "Prox1/Ccl21 lymphatic",
    "Epithelial_malignant__BA_S01": "adhesion / TEAD", "Epithelial_malignant__BA_S02": "hypoxia / ER stress",
    "Epithelial_malignant__BA_S03": "ECM / EMT-like", "Epithelial_malignant__BA_S04": "OXPHOS / proteasome",
    "Epithelial_malignant__BA_S05": "NF-κB / Cd44 invasion",
    "Macrophage_myeloid__BA_S01": "migration-signalling", "Macrophage_myeloid__BA_S02": "Folr2/Lyve1 resident",
    "Macrophage_myeloid__BA_S03": "Ly6c2/Vcan IFN-mono",
    "Neutrophil_myeloid__BA_S01": "cell-cycle", "Neutrophil_myeloid__BA_S02": "Tlr4/Spi1 activated",
    "Neutrophil_myeloid__BA_S03": "Atf6 ER stress",
    "NK__BA_S01": "proteostasis", "NK__BA_S02": "Il1r1/Il23r cytokine", "NK__BA_S03": "Eomes/Tbx21 effector",
    "Osteoclast_like_myeloid__BA_S01": "unclassified metabolic",
    "T_cell_CD4_CD8__BA_S01": "Tcf7/Lef1 memory-like", "T_cell_CD4_CD8__BA_S02": "Foxp3/Ctla4 Treg-like",
}
P06_LABEL = {"CAF_S01": "S01 Pi16/Dcn IFN-active", "CAF_S02": "S02 Has2/Cxcl5 inflam.",
             "CAF_S03": "S03 Spp1/Postn contractile", "CAF_S04": "S04 Ndufa4l2/Pgf hypoxic"}
LIN_SHORT = {
    "CD8_T": "CD8 T", "Dendritic": "DC", "Macrophage_myeloid": "Macrophage", "Neutrophil_myeloid": "Neutrophil",
    "Osteoclast_like_myeloid": "OC-like", "NK": "NK", "B_plasma": "B/plasma", "CAF_fibroblast": "CAF",
    "Endothelial": "Endo", "Epithelial_malignant": "Malig. epi", "T_cell_CD4_CD8": "T",
}
LIN_TINY = {  # 用于窄色带（≤3 行）
    "CD8_T": "CD8", "Dendritic": "DC", "Macrophage_myeloid": "Mac", "Neutrophil_myeloid": "Neu",
    "Osteoclast_like_myeloid": "OC", "NK": "NK", "B_plasma": "B", "CAF_fibroblast": "CAF",
    "Endothelial": "Endo", "Epithelial_malignant": "Epi", "T_cell_CD4_CD8": "T",
}
FAMILY_SHORT = {"P03_receiver_positive_response": "P03 receiver response (top 20)",
                "P05_biology_adapted_NMF_state": "P05 NMF state (orthogonal top 50)",
                "P06_CAF_positive_marker": "P06 CAF-state markers"}


def parse_sig(sid):
    """signature_id → (family_code, lineage, code, short_label)。"""
    parts = sid.split("__")
    fam = parts[0]
    if fam == "P03":
        lin, code = parts[1], parts[2]
        return fam, lin, code, CONTRAST_LABEL[code]
    if fam == "P05":
        lin, code = parts[1], parts[2]
        return fam, lin, code, code.replace("BA_", "") + " " + P05_LABEL[f"{lin}__{code}"]
    if fam == "P06":
        st = parts[1]
        return fam, "CAF_fibroblast", st, P06_LABEL[st]
    raise ValueError(sid)


def sig_color(sid):
    fam, lin, code, _ = parse_sig(sid)
    if fam == "P06":
        return CAF_COLOR[code]
    return CELLTYPE_COLOR[lin]


def ax_mm(fig, x, y_top, w, h, W, H):
    """以 mm 为单位、左上角为原点建轴。"""
    return fig.add_axes([x / W, 1 - (y_top + h) / H, w / W, h / H])


def lum(rgb):
    return 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]


# ── 雕琢阶段（2026-10-28）：按版面目标尺寸出图 ──────────────────────────
def mm_overlay(fig, W, H):
    """整幅 mm 坐标覆盖轴（左上原点，y 向下，axis off、透明）。
    它的轴框 = 画布，会把 save_panel 的 tight bbox 钉在画布边界：输出尺寸 = (W + 1.6) × (H + 1.6) mm
    （只要没有元素画出画布）。版面设计时让内容铺满画布、目检无大块留白。"""
    ov = fig.add_axes([0, 0, 1, 1])
    ov.set_xlim(0, W); ov.set_ylim(H, 0)
    ov.axis("off"); ov.patch.set_alpha(0); ov.set_zorder(10)
    return ov


def text_w(fig, t):
    """已放置文本的宽度（mm）。"""
    return t.get_window_extent(renderer=fig.canvas.get_renderer()).width / fig.dpi * 25.4


def legend_row(fig, ov, x, y, items, fs=8, gap=2.0, hw=2.4):   # 2026-11-24：默认字号 5.5→8 pt
    """在 overlay 轴 (x, y)（y = 行中线，mm）横排一行图例，返回行末 x。
    items：dict(kind=title|line|marker|linemarker|patch|cell, label=..., 其余为样式)。"""
    for it in items:
        k, lab = it["kind"], it.get("label", "")
        if k == "title":
            t = ov.text(x, y, lab, fontsize=it.get("fs", fs), fontweight="bold", va="center", ha="left", color=DARK)
            x += text_w(fig, t) + 1.0
            continue
        w = it.get("w", hw)
        if k in ("line", "linemarker"):
            ov.plot([x, x + w], [y, y], color=it["color"], lw=it.get("lw", 0.9), solid_capstyle="butt")
        if k in ("marker", "linemarker"):
            ov.plot([x + w / 2], [y], marker=it["marker"], ms=it.get("ms", 2.8), mfc=it["mfc"],
                    mec=it.get("mec", "none"), mew=it.get("mew", 0.3), ls="")
        if k == "patch":
            h = it.get("h", 1.3)
            ov.add_patch(Rectangle((x, y - h / 2), w, h, facecolor=it["color"], edgecolor=it.get("ec", "none"),
                                   lw=it.get("plw", 0)))
        if k == "cell":   # NE 格子样例
            h = it.get("h", 1.8)
            ne_cell(ov, x, y - h / 2, w, h, text=it.get("text", "NE"), fs=it.get("cfs", 8), lw=0.4)
        t = ov.text(x + w + 0.6, y, lab, fontsize=fs, va="center", ha="left", color=it.get("tc", DARK))
        x += w + 0.6 + text_w(fig, t) + gap
    return x


def ne_cell(ax, x0, y0, w, h, text="NE", fs=8, lw=0.5):
    """不可估计 = 白底 + NE。"""
    ax.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor=NS_COLOR, lw=lw, zorder=2))
    if text:
        ax.text(x0 + w / 2, y0 + h / 2, text, ha="center", va="center", fontsize=fs, color=GREY, zorder=3)


def empty_cell(ax, x0, y0, w, h, text=EMPTY, fs=8, lw=0.5):
    """空集 = 浅灰斜纹 + ∅ valid。"""
    ax.add_patch(Rectangle((x0, y0), w, h, facecolor="#F2F2F2", edgecolor=NS_COLOR, lw=lw, hatch="//////",
                           zorder=1))
    if text:
        ax.text(x0 + w / 2, y0 + h / 2, text, ha="center", va="center", fontsize=fs, color=GREY, zorder=3,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.85))
