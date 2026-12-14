# -*- coding: utf-8 -*-
"""Fig6_d  空间选择性：CAF_S03 程序与各目标在每张 Visium 切片内的 spot 级 Pearson r。

P13 结论号：Q06（E019–E022 状态选择性组织）、Q12（E039/E040 反"全局排斥 / IFN-low"）。
统计单位：先切片内（spot 级 Pearson）→ 再按患者取中位（2 名患者 × 4 张切片）。spot 不是重复；不做检验。
数据源（结果章节标准化模块/Module_R06/02_results/07_spatial/）：
  R06_A026__P11__key_biology_numeric_summary.tsv   目标集合 + 患者中位 median_slide_pearson_r、positive/negative_slides
  R06_A024__P11__spotwise_pearson_by_slide.tsv      anchor == P06__CAF_S03__positive_markers 的逐切片 pearson_r
  R06_A025__P11__patient_nested_correlation_summary.tsv  交叉核对患者中位
  R06_A020__P11__spatial_sample_contract.tsv        切片 → 患者、取材部位（invasive front / inner site）
分组规则：两名患者的中位 r 均 > 0 → "Co-localized"；均 < 0 → "Segregated"；组内按 8 张切片的合并中位 r 降序。
灰带 |r| < 0.1 为弱相关参考区（描述性阈值，非检验）。
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

R06 = MOD + "/Module_R06_跨物种人源单细胞_bulk_空间验证/02_results/07_spatial"
OUT = SOP + "/01_主图单图/Fig6"
ANCHOR = "P06__CAF_S03__positive_markers"
PT_COLOR = {"UPN1": "#2A9D8F", "UPN2": "#7B5EA7"}
SITE_MARK = {"Invasive front": "o", "Inner site": "^"}
LABEL = {
    "Desmoplastic fibroblast": "Desmoplastic fibroblast",
    "C1QC+ macrophage": "C1QC+ macrophage",
    "ISG15+ macrophage": "ISG15+ macrophage",
    "P06__CAF_S01__positive_markers": "CAF_S01 program (IFN-active)",
    "DC2": "DC2",
    "CD8+ T-cell": "CD8+ T cell",
    "Exhausted CD8+ T-cell": "Exhausted CD8+ T cell",
    "NLRP3+ monocyte derived macrophage": "NLRP3+ mono-macrophage",
    "Neutrophil": "Neutrophil",
}


def load():
    a26 = pd.read_csv(R06 + "/R06_A026__P11__key_biology_numeric_summary.tsv", sep="\t")
    a24 = pd.read_csv(R06 + "/R06_A024__P11__spotwise_pearson_by_slide.tsv", sep="\t")
    a25 = pd.read_csv(R06 + "/R06_A025__P11__patient_nested_correlation_summary.tsv", sep="\t")
    a20 = pd.read_csv(R06 + "/R06_A020__P11__spatial_sample_contract.tsv", sep="\t")
    a26 = a26[a26.anchor == ANCHOR]
    targets = list(dict.fromkeys(a26.target))
    s = a24[(a24.anchor == ANCHOR) & a24.target.isin(targets)].copy()
    assert (s.correlation_status == "PASS").all() and len(s) == 8 * len(targets)
    s["site"] = s.slide_id.map(a20.set_index("slide_id").tumor_site).str.replace("Primary Tumor ", "") \
        .str.strip("()").str.capitalize()
    s["site"] = s.site.str.replace("Invasive front", "Invasive front").str.replace("Inner site", "Inner site")
    # 核对：患者中位 = A024 逐切片中位 = A025
    med = s.groupby(["target", "patient_id"]).pearson_r.median()
    chk = a26.set_index(["target", "patient_id"]).median_slide_pearson_r
    assert np.allclose(med.loc[chk.index].values, chk.values)
    a25s = a25[a25.anchor == ANCHOR].set_index(["target", "patient_id"]).median_slide_pearson_r
    assert np.allclose(a25s.loc[chk.index].values, chk.values)
    return s, a26, targets


def main():
    s, a26, targets = load()
    pm = a26.pivot(index="target", columns="patient_id", values="median_slide_pearson_r")
    pooled = s.groupby("target").pearson_r.median()
    pos = [t for t in targets if (pm.loc[t] > 0).all()]
    neg = [t for t in targets if (pm.loc[t] < 0).all()]
    assert len(pos) + len(neg) == len(targets)
    pos = sorted(pos, key=lambda t: -pooled[t])
    neg = sorted(neg, key=lambda t: -pooled[t])
    order = pos + neg
    gap = 0.7
    ypos = {t: i for i, t in enumerate(pos)}
    ypos.update({t: len(pos) + gap + i for i, t in enumerate(neg)})
    off = {"UPN1": -0.17, "UPN2": 0.17}

    # 2026-11-24 8 pt 重排：v1 80 × 62 mm（组图缩放 0.81）→ 画布 182 × 56 mm（tight 后约 177 × 54.5 mm，整行），图例移到右侧单列
    FW, FH = 182.0, 56.0
    fig, ax = new_panel(FW, FH)
    fig.subplots_adjust(left=52.0 / FW, right=137.5 / FW, bottom=13.0 / FH, top=1 - 6.5 / FH)
    ax.axvspan(-0.1, 0.1, color=LIGHT, alpha=0.55, lw=0, zorder=0)
    ax.axvline(0, color=DARK, lw=0.8, zorder=1)
    for t in order:
        y = ypos[t]
        ax.axhline(y, color="#EFEFEF", lw=0.5, zorder=0)
        for p in ("UPN1", "UPN2"):
            dd = s[(s.target == t) & (s.patient_id == p)]
            yy = y + off[p]
            ax.plot([dd.pearson_r.min(), dd.pearson_r.max()], [yy, yy], color=PT_COLOR[p], lw=0.6, alpha=0.7,
                    zorder=2)
            for _, r in dd.iterrows():
                ax.scatter(r.pearson_r, yy, s=9, marker=SITE_MARK[r.site], facecolor="white",
                           edgecolor=PT_COLOR[p], lw=0.8, zorder=3)
            ax.scatter(pm.loc[t, p], yy, s=26, marker="D", facecolor=PT_COLOR[p], edgecolor=DARK, lw=0.6,
                       zorder=4)
        npos = int((s[s.target == t].pearson_r > 0).sum())
        ax.text(1.03, y, f"{npos}/8", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8,
                color=DARK, clip_on=False)
    ax.text(1.03, -0.75, "slides\nr > 0", transform=ax.get_yaxis_transform(), ha="left", va="bottom", fontsize=8,
            color=GREY, clip_on=False)
    ax.set_yticks([ypos[t] for t in order])
    ax.set_yticklabels([LABEL[t] for t in order])
    ax.tick_params(axis="y", length=0, pad=6)
    ax.spines["left"].set_visible(False)
    ax.set_ylim(ypos[order[-1]] + 0.6, -0.6)
    ax.set_xlim(-0.8, 1.0)
    ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(0.4))
    ax.set_xlabel("Spot-level Pearson r with CAF_S03\n(per slide; diamond = patient median)", linespacing=1.15)
    # 组色带 + 组名（y 标签左侧）
    fig.canvas.draw()
    inv = fig.transFigure.inverted()
    xlab = min(inv.transform(t.get_window_extent())[0, 0] for t in ax.get_yticklabels())
    for ts, col, name in ((pos, "#B2182B", "Positive"), (neg, "#2A5496", "Negative")):
        yf0 = inv.transform(ax.transData.transform((0, ypos[ts[0]] - 0.42)))[1]
        yf1 = inv.transform(ax.transData.transform((0, ypos[ts[-1]] + 0.42)))[1]
        fig.add_artist(Line2D([xlab - 0.012] * 2, [yf0, yf1], color=col, lw=1.6, solid_capstyle="butt"))
        fig.text(xlab - 0.022, (yf0 + yf1) / 2, name, rotation=90, ha="right", va="center", fontsize=8,
                 color=col)
    fig.text(xlab - 0.05, ax.get_position().y1 + 0.02, "Visium: CAF_S03 vs partners (2 patients, 8 slides)",
             ha="left", va="bottom", fontsize=8)
    h = [Line2D([0], [0], marker="s", ls="", mfc=PT_COLOR["UPN1"], mec="none", ms=4, label="UPN1"),
         Line2D([0], [0], marker="s", ls="", mfc=PT_COLOR["UPN2"], mec="none", ms=4, label="UPN2"),
         Line2D([0], [0], marker="o", ls="", mfc="white", mec=DARK, mew=0.8, ms=3.2, label="Invasive front"),
         Line2D([0], [0], marker="^", ls="", mfc="white", mec=DARK, mew=0.8, ms=3.4, label="Inner site"),
         Line2D([0], [0], marker="D", ls="", mfc=GREY, mec=DARK, mew=0.6, ms=3.6, label="Patient median"),
         Line2D([0], [0], marker="s", ls="", mfc=LIGHT, mec="none", ms=5, label="|r| < 0.1")]
    fig.legend(handles=h, loc="center left", bbox_to_anchor=(151.5 / FW, 0.55), ncol=1, fontsize=8,
               columnspacing=1.0, handletextpad=0.3, labelspacing=0.35, borderaxespad=0.1)
    print(pm.round(3)); print("pooled median:", pooled.round(3).to_dict())
    print("r>0 slides:", s.groupby("target").pearson_r.apply(lambda v: int((v > 0).sum())).to_dict())
    return save_panel(fig, OUT, "Fig6_d_spatial_selectivity")


if __name__ == "__main__":
    print(main())
