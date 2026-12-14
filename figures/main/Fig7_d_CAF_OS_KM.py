# -*- coding: utf-8 -*-
"""Fig7_d  GSE159067（HNSCC，ICI，靶向 panel）OS 的 Kaplan–Meier：两个 CAF 程序按队列中位数二分，
方向相反（收缩型 ECM 程序高分 → OS 较短；IFN-active CAF_S01 程序高分 → OS 较长），两者 log-rank 均未达 0.05。

P13 结论号：Q08（CAF 程序不能作为跨队列统一的 ICI 耐药方向）、
            Q15（不同 CAF 亚状态预后方向不一致，不能定义为稳定预后标志物；观察性次级生存关联）。
数据（只读真实结果，Module_R07_ICI应答与临床边界/02_results/09_clinical_association/）：
  R07_A011__patient_signature_endpoint_long__subset.tsv.gz  列：dataset_id, signature_id, NES, os_month, os_event
  R07_A016__survival_median_split_logrank.tsv  列：median_split_value, n_low, n_high, events_low, events_high,
      median_survival_low_month, median_survival_high_month, raw_logrank_p, BH_FDR_diagnostic
  （脚本内用 lifelines 由 A011 复算分组、中位 OS 与 log-rank P，与 A016 一致才出图；
   高分组定义 NES > median_split_value，51 vs 51，无并列）
  R07_A017__os_survival_results.tsv（TCGA-HNSC 非 ICI 队列，同名程序 Cox HR）只写入 README 作对照，不上图。
统计单位：患者（n = 102，92 例 OS 事件）。删失以竖线刻度标出；风险表为各时间点仍在随访的人数。
雕琢（2026-10-28）：收窄为 92 × 60 mm，与 Fig7_a（88 × 65 mm）同行；两个 KM 左右并排、共享 y 轴，
      统计角标压缩为 中位 OS（事件/人数）+ log-rank P（三位小数）+ 实测基因数；风险表保留。数值不变。
"""
import os, sys
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *  # noqa
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

R07 = MOD + "/Module_R07_ICI应答与临床边界/02_results/09_clinical_association"
F_LONG = R07 + "/R07_A011__patient_signature_endpoint_long__subset.tsv.gz"
F_SURV = R07 + "/R07_A016__survival_median_split_logrank.tsv"
OUT = SOP + "/01_主图单图/Fig7"
NAME = "Fig7_d_CAF_OS_KM"
DS = "GSE159067"

PROGS = [
    ("P05__CAF_fibroblast__BA_S02__orthogonal_top50", "CAF BA_S02 · contractile ECM", "#D9622B"),
    ("P06__CAF_S01__positive_markers", "CAF_S01 · Pi16/Dcn IFN-active", CAF_COLOR["CAF_S01"]),
]
LOW_COLOR = "#8C8C8C"
TICKS = [0, 12, 24, 36]

long = pd.read_csv(F_LONG, sep="\t", usecols=["dataset_id", "signature_id", "sample_id", "NES",
                                               "os_month", "os_event", "measured_gene_count",
                                               "frozen_human_gene_count"])
surv = pd.read_csv(F_SURV, sep="\t")

# ── 版面（单位 mm）2026-11-24 8 pt 重排：v1 两个 KM 左右并排 90 × 58 mm → 上下纵排 73.6 × 94 mm，
#    与 Fig7_a（97.5 × 94.6 mm）同行；每个 KM 各带风险表；统计角标仍在右上空白区（行距按 8 pt 收紧）。
FW, FH = 73.6, 94.0
fig = plt.figure(figsize=(FW * MM, FH * MM))
X0, XR = 11.0, 0.6                    # 左边距（y 轴标签 / 风险表组名）、右边距
AW = FW - X0 - XR                     # KM 宽
TITLE_H = 7.6                         # 顶部两行总标题
P_H = 25.0                            # KM 轴高
BLK = 3.3 + P_H + 3.4 + 3.4 + 0.5 + 6.4   # 每块：小标题 + 轴 + 刻度 + "Months" + 间隙 + 风险表
GAPB = 2.5                            # 两块间距
RH = 6.4                              # 风险表区高
LSP = 2.75                            # 统计角标行距（mm）
XMAX = 44

def pval(p):   # 三位小数，照实显示
    return f"P={p:.3f}"

for j, (sid, title, hcol) in enumerate(PROGS):
    x = long[(long.dataset_id == DS) & (long.signature_id == sid)].copy()
    r = surv[(surv.dataset_id == DS) & (surv.endpoint == "OS") & (surv.signature_id == sid)].iloc[0]
    assert abs(x.NES.median() - r.median_split_value) < 1e-9
    x["grp"] = np.where(x.NES > r.median_split_value, "High", "Low")
    hi, lo = x[x.grp == "High"], x[x.grp == "Low"]
    assert len(hi) == r.n_high and len(lo) == r.n_low
    lr = logrank_test(hi.os_month, lo.os_month, hi.os_event, lo.os_event)
    assert abs(lr.p_value - r.raw_logrank_p) < 1e-6

    top = FH - TITLE_H - j * (BLK + GAPB)       # 本块上沿
    AT = top - 3.3; AB = AT - P_H; RB = AB - 3.4 - 3.4 - 0.5 - RH
    ax = fig.add_axes([X0 / FW, AB / FH, AW / FW, P_H / FH])
    axr = fig.add_axes([X0 / FW, RB / FH, AW / FW, RH / FH], sharex=ax)
    kms = {}
    for g, sub, col in [("Low", lo, LOW_COLOR), ("High", hi, hcol)]:
        km = KaplanMeierFitter().fit(sub.os_month, sub.os_event, label=g)
        kms[g] = km
        sf = km.survival_function_
        ax.step(sf.index, sf.iloc[:, 0], where="post", color=col, lw=1.0, zorder=3 if g == "High" else 2)
        ci = km.confidence_interval_
        ax.fill_between(ci.index, ci.iloc[:, 0], ci.iloc[:, 1], step="post", color=col, alpha=0.12, lw=0)
        cens = sub.loc[sub.os_event == 0, "os_month"].values
        if len(cens):
            ax.plot(cens, km.survival_function_at_times(cens).values, ls="", marker="|", ms=3.0,
                    mew=0.7, color=col, zorder=4)
    exp_med = {"High": r.median_survival_high_month, "Low": r.median_survival_low_month}
    for g in ("High", "Low"):
        assert abs(kms[g].median_survival_time_ - exp_med[g]) < 1e-6
    ax.set_xlim(0, XMAX)
    ax.set_ylim(0, 1.03)
    ax.set_yticks([0, 0.5, 1])
    ax.set_yticklabels(["0", "0.5", "1"])
    ax.set_xticks(TICKS)
    ax.set_xlabel("Months", labelpad=1)
    if j == 0:
        ax.set_ylabel("OS probability", labelpad=1.5)
    ax.set_title(title, fontsize=8, pad=2, color=DARK)
    # 统计角标（右上空白区；逐行着色）
    lines = [("Median OS (events/n)", DARK),
             (f"High {r.median_survival_high_month:.1f} mo ({int(r.events_high)}/{int(r.n_high)})", hcol),
             (f"Low {r.median_survival_low_month:.1f} mo ({int(r.events_low)}/{int(r.n_low)})", LOW_COLOR),
             (f"log-rank {pval(r.raw_logrank_p)}", DARK),
             (f"{int(x.measured_gene_count.iloc[0])}/{int(x.frozen_human_gene_count.iloc[0])} genes measured", GREY)]
    for k, (txt, col) in enumerate(lines):
        ax.text(0.99, 0.985 - k * LSP / P_H, txt, transform=ax.transAxes, ha="right", va="top", fontsize=8,
                color=col, fontweight="bold" if k in (1, 2) else "normal")
    # 风险表（纯文本）
    for k, (g, sub, col) in enumerate([("High", hi, hcol), ("Low", lo, LOW_COLOR)]):
        for t in TICKS:
            n_at = int((sub.os_month >= t).sum())
            axr.text(t, 1 - k, str(n_at), ha="center", va="center", fontsize=8, color=col)
        axr.text(-2.6, 1 - k, g, ha="right", va="center", fontsize=8, color=col)
    axr.set_ylim(-0.55, 1.55)
    axr.axis("off")
    if j == 0:
        fig.text(0.3 / FW, (AB - 4.3) / FH, "No. at risk", ha="left", va="top", fontsize=8, color=GREY)

fig.text(0.3 / FW, 1 - 0.3 / FH, f"{DS} · HNSCC · ICI ·\nOS by median NES split (n = 102)",
         ha="left", va="top", linespacing=1.1)
fig.text(1 - XR / FW, 1 - 0.3 / FH, "| censored", ha="right", va="top", fontsize=8, color=GREY)
p = save_panel(fig, OUT, NAME)
print(p, panel_size_mm(p[0]))
