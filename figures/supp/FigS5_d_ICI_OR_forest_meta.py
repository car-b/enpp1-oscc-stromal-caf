# -*- coding: utf-8 -*-
"""FigS5_d  ICI 全量：两个 bulk 队列 × 71 个冻结程序的应答 OR 森林（142 个 GLM 全部画出）
+ 右侧 meta 分层网格（142 个 癌种×终点 分层全部 k = 1 < 2 → NE）。锚点面板。

P13 结论号：Q07（T/DC 程序 OR>1 方向；措辞上限 = 探索性疗效关联，无多重校正确证）、
            Q08（CAF 程序不能作为跨队列统一的 ICI 耐药方向）、
            Q16（癌种和应答定义分层后 k<2，随机效应 meta 不可估计；不得跨癌种/跨结局强行合并）。
数据（只读真实结果，Module_R07_ICI应答与临床边界/02_results/09_clinical_association/）：
  R07_A012__response_glm_by_cohort.tsv   列 dataset_id, signature_id, status, patients, responders, nonresponders,
      cancer, response_definition, coverage_fraction, signature_family, source_lineage,
      OR_per_1SD_NES, OR_CI95_low, OR_CI95_high, raw_p, BH_FDR_diagnostic
  R07_A015__stratified_meta_results.tsv  列 signature_id, cancer, response_definition, cohorts, status, pooled_OR
统计单位：患者。逐队列 logistic GLM，OR 为每 1 SD NES；CI 为名义 95% CI（未做多重校正）。
筛选：无——142 个 GLM 全部画出（P03 36 个程序 × 2 队列在左块，P05 31 + P06 4 个程序 × 2 队列在右块）。
编码：实心队列色 = 名义 95% CI 不含 1；NS_COLOR 灰 = CI 跨 1；BH-FDR 全部 ≥ 0.05（角标写明最小值）。
      x 轴 log，显示范围 0.3–3.4（计划中的 0.1–10 封顶在本数据中不起作用：全部 CI 落在 0.33–2.88）；
      若有 CI 越界，用箭头标在边界（脚本内计数并打印，本数据 0 个）。
      meta 网格：白底 + "NE"（不可估计编码）；每格的 k（= 1）写在网格列头。
版面（雕琢 2026-10-28；2026-11-24 8 pt 重排为 177 × 277 mm 两块上下堆叠，见版面段注释）：原 177 × 100 mm 整行；行距压缩到约 2.0 mm（行标签 5.5 pt）；队列色图例与 NE 图例
      移到两块左上角（行标签上方的空白），底部只留一行汇总角标。
"""
import sys
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts/supp")
from figS5_common import *  # noqa
import numpy as np
import pandas as pd
import matplotlib as mpl
from matplotlib.ticker import FixedLocator, NullLocator, FixedFormatter

NAME = "FigS5_d_ICI_OR_forest_meta"
glm = pd.read_csv(R07 + "/R07_A012__response_glm_by_cohort.tsv", sep="\t")
meta = pd.read_csv(R07 + "/R07_A015__stratified_meta_results.tsv", sep="\t")
assert len(glm) == 142 and (glm.status == "estimated").all() and glm.model_converged.all()
assert len(meta) == 142 and meta.pooled_OR.isna().all() and (meta.cohorts == 1).all()
assert meta.status.str.startswith("not_estimable_k_lt_2").all()

COH = ["GSE218989", "GSE159067"]
COH_CANCER = {"GSE218989": "NSCLC", "GSE159067": "HNSCC"}
COH_COLOR = {"GSE218989": "#3C3C3C", "GSE159067": "#9C755F"}   # 与主图 Fig7_b 一致
COH_MARK = {"GSE218989": "o", "GSE159067": "s"}
META_COLS = [("HNSCC", "HNSCC", "DCB"), ("NSCLC", "NSCLC", "R/NR")]   # (cancer, line1, line2)
XLIM = (0.30, 3.40)    # 显示范围；全部 CI 落在 0.326–2.877，0 个越界

D = {(r.dataset_id, r.signature_id): r for r in glm.itertuples()}
M = {(r.signature_id, r.cancer): r for r in meta.itertuples()}
sig_order = list(dict.fromkeys(glm.signature_id))      # 源表顺序（P03 → P05 → P06）
fam_of = {s: parse_sig(s)[0] for s in sig_order}
blockA = [s for s in sig_order if fam_of[s] == "P03"]
blockB = [s for s in sig_order if fam_of[s] == "P05"] + \
         sorted([s for s in sig_order if fam_of[s] == "P06"], key=lambda s: parse_sig(s)[2])
assert len(blockA) == 36 and len(blockB) == 35

# 汇总数
min_bh = glm.BH_FDR_diagnostic.min()
n_bh = int((glm.BH_FDR_diagnostic < 0.05).sum())
nom = {c: int(((glm.dataset_id == c) & (glm.raw_p < 0.05)).sum()) for c in COH}
excl = {c: int(((glm.dataset_id == c) & ((glm.OR_CI95_low > 1) | (glm.OR_CI95_high < 1))).sum()) for c in COH}
n_cap = int(((glm.OR_CI95_low < XLIM[0]) | (glm.OR_CI95_high > XLIM[1])).sum())
cov_med = {c: glm[glm.dataset_id == c].coverage_fraction.median() for c in COH}
head = {c: glm[glm.dataset_id == c].iloc[0] for c in COH}
k_all = sorted(meta.cohorts.unique())
assert k_all == [1]

# ── 行坐标（行单位）──────────────────────────────────────────────
GAP_LIN, GAP_FAM = 0.3, 0.8


def layout(sigs):
    ys, groups, y, prev = [], [], 0.0, None
    for s in sigs:
        fam, lin, code, _ = parse_sig(s)
        key = (fam, lin)
        if prev is not None and key != prev:
            y += GAP_FAM if fam != prev[0] else GAP_LIN
        if not groups or groups[-1][0] != key:
            groups.append([key, y, y])
        groups[-1][2] = y
        ys.append(y)
        y += 1
        prev = key
    return np.array(ys), groups


yA, gA = layout(blockA)
yB, gB = layout(blockB)
NU = max(yA[-1], yB[-1]) + 1     # 行单位总数


def row_label(s, groups):
    fam, lin, code, lab = parse_sig(s)
    single = {g[0] for g in groups if g[1] == g[2] and g[0][0] != "P06"}
    if (fam, lin) in single:
        lab = f"{LIN_SHORT[lin]} {code.replace('BA_', '')} unclassified"
    return lab


# ── 版面（mm；输出 = W×H + 2×0.8 mm = 177 × 277）────────────────────────
# 2026-11-24 8 pt 重排（Frontiers 成品字号 ≥ 8 pt）：全部文字 5.5–7 pt → 8 pt；177 × 100 → 177 × 277（FigS5 第 2 页整页）。
#   两块（P03 36 个 | P05 31 + P06 4 个）由左右并排改为上下堆叠，各自行距约 2.85 mm；两块共用同一组列位置；
#   每块左上角图例、列头（4 行）与 meta 网格列头位置不变；底部汇总角标在 "·" 后换行为两行。
#   数据、颜色、文字内容不变（行坐标仍为行单位，x 为 OR 原值）。
W, H = 175.4, 275.4
fig = plt.figure(figsize=(W * MM, H * MM))
ov = mm_overlay(fig, W, H)
mpl.rcParams["hatch.linewidth"] = 0.4
FS_LAB = 8


def str_w(txt, fs, **kw):
    t = ov.text(0, 0, txt, fontsize=fs, **kw)
    w = text_w(fig, t); t.remove()
    return w


LAB_A = max(str_w(row_label(s, gA), FS_LAB) for s in blockA) + 0.5
LAB_B = max(str_w(row_label(s, gB), FS_LAB) for s in blockB) + 0.5
LAB = max(LAB_A, LAB_B)                      # 两块共用列位置
BAND_W, GAP_W, META_CW = 3.0, 3.0, 11.5
FO_W = (W - BAND_W - LAB - 0.4 - GAP_W - 1.8 - 2 * META_CW - 0.2) / 2
HDR, XAX, BLK_GAP = 16.0, 7.6, 4.0          # 块头高（标题 + 图例/列头）；x 轴区高；块间距
SUM_H = 7.0                                  # 底部两行汇总角标
NUA, NUB = yA[-1] + 1, yB[-1] + 1
PITCH = (H - 2 * (HDR + XAX) - BLK_GAP - SUM_H) / (NUA + NUB)
TOP_A = HDR
TOP_B = TOP_A + NUA * PITCH + XAX + BLK_GAP + HDR
print("LAB", round(LAB_A, 1), round(LAB_B, 1), "FO_W", round(FO_W, 2), "PITCH", round(PITCH, 3), "NU", NUA, NUB)


def draw_block(y_blk, top, nu, sigs, ys, groups, title):
    ROWS_H = nu * PITCH
    xb = 0.0
    xf1 = xb + BAND_W + LAB + 0.4
    xf2 = xf1 + FO_W + GAP_W
    xm = xf2 + FO_W + 1.8
    yrow = lambda yy: top + (yy + 0.5) * PITCH
    ylim_for = lambda ax: ax.set_ylim(nu - 0.5, -0.5)
    ax_band = ax_mm(fig, xb, top, BAND_W, ROWS_H, W, H)
    ax_f = [ax_mm(fig, xf1, top, FO_W, ROWS_H, W, H), ax_mm(fig, xf2, top, FO_W, ROWS_H, W, H)]
    ax_m = ax_mm(fig, xm, top, 2 * META_CW, ROWS_H, W, H)
    for a in (ax_band, ax_m):
        ylim_for(a); a.axis("off")
    # 谱系色带
    ax_band.set_xlim(0, 1)
    for (fam, lin), y0, y1 in groups:
        if fam == "P06":
            for s, yy in zip(sigs, ys):
                if parse_sig(s)[0] == "P06":
                    ax_band.add_patch(Rectangle((0.05, yy - 0.46), 0.9, 0.92, facecolor=sig_color(s), lw=0))
            txt, col = "CAF", "white"
        else:
            c = CELLTYPE_COLOR[lin]
            ax_band.add_patch(Rectangle((0.05, y0 - 0.46), 0.9, y1 - y0 + 0.92, facecolor=c, lw=0))
            band_h = (y1 - y0 + 0.92) * PITCH
            txt = ""
            for cand in (LIN_SHORT[lin], LIN_TINY[lin]):     # 放得下就用长名，否则短名；单行组写进行标签
                if str_w(cand, 8) <= band_h + 0.3:   # 字形墨迹比字宽窄约 0.26 mm（8 pt 实测），按墨迹判断放得下
                    txt = cand
                    break
            col = "white" if lum(mpl.colors.to_rgb(c)) < 0.55 else DARK
        ax_band.text(0.5, (y0 + y1) / 2, txt, rotation=90 if len(txt) > 1 else 0, ha="center", va="center",
                     fontsize=8, color=col)
    # 行标签
    for s, yy in zip(sigs, ys):
        ov.text(xf1 - 0.4, yrow(yy), row_label(s, groups), ha="right", va="center", fontsize=FS_LAB, color=DARK)
    # 森林
    for j, (c, ax) in enumerate(zip(COH, ax_f)):
        ylim_for(ax)
        ax.set_xscale("log")
        ax.set_xlim(*XLIM)
        ax.axvline(1, color=GREY, lw=0.6, ls=(0, (2, 1.5)), zorder=0)
        for s, yy in zip(sigs, ys):
            r = D[(c, s)]
            lo, hi, orv = r.OR_CI95_low, r.OR_CI95_high, r.OR_per_1SD_NES
            sig_nom = (lo > 1) or (hi < 1)
            colr = COH_COLOR[c] if sig_nom else NS_COLOR
            lo_d, hi_d = max(lo, XLIM[0]), min(hi, XLIM[1])
            ax.plot([lo_d, hi_d], [yy, yy], color=colr, lw=0.8, solid_capstyle="butt", zorder=2)
            if lo < XLIM[0]:
                ax.annotate("", xy=(XLIM[0], yy), xytext=(XLIM[0] * 1.25, yy),
                            arrowprops=dict(arrowstyle="-|>", lw=0.6, color=colr, mutation_scale=4))
            if hi > XLIM[1]:
                ax.annotate("", xy=(XLIM[1], yy), xytext=(XLIM[1] / 1.25, yy),
                            arrowprops=dict(arrowstyle="-|>", lw=0.6, color=colr, mutation_scale=4))
            ax.plot([min(max(orv, XLIM[0]), XLIM[1])], [yy], marker=COH_MARK[c], ms=2.5 if c == "GSE218989" else 2.2,
                    mfc=colr, mec="white" if sig_nom else GREY, mew=0.3, ls="", zorder=3)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.spines["bottom"].set_linewidth(0.8)
        ax.set_yticks([])
        ax.xaxis.set_major_locator(FixedLocator([0.5, 1, 2]))
        ax.xaxis.set_major_formatter(FixedFormatter(["0.5", "1", "2"]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.tick_params(axis="x", labelsize=8, length=2, width=0.8, pad=1)
        ax.set_xlabel("OR per 1 SD NES", fontsize=8, labelpad=0.8)
        # 列头（4 行：癌种 / 队列 · n / 应答构成 / 中位覆盖）
        hr = head[c]
        rn = (f"{hr.responders} R / {hr.nonresponders} NR" if c == "GSE218989"
              else f"{hr.responders} DCB / {hr.nonresponders} no DCB")
        cx = (xf1 if j == 0 else xf2) + FO_W / 2
        lines = [(f"{COH_CANCER[c]}", 8, "bold", COH_COLOR[c]), (f"{c} · n = {hr.patients}", 8, "normal", DARK),
                 (rn, 8, "normal", DARK), (f"median coverage {cov_med[c]:.2f}", 8, "normal", GREY)]
        yy = top - 0.35
        for t_, fs, fw, cl in lines[::-1]:
            ov.text(cx, yy, t_, ha="center", va="bottom", fontsize=fs, fontweight=fw, color=cl)
            yy -= 3.0
    # meta 网格：格内 NE，列头写分层与 k
    ax_m.set_xlim(0, 2)
    for k, (canc, l1, l2) in enumerate(META_COLS):
        ks = sorted({M[(s, canc)].cohorts for s in sigs})
        for s, yy in zip(sigs, ys):
            ne_cell(ax_m, k + 0.06, yy - 0.45, 0.88, 0.9, text="", lw=0.4)
            # 大写字母按字高居中：基线下移半个 cap height（Arial 0.716 em）
            ax_m.text(k + 0.5, yy + 0.5 * 0.716 * 8 / 72 * 25.4 / PITCH, "NE", ha="center", va="baseline",
                      fontsize=8, color=GREY, zorder=3)
        cx = xm + (k + 0.5) * META_CW
        ov.text(cx, top - 0.35, "k = " + ",".join(map(str, ks)), ha="center", va="bottom", fontsize=8, color=GREY)
        ov.text(cx, top - 3.35, l2, ha="center", va="bottom", fontsize=8, color=DARK)
        ov.text(cx, top - 6.35, l1, ha="center", va="bottom", fontsize=8, color=DARK)
    ov.text(xm + META_CW, top - 9.35, "Meta", ha="center", va="bottom", fontsize=8, fontweight="bold", color=DARK)
    # 块标题
    ov.text(0.0, y_blk, title, ha="left", va="top", fontsize=8, fontweight="bold", color=DARK)
    return ax_f


axA = draw_block(0.0, TOP_A, NUA, blockA, yA, gA, "Receiver-response programs (n = 36)")
axB = draw_block(TOP_B - HDR, TOP_B, NUB, blockB, yB, gB, "NMF states (n = 31) + CAF states (n = 4)")

# 块左上角图例（块 A：队列色；块 B：NE）——限制在色带 + 行标签宽度内，不压到列头
XLIM_LG = BAND_W + LAB + 1.2
ly = 4.9
xe = 0.0
for mk, fc, ec, lab in [("o", COH_COLOR["GSE218989"], "white", "NSCLC, CI excludes 1"),
                        ("s", COH_COLOR["GSE159067"], "white", "HNSCC, CI excludes 1"),
                        ("o", NS_COLOR, GREY, "95% CI spans 1")]:
    xe = max(xe, legend_row(fig, ov, 0.2, ly, [dict(kind="linemarker", color=fc, lw=0.8, marker=mk, ms=2.5, mfc=fc,
                                                    mec=ec, w=2.8, label=lab)], gap=0))
    ly += 3.0
assert xe < XLIM_LG, xe     # 列头文字居中，左端约在森林轴起点之后
yB0 = TOP_B - HDR
xe = legend_row(fig, ov, 0.2, yB0 + 4.9, [dict(kind="cell", w=5.0, h=2.4, text="NE", label="meta not estimable")],
                gap=0)
t1 = ov.text(0.2, yB0 + 7.9, "k = 1 < 2 cohorts per stratum", ha="left", va="center", fontsize=8, color=DARK)
t2 = ov.text(0.2, yB0 + 10.9, "no pooling across strata", ha="left", va="center", fontsize=8,
             color=DARK)
assert max(xe, 0.2 + text_w(fig, t1), 0.2 + text_w(fig, t2)) < XLIM_LG, (xe, text_w(fig, t1), text_w(fig, t2))

# 底部汇总角标（两行）
ov.text(0.2, H, f"BH-FDR < 0.05: {n_bh}/142 GLMs (min {min_bh:.3f})  ·  nominal P < 0.05: {nom['GSE218989']}/71 NSCLC, "
                f"{nom['GSE159067']}/71 HNSCC  ·\nmeta (cancer × endpoint): 142/142 k = 1, NE  ·  "
                f"display 0.3–3.4, {n_cap}/142 CIs capped",
        ha="left", va="bottom", fontsize=8, color=DARK, linespacing=1.15)

print("n BH<0.05:", n_bh, "min BH:", round(min_bh, 4), "nominal:", nom, "CI excl 1:", excl, "capped:", n_cap)
print("coverage median:", {k: round(v, 3) for k, v in cov_med.items()})
print("OR range:", glm.groupby("dataset_id").OR_per_1SD_NES.agg(["min", "max"]).round(3).to_dict("index"))
print("CI range:", round(glm.OR_CI95_low.min(), 3), round(glm.OR_CI95_high.max(), 3))
pdf, png = save_panel(fig, OUT, NAME)
print(pdf, panel_size_mm(pdf))
