# -*- coding: utf-8 -*-
"""Fig6_b  TCGA-HNSC：ENPP1 与冻结 CAF_S03 程序的患者级共现（左）、CAF_S03 与各程序的相关（中）、
去除 ENPP1 的循环性敏感性分析（右，2026-10-28 雕琢新增）。目标尺寸 177 × 60 mm。

P13 结论号：Q05（E016，bulk 共现）、Q06（E018）、Q12（E038，反"全局免疫低"）。
统计单位：患者（n = 520，TCGA-HNSC 每患者 1 个原发肿瘤样本：01A 515、01B 5）。观察性相关，非 ICI 队列，未使用生存/结局字段。
数据源（结果章节标准化模块/Module_R06/02_results/09_clinical_association/）：
  R06_A016__P10__tcga_hnsc_enpp1_expression.tsv          列 patient_id, sample_id, ENPP1_log2_FPKM_UQ_plus_1
  R06_A017__P10__tcga_hnsc_corto_ssgsea_scores_long__subset.tsv.gz
                                                         signature_id == P06__CAF_S03__positive_markers；列 corto_ssgsea_nes
  R06_A015__P10__mechanism_focused_correlations.tsv      列 partner_signature, partner_biological_role, n_patients,
                                                         pearson_r, pearson_p, spearman_rho, spearman_p（原样使用）
左图 r / rho / P 由 A016 × A017（按 patient_id + sample_id 内连）重算，与 P13 E016 一致（r = 0.574，rho = 0.623）。
回归线 = OLS，阴影 = 均值的 95% 置信带（t 分布）。

敏感性分析（右图）：ENPP1 是冻结 CAF_S03 人源签名（291 基因）的成员，左图相关存在部分循环。
  表达矩阵 = P10 同一输入（公共数据/03_TCGA_HNSC/TCGA-HNSC.star_fpkm-uq.tsv.gz，sha256 5e69ae3e…，与
  P10 provenance/input_sha256.tsv 一致），GENCODE v36 probemap 精确版本号映射、同名基因保留首个出现行（P10 规则），
  样本 = P10 sample_filter_ledger 的 520 个 selected_primary_patient_unique（脚本内重建并断言与 ledger 一致）。
  签名 = R06_A003（与 P10 输入 P08 one_to_one_human_signatures.tsv.gz 同 sha256）中 P06__CAF_S03__positive_markers 的 291 个 human_hgnc。
  得分 = 基因 z 分数均值：每个基因在 520 名患者内对 log2(FPKM-UQ + 1) 做 z 标准化，再对签名基因取均值；
  两版：含 ENPP1（291 基因）与去除 ENPP1（290 基因）。ENPP1 表达断言与 A016 一致（最大差 < 1e-10）。
  Pearson r 的 95% CI = Fisher z；Δr（去除 − 含）的 95% CI = 患者配对 bootstrap（2000 次，seed 20261028）。
  逐患者得分与统计表写入 01_主图单图/Fig6/Fig6_b_S03_zscore_sensitivity_*.tsv(.gz)。
"""
import sys
import gzip
sys.path.insert(0, r"E:/项目/正在分析得项目/ENPP1新计算/作图SOP_真实数据版/scripts")
from figstyle import *

import matplotlib as _mpl
_mpl.rcParams["font.family"] = ["Arial", "Segoe UI"]   # 2026-11-25：上下标改用 8 pt Unicode 字符；Arial 缺 ⁺ ⁻ 两个字形，仅这两个回退到 Segoe UI
import numpy as np
import pandas as pd
from scipy import stats
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

R06 = MOD + "/Module_R06_跨物种人源单细胞_bulk_空间验证/02_results/09_clinical_association"
A003 = MOD + "/Module_R06_跨物种人源单细胞_bulk_空间验证/02_results/01_overview/R06_A003__P08__one_to_one_human_signatures.tsv.gz"
TCGA = PROJECT + "/公共数据/03_TCGA_HNSC"
EXPR = TCGA + "/TCGA-HNSC.star_fpkm-uq.tsv.gz"
PMAP = TCGA + "/gencode.v36.annotation.gtf.gene.probemap"
LEDGER = RES + "/P10_tcga_hnsc_projection/qc/sample_filter_ledger.tsv"
OUT = SOP + "/01_主图单图/Fig6"
SIG = "P06__CAF_S03__positive_markers"
S03C = CAF_COLOR["CAF_S03"]
W, H = 182.0, 75.0   # 画布（mm）；2026-11-24 8 pt 重排（v1 182 × 63），bbox tight 后约 177 × 73

# A015 partner → (显示名, 谱系组, 颜色)
PARTNER = {
    "P06__CAF_S01__positive_markers": ("CAF_S01 IFN-active", "CAF", GREY),
    "P03__CD8_T__C1__positive_top20": ("CD8 response sig. C1", "CD8", CELLTYPE_COLOR["CD8_T"]),
    "P03__CD8_T__C2__positive_top20": ("CD8 response sig. C2", "CD8", CELLTYPE_COLOR["CD8_T"]),
    "P03__CD8_T__C3__positive_top20": ("CD8 response sig. C3", "CD8", CELLTYPE_COLOR["CD8_T"]),
    "P03__CD8_T__C4__positive_top20": ("CD8 response sig. C4", "CD8", CELLTYPE_COLOR["CD8_T"]),
    "P03__CD8_T__C5__positive_top20": ("CD8 response sig. C5", "CD8", CELLTYPE_COLOR["CD8_T"]),
    "P05__T_cell_CD4_CD8__BA_S01__orthogonal_top50": ("Memory-like T", "TNK", CELLTYPE_COLOR["T_cell_CD4_CD8"]),
    "P05__NK__BA_S03__orthogonal_top50": ("Effector NK", "TNK", CELLTYPE_COLOR["NK"]),
    "P05__Dendritic__BA_S03__orthogonal_top50": ("Migratory mature DC", "DC", CELLTYPE_COLOR["Dendritic"]),
    "P05__Dendritic__BA_S02__orthogonal_top50": ("MHC-II APC DC", "DC", CELLTYPE_COLOR["Dendritic"]),
    "P05__Macrophage_myeloid__BA_S03__orthogonal_top50": ("IFN-responsive monocyte", "MYE",
                                                          CELLTYPE_COLOR["Macrophage_myeloid"]),
}
GROUPS = [("CAF", "CAF program (collinear)"), ("CD8", "CD8 T"), ("TNK", "T / NK"), ("DC", "Dendritic"),
          ("MYE", "Myeloid")]


def sci(p):
    """精确 P 值（科学计数，mathtext）。"""
    if p >= 0.001:
        return f"{p:.3f}"
    m, e = f"{p:.1e}".split("e")
    return f"{m}×10" + str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))   # 2026-11-25：指数由 mathtext 上标（约 5.6 pt）改为 8 pt Unicode 上标字符，数值不变


def axmm(fig, x, y, w, h, **kw):
    """按 mm（画布左下为原点）放置坐标轴。"""
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)


def load():
    a16 = pd.read_csv(R06 + "/R06_A016__P10__tcga_hnsc_enpp1_expression.tsv", sep="\t")
    a17 = pd.read_csv(R06 + "/R06_A017__P10__tcga_hnsc_corto_ssgsea_scores_long__subset.tsv.gz", sep="\t")
    a15 = pd.read_csv(R06 + "/R06_A015__P10__mechanism_focused_correlations.tsv", sep="\t")
    m = a16.merge(a17[a17.signature_id == SIG], on=["patient_id", "sample_id"], how="inner")
    assert len(m) == 520 and m.patient_id.is_unique
    assert len(a15) == 11 and (a15.anchor_signature == SIG).all() and (a15.n_patients == 520).all()
    return m, a15


# ── 敏感性分析：基因 z 分数均值（含 / 去除 ENPP1）─────────────────────────────
def fisher_ci(r, n):
    z, se = np.arctanh(r), 1 / np.sqrt(n - 3)
    return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)


def corr_row(name, x, y):
    r, pr = stats.pearsonr(x, y)
    rho, prho = stats.spearmanr(x, y)
    lo, hi = fisher_ci(r, len(x))
    return dict(comparison=name, n=len(x), pearson_r=r, pearson_ci_lo=lo, pearson_ci_hi=hi, pearson_p=pr,
                spearman_rho=rho, spearman_p=prho)


def sensitivity(m):
    sig = pd.read_csv(A003, sep="\t")
    genes = list(dict.fromkeys(sig.loc[sig.signature_id == SIG, "human_hgnc"]))
    assert len(genes) == 291 and "ENPP1" in genes
    src_rank = int(sig.loc[(sig.signature_id == SIG) & (sig.human_hgnc == "ENPP1"), "source_rank"].iloc[0])
    pm = pd.read_csv(PMAP, sep="\t", usecols=["id", "gene"])
    id2g = dict(zip(pm.id, pm.gene))
    want, seen, rows = set(genes), set(), {}
    with gzip.open(EXPR, "rt") as fh:     # P10 规则：精确版本号映射；同名基因保留首个出现行
        samples = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            g = id2g.get(line[:line.find("\t")])
            if not g or g in seen:
                continue
            seen.add(g)
            if g in want:
                rows[g] = np.array(line.rstrip("\n").split("\t")[1:], dtype=float)
    assert len(seen) == 59427, len(seen)          # = P10 expression_transform_audit unique_symbol_rows
    assert set(rows) == want                       # 291/291 覆盖（= P10 signature_coverage）
    # P10 样本规则：sample type 01；同一患者按列序取首个
    sl = pd.DataFrame({"sample_id": samples, "idx": np.arange(len(samples))})
    sl["patient_id"] = sl.sample_id.str[:12]
    prim = sl[sl.sample_id.str[13:15] == "01"].sort_values("idx")
    sel = prim[~prim.patient_id.duplicated()]
    led = pd.read_csv(LEDGER, sep="\t")
    assert sel.sample_id.tolist() == led.loc[led.selection_status == "selected_primary_patient_unique",
                                               "sample_id"].tolist()
    assert len(sel) == 520
    X = pd.DataFrame({g: rows[g][sel.idx.values] for g in genes}, index=sel.sample_id.values).T  # log2(FPKM-UQ+1)
    mm = m.set_index("sample_id").loc[X.columns]
    e = X.loc["ENPP1"].values
    assert np.abs(e - mm.ENPP1_log2_FPKM_UQ_plus_1.values).max() < 1e-10
    sd = X.std(axis=1, ddof=1)
    assert (sd > 0).all()
    Z = X.sub(X.mean(axis=1), axis=0).div(sd, axis=0)
    z_with = Z.mean(axis=0).values
    z_wo = Z.drop(index="ENPP1").mean(axis=0).values
    nes = mm.corto_ssgsea_nes.values
    res = [corr_row("ENPP1 vs ssGSEA NES (291 genes; original)", e, nes),
           corr_row("ENPP1 vs mean z (291 genes, incl. ENPP1)", e, z_with),
           corr_row("ENPP1 vs mean z (290 genes, ENPP1 removed)", e, z_wo),
           corr_row("mean z (291, incl. ENPP1) vs ssGSEA NES", z_with, nes),
           corr_row("mean z (290, ENPP1 removed) vs ssGSEA NES", z_wo, nes),
           corr_row("mean z (291) vs mean z (290)", z_with, z_wo)]
    # 补充 1：线性 FPKM-UQ 尺度的 z（仅 README 报告）
    L = 2 ** X - 1
    ZL = L.sub(L.mean(axis=1), axis=0).div(L.std(axis=1, ddof=1), axis=0)
    res += [corr_row("[linear FPKM-UQ] ENPP1 vs mean z (291)", e, ZL.mean(axis=0).values),
            corr_row("[linear FPKM-UQ] ENPP1 vs mean z (290, ENPP1 removed)", e,
                     ZL.drop(index="ENPP1").mean(axis=0).values),
            corr_row("[linear FPKM-UQ] mean z (291) vs ssGSEA NES", ZL.mean(axis=0).values, nes)]
    # Δr 的配对 bootstrap CI
    rng = np.random.default_rng(20261028)
    n = len(e)
    B = 2000
    idx = rng.integers(0, n, size=(B, n))

    def rb(a, b):
        a, b = a[idx], b[idx]
        a = a - a.mean(1, keepdims=True); b = b - b.mean(1, keepdims=True)
        return (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))

    d_boot = rb(e, z_wo) - rb(e, z_with)
    d_obs = res[2]["pearson_r"] - res[1]["pearson_r"]
    d_lo, d_hi = np.percentile(d_boot, [2.5, 97.5])
    # 补充 2：每个成员基因与"其余 290 基因 z 均值"的相关（item-rest），ENPP1 的位次
    tot = Z.sum(axis=0)
    ir = pd.Series({g: np.corrcoef(X.loc[g].values, (tot - Z.loc[g]).values / (len(Z) - 1))[0, 1]
                    for g in Z.index}).sort_values(ascending=False)
    st = pd.DataFrame(res)
    extra = pd.DataFrame([
        dict(comparison="delta_r (ENPP1 removed - incl.) [paired bootstrap 2000, seed 20261028]", n=n,
             pearson_r=d_obs, pearson_ci_lo=d_lo, pearson_ci_hi=d_hi),
        dict(comparison=f"ENPP1 item-rest r rank among 291 members (rank {list(ir.index).index('ENPP1') + 1}; "
                        f"member median r = {ir.median():.3f}; ENPP1 source_rank {src_rank})",
             n=n, pearson_r=ir["ENPP1"])])
    st = pd.concat([st, extra], ignore_index=True)
    st.to_csv(OUT + "/Fig6_b_S03_zscore_sensitivity_stats.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame({"patient_id": mm.patient_id.values, "sample_id": X.columns,
                  "ENPP1_log2_FPKM_UQ_plus_1": e, "CAF_S03_ssgsea_nes": nes,
                  "CAF_S03_meanz_291_incl_ENPP1": z_with, "CAF_S03_meanz_290_ENPP1_removed": z_wo}).to_csv(
        OUT + "/Fig6_b_S03_zscore_sensitivity_patient_scores.tsv.gz", sep="\t", index=False,
        float_format="%.6g", compression="gzip")
    return dict(res=res, d=(d_obs, d_lo, d_hi), ir_rank=list(ir.index).index("ENPP1") + 1,
                ir_med=ir.median(), ir_enpp1=ir["ENPP1"])


# ── 左：散点 ─────────────────────────────────────────────────────────────
def panel_scatter(fig, m):
    x = m.ENPP1_log2_FPKM_UQ_plus_1.values
    y = m.corto_ssgsea_nes.values
    n = len(x)
    r, pr = stats.pearsonr(x, y)
    rho, prho = stats.spearmanr(x, y)
    # 8 pt：统计文字（3 行）放在顶部边缘密度图之上、标题之下；块宽 ≈ 46 mm（最长一行 45.7 mm）
    X0, Y0, PW, MT, MR = 11.5, 9.0, 30.4, 6.0, 6.0
    TXT_H = 11.2                                  # 3 行统计文字高度（mm）
    PH = H - 0.6 - Y0 - 0.6 - MT - 0.4 - TXT_H - 0.6
    ax = axmm(fig, X0, Y0, PW, PH)
    axt = axmm(fig, X0, Y0 + PH + 0.6, PW, MT, sharex=ax)
    axr = axmm(fig, X0 + PW + 0.6, Y0, MR, PH, sharey=ax)
    cm = LinearSegmentedColormap.from_list("hx", ["#FBE3D3", "#F2A07B", "#E15759", "#8E1B2E", "#3D0A1A"])
    hb = ax.hexbin(x, y, gridsize=(20, 13), cmap=cm, mincnt=1, linewidths=0.2, edgecolors="white",
                   rasterized=True, zorder=1)
    b1, b0 = np.polyfit(x, y, 1)
    xs = np.linspace(x.min(), x.max(), 200)
    yhat = b0 + b1 * xs
    res = y - (b0 + b1 * x)
    s = np.sqrt((res ** 2).sum() / (n - 2))
    se = s * np.sqrt(1 / n + (xs - x.mean()) ** 2 / ((x - x.mean()) ** 2).sum())
    t = stats.t.ppf(0.975, n - 2)
    ax.fill_between(xs, yhat - t * se, yhat + t * se, color=DARK, alpha=0.18, lw=0, zorder=2)
    ax.plot(xs, yhat, color=DARK, lw=1.0, zorder=3)
    ax.set_xlabel("ENPP1 (log2 FPKM-UQ + 1)")   # 2026-11-25：下标改普通文本（与 FigS3/FigS5 的 log2/log10 写法一致）
    ax.set_ylabel("CAF_S03 program (ssGSEA NES)")
    ax.set_xlim(-0.05, x.max() + 0.12)
    ax.set_ylim(y.min() - 1.5, y.max() + 1.5)
    ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(1))
    ax.yaxis.set_major_locator(mpl.ticker.MultipleLocator(10))
    txt = (f"Pearson r = {r:.3f}, P = {sci(pr)}\n"
           f"Spearman ρ = {rho:.3f}, P = {sci(prho)}\n"   # 2026-11-25：ρ 改 Unicode（整串不再走 mathtext）
           f"n = {n} patients")
    fig.text((X0 + PW + 0.6 + MR) / W, (Y0 + PH + 0.6 + MT + 0.4 + TXT_H) / H, txt, ha="right", va="top", fontsize=8,
             linespacing=1.15)
    cax = ax.inset_axes([0.50, 0.12, 0.46, 0.035])
    cb = fig.colorbar(hb, cax=cax, orientation="horizontal")
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(labelsize=8, length=1.5, width=0.5, pad=1)
    cb.locator = mpl.ticker.MaxNLocator(3, integer=True); cb.update_ticks()
    cax.set_title("Patients / bin", fontsize=8, pad=1.5, loc="center")
    for a, v, col, orient in ((axt, x, GREY, "x"), (axr, y, S03C, "y")):
        kde = stats.gaussian_kde(v)
        g = np.linspace(v.min() - 0.1 * np.ptp(v), v.max() + 0.1 * np.ptp(v), 300)
        dv = kde(g)
        if orient == "x":
            a.fill_between(g, 0, dv, color=col, alpha=0.35, lw=0)
            a.plot(g, dv, color=col, lw=0.8)
            a.set_ylim(0, dv.max() * 1.55)
        else:
            a.fill_betweenx(g, 0, dv, color=col, alpha=0.30, lw=0)
            a.plot(dv, g, color=col, lw=0.8)
            a.set_xlim(0, dv.max() * 1.08)
        for sp in a.spines.values():
            sp.set_visible(False)
        a.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)
    axt.set_title("TCGA-HNSC bulk", fontsize=8, loc="left", pad=(0.4 + TXT_H + 0.4) / 25.4 * 72)
    return r, rho, pr, prho, n


# ── 中：CAF_S03 vs 各程序 ───────────────────────────────────────────────────
def panel_lollipop(fig, a15, x0, w):
    Y0 = 9.0
    PH = H - Y0 - 5.6
    XR, XP = 1 + 0.8 / w, 1 + 8.6 / w      # r / P 两列的位置（按 mm 换算为轴分数；8 pt 下 P 列需 14.5 mm）
    ax = axmm(fig, x0, Y0, w, PH)
    d = a15.copy()
    d["label"] = d.partner_signature.map(lambda k: PARTNER[k][0])
    d["grp"] = d.partner_signature.map(lambda k: PARTNER[k][1])
    d["col"] = d.partner_signature.map(lambda k: PARTNER[k][2])
    rows, ypos, y = [], [], 0.0
    gap = 0.55
    for gk, _ in GROUPS:
        sub = d[d.grp == gk].sort_values("pearson_r", ascending=False)
        for _, rr in sub.iterrows():
            rows.append(rr); ypos.append(y); y += 1
        y += gap
    ymax = y - gap
    for rr, yy in zip(rows, ypos):
        collin = rr.grp == "CAF"
        ax.plot([0, rr.pearson_r], [yy, yy], color=(GREY if collin else rr.col), lw=1.0,
                ls=((0, (2, 1.2)) if collin else "-"), zorder=2, solid_capstyle="butt")
        ax.scatter([rr.pearson_r], [yy], s=14, marker="o", zorder=4,
                   facecolor=("white" if collin else rr.col), edgecolor=(GREY if collin else rr.col), lw=1.0)
        ax.scatter([rr.spearman_rho], [yy], s=8, marker="|", color=DARK, lw=0.8, zorder=5)
        ax.text(XR, yy, f"{rr.pearson_r:.2f}", transform=ax.get_yaxis_transform(), ha="left", va="center",
                fontsize=8, color=DARK)
        ax.text(XP, yy, sci(rr.pearson_p), transform=ax.get_yaxis_transform(), ha="left", va="center",
                fontsize=8, color=DARK)
    ax.set_yticks(ypos)
    ax.set_yticklabels([rr.label.replace("IFN-responsive monocyte", "IFN-responsive\nmonocyte") for rr in rows],
                       fontsize=8, linespacing=1.0)
    for tl, rr in zip(ax.get_yticklabels(), rows):
        tl.set_color(GREY if rr.grp == "CAF" else DARK)
        if rr.grp == "CAF":
            tl.set_fontstyle("italic")
    ax.tick_params(axis="y", length=0, pad=4.5)
    ax.spines["left"].set_visible(False)
    ax.axvline(0, color=DARK, lw=0.8)
    ax.set_xlim(0, 0.9)
    ax.set_ylim(ymax + 0.15, -1.5)
    ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(0.3))
    ax.set_xlabel("Correlation with CAF_S03 (r)")
    for rr, yy in zip(rows, ypos):
        ax.plot([-0.035, -0.035], [yy - 0.36, yy + 0.36], transform=ax.get_yaxis_transform(),
                color=(GREY if rr.grp == "CAF" else rr.col), lw=2.0, clip_on=False, solid_capstyle="butt")
    ax.text(0.02, ypos[0] + 0.68, "collinear CAF program", transform=ax.get_yaxis_transform(), ha="left",
            va="center", fontsize=8, color=GREY, fontstyle="italic")
    ax.text(XR, -0.95, "r", transform=ax.get_yaxis_transform(), ha="left", va="bottom", fontsize=8,
            fontstyle="italic", color=GREY)
    ax.text(XP, -0.95, "P", transform=ax.get_yaxis_transform(), ha="left", va="bottom", fontsize=8,
            fontstyle="italic", color=GREY)
    h = [Line2D([0], [0], marker="o", ls="", mfc=DARK, mec=DARK, ms=3.2, label="Pearson r"),
         Line2D([0], [0], marker="|", ls="", color=DARK, ms=4, mew=0.8, label="Spearman ρ")]
    fig.legend(handles=h, loc="lower right", bbox_to_anchor=((x0 - 7.5) / W, 0.2 / H), fontsize=8, handletextpad=0.2,
               borderaxespad=0.1, labelspacing=0.15, handlelength=0.8)   # 8 pt：移到标签列下方空白处
    fig.canvas.draw()
    inv = fig.transFigure.inverted()
    xl = min(inv.transform(t.get_window_extent())[0, 0] for t in ax.get_yticklabels())
    fig.text(xl, (Y0 + PH + 1.6) / H, "CAF_S03 vs mouse-derived programs (n = 520)", ha="left",
             va="bottom", fontsize=8)
    return rows


# ── 右：循环性敏感性 ────────────────────────────────────────────────────────
def panel_sensitivity(fig, sens, x0, w):
    Y0 = 9.0
    PH = H - Y0 - 5.6
    ax = axmm(fig, x0, Y0, w, PH)
    res = sens["res"]
    # (结果行, 标签, 颜色, 实心, 加粗)
    # 8 pt 重排：纵轴改为版面 mm（自上而下），标签按需换行；x（r 与 95% CI）不变
    spec = [("A", res[0], "ssGSEA NES, 291 genes\n(left)", DARK, True, False),
            ("A", res[1], "Mean z, 291 genes\n(incl. ENPP1)", S03C, False, False),
            ("A", res[2], "Mean z, 290 genes\n(ENPP1 removed)", S03C, True, True),
            ("B", res[3], "Mean z (291) vs NES", GREY, False, False),
            ("B", res[4], "Mean z (290) vs NES", GREY, True, False)]
    LH, BAR = 3.25, 2.4                      # 每行文字高、标签底到横条中心（mm）
    lines = lambda t: t.count("\n") + 1
    hdr_txt = {"A": "Correlation with ENPP1", "B": "Agreement with\nssGSEA NES"}
    yc, ypos, ylab, yhdr = 0.9, [], [], {}
    for i, (gk, rr, lab, col, fill, bold) in enumerate(spec):
        if i == 0 or spec[i - 1][0] != gk:
            if gk == "B":
                yd = yc; yc += 2 * LH + 1.6     # Δr 两行
            yhdr[gk] = yc; yc += lines(hdr_txt[gk]) * LH
        ylab.append(yc); yc += lines(lab) * LH - 0.6
        ypos.append(yc + BAR - 1.2); yc += BAR + 1.0
    for gk, t in hdr_txt.items():
        ax.text(0.01, yhdr[gk], t, transform=ax.get_yaxis_transform(), ha="left", va="top", fontsize=8,
                fontweight="bold", color=DARK, linespacing=1.0)
    for (gk, rr, lab, col, fill, bold), yy, yl in zip(spec, ypos, ylab):
        r, lo, hi = rr["pearson_r"], rr["pearson_ci_lo"], rr["pearson_ci_hi"]
        ax.plot([0, r], [yy, yy], color=col, lw=1.0, alpha=0.45, zorder=1, solid_capstyle="butt")
        ax.plot([lo, hi], [yy, yy], color=col, lw=1.6, zorder=2, solid_capstyle="butt")
        ax.scatter([r], [yy], s=14, marker="o", zorder=4, facecolor=(col if fill else "white"), edgecolor=col,
                   lw=1.0)
        ax.scatter([rr["spearman_rho"]], [yy], s=8, marker="|", color=DARK, lw=0.8, zorder=5)
        ax.text(0.01, yl, lab, transform=ax.get_yaxis_transform(), ha="left", va="top", fontsize=8,
                color=(DARK if gk == "A" else GREY), fontweight=("bold" if bold else "normal"), linespacing=1.0)
        ax.text(1 + 0.8 / w, yy, f"{r:.3f}", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8,
                color=DARK, fontweight=("bold" if bold else "normal"))
    d, dlo, dhi = sens["d"]
    ax.text(0.01, yd, f"Δr (removal) = {d:+.4f}" + f"\n[{dlo:+.4f}, {dhi:+.4f}]",
            transform=ax.get_yaxis_transform(), ha="left", va="top", fontsize=8, color=S03C, linespacing=1.0)
    ax.text(1 + 0.8 / w, 0.9, "r", transform=ax.get_yaxis_transform(), ha="left", va="top", fontsize=8,
            fontstyle="italic", color=GREY)
    ax.axvline(0, color=DARK, lw=0.8)
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])
    ax.set_xlim(0, 1.0)
    assert yc <= PH, (yc, PH)
    ax.set_ylim(PH, 0)
    ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(0.5))
    ax.xaxis.set_minor_locator(mpl.ticker.MultipleLocator(0.25))
    ax.set_xlabel("Pearson r (95% CI), n = 520")
    fig.text(x0 / W, (Y0 + PH + 1.6) / H, "Circularity check: ENPP1 removed", ha="left", va="bottom",
             fontsize=8)
    return ax


def main():
    m, a15 = load()
    sens = sensitivity(m)
    fig = plt.figure(figsize=(W * MM, H * MM))
    r, rho, pr, prho, n = panel_scatter(fig, m)
    print(f"ENPP1 vs CAF_S03: r={r:.4f} P={pr:.3g}; rho={rho:.4f} P={prho:.3g}; n={n}")
    panel_lollipop(fig, a15, x0=81.0, w=23.5)          # 8 pt：标签列 ≈ 30 mm；r/P 两列 ≈ 24 mm
    panel_sensitivity(fig, sens, x0=131.0, w=37.5)
    for rr in sens["res"]:
        print(f"  {rr['comparison']}: r={rr['pearson_r']:.4f} [{rr['pearson_ci_lo']:.4f},{rr['pearson_ci_hi']:.4f}]"
              f" P={rr['pearson_p']:.3g}; rho={rr['spearman_rho']:.4f} P={rr['spearman_p']:.3g}; n={rr['n']}")
    print("  delta r = %.4f [%.4f, %.4f]" % sens["d"],
          "| ENPP1 item-rest r = %.4f rank %d/291 (member median %.3f)" % (sens["ir_enpp1"], sens["ir_rank"],
                                                                          sens["ir_med"]))
    paths = save_panel(fig, OUT, "Fig6_b_TCGA_cooccurrence")
    print("size mm:", panel_size_mm(paths[0]))
    return paths


if __name__ == "__main__":
    print(main())
