# -*- coding: utf-8 -*-
"""
Reproduce the four-panel quantitative IHC figure (Figure 1E) from the
anonymized paired human OSCC/PCA cohort table (n = 20 pairs).

Usage:
    python figures/main/Fig1_E_IHC_quantification.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib as mpl
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_CSV = REPO_ROOT / "source_data" / "Fig1" / "Fig1_E_human_IHC_anonymized.csv"
OUT_DIR = REPO_ROOT / "output_figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.default": "regular",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.edgecolor": "#262626",
    "axes.linewidth": 0.70,
    "xtick.color": "#262626",
    "ytick.color": "#262626",
    "text.color": "#262626",
    "axes.labelcolor": "#262626",
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 2.4,
    "ytick.major.size": 2.4,
    "xtick.major.pad": 2.0,
    "ytick.major.pad": 2.0,
    "axes.labelsize": 7.0,
    "xtick.labelsize": 6.6,
    "ytick.labelsize": 6.6,
    "axes.titlesize": 7.4,
    "axes.titleweight": "bold",
    "axes.titlepad": 5.5,
})

COL_CTRL_FILL, COL_CTRL_EDGE, COL_CTRL_DOT = "#7A7A7A", "#333333", "#262626"
COL_CASE_FILL, COL_CASE_EDGE, COL_CASE_DOT = "#DC7F72", "#A63D37", "#A63D37"
COL_SCAT_DOT, COL_SCAT_LINE = "#C0504D", "#A63D37"


def p_to_stars(p: float) -> str:
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out")


def draw_bar_panel(ax, vals_a, vals_b, labels, ylabel, title, pval, ylim, yticks, show_zero=False, seed=42):
    rng = np.random.default_rng(seed)
    means = [np.mean(vals_a), np.mean(vals_b)]
    sds = [np.std(vals_a, ddof=1), np.std(vals_b, ddof=1)]
    xs = [0, 1]

    ax.bar(xs[0], means[0], width=0.50, color=COL_CTRL_FILL, edgecolor=COL_CTRL_EDGE, linewidth=0.75, zorder=2)
    ax.bar(xs[1], means[1], width=0.50, color=COL_CASE_FILL, edgecolor=COL_CASE_EDGE, linewidth=0.75, zorder=2)
    ax.errorbar(xs, means, yerr=sds, fmt="none", ecolor="#262626", elinewidth=0.75, capsize=2.6, capthick=0.75, zorder=4)

    for idx, (vals, dot_col, marker) in enumerate([(vals_a, COL_CTRL_DOT, "o"), (vals_b, COL_CASE_DOT, "s")]):
        jitter = rng.uniform(-0.14, 0.14, size=len(vals))
        ax.scatter(
            np.full(len(vals), xs[idx]) + jitter, vals,
            s=8.0, color=dot_col, marker=marker,
            edgecolors="white", linewidths=0.28, alpha=0.88, zorder=5,
        )

    if show_zero:
        ax.axhline(0, color="#262626", linewidth=0.55, zorder=1)

    ax.set_xticks(xs)
    ax.set_xticklabels(labels)
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(ylim)
    ax.set_yticks(yticks)
    ax.set_ylabel(ylabel, labelpad=2.0)
    ax.set_title(title)
    style_ax(ax)

    top_val = max(np.max(vals_a), np.max(vals_b), means[0] + sds[0], means[1] + sds[1])
    yrange = ylim[1] - ylim[0]
    y_brk = top_val + 0.065 * yrange
    h_tick = 0.032 * yrange
    ax.plot([0, 0, 1, 1], [y_brk - h_tick, y_brk, y_brk, y_brk - h_tick], color="#262626", linewidth=0.70, clip_on=False, zorder=6)
    ax.text(0.5, y_brk + 0.005 * yrange, p_to_stars(pval), ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#262626", zorder=6)


def main():
    df = pd.read_csv(DATA_CSV)
    pca = df[df["tissue_group"] == "PCA"].sort_values("patient_id")
    oscc = df[df["tissue_group"] == "OSCC"].sort_values("patient_id")
    t12 = oscc[oscc["t_stage"].isin(["T1", "T2"])]
    t34 = oscc[oscc["t_stage"].isin(["T3", "T4"])]

    _, p_iss = stats.ttest_rel(oscc["iss"], pca["iss"])
    _, p_tstage = stats.ttest_ind(t34["iss"], t12["iss"], equal_var=False)
    r_corr, p_corr = stats.pearsonr(oscc["enpp1_aod"], oscc["cd8_density_cells_per_mm2"])
    _, p_aod = stats.ttest_rel(oscc["enpp1_aod"], pca["enpp1_aod"])

    print(f"ISS (PCA vs OSCC, paired t): P = {p_iss:.3e}")
    print(f"ISS by T stage (T1/T2 n={len(t12)} vs T3/T4 n={len(t34)}, Welch t): P = {p_tstage:.3e}")
    print(f"ENPP1 vs CD8 (OSCC n={len(oscc)}, Pearson): r = {r_corr:.4f}, P = {p_corr:.3e}")
    print(f"ENPP1 AOD (PCA vs OSCC, paired t): P = {p_aod:.3e}")

    fig, axes = plt.subplots(2, 2, figsize=(3.4375, 2.2778))
    fig.patch.set_facecolor("white")

    draw_bar_panel(axes[0, 0], pca["iss"].values, oscc["iss"].values, ["PCA", "OSCC"], "ISS", "ISS", p_iss, (-5.2, 7.2), [-4, -2, 0, 2, 4, 6], show_zero=True, seed=11)
    draw_bar_panel(axes[0, 1], t12["iss"].values, t34["iss"].values, ["T1/T2", "T3/T4"], "ISS", "ISS by T stage", p_tstage, (-1.6, 6.9), [0, 2, 4, 6], show_zero=True, seed=22)

    ax_s = axes[1, 0]
    x_v = oscc["enpp1_aod"].values
    y_v = oscc["cd8_density_cells_per_mm2"].values
    slope, intercept = np.polyfit(x_v, y_v, 1)
    x_grid = np.linspace(x_v.min() - 0.015, x_v.max() + 0.015, 100)
    y_hat = slope * x_grid + intercept
    n_pt = len(x_v)
    s_err = np.sqrt(np.sum((y_v - (slope * x_v + intercept)) ** 2) / (n_pt - 2))
    ci = stats.t.ppf(0.975, df=n_pt - 2) * s_err * np.sqrt(1.0 / n_pt + (x_grid - np.mean(x_v)) ** 2 / np.sum((x_v - np.mean(x_v)) ** 2))

    ax_s.fill_between(x_grid, y_hat - ci, y_hat + ci, color=COL_SCAT_DOT, alpha=0.14, edgecolor="none", zorder=1)
    ax_s.plot(x_grid, y_hat, linestyle="--", color=COL_SCAT_LINE, linewidth=1.0, zorder=3)
    ax_s.scatter(x_v, y_v, s=11.0, color=COL_SCAT_DOT, edgecolors="white", linewidths=0.35, alpha=0.92, zorder=4)
    ax_s.set_xlim(0.07, 0.38)
    ax_s.set_xticks([0.1, 0.2, 0.3])
    ax_s.set_ylim(100, 810)
    ax_s.set_yticks([200, 400, 600])
    ax_s.set_xlabel("ENPP1 AOD", labelpad=1.8)
    ax_s.set_ylabel("CD8 density\n(cells/mm\u00b2)", labelpad=1.5)
    ax_s.set_title("ENPP1 vs. CD8")
    style_ax(ax_s)
    ax_s.text(0.98, 0.98, "r = \u22120.709\nP = 4.65\u00d710$^{-4}$", transform=ax_s.transAxes, ha="right", va="top", fontsize=6.1, color="#262626", linespacing=1.18)

    draw_bar_panel(axes[1, 1], pca["enpp1_aod"].values, oscc["enpp1_aod"].values, ["PCA", "OSCC"], "ENPP1 AOD", "ENPP1 AOD", p_aod, (0.0, 0.48), [0.0, 0.1, 0.2, 0.3, 0.4], show_zero=False, seed=33)

    fig.subplots_adjust(left=0.145, right=0.985, top=0.915, bottom=0.135, wspace=0.40, hspace=0.50)
    fig.savefig(OUT_DIR / "Fig1E_4panels.pdf", dpi=600)
    fig.savefig(OUT_DIR / "Fig1E_4panels.png", dpi=600)
    plt.close(fig)
    print("Saved:", OUT_DIR / "Fig1E_4panels.pdf")


if __name__ == "__main__":
    main()
