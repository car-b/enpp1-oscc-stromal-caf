# -*- coding: utf-8 -*-
"""Fig1_C1  新 Fig 1C 的 TCGA-HNSC 计算（方案与判定标准见报告第 0 节，运行前写定）。

输入（只读）：
  公共数据/03_TCGA_HNSC/TCGA-HNSC.star_tpm.tsv.gz（Xena GDC hub，log2(TPM+1)，GENCODE v36）
  公共数据/03_TCGA_HNSC/gencode.v36.annotation.gtf.gene.probemap
  公共数据/03_TCGA_HNSC/TCGA-HNSC.clinical.tsv.gz
  01_主图单图/Fig1/source_data/_work/tcga_hnsc_deconvolution_long.tsv（Fig1_C0_tcga_deconvolution.R 产出）
输出（01_主图单图/Fig1/source_data/）：
  Fig1_C_tcga_sample_values.csv     每个样本的全部指标
  Fig1_C_A1_tumor_vs_normal.csv     分析 1
  Fig1_C_A2_ENPP1_vs_CD8.csv        分析 2（含敏感性）
  Fig1_C_A3_ENPP1_high_low.csv      分析 3
  Fig1_C_context_correlations.csv   解释用的背景相关（ENPP1/CD8 与基质、免疫总量）
  Fig1_C_gene_sets.csv              使用的基因集与 GENCODE v36 中实际找到的基因
"""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

PROJ = r"E:/项目/正在分析得项目/ENPP1新计算"
IN = PROJ + "/公共数据/03_TCGA_HNSC"
SRC = PROJ + "/作图SOP_真实数据版/01_主图单图/Fig1/source_data"
WORK = SRC + "/_work"

# ── 基因集（事先指定）─────────────────────────────────────────────
GENESETS = {
    "Danaher_CD8": ["CD8A", "CD8B"],                                   # Danaher 2017 JITC
    "TIDE_CTL": ["CD8A", "CD8B", "GZMA", "GZMB", "PRF1"],              # Jiang 2018 Nat Med
    "CYT": ["GZMA", "PRF1"],                                           # Rooney 2015 Cell（TPM 几何均值）
    "IPS_inhibitory_checkpoints": ["PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2", "CD274", "PDCD1LG2"],  # Charoentong 2017
    "Pan_F_TBRS": ["ACTA2", "ACTG2", "ADAM12", "ADAM19", "CNN1", "COL4A1", "CTGF", "CTPS1", "FAM101B",
                   "FSTL3", "HSPB1", "IGFBP3", "PXDC1", "SEMA7A", "SH3PXD2A", "TAGLN", "TGFBI", "TNS1",
                   "TPM1"],                                            # Mariathasan 2018 Nature
}
ALIAS = {"CTGF": "CCN2", "FAM101B": "RFLNB"}   # HGNC 新名（GENCODE v36 使用新名）
EXTRA = ["ENPP1", "PTPRC"]

ORAL_STRICT = {"Tongue, NOS", "Border of tongue", "Ventral surface of tongue, NOS", "Floor of mouth, NOS",
               "Anterior floor of mouth", "Gum, NOS", "Upper Gum", "Lower gum", "Cheek mucosa",
               "Retromolar area", "Mouth, NOS", "Hard palate", "Palate, NOS", "Lip, NOS"}
ORAL_BROAD_ADD = {"Overlapping lesion of lip, oral cavity and pharynx", "Mandible"}

# ── 表达 ─────────────────────────────────────────────────────────
pm = pd.read_csv(IN + "/gencode.v36.annotation.gtf.gene.probemap", sep="\t")
need = set(EXTRA)
for gs in GENESETS.values():
    need |= {ALIAS.get(g, g) for g in gs}
ids = pm.loc[pm["gene"].isin(need), "id"]
x = pd.read_csv(IN + "/TCGA-HNSC.star_tpm.tsv.gz", sep="\t", index_col=0)
x = x.loc[x.index.intersection(ids)]
sym = pm.set_index("id").loc[x.index, "gene"]
tpm = (2 ** x - 1).clip(lower=0)
tpm = tpm.groupby(sym.values).sum()          # 同名多 ID 时 TPM 相加（与 C0 R 脚本一致）
lg = np.log2(tpm + 1)
missing = sorted(need - set(lg.index))
assert not missing, missing

samp = pd.DataFrame({"sample": lg.columns})
samp["patient"] = samp["sample"].str[:12]
samp["type_code"] = samp["sample"].str[13:15]
samp = samp[samp["type_code"].isin(["01", "11"])].copy()
samp["tissue"] = samp["type_code"].map({"01": "Tumor", "11": "Normal"})
assert not samp.duplicated(["patient", "type_code"]).any(), "duplicate sample per patient/type"

clin = pd.read_csv(IN + "/TCGA-HNSC.clinical.tsv.gz", sep="\t", low_memory=False)
site = clin.drop_duplicates("submitter_id").set_index("submitter_id")["tissue_or_organ_of_origin.diagnoses"]
samp["site"] = samp["patient"].map(site)
samp["oral_strict"] = samp["site"].isin(ORAL_STRICT)
samp["oral_broad"] = samp["site"].isin(ORAL_STRICT | ORAL_BROAD_ADD)
samp = samp.set_index("sample")

V = pd.DataFrame(index=samp.index)
V["ENPP1"] = lg.loc["ENPP1", samp.index]
V["PTPRC"] = lg.loc["PTPRC", samp.index]
gs_found = []
for name, genes in GENESETS.items():
    gg = [ALIAS.get(g, g) for g in genes]
    gs_found.append(dict(gene_set=name, genes_published=";".join(genes), genes_used_v36=";".join(gg),
                         n=len(gg), n_found=sum(g in lg.index for g in gg)))
V["Danaher_CD8"] = lg.loc[["CD8A", "CD8B"], samp.index].mean()
V["TIDE_CTL"] = lg.loc[["CD8A", "CD8B", "GZMA", "GZMB", "PRF1"], samp.index].mean()
V["CYT"] = np.sqrt((tpm.loc["GZMA", samp.index] + 0.01) * (tpm.loc["PRF1", samp.index] + 0.01))

# 解卷积
dec = pd.read_csv(WORK + "/tcga_hnsc_deconvolution_long.tsv", sep="\t")
def pick(method, cell):
    s = dec[(dec.method == method) & (dec.cell_type == cell)].set_index("sample")["value"]
    assert len(s) > 0, (method, cell)
    return s.reindex(samp.index)
V["quanTIseq_CD8"] = pick("quantiseq", "T cell CD8+")
V["EPIC_CD8"] = pick("epic", "T cell CD8+")
V["MCP_CD8"] = pick("mcp_counter", "T cell CD8+")
V["TIMER_CD8"] = pick("timer", "T cell CD8+")
V["MCP_fibroblast"] = pick("mcp_counter", "Cancer associated fibroblast")
V["ESTIMATE_stromal"] = pick("estimate", "stroma score")
V["ESTIMATE_immune"] = pick("estimate", "immune score")
V["quanTIseq_Treg"] = pick("quantiseq", "T cell regulatory (Tregs)")
V["quanTIseq_M2"] = pick("quantiseq", "Macrophage M2")
qi = dec[(dec.method == "quantiseq") & (dec.cell_type != "uncharacterized cell")]
V["quanTIseq_immune_total"] = qi.groupby("sample")["value"].sum().reindex(samp.index)
V["quanTIseq_CD8_share_of_immune"] = V["quanTIseq_CD8"] / V["quanTIseq_immune_total"]
V["quanTIseq_uncharacterized"] = pick("quantiseq", "uncharacterized cell")
print("quanTIseq cell types:", sorted(dec[dec.method == "quantiseq"].cell_type.unique()))

# z 分数评分：在各分析队列内（原发肿瘤）计算
def zscore_score(genes, idx):
    m = lg.loc[genes, idx]
    z = m.sub(m.mean(axis=1), axis=0).div(m.std(axis=1, ddof=1), axis=0)
    return z.mean()

TUM = samp[samp.tissue == "Tumor"]
COHORTS = {"All HNSC": TUM.index, "Oral cavity": TUM[TUM.oral_strict].index,
           "Oral cavity (broad)": TUM[TUM.oral_broad].index}
for cname, idx in COHORTS.items():
    tag = {"All HNSC": "all", "Oral cavity": "oral", "Oral cavity (broad)": "oralbroad"}[cname]
    V.loc[idx, f"ICP_score_z_{tag}"] = zscore_score(GENESETS["IPS_inhibitory_checkpoints"], idx)
    V.loc[idx, f"PanFTBRS_z_{tag}"] = zscore_score([ALIAS.get(g, g) for g in GENESETS["Pan_F_TBRS"]], idx)

out = samp.join(V)
out.to_csv(SRC + "/Fig1_C_tcga_sample_values.csv")
pd.DataFrame(gs_found).to_csv(SRC + "/Fig1_C_gene_sets.csv", index=False)
print("tumours", len(TUM), "| oral strict", TUM.oral_strict.sum(), "| oral broad", TUM.oral_broad.sum(),
      "| normals", (samp.tissue == "Normal").sum())

# ── 统计工具 ─────────────────────────────────────────────────────
def partial_spearman(x, y, Z):
    d = pd.concat([x, y, Z], axis=1).dropna()
    r = d.rank()
    X = np.column_stack([np.ones(len(r)), r.iloc[:, 2:].values])
    res = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]
    ex, ey = res(r.iloc[:, 0].values), res(r.iloc[:, 1].values)
    rho = np.corrcoef(ex, ey)[0, 1]
    k = Z.shape[1] if Z.ndim > 1 else 1
    df = len(d) - 2 - k
    t = rho * np.sqrt(df / (1 - rho ** 2))
    return rho, 2 * stats.t.sf(abs(t), df), len(d)

def cliffs_delta(a, b):
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return 2 * u / (len(a) * len(b)) - 1

# ── 分析 1：肿瘤 vs 正常 ─────────────────────────────────────────
A1 = []
for var in ["ENPP1", "MCP_fibroblast"]:
    for cname, mask in [("All HNSC", pd.Series(True, index=samp.index)), ("Oral cavity", samp.oral_strict),
                        ("Oral cavity (broad)", samp.oral_broad)]:
        s = samp[mask]
        t = out.loc[s[s.tissue == "Tumor"].index].set_index("patient")[var]
        n = out.loc[s[s.tissue == "Normal"].index].set_index("patient")[var]
        pp = sorted(set(t.index) & set(n.index))
        dlt = t.loc[pp] - n.loc[pp]
        w = stats.wilcoxon(t.loc[pp], n.loc[pp], alternative="two-sided")
        A1.append(dict(variable=var, cohort=cname, design="paired", test="Wilcoxon signed-rank, two-sided",
                       n_tumor=len(pp), n_normal=len(pp), median_tumor=t.loc[pp].median(),
                       median_normal=n.loc[pp].median(), median_paired_diff=dlt.median(),
                       n_tumor_gt_normal=int((dlt > 0).sum()), n_tumor_lt_normal=int((dlt < 0).sum()),
                       statistic=w.statistic, p=w.pvalue))
        u = stats.mannwhitneyu(t, n, alternative="two-sided")
        A1.append(dict(variable=var, cohort=cname, design="unpaired", test="Mann-Whitney U, two-sided",
                       n_tumor=len(t), n_normal=len(n), median_tumor=t.median(), median_normal=n.median(),
                       median_paired_diff=np.nan, n_tumor_gt_normal=np.nan, n_tumor_lt_normal=np.nan,
                       statistic=u.statistic, p=u.pvalue, cliffs_delta=cliffs_delta(t.values, n.values)))
A1 = pd.DataFrame(A1)
A1["unit"] = np.where(A1.variable == "ENPP1", "log2(TPM+1)", "MCP-counter score (log2 scale)")
A1.to_csv(SRC + "/Fig1_C_A1_tumor_vs_normal.csv", index=False)

# ── 分析 2：ENPP1 vs CD8 ─────────────────────────────────────────
CD8 = ["quanTIseq_CD8", "EPIC_CD8", "MCP_CD8", "TIMER_CD8", "Danaher_CD8", "TIDE_CTL", "CYT"]
A2 = []
for cname, idx in COHORTS.items():
    d = out.loc[idx]
    block = []
    for m in CD8:
        r, p = stats.spearmanr(d["ENPP1"], d[m], nan_policy="omit")
        block.append(dict(cohort=cname, analysis="raw Spearman", cd8_measure=m, covariates="",
                          n=int(d[["ENPP1", m]].dropna().shape[0]), rho=r, p=p,
                          primary=(m == "quanTIseq_CD8")))
    padj = multipletests([b["p"] for b in block], method="fdr_bh")[1]
    for b, q in zip(block, padj):
        b["p_BH_within_7"] = q
    A2 += block
    for m in CD8:
        for cov in [["MCP_fibroblast"], ["ESTIMATE_stromal"]]:
            r, p, n = partial_spearman(d["ENPP1"], d[m], d[cov])
            A2.append(dict(cohort=cname, analysis="partial Spearman (S1/S2)", cd8_measure=m,
                           covariates="+".join(cov), n=n, rho=r, p=p, primary=(m == "quanTIseq_CD8")))
    r, p = stats.spearmanr(d["ENPP1"], d["quanTIseq_CD8_share_of_immune"], nan_policy="omit")
    A2.append(dict(cohort=cname, analysis="S3 CD8 share of quanTIseq immune cells", cd8_measure=
                   "quanTIseq_CD8_share_of_immune", covariates="", n=int(d["quanTIseq_CD8_share_of_immune"].notna().sum()),
                   rho=r, p=p, primary=False))
A2 = pd.DataFrame(A2)
A2.to_csv(SRC + "/Fig1_C_A2_ENPP1_vs_CD8.csv", index=False)

# ── 分析 3：ENPP1-high vs low ────────────────────────────────────
A3 = []
for cname, idx in COHORTS.items():
    tag = {"All HNSC": "all", "Oral cavity": "oral", "Oral cavity (broad)": "oralbroad"}[cname]
    d = out.loc[idx].copy()
    cut = d["ENPP1"].median()
    d["grp"] = np.where(d["ENPP1"] > cut, "High", "Low")
    out.loc[idx, f"ENPP1_group_{tag}"] = d["grp"]
    block = []
    for sc in [f"ICP_score_z_{tag}", f"PanFTBRS_z_{tag}", "quanTIseq_Treg", "quanTIseq_M2"]:
        hi, lo = d.loc[d.grp == "High", sc], d.loc[d.grp == "Low", sc]
        u = stats.mannwhitneyu(hi, lo, alternative="two-sided")
        rs, ps = stats.spearmanr(d["ENPP1"], d[sc])
        rc, pc = stats.spearmanr(d[sc], d["quanTIseq_CD8"])
        block.append(dict(cohort=cname, score=sc, primary=sc.startswith("ICP"), ENPP1_cut_median=cut,
                          n_high=len(hi), n_low=len(lo), median_high=hi.median(), median_low=lo.median(),
                          diff_median=hi.median() - lo.median(), cliffs_delta=cliffs_delta(hi.values, lo.values),
                          U=u.statistic, p=u.pvalue, spearman_rho_ENPP1=rs, spearman_p_ENPP1=ps,
                          spearman_rho_vs_quanTIseq_CD8=rc, spearman_p_vs_quanTIseq_CD8=pc))
    sec = [b for b in block if not b["primary"]]
    q = multipletests([b["p"] for b in sec], method="fdr_bh")[1]
    for b, qq in zip(sec, q):
        b["p_BH_secondary"] = qq
    A3 += block
A3 = pd.DataFrame(A3)
A3.to_csv(SRC + "/Fig1_C_A3_ENPP1_high_low.csv", index=False)
out.to_csv(SRC + "/Fig1_C_tcga_sample_values.csv")

# ── 背景相关（解释用）─────────────────────────────────────────────
CX = []
pairs = [("ENPP1", "MCP_fibroblast"), ("ENPP1", "ESTIMATE_stromal"), ("ENPP1", "ESTIMATE_immune"),
         ("ENPP1", "quanTIseq_uncharacterized"), ("ENPP1", "quanTIseq_immune_total"),
         ("MCP_fibroblast", "quanTIseq_CD8"), ("ESTIMATE_stromal", "quanTIseq_CD8"),
         ("ESTIMATE_stromal", "ESTIMATE_immune"), ("quanTIseq_CD8", "EPIC_CD8"), ("quanTIseq_CD8", "TIDE_CTL"),
         ("ENPP1", "PTPRC")]
for cname, idx in COHORTS.items():
    d = out.loc[idx]
    for a, b in pairs:
        r, p = stats.spearmanr(d[a], d[b], nan_policy="omit")
        CX.append(dict(cohort=cname, x=a, y=b, n=int(d[[a, b]].dropna().shape[0]), rho=r, p=p))
pd.DataFrame(CX).to_csv(SRC + "/Fig1_C_context_correlations.csv", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(A1.round(4).to_string())
print(A2.round(4).to_string())
print(A3.round(4).to_string())
print(pd.DataFrame(CX).round(4).to_string())
