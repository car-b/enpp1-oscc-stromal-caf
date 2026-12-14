# Stromal ENPP1 in oral squamous cell carcinoma (OSCC)

Analysis and figure-generation code for the manuscript:

> *Stromal ENPP1 marks a contractile ECM-remodelling fibroblast state in oral squamous cell carcinoma* (submitted to *Frontiers in Immunology*).

No raw sequencing reads, raw microscopy/immunoblot images, or patient-identifying clinical records are included in this repository. All clinical IHC quantification tables provided in `source_data/` are fully de-identified (`P01`–`P20`).

---

## Repository layout

| Folder | Content |
|---|---|
| `analysis/01_mouse_scrna/` | Four-arm MOC2 mouse scRNA-seq pipeline (`P00`–`P06`): data contract verification, Seurat QC and nested annotation, scCODA/tascCODA compositional modelling, PyDESeq2 2 × 2 factorial pseudobulk DE, scDist perturbation distances, cross-library NMF cell-state programmes, and fastMNN CAF sub-state clustering (`S01`–`S04`), Hallmark GSEA, SCENIC regulons and Monocle 2 pseudotime. |
| `analysis/02_communication/` | Three-layer CAF → immune communication pipeline (`P07`): Ensembl v108 one-to-one mouse-to-human orthologue mapping (`biomaRt`), CellPhoneDB v2 statistical analysis helper/export, and NicheNet ligand-activity / target-gene integration. |
| `analysis/03_signature_freeze/` | Pre-outcome cross-species signature freeze (`P08`, version `P08_ENPP1_OSCC_MOUSE2HUMAN_v1.0.0_c65870a164e1`): 71 frozen mouse programmes mapped one-to-one to 2,908 human genes with SHA-256 verification. |
| `analysis/04_human_validation/` | Human validation modules (`P09`–`P12`): cell-type localisation of *ENPP1* and `CAF_S03` across six human HNSCC/OSCC scRNA-seq cohorts (`P09`), TCGA-HNSC `corto` ssGSEA projection and survival (`P10`), GSE181300 Visium spatial signature scoring and per-patient correlation (`P11`), and human ICI cohort validation (`P12`: GSE200996 Azimuth + scDist; GSE159067 and GSE218989 `gseapy` ssGSEA, binomial GLMs and Kaplan–Meier survival). |
| `analysis/05_audit/` | Cross-phase evidence audit and independent numerical verification (`P13`). |
| `figures/` | Publication figure scripts (`figstyle.py`, `main/`, `supp/`) for all computational panels of Figures 1–7 and Supplementary Figures 2–6, plus standalone reproduction of the four-panel quantitative human IHC panel (`figures/main/Fig1_E_IHC_quantification.py`). |
| `resources/` | Frozen mouse and one-to-one human gene signatures (`frozen_mouse_signatures.tsv.gz`, `one_to_one_human_signatures.tsv.gz`, manifest and SHA-256 certificate) and TCGA deconvolution gene sets (`tcga_deconvolution_gene_sets.csv`). |
| `source_data/` | Lightweight, de-identified figure-level source data tables supporting Figures 1, 4, 5H–I, 6, S3 and S4. |

---

## Data sources and accessions

All external cohorts analysed in this study are publicly available under the accessions below. The newly generated four-arm mouse MOC2 single-cell RNA-seq dataset has been deposited in the NCBI Sequence Read Archive (SRA); the accession number will be linked here upon manuscript publication.

| Cohort / Dataset | Modality & Scope | Source / Accession | Manuscript Figures |
|---|---|---|---|
| Mouse MOC2 four-arm OSCC (Ctrl, αPD-1, Enpp1-In, Combo; 8 libraries / 46,976 QC-retained cells) | 10x Genomics scRNA-seq (newly generated) | NCBI SRA (accession deposited by authors; to be released with publication) | Figs. 3, 4A–D, 5H–I, S2, S3, S4 |
| Puram et al. (2017) HNSCC | Human Smart-seq2 scRNA-seq (17 paired/stroma patients) | GEO `GSE103322` | Figs. 1A–B, 6A |
| Kang et al. (2024) pan-cancer HNSCC/OSCC cohorts | Human droplet scRNA-seq (4 cohorts: 4, 6, 7 and 18 patients) | GEO `GSE195832`, `GSE172577`, `GSE140042`, `GSE164690` via Zenodo `10651059` | Figs. 1A, 6A |
| Luoma et al. / neoadjuvant ICI HNSCC | Human CD45⁺ scRNA-seq (19 patients; 6 paired pre/post) | GEO `GSE200996` | Figs. 1A, 7A, S5C |
| TCGA-HNSC primary tumours | Bulk RNA-seq (*n* = 520; oral cavity *n* = 245) | UCSC Xena GDC Hub (`TCGA-HNSC`, STAR FPKM-UQ) | Figs. 1C, 6C, S5D, S6A–B, Table S1 |
| Arora et al. OSCC Visium spatial transcriptomics | 10x Visium (2 patients, 8 sections, 11,925 spots + author cell2location q05 posteriors) | GEO `GSE181300` via Zenodo `10651059` | Figs. 6B, 6D, S5B |
| Foy et al. HNSCC ICI cohort | Targeted-panel bulk RNA-seq (*n* = 102, anti-PD-1/PD-L1) | GEO `GSE159067` | Figs. 7B, 7C, S5A, S5E |
| Ravi et al. NSCLC ICI cohort | Whole-transcriptome bulk RNA-seq (*n* = 355, ICI) | GEO `GSE218989` | Figs. 7C, S5A, S5E |
| NicheNet prior model (v1) | Human ligand–target matrix & ligand–receptor network | Zenodo `3260758` | Figs. 5I, S4D–E |
| Paired human OSCC/PCA IHC cohort | De-identified quantitative IHC scores (*n* = 20 pairs) | `source_data/Fig1/Fig1_E_human_IHC_anonymized.csv` | Fig. 1E |

---

## Mapping of figure scripts to final manuscript panels

Some computational plotting scripts retain pre-assembly working file names; their exact correspondence to the final manuscript panels is listed below:

| Manuscript Panel | Script |
|---|---|
| Fig. 1A, 1B | `figures/main/Fig1_A_ENPP1_localization_bubble.py`, `Fig1_B_patient_fibroblast_vs_malignant.py` |
| Fig. 1C & Fig. S6A–B | `figures/main/Fig1_C0_tcga_deconvolution.R`, `Fig1_C1_tcga_analysis.py`, `Fig1_C2_panels.py` |
| Fig. 1E | `figures/main/Fig1_E_IHC_quantification.py` (runs directly on `source_data/Fig1/Fig1_E_human_IHC_anonymized.csv`) |
| Fig. 3A–F | `figures/main/Fig2_a_design_factorial.py` (3A), `Fig3_a_umap_atlas.py` (3B), `Fig3_c_epi_T_state.py` (3C), `Fig3_b_composition_sccoda.py` (3D), `Fig3_d_scdist_perturbation.py` (3E), `Fig3_e_nmf_program_heatmap.py` (3F) |
| Fig. 4A–D | `figures/main/Fig4_a_caf_state_embedding.py` (4A), `Fig4_c_enpp1_by_state_library.py` (4B), `Fig4_b_identity_fingerprint.py` (4C), `Fig4_d_treatment_decomposition.py` (4D) |
| Fig. 5H–I | `figures/main/Fig5_d_invivo_CAF_pseudobulk.py` (5H), `Fig5_e_CAF_immune_three_layer.py` (5I) |
| Fig. 6A–D | `figures/main/Fig6_a_scRNA_localization.py` (6A), `Fig6_d_spatial_selectivity.py` (6B), `Fig6_b_TCGA_cooccurrence.py` (6C), `Fig6_c_Visium_maps.py` (6D) |
| Fig. 7A–D | `figures/main/Fig7_a_ICI_scdist.py` (7A), `Fig7_d_CAF_OS_KM.py` (7B), `Fig7_b_ICI_OR_heatmap_forest.py` (7C), `Fig7_e_evidence_tiered_model.py` (7D) |
| Figs. S2–S5 | `figures/supp/FigS2_*.py`, `FigS3_*.py`, `FigS4_*.py`, `FigS5_*.py` |

---

## Software environment

Computational modules were executed in isolated R and Python environments matched to package version requirements (exact versions and random seeds are documented in Materials and Methods):

- **Mouse scRNA-seq QC & annotation (`P01`)**: R 3.6 / Seurat 3.1.5
- **Compositional & pseudobulk modelling (`P02`, `P03`)**: Python 3.11.15, Scanpy 1.11.5, Pertpy 0.10.0 (NumPyro 0.21.0, ArviZ 0.23.4), PyDESeq2 0.5.4, Formulaic 1.2.2
- **Perturbation distance (`P04`, `P12`)**: R 4.5.3, scDist 1.1.5, Seurat 5.5.1, lme4 2.0.6, ashr 2.2.63
- **NMF & human scRNA/Visium scoring (`P05`, `P09`, `P11`)**: Python 3.8–3.10, scikit-learn 1.0.2, Scanpy 1.8.2 / 1.9.1, leidenalg 0.8.10
- **CAF sub-states, GSEA, SCENIC & Monocle 2 (`P06`)**: R 4.1, Seurat 4.1.1, SeuratWrappers 0.3.0, batchelor 1.10.0, clusterProfiler 4.2.0, msigdbr 7.5.1, SCENIC 1.2.4, RcisTarget 1.14.0, monocle 2.22.0
- **Cell–cell communication & orthologues (`P07`, `P08`)**: biomaRt 2.54.0 (Ensembl v108), CellPhoneDB 2.0.0, nichenetr 1.0.0
- **TCGA & ICI bulk analyses (`P10`, `P12`, `Fig1_C`)**: R 4.4.3 / 4.5.3 (`corto` 1.1.10, `immunedeconv`, `survival` 3.8.9, `meta`), Python (`gseapy` 0.10.8)
- **Figure generation & experimental statistics**: Python 3.12 (`numpy`, `pandas` 2.3.3, `scipy` 1.16.3, `statsmodels` 0.14.6, `matplotlib` 3.10.8)

---

## Reproducing the analyses

1. **Quick standalone check (no external downloads needed)**:
   ```bash
   python figures/main/Fig1_E_IHC_quantification.py
   ```
   This reads the anonymized human IHC dataset (`source_data/Fig1/Fig1_E_human_IHC_anonymized.csv`), prints all four statistical tests, and saves `output_figures/Fig1E_4panels.{pdf,png}`.

2. **Full upstream pipeline (`analysis/01_mouse_scrna/` through `analysis/05_audit/`)**:
   - Download the public datasets listed in **Data sources and accessions** and the mouse scRNA-seq matrices from SRA.
   - Upstream scripts use explicit path constants at the top of each file (or CLI arguments where supported). Update the root input/output path constants to your local data directory and run phases in numerical order (`p00` → `p13`), followed by the figure scripts in `figures/main/` and `figures/supp/`.

---

## License

This code is released under the [MIT License](LICENSE).
