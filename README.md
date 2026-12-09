# PCOS × metabolic comorbidity: transcriptional–genetic decoupling

Analysis code and data for the study **"Opposing transcriptional–genetic decoupling dissects the dual identity of polycystic ovary syndrome"** (PCOS and its two principal comorbidities — NAFLD and endometrial cancer — analyzed through a dual-layer transcriptomic–genetic decoupling framework).

## Overview

We apply a two-layer framework to PCOS and its comorbidities:

- **Transcriptional layer**: per-disease log2FC fingerprints (relative to matched normal tissue) → Spearman correlation → shared-gene modules → pathway enrichment.
- **Genetic layer**: LDSC genetic correlation (rg) and bidirectional Mendelian randomization (MR).

**Headline findings**

| Comparison | Transcriptional | Genetic (LDSC rg) |
|---|---|---|
| PCOS–NAFLD | divergent (r = 0.047) | shared (rg = +0.51, p = 0.085) |
| PCOS–endometrial cancer | **convergent (r = 0.226, rank 1/47)** | divergent (rg = −0.48, p = 0.046) |

The shared PCOS–endometrial cancer program is a **de novo lipogenesis program** (FASN/SREBF1/ACLY) driven by the **androgen/insulin axis through SREBF1**, and is **PCOS-specific rather than obesity-general** (in non-PCOS obese women, FASN is downregulated, log2FC = −1.12, vs +1.84 in PCOS adipose).

## Repository layout

```
├── data/                          # key result tables (CSV)
│   ├── pcos_adipose__PCOS_vs_Normal_DEG.csv            # PCOS adipose DEG (964 sig)
│   ├── pcos_granulosa_merged__PCOS_vs_Normal_DEG.csv   # granulosa (3 datasets, 0 sig)
│   ├── pcos__PCOS_vs_Normal_DEG.csv                    # granulosa single-dataset
│   ├── obesity_adipose__OBF_vs_NW_DEG.csv              # non-PCOS obesity control (GSE166047)
│   ├── PCOS_内膜癌_共享同向基因.csv                     # shared concordant genes
│   └── 激素通路富集结果.csv                             # hormone-pathway enrichment
├── scripts/
│   ├── transcriptomic/            # Steps 1–6 (differential expression → enrichment)
│   └── genetic/                   # LDSC rg + MR scripts
└── figures/                       # main figures
```

## Data sources

| Dataset | Tissue | Design | Use |
|---|---|---|---|
| GSE156067 | subcutaneous adipose | 9 PCOS / 9 control | primary transcriptomic source |
| GSE277906 + GSE138518 + GSE193123 | ovarian granulosa cells | 52 samples (29/23) | tissue-specificity negative control |
| GSE166047 | subcutaneous adipose | 5 obese / 5 normal-weight women | non-PCOS obesity control |
| FinnGen R12 | GWAS | PCOS (42,630 cases), NAFLD (3,504), endometrial cancer (3,490) | LDSC rg + MR |
| GTEx v8 | adipose eQTL | — | eQTL-MR |

Raw expression matrices were downloaded from GEO; the per-disease log2FC fingerprints were computed as `mean(log2(CPM+1))` differences with Welch's t-test and BH FDR (see `scripts/transcriptomic/`).

## Reproducing the analysis

### Transcriptional layer

```bash
python scripts/transcriptomic/step1_pcos_deg.py   # granulosa single dataset
python scripts/transcriptomic/step2_pca_diagnose.py
python scripts/transcriptomic/step3_adipose_deg.py  # PCOS adipose DEG
python scripts/transcriptomic/step4_granulosa_merge.py  # merged granulosa
python scripts/transcriptomic/step5_hormone_enrichment.py  # hormone-pathway enrichment
python scripts/transcriptomic/step6_obesity_deg.py  # obesity control (GSE166047)
```

### Genetic layer (LDSC + MR)

Run in the LDSC environment (`ldsc` executable, `eur_w_ld_chr/` reference panels):

```bash
python scripts/genetic/pcos_nafld_ldsc.py        # LDSC rg: PCOS–NAFLD, PCOS–endometrial cancer
python scripts/genetic/pcos_endometrioid_mr.py   # bidirectional MR
python scripts/genetic/nafld_endometrioid_mr.py
python scripts/genetic/lipid_eqtl_mr.py          # eQTL-MR
python scripts/genetic/fasting_insulin_mr.py     # fasting-insulin MR
```

## Citation

If you use this code/data, please cite the accompanying manuscript. A Zenodo DOI will be provided upon publication.

## Contact

Corresponding author: Yifang Zheng (zhengyifang@sxbqeh.com.cn)
