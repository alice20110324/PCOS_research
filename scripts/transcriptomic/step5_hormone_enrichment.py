#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""方案1：证明共享脂质程序由雄激素/胰岛素驱动 —— 激素通路富集检验"""
import os
import pandas as pd
import numpy as np
from scipy.stats import hypergeom

HERE = os.path.dirname(os.path.abspath(__file__))
WS = os.path.dirname(HERE)

# 共享同向基因
shared = pd.read_csv(os.path.join(HERE, 'PCOS_内膜癌_共享同向基因.csv'))
genes = set(shared.gene)

# 背景：11,108 共享基因
deg = pd.read_csv(os.path.join(WS, 'comorbidity_deg', 'uterus__Endometrioid_vs_Normal_DEG.csv'))
background = set(deg.gene)

# 权威基因集（HALLMARK / KEGG 核心成员）
GENE_SETS = {
    '雄激素反应 (HALLMARK_ANDROGEN_RESPONSE)': '''ABCC4 ACPP ACSL3 ADAMTS1 ANG AR CAMKK2 DHCR24 EAF2 ELL2 FASN FKBP5 GUCY1A3 HERC3 HPGD KLK2 KLK3 LIFR MAF MYO6 NDRG1 NKX3-1 PLPP1 PMEPA1 PPAP2A PPM1E PSAP SCD SLC38A4 SLC45A3 SREBF1 SGK1 TMPRSS2 UAP1 ZBTB16 G6PD PGD IDH1 ME1 ACLY ACACA ELOVL6 ELOVL5 FADS1 LPCAT3 GPD1'''.split(),
    'SREBP1 脂质合成靶基因': '''FASN ACLY ACACA SCD ELOVL6 ELOVL5 FADS1 FADS2 GPD1 LPCAT3 DGAT2 AGPAT2 LPIN1 HMGCR HMGCS1 SQLE MVK PMVK MVD IDI1 FDFT1 LSS CYP51A1 DHCR7 DHCR24 MSMO1 NSDHL INSIG1 SCAP SREBF1 SREBF2'''.split(),
    '胰岛素信号 (KEGG_INSULIN_SIGNALING)': '''INSR IRS1 IRS2 PIK3CA PIK3CB PIK3R1 AKT1 AKT2 AKT3 FOXO1 FOXO3 SREBF1 FASN ACLY ACACA SCD LPL SLC2A4 GCK PCK1 G6PC PPARGC1A MTOR RPTOR TSC1 TSC2 EIF4EBP1 RPS6KB1 SHC1 GRB2 SOS1'''.split(),
}

print(f'背景基因数: {len(background)}')
print(f'共享同向基因数: {len(genes)}')
print()

results = []
for name, gset in GENE_SETS.items():
    gset_in_bg = set(gset) & background
    K = len(gset_in_bg)
    k = len(set(gset) & genes)
    n = len(genes)
    N = len(background)
    # 超几何检验
    p_enrich = hypergeom.sf(k - 1, N, K, n) if k > 0 else 1.0
    fold = (k / n) / (K / N) if K > 0 else 0
    hit = sorted(set(gset) & genes)
    results.append((name, K, k, fold, p_enrich, hit))
    print(f'=== {name} ===')
    print(f'  背景 {K} 个基因，共享命中 {k} 个')
    print(f'  富集倍数 {fold:.1f} 倍，超几何 p = {p_enrich:.2e}')
    print(f'  命中基因: {hit}')
    print()

# 保存
out = pd.DataFrame([(r[0], r[1], r[2], r[3], r[4]) for r in results],
                   columns=['gene_set', 'n_bg', 'n_hit', 'fold_enrichment', 'p_hypergeom'])
out.to_csv(os.path.join(HERE, '激素通路富集结果.csv'), index=False)
print(f'OUTPUT={os.path.abspath(os.path.join(HERE, "激素通路富集结果.csv"))}')
