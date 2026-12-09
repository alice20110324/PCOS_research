#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""脂质合成基因 eQTL → 内膜癌 的 SMR 风格因果推断（优化版：一次遍历 GWAS）"""
import gzip
import os
import numpy as np
import pandas as pd
from scipy import stats

HERE = r'E:\data\all-disease-bulk-rna-seq\all\ldsc_rg'
GTEX = os.path.join(HERE, 'GTEx_Analysis_v8_eQTL')
ENDO_GWAS = os.path.join(HERE, 'data', 'uterus__Endometrioid.gz')

LIPID_GENES = ['FASN', 'SREBF1', 'ACLY', 'FADS1', 'ELOVL5', 'GPD1', 'LPCAT3', 'DBI', 'BDH1', 'CS', 'MVK', 'PMVK', 'NSDHL']


def read_egenes(path):
    out = {}
    with gzip.open(path, 'rt') as f:
        header = f.readline().rstrip().split('\t')
        idx = {c: i for i, c in enumerate(header)}
        for line in f:
            p = line.rstrip('\n').split('\t')
            gname = p[idx['gene_name']]
            if gname in LIPID_GENES:
                out[gname] = {
                    'rsid': p[idx['rs_id_dbSNP151_GRCh38p7']],
                    'alt': p[idx['alt']],
                    'ref': p[idx['ref']],
                    'slope': float(p[idx['slope']]),
                    'slope_se': float(p[idx['slope_se']]),
                    'pval': float(p[idx['pval_nominal']]),
                }
    return out


def main():
    sub = read_egenes(os.path.join(GTEX, 'Adipose_Subcutaneous.v8.egenes.txt.gz'))
    vis = read_egenes(os.path.join(GTEX, 'Adipose_Visceral_Omentum.v8.egenes.txt.gz'))
    print(f'皮下脂肪 eQTL 命中 {len(sub)}/{len(LIPID_GENES)}，内脏脂肪 {len(vis)}/{len(LIPID_GENES)}')

    # 收集所有需要的 rsid
    need = {}
    for tissue, eq in [('皮下脂肪', sub), ('内脏脂肪', vis)]:
        for gene, e in eq.items():
            need[e['rsid']] = (tissue, gene, e)

    # 一次遍历内膜癌 GWAS，匹配这些 rsid
    print(f'遍历内膜癌 GWAS，匹配 {len(need)} 个 rsid ...', flush=True)
    gw_found = {}
    with gzip.open(ENDO_GWAS, 'rt') as f:
        f.readline()
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) > 9 and p[4] in need:
                rsid = p[4]
                gw_found[rsid] = (p[3], p[2], float(p[8]), float(p[9]))  # alt, ref, beta, se
    print(f'GWAS 匹配到 {len(gw_found)} 个 rsid')

    rows = []
    for rsid, (tissue, gene, e) in need.items():
        if rsid not in gw_found:
            continue
        gw_alt, gw_ref, gw_beta, gw_se = gw_found[rsid]
        # 对齐：GWAS alt 效应 vs eQTL alt 效应
        if gw_alt == e['alt'] and gw_ref == e['ref']:
            pass
        elif gw_alt == e['ref'] and gw_ref == e['alt']:
            gw_beta = -gw_beta
        else:
            continue
        smr_beta = gw_beta / e['slope']
        smr_se = gw_se / abs(e['slope'])
        smr_z = smr_beta / smr_se if smr_se > 0 else np.nan
        smr_p = 2 * (1 - stats.norm.cdf(abs(smr_z))) if smr_se > 0 else np.nan
        rows.append({
            'gene': gene, 'tissue': tissue, 'rsid': rsid,
            'eQTL_slope': e['slope'], 'eQTL_p': e['pval'],
            'GWAS_beta': gw_beta, 'GWAS_se': gw_se,
            'SMR_beta': smr_beta, 'SMR_se': smr_se, 'SMR_p': smr_p,
        })

    res = pd.DataFrame(rows)
    if len(res):
        print('\n=== 脂质基因 eQTL → 内膜癌 SMR 结果 ===')
        print(res[['gene', 'tissue', 'eQTL_slope', 'GWAS_beta', 'SMR_beta', 'SMR_p']].to_string(index=False))
        out = os.path.join(HERE, 'results', 'mr', 'lipid_gene_eqtl_mr.csv')
        os.makedirs(os.path.dirname(out), exist_ok=True)
        res.to_csv(out, index=False)
        print(f'\nOUTPUT={out}')
    else:
        print('无结果')


if __name__ == '__main__':
    main()
