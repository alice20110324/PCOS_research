#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""PCOS ↔ 子宫内膜癌 双向两样本 MR"""
import os
import sys
import csv
import numpy as np

HERE = r'E:\data\all-disease-bulk-rna-seq\all\ldsc_rg'
sys.path.insert(0, HERE)
from run_mr import read_gwas, clump, harmonize, mr_analysis, log, DATA, OUT

FILES = {
    'E4_PCOS_CONCORTIUM': 'E4_PCOS_CONCORTIUM.gz',
    'uterus__Endometrioid': 'uterus__Endometrioid.gz',
}

def run_pair(exp_key, outc_key):
    log(f'\n===== MR: {exp_key} → {outc_key} =====')
    exp_path = os.path.join(DATA, FILES[exp_key])
    out_path = os.path.join(DATA, FILES[outc_key])
    if not os.path.exists(exp_path) or not os.path.exists(out_path):
        log(f'数据缺失')
        return None
    exp_all = read_gwas(exp_path, p_thresh=5e-8)
    iv = clump(exp_all)
    log(f'  暴露显著 SNP: {len(exp_all)}, clump 后 IV: {len(iv)}')
    out_snps = read_gwas(out_path, rsid_set=set(iv))
    rows = harmonize({r: exp_all[r] for r in iv}, out_snps)
    log(f'  harmonize 后: {len(rows)} SNP')
    if len(rows) < 2:
        log('  IV 不足')
        return None
    res = mr_analysis(rows)
    res.update(exposure=exp_key, outcome=outc_key)
    or_ = np.exp(res['ivw_beta'])
    print(f"  IVW: beta={res['ivw_beta']:.4f} (OR={or_:.2f}), p={res['ivw_p']:.3e}, n={res['n_snp']}")
    print(f"  Egger: beta={res['egger_beta']:.4f}, p={res['egger_p']:.3e}, 截距p={res['egger_int_p']:.3e}")
    print(f"  Q={res['q']:.1f} (p={res['q_p']:.3e})")
    return res

def main():
    os.makedirs(OUT, exist_ok=True)
    results = []
    for exp, outc in [('E4_PCOS_CONCORTIUM', 'uterus__Endometrioid'),
                      ('uterus__Endometrioid', 'E4_PCOS_CONCORTIUM')]:
        r = run_pair(exp, outc)
        if r:
            results.append(r)
    if results:
        path = os.path.join(OUT, 'mr_results_pcos_endometrioid.csv')
        keys = ['exposure', 'outcome', 'n_snp', 'ivw_beta', 'ivw_se', 'ivw_p',
                'q', 'q_p', 'egger_beta', 'egger_se', 'egger_p', 'egger_int', 'egger_int_se', 'egger_int_p',
                'wm_beta', 'wm_se', 'wm_p']
        with open(path, 'w', newline='', encoding='utf-8-sig') as f:
            w = csv.DictWriter(f, fieldnames=keys, extrasaction='ignore')
            w.writeheader()
            for r in results:
                w.writerow(r)
        print(f'OUTPUT={path}')

if __name__ == '__main__':
    main()
