#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""空腹胰岛素(BMI-adjusted, 胰岛素抵抗代理) → 子宫内膜癌 两样本 MR"""
import gzip
import os
import math
import numpy as np
import pandas as pd
from scipy import stats

HERE = r'E:\data\all-disease-bulk-rna-seq\all\ldsc_rg'
DATA = os.path.join(HERE, 'data')
OUT = os.path.join(HERE, 'results', 'mr')
os.makedirs(OUT, exist_ok=True)

FI_FILE = os.path.join(DATA, 'fasting_insulin_BMIadj_GCST005185.h.tsv.gz')
ENDO_FILE = os.path.join(DATA, 'uterus__Endometrioid.gz')
P_THRESH = 5e-8
CLUMP_KB = 1000


def norm_cdf(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def read_fi_significant():
    """读空腹胰岛素 GWAS，返回 {rsid: dict(chr, pos, alt, ref, beta, se, p)}（p<5e-8）"""
    out = {}
    with gzip.open(FI_FILE, 'rt') as f:
        header = f.readline().rstrip().split('\t')
        idx = {c: i for i, c in enumerate(header)}
        for line in f:
            p = line.rstrip('\n').split('\t')
            try:
                pval = float(p[idx['p_value']])
            except (ValueError, IndexError):
                continue
            if pval >= P_THRESH:
                continue
            rsid = p[idx['hm_rsid']]
            if rsid in ('', 'NA', None):
                continue
            try:
                beta = float(p[idx['hm_beta']])
                se = float(p[idx['standard_error']])
                chrom = str(p[idx['hm_chrom']])
                pos = int(p[idx['hm_pos']])
            except (ValueError, IndexError):
                continue
            if se <= 0:
                continue
            out[rsid] = {
                'chr': chrom, 'pos': pos,
                'alt': p[idx['hm_effect_allele']].upper(),
                'ref': p[idx['hm_other_allele']].upper(),
                'beta': beta, 'se': se, 'p': pval,
            }
    return out


def clump(snps):
    kept = []
    for rsid in sorted(snps, key=lambda k: snps[k]['p']):
        s = snps[rsid]
        if all(snps[k]['chr'] != s['chr'] or abs(snps[k]['pos'] - s['pos']) > CLUMP_KB * 1000
               for k in kept):
            kept.append(rsid)
    return kept


def read_endo(rsids):
    """在内膜癌 GWAS 匹配 rsid，返回 {rsid: (alt, ref, beta, se)}"""
    need = set(rsids)
    out = {}
    with gzip.open(ENDO_FILE, 'rt') as f:
        f.readline()
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) > 9 and p[4] in need:
                out[p[4]] = (p[3], p[2], float(p[8]), float(p[9]))
                if len(out) == len(need):
                    break
    return out


def harmonize(fi_snps, endo_snps):
    rows = []
    for rsid, e in fi_snps.items():
        if rsid not in endo_snps:
            continue
        gw_alt, gw_ref, gw_beta, gw_se = endo_snps[rsid]
        # 对齐：空腹胰岛素的 alt 效应 vs 内膜癌的 alt 效应
        if gw_alt == e['alt'] and gw_ref == e['ref']:
            pass
        elif gw_alt == e['ref'] and gw_ref == e['alt']:
            gw_beta = -gw_beta
        else:
            continue
        rows.append((rsid, e['beta'], e['se'], gw_beta, gw_se))
    return rows


def mr_analysis(rows):
    n = len(rows)
    beta_exp = np.array([r[1] for r in rows])
    se_exp = np.array([r[2] for r in rows])
    beta_out = np.array([r[3] for r in rows])
    se_out = np.array([r[4] for r in rows])
    beta_iv = beta_out / beta_exp
    se_iv = se_out / np.abs(beta_exp)
    w = 1 / se_iv ** 2
    beta_ivw = np.sum(beta_iv * w) / np.sum(w)
    se_ivw = 1 / np.sqrt(np.sum(w))
    z = beta_ivw / se_ivw
    p_ivw = 2 * (1 - norm_cdf(abs(z)))
    q = np.sum(w * (beta_iv - beta_ivw) ** 2)
    q_p = stats.chi2.sf(q, n - 1) if n > 1 else 1.0
    # Egger
    egger_beta = egger_p = egger_int_p = np.nan
    if n >= 3:
        X = np.column_stack([np.ones(n), beta_exp])
        W = np.diag(1 / se_out ** 2)
        try:
            coef = np.linalg.solve(X.T @ W @ X, X.T @ W @ beta_out)
            resid = beta_out - X @ coef
            cov = (np.sum((1 / se_out ** 2) * resid ** 2) / (n - 2)) * np.linalg.inv(X.T @ W @ X)
            egger_beta = coef[1]
            egger_p = 2 * (1 - norm_cdf(abs(coef[1] / np.sqrt(cov[1, 1]))))
            egger_int_p = 2 * (1 - norm_cdf(abs(coef[0] / np.sqrt(cov[0, 0]))))
        except np.linalg.LinAlgError:
            pass
    return {'n_snp': n, 'ivw_beta': beta_ivw, 'ivw_se': se_ivw, 'ivw_p': p_ivw,
            'q': q, 'q_p': q_p, 'egger_beta': egger_beta, 'egger_p': egger_p,
            'egger_int_p': egger_int_p}


def main():
    print('读空腹胰岛素 GWAS（p<5e-8）...', flush=True)
    fi = read_fi_significant()
    print(f'显著 SNP: {len(fi)}', flush=True)
    iv = clump(fi)
    print(f'clump 后 IV: {len(iv)}', flush=True)
    fi_iv = {r: fi[r] for r in iv}

    print('读内膜癌 GWAS 匹配 ...', flush=True)
    endo = read_endo(fi_iv.keys())
    print(f'匹配 {len(endo)} 个 SNP', flush=True)

    rows = harmonize(fi_iv, endo)
    print(f'harmonize 后: {len(rows)} SNP', flush=True)
    if len(rows) < 2:
        print('IV 不足')
        return
    res = mr_analysis(rows)
    # 每 1 单位空腹胰岛素（log 尺度）→ 内膜癌 log(OR)
    print(f'\n=== 空腹胰岛素(BMI-adjusted) → 内膜癌 MR ===')
    print(f"IVW: beta={res['ivw_beta']:.4f} (每1单位胰岛素→log(OR)), p={res['ivw_p']:.3e}, n={res['n_snp']}")
    print(f"Egger: beta={res['egger_beta']:.4f}, p={res['egger_p']:.3e}, 截距p={res['egger_int_p']:.3e}")
    print(f"Q={res['q']:.1f} (p={res['q_p']:.3e})")
    # 保存
    import csv
    path = os.path.join(OUT, 'mr_results_fasting_insulin_endometrioid.csv')
    with open(path, 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f)
        w.writerow(['exposure', 'outcome', 'n_snp', 'ivw_beta', 'ivw_se', 'ivw_p', 'q', 'q_p', 'egger_beta', 'egger_p', 'egger_int_p'])
        w.writerow(['fasting_insulin_BMIadj', 'uterus__Endometrioid', res['n_snp'], res['ivw_beta'], res['ivw_se'], res['ivw_p'], res['q'], res['q_p'], res['egger_beta'], res['egger_p'], res['egger_int_p']])
    print(f'OUTPUT={path}')


if __name__ == '__main__':
    main()
