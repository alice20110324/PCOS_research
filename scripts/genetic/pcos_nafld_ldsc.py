#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""PCOS ↔ NAFLD 遗传层分析：munge + LDSC rg + 两样本 MR"""
import os
import subprocess
import time

HERE = r'E:\data\all-disease-bulk-rna-seq\all\ldsc_rg'
LDSC = os.path.join(HERE, 'ldsc_rs', 'ldsc.exe')
DATA = os.path.join(HERE, 'data')
MUNGED = os.path.join(HERE, 'munged')
OUT = os.path.join(HERE, 'results', 'pcos_nafld')
SNPLIST = os.path.join(HERE, 'eur_w_ld_chr', 'w_hm3.snplist')
LD_CHR = os.path.join(HERE, 'eur_w_ld_chr')
os.makedirs(OUT, exist_ok=True)
os.makedirs(MUNGED, exist_ok=True)

TRAITS = {
    'NAFLD': {'raw': os.path.join(DATA, 'NAFLD.gz'), 'N_cas': '3504', 'N_con': '496844'},
    'E4_PCOS_CONCORTIUM': {'raw': os.path.join(DATA, 'E4_PCOS_CONCORTIUM.gz'), 'N_cas': '42630', 'N_con': '239434'},
}

def log(m):
    print(f'[分析] {m}', flush=True)

def munge(key):
    cfg = TRAITS[key]
    prefix = os.path.join(MUNGED, key)
    if os.path.exists(prefix + '.sumstats.gz'):
        log(f'{key} 已 munge，跳过')
        return prefix + '.sumstats.gz'
    if not os.path.exists(cfg['raw']):
        log(f'{key} raw 文件不存在，等待下载...')
        return None
    log(f'munge {key} (N_cas={cfg["N_cas"]}, N_con={cfg["N_con"]})...')
    cmd = [LDSC, 'munge-sumstats', '--sumstats', cfg['raw'], '--out', prefix,
           '--snp', 'rsids', '--a1', 'alt', '--a2', 'ref', '--p', 'pval',
           '--signed-sumstats', 'beta,0',
           '--N-cas', cfg['N_cas'], '--N-con', cfg['N_con'],
           '--merge-alleles', SNPLIST]
    r = subprocess.run(cmd, capture_output=True, text=True)
    print(r.stdout[-2000:])
    print(r.stderr[-2000:])
    if os.path.exists(prefix + '.sumstats.gz'):
        log(f'munge {key} 完成')
        return prefix + '.sumstats.gz'
    log(f'munge {key} 失败')
    return None

def run_rg(path_a, path_b, label_a, label_b):
    log(f'LDSC rg: {label_a} vs {label_b} ...')
    cmd = [LDSC, 'rg', '--rg', f'{path_a},{path_b}',
           '--ref-ld-chr', LD_CHR + os.sep,
           '--w-ld-chr', LD_CHR + os.sep,
           '--out', os.path.join(OUT, '_tmp')]
    r = subprocess.run(cmd, capture_output=True, text=True)
    # 解析 stdout 里的 summary 表
    lines = r.stdout.split('\n')
    for i, line in enumerate(lines):
        if 'Summary of Genetic Correlation Results' in line:
            for l in lines[i:i+10]:
                print(l)
            break
    return r.stdout

# 主流程
if __name__ == '__main__':
    # 等下载完成
    pcos_raw = TRAITS['E4_PCOS_CONCORTIUM']['raw']
    while not os.path.exists(pcos_raw) or os.path.getsize(pcos_raw) < 8e8:
        sz = os.path.getsize(pcos_raw) if os.path.exists(pcos_raw) else 0
        print(f'等待 E4_PCOS_CONCORTIUM 下载完成: {sz/1e6:.0f}/807 MB', flush=True)
        time.sleep(30)

    log('下载完成，开始 munge')
    nafld = munge('NAFLD')
    pcos = munge('E4_PCOS_CONCORTIUM')
    if nafld and pcos:
        run_rg(nafld, pcos, 'NAFLD', 'E4_PCOS_CONCORTIUM')
    log('LDSC rg 完成')
