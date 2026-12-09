#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""PCOS 颗粒细胞 DEG：解析 GSE277906 count matrix，对齐 11,108 共享基因，算 log2FC"""
import gzip
import os
import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(pvals):
    """Benjamini-Hochberg FDR（无 statsmodels 依赖）"""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    sorted_p = p[order]
    adj = np.empty(n)
    cummin = np.inf
    for i in range(n - 1, -1, -1):
        cummin = min(cummin, sorted_p[i] * n / (i + 1))
        adj[order[i]] = cummin
    return np.minimum(adj, 1.0)

HERE = os.path.dirname(os.path.abspath(__file__))
WS = os.path.dirname(HERE)

# 1. 读 count matrix
count_file = os.path.join(HERE, 'GSE277906_counts_anno.txt.gz')
with gzip.open(count_file, 'rt') as f:
    header = f.readline().strip().split('\t')
    ctrl = [c for c in header if c.startswith('Control')]
    pcos = [c for c in header if c.startswith('PCOS')]
    sample_cols = ctrl + pcos
    idx = [header.index(c) for c in sample_cols]

    data = {}
    for line in f:
        parts = line.rstrip('\n').split('\t')
        gene = parts[0]
        counts = [int(parts[i]) for i in idx]
        data[gene] = counts

print(f'Control {len(ctrl)} | PCOS {len(pcos)} | 读取基因 {len(data)}')

# 2. 对齐 11,108 共享基因
shared_file = os.path.join(HERE, 'shared_genes_11108.txt')
shared = [g for g in open(shared_file).read().split('\n') if g]
matched = [g for g in shared if g in data]
missing = [g for g in shared if g not in data]
print(f'共享基因对齐 {len(matched)}/{len(shared)}，缺失 {len(missing)}')

# 3. CPM 归一化
mat = np.array([data[g] for g in matched], dtype=float)
lib = mat.sum(axis=0)
cpm = mat / lib * 1e6
logcpm = np.log2(cpm + 1)

# 4. log2FC + Welch t + BH FDR
n_ctrl, n_pcos = len(ctrl), len(pcos)
ctrl_idx = np.arange(n_ctrl)
pcos_idx = np.arange(n_ctrl, n_ctrl + n_pcos)
log2fc = logcpm[:, pcos_idx].mean(1) - logcpm[:, ctrl_idx].mean(1)

tvals = np.zeros(len(matched))
pvals = np.ones(len(matched))
for i in range(len(matched)):
    a = logcpm[i, pcos_idx]
    b = logcpm[i, ctrl_idx]
    t, p = stats.ttest_ind(a, b, equal_var=False)  # Welch
    tvals[i] = t
    pvals[i] = p
padj = bh_fdr(pvals)

res = pd.DataFrame({
    'gene': matched,
    'log2FoldChange': log2fc,
    't': tvals,
    'pvalue': pvals,
    'padj': padj,
}).sort_values('padj')

out = os.path.join(HERE, 'pcos__PCOS_vs_Normal_DEG.csv')
res.to_csv(out, index=False)
print(f'OUTPUT={os.path.abspath(out)}')

n_sig_05 = ((res.padj < 0.05) & (res.log2FoldChange.abs() > 0.5)).sum()
n_sig_1 = ((res.padj < 0.05) & (res.log2FoldChange.abs() > 1)).sum()
print(f'显著基因 |LFC|>0.5 & padj<0.05: {n_sig_05}')
print(f'显著基因 |LFC|>1 & padj<0.05: {n_sig_1}')
print('--- top10 上调 ---')
print(res.sort_values('log2FoldChange', ascending=False).head(10)[['gene', 'log2FoldChange', 'padj']].to_string(index=False))
