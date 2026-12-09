#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""方案2：非 PCOS 肥胖女性脂肪对照 —— 构建 count matrix + log2FC 指纹"""
import gzip
import os
import re
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
GSE = os.path.join(HERE, 'gse166047')


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    sp = p[order]
    adj = np.empty(n)
    cmin = np.inf
    for i in range(n - 1, -1, -1):
        cmin = min(cmin, sp[i] * n / (i + 1))
        adj[order[i]] = cmin
    return np.minimum(adj, 1.0)


# 读 NW + OBF 样本（10 个）
files = sorted(os.listdir(GSE))
samples = []
counts = {}
for fn in files:
    m = re.match(r'GSM\d+_(NW\d+|OBF\d+)_S\d+\.dat\.gz', fn)
    if not m:
        continue
    label = m.group(1)
    samples.append(label)
    with gzip.open(os.path.join(GSE, fn), 'rt') as f:
        header = f.readline().rstrip().split('\t')
        gname_idx = header.index('gene_name')
        frags_idx = header.index('frags_locus')
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) <= max(gname_idx, frags_idx):
                continue
            counts.setdefault(p[gname_idx], {})[label] = float(p[frags_idx])

print(f'样本数: {len(samples)}')
print('样本:', samples)

genes = list(counts.keys())
mat = np.array([[counts[g].get(s, 0) for s in samples] for g in genes], dtype=float)
print(f'基因数: {len(genes)}')

# CPM + log2
lib = mat.sum(0)
cpm = mat / lib * 1e6
logcpm = np.log2(cpm + 1)

# 分组：NW = 对照，OBF = 肥胖
ctrl_mask = np.array([s.startswith('NW') for s in samples])
obese_mask = ~ctrl_mask
print(f'对照(NW) {ctrl_mask.sum()} | 肥胖(OBF) {obese_mask.sum()}')

log2fc = logcpm[:, obese_mask].mean(1) - logcpm[:, ctrl_mask].mean(1)
tvals = np.zeros(len(genes))
pvals = np.ones(len(genes))
for i in range(len(genes)):
    a = logcpm[i, obese_mask]
    b = logcpm[i, ctrl_mask]
    t, p = stats.ttest_ind(a, b, equal_var=False)
    tvals[i] = t
    pvals[i] = p
padj = bh_fdr(pvals)

res = pd.DataFrame({'gene': genes, 'log2FoldChange': log2fc, 't': tvals, 'pvalue': pvals, 'padj': padj}).sort_values('padj')
out = os.path.join(HERE, 'obesity_adipose__OBF_vs_NW_DEG.csv')
res.to_csv(out, index=False)
print(f'OUTPUT={os.path.abspath(out)}')
print(f'显著 |LFC|>0.5 & padj<0.05: {((res.padj<0.05)&(res.log2FoldChange.abs()>0.5)).sum()}')
print(f'|LFC| 中位: {res.log2FoldChange.abs().median():.3f}')
