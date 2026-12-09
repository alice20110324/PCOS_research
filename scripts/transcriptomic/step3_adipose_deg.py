#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""GSE156067 皮下脂肪 PCOS DEG：构建 count matrix，对齐 11,108 共享基因"""
import gzip
import os
import re
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
WS = os.path.dirname(HERE)


def bh_fdr(pvals):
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


# 1. 读 18 个 counts 文件（unstranded 列）
gse_dir = os.path.join(HERE, 'gse156067')
files = sorted(os.listdir(gse_dir))
samples = []
counts = {}
for fn in files:
    m = re.match(r'GSM\d+_([A-F]\d+)_counts\.txt\.gz', fn)
    if not m:
        continue
    label = m.group(1)
    samples.append(label)
    with gzip.open(os.path.join(gse_dir, fn), 'rt') as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if p[0].startswith('N_'):
                continue
            counts.setdefault(p[0], {})[label] = int(p[1])  # unstranded

print(f'样本数: {len(samples)}')
print('样本:', samples)

# 2. 构建矩阵
genes = list(counts.keys())
mat = np.array([[counts[g].get(s, 0) for s in samples] for g in genes], dtype=float)
print(f'基因数: {len(genes)}')

# 3. ENSG -> symbol 映射（用 GSE193123 的注释）
mapping = {}
with gzip.open(os.path.join(HERE, 'GSE193123_gene_count.txt.gz'), 'rt') as f:
    header = f.readline().strip().split('\t')
    gname_idx = header.index('gene_name')
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) > gname_idx:
            mapping[p[0]] = p[gname_idx]
print(f'ENSG->symbol 映射: {len(mapping)}')

# 4. 对齐 11,108 共享基因（symbol）
shared = [g for g in open(os.path.join(HERE, 'shared_genes_11108.txt')).read().split('\n') if g]
ensg_by_symbol = {}
for ensg, sym in mapping.items():
    ensg_by_symbol.setdefault(sym, []).append(ensg)

# 构建 symbol 级 count（同 symbol 多 ENSG 求和）
symbol_mat = {}
for i, g in enumerate(genes):
    sym = mapping.get(g)
    if sym is None:
        continue
    if sym not in symbol_mat:
        symbol_mat[sym] = mat[i].copy()
    else:
        symbol_mat[sym] += mat[i]
print(f'symbol 级基因数: {len(symbol_mat)}')

matched = [g for g in shared if g in symbol_mat]
print(f'共享基因对齐: {len(matched)}/{len(shared)}')

# 5. CPM + log2
M = np.array([symbol_mat[g] for g in matched], dtype=float)
lib = M.sum(0)
cpm = M / lib * 1e6
logcpm = np.log2(cpm + 1)

# 6. 分组：A/C/B = control, D/E/F = PCOS
ctrl_mask = np.array([s[0] in 'ACB' for s in samples])
pcos_mask = ~ctrl_mask
print(f'control {ctrl_mask.sum()} | PCOS {pcos_mask.sum()}')

log2fc = logcpm[:, pcos_mask].mean(1) - logcpm[:, ctrl_mask].mean(1)
tvals = np.zeros(len(matched))
pvals = np.ones(len(matched))
for i in range(len(matched)):
    a = logcpm[i, pcos_mask]
    b = logcpm[i, ctrl_mask]
    t, p = stats.ttest_ind(a, b, equal_var=False)
    tvals[i] = t
    pvals[i] = p
padj = bh_fdr(pvals)

res = pd.DataFrame({'gene': matched, 'log2FoldChange': log2fc, 't': tvals, 'pvalue': pvals, 'padj': padj}).sort_values('padj')
out = os.path.join(HERE, 'pcos_adipose__PCOS_vs_Normal_DEG.csv')
res.to_csv(out, index=False)
print(f'OUTPUT={os.path.abspath(out)}')

print(f'显著 |LFC|>0.5 & padj<0.05: {((res.padj<0.05)&(res.log2FoldChange.abs()>0.5)).sum()}')
print(f'显著 |LFC|>1 & padj<0.05: {((res.padj<0.05)&(res.log2FoldChange.abs()>1)).sum()}')
print('|LFC| 中位:', res.log2FoldChange.abs().median())
print('top5 上调:')
print(res.sort_values('log2FoldChange', ascending=False).head(5)[['gene', 'log2FoldChange', 'padj']].to_string(index=False))
