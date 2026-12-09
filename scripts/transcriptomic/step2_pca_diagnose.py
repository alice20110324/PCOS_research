#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""GSE277906 PCOS vs control 可分性诊断（PCA）"""
import gzip
import os
import numpy as np
from scipy import stats
from sklearn.decomposition import PCA

HERE = os.path.dirname(os.path.abspath(__file__))
count_file = os.path.join(HERE, 'GSE277906_counts_anno.txt.gz')

with gzip.open(count_file, 'rt') as f:
    header = f.readline().strip().split('\t')
    ctrl = [c for c in header if c.startswith('Control')]
    pcos = [c for c in header if c.startswith('PCOS')]
    sample_cols = ctrl + pcos
    idx = [header.index(c) for c in sample_cols]
    data = []
    genes = []
    for line in f:
        p = line.rstrip().split('\t')
        genes.append(p[0])
        data.append([int(p[i]) for i in idx])

mat = np.array(data, dtype=float)
lib = mat.sum(0)
cpm = mat / lib * 1e6
logcpm = np.log2(cpm + 1)
X = logcpm.T  # 40 样本 × 基因

# 高变基因
var = X.var(0)
top = np.argsort(var)[-2000:]
Xh = X[:, top]
pca = PCA(n_components=2)
Z = pca.fit_transform(Xh)
n = len(ctrl)
print('PCA 方差解释:', pca.explained_variance_ratio_)
for k in range(2):
    t, p = stats.ttest_ind(Z[n:, k], Z[:n, k])
    print(f'PC{k+1} 组间差异 t={t:.2f} p={p:.4f}  (PCOS均值={Z[n:,k].mean():.3f}, Ctrl均值={Z[:n,k].mean():.3f})')
