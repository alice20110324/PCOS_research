#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""PCOS 颗粒细胞三数据集合并：GSE277906(40) + GSE138518(6) + GSE193123(6) = 52 样本"""
import gzip
import os
import re
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))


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


def read_gse277906():
    """40 样本：gene symbol，列 Control*/PCOS*"""
    counts = {}
    with gzip.open(os.path.join(HERE, 'GSE277906_counts_anno.txt.gz'), 'rt') as f:
        header = f.readline().strip().split('\t')
        ctrl = [c for c in header if c.startswith('Control')]
        pcos = [c for c in header if c.startswith('PCOS')]
        cols = ctrl + pcos
        idx = [header.index(c) for c in cols]
        for line in f:
            p = line.rstrip('\n').split('\t')
            counts[p[0]] = [int(p[i]) for i in idx]
    labels = ['Ctrl'] * len(ctrl) + ['PCOS'] * len(pcos)
    return counts, labels, 'GSE277906'


def read_gse138518():
    """6 样本：N20/N21/N25 (normal) + P14/P15/P16 (PCOS)，SYMBOL 列"""
    import openpyxl
    wb = openpyxl.load_workbook(os.path.join(HERE, 'GSE138518_RNA.xlsx'), read_only=True)
    ws = wb['RNA']
    rows = ws.iter_rows(values_only=True)
    header = next(rows)
    sym_idx = header.index('SYMBOL')
    n_cols = [i for i, c in enumerate(header) if isinstance(c, str) and c.startswith('N') and 'FPKM' not in c]
    p_cols = [i for i, c in enumerate(header) if isinstance(c, str) and c.startswith('P') and 'FPKM' not in c]
    cols = n_cols + p_cols
    counts = {}
    for row in rows:
        if row[sym_idx] is None:
            continue
        counts[row[sym_idx]] = [float(row[i]) for i in cols]
    labels = ['Ctrl'] * len(n_cols) + ['PCOS'] * len(p_cols)
    return counts, labels, 'GSE138518'


def read_gse193123():
    """6 样本：C1-3 (control) + P1-3 (PCOS)，gene_name 列"""
    counts = {}
    with gzip.open(os.path.join(HERE, 'GSE193123_gene_count.txt.gz'), 'rt') as f:
        header = f.readline().strip().split('\t')
        c_cols = [i for i, c in enumerate(header) if c.startswith('C') and c[1:].isdigit()]
        p_cols = [i for i, c in enumerate(header) if c.startswith('P') and c[1:].isdigit()]
        gname_idx = header.index('gene_name')
        cols = c_cols + p_cols
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) <= gname_idx:
                continue
            sym = p[gname_idx]
            counts[sym] = [float(p[i]) for i in cols]
    labels = ['Ctrl'] * len(c_cols) + ['PCOS'] * len(p_cols)
    return counts, labels, 'GSE193123'


def main():
    datasets = [read_gse277906(), read_gse138518(), read_gse193123()]
    print('数据集样本数:', [(d[2], len(d[1])) for d in datasets])

    # 共同基因
    common = set(datasets[0][0].keys())
    for d in datasets[1:]:
        common &= set(d[0].keys())
    common = sorted(common)
    print(f'共同基因: {len(common)}')

    # 构建 log2(CPM+1) 矩阵（每数据集内 CPM 归一化）
    mats = []
    all_labels = []
    all_batch = []
    for counts, labels, batch in datasets:
        M = np.array([counts[g] for g in common], dtype=float)
        lib = M.sum(0)
        cpm = M / lib * 1e6
        logcpm = np.log2(cpm + 1)
        mats.append(logcpm)
        all_labels.extend(labels)
        all_batch.extend([batch] * len(labels))

    X = np.hstack(mats)  # 基因 × 52 样本
    all_labels = np.array(all_labels)
    all_batch = np.array(all_batch)
    print(f'合并矩阵: {X.shape}, PCOS={sum(all_labels=="PCOS")}, Ctrl={sum(all_labels=="Ctrl")}')

    # 简化 ComBat：每基因按 batch 均值中心化（去数据集批次）
    X_corr = X.copy()
    for b in np.unique(all_batch):
        m = all_batch == b
        X_corr[:, m] = X_corr[:, m] - X_corr[:, m].mean(1, keepdims=True)
    # 加回全局均值
    X_corr = X_corr + X.mean(1, keepdims=True)

    # log2FC + Welch t + BH FDR
    pcos_mask = all_labels == 'PCOS'
    log2fc = X_corr[:, pcos_mask].mean(1) - X_corr[:, ~pcos_mask].mean(1)
    tvals = np.zeros(len(common))
    pvals = np.ones(len(common))
    for i in range(len(common)):
        a = X_corr[i, pcos_mask]
        b = X_corr[i, ~pcos_mask]
        t, p = stats.ttest_ind(a, b, equal_var=False)
        tvals[i] = t
        pvals[i] = p
    padj = bh_fdr(pvals)

    res = pd.DataFrame({'gene': common, 'log2FoldChange': log2fc, 't': tvals, 'pvalue': pvals, 'padj': padj}).sort_values('padj')
    out = os.path.join(HERE, 'pcos_granulosa_merged__PCOS_vs_Normal_DEG.csv')
    res.to_csv(out, index=False)
    print(f'OUTPUT={os.path.abspath(out)}')
    print(f'显著 |LFC|>0.5 & padj<0.05: {((res.padj<0.05)&(res.log2FoldChange.abs()>0.5)).sum()}')
    print(f'显著 |LFC|>1 & padj<0.05: {((res.padj<0.05)&(res.log2FoldChange.abs()>1)).sum()}')
    print(f'|LFC| 中位: {res.log2FoldChange.abs().median():.3f}')


if __name__ == '__main__':
    main()
