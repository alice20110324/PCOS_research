#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""重新 munge E4_PCOS_CONCORTIUM：A1=alt, A2=ref（与 ldsc-rs 一致，只筛选 HapMap3 SNP）"""
import os
import gzip
import pandas as pd
import numpy as np

HERE = r'E:\data\all-disease-bulk-rna-seq\all\ldsc_rg'
raw = os.path.join(HERE, 'data', 'E4_PCOS_CONCORTIUM.gz')
snplist = os.path.join(HERE, 'eur_w_ld_chr', 'w_hm3.snplist')
out = os.path.join(HERE, 'munged', 'E4_PCOS_CONCORTIUM.sumstats.gz')
N = 42630 + 239434

# snplist 的 SNP 集合（只要 rsid）
print('读 snplist ...', flush=True)
snp_set = set()
with open(snplist) as f:
    f.readline()
    for line in f:
        p = line.strip().split('\t')
        if p:
            snp_set.add(p[0])
print(f'snplist SNP: {len(snp_set)}', flush=True)

cols = ['rsids', 'ref', 'alt', 'beta', 'sebeta']
result_chunks = []
for i, chunk in enumerate(pd.read_csv(raw, sep='\t', usecols=cols, chunksize=2_000_000,
                                      low_memory=False, dtype={'rsids': str})):
    chunk = chunk.dropna(subset=['rsids', 'ref', 'alt', 'beta', 'sebeta'])
    chunk = chunk[(chunk['beta'] != 0) & (chunk['sebeta'] > 0)]
    chunk = chunk[chunk['rsids'].isin(snp_set)]
    if len(chunk) == 0:
        continue
    z = (chunk['beta'] / chunk['sebeta']).astype(float)
    result_chunks.append(pd.DataFrame({
        'SNP': chunk['rsids'].values,
        'A1': chunk['alt'].values,   # A1 = alt（effect allele）
        'A2': chunk['ref'].values,   # A2 = ref
        'Z': z.values,
        'N': float(N)
    }))
    print(f'  chunk {i}: 累计 {sum(len(c) for c in result_chunks)} SNP', flush=True)

result = pd.concat(result_chunks, ignore_index=True)
result = result.drop_duplicates(subset=['SNP'])
print(f'最终 SNP: {len(result)}', flush=True)

# 输出：先写临时 txt，再 gzip 压缩（避免换行符问题）
tmp_txt = out + '.tmp.txt'
with open(tmp_txt, 'w', newline='') as f:
    f.write('SNP\tA1\tA2\tZ\tN\n')
    result.to_csv(f, sep='\t', index=False, header=False, lineterminator='\n')
import shutil
with open(tmp_txt, 'rb') as fin, gzip.open(out, 'wb') as fout:
    shutil.copyfileobj(fin, fout)
os.remove(tmp_txt)
print(f'OUTPUT={out}')
