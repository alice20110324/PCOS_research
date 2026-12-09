#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""下载 Manning 2012 空腹胰岛素(BMI-adjusted) GWAS（流式）"""
import os
import ssl
import urllib.request

ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

url = 'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005185/harmonised/22581228-GCST005185-EFO_0004466.h.tsv.gz'
dest = r'E:\data\all-disease-bulk-rna-seq\all\ldsc_rg\data\fasting_insulin_BMIadj_GCST005185.h.tsv.gz'
dest_part = dest + '.part'

existing = os.path.getsize(dest_part) if os.path.exists(dest_part) else 0
if os.path.exists(dest) and os.path.getsize(dest) > 80e6:
    print('已存在')
    raise SystemExit

req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
with urllib.request.urlopen(req, timeout=60, context=ctx) as r:
    total = int(r.headers.get('Content-Length', 0))
print(f'总大小 {total/1e6:.0f} MB，已下载 {existing/1e6:.0f} MB')

headers = {'User-Agent': 'Mozilla/5.0'}
if existing > 0:
    headers['Range'] = f'bytes={existing}-'
req = urllib.request.Request(url, headers=headers)
mode = 'ab' if existing > 0 else 'wb'
with urllib.request.urlopen(req, timeout=300, context=ctx) as r, open(dest_part, mode) as f:
    while True:
        chunk = r.read(1 << 20)
        if not chunk:
            break
        f.write(chunk)
        got = os.path.getsize(dest_part)
        pct = got * 100.0 / total
        print(f'\rfasting_insulin: {got/1e6:.0f}/{total/1e6:.0f} MB ({pct:.1f}%)', end='', flush=True)
print()
os.replace(dest_part, dest)
print(f'DONE {dest}')
