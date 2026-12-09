#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""下载 GTEx v8 eQTL（含脂肪组织），流式 + 断点续传，到 E 盘"""
import os
import ssl
import urllib.request

ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

url = 'https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar'
dest = r'E:\data\all-disease-bulk-rna-seq\all\ldsc_rg\GTEx_Analysis_v8_eQTL.tar'
dest_part = dest + '.part'

existing = os.path.getsize(dest_part) if os.path.exists(dest_part) else 0
if os.path.exists(dest) and os.path.getsize(dest) > 1.5e9:
    print('已存在，跳过')
    raise SystemExit

req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
with urllib.request.urlopen(req, timeout=60, context=ctx) as r:
    total = int(r.headers.get('Content-Length', 0))
print(f'总大小 {total/1e6:.0f} MB，已下载 {existing/1e6:.0f} MB', flush=True)

headers = {'User-Agent': 'Mozilla/5.0'}
if existing > 0:
    headers['Range'] = f'bytes={existing}-'
req = urllib.request.Request(url, headers=headers)
mode = 'ab' if existing > 0 else 'wb'
with urllib.request.urlopen(req, timeout=600, context=ctx) as r, open(dest_part, mode) as f:
    while True:
        chunk = r.read(1 << 20)
        if not chunk:
            break
        f.write(chunk)
        got = os.path.getsize(dest_part)
        pct = got * 100.0 / total
        print(f'\rGTEx eQTL: {got/1e6:.0f}/{total/1e6:.0f} MB ({pct:.1f}%)', end='', flush=True)
print()
os.replace(dest_part, dest)
print(f'DONE {dest}')
