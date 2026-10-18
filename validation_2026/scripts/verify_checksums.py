#!/usr/bin/env python3
"""Read-only integrity check for the add-only validation deposit."""
import csv
import hashlib
from pathlib import Path
import sys

root = Path(__file__).resolve().parent.parent
manifest = root/'FILES_SHA256.tsv'
if not manifest.is_file():
    sys.exit('STOP: no FILES_SHA256.tsv; run collect_results.py first.')
errors=[]
count=0
with manifest.open(encoding='utf-8',newline='') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        count+=1
        rel=Path(row['relative_path'])
        p=root/rel
        if rel.is_absolute() or '..' in rel.parts or not p.resolve().is_relative_to(root.resolve()):
            errors.append('UNSAFE: '+str(rel)); continue
        if not p.is_file() or p.is_symlink():
            errors.append('MISSING: '+str(rel)); continue
        h=hashlib.sha256()
        with p.open('rb') as inf:
            for block in iter(lambda: inf.read(1024*1024),b''):
                h.update(block)
        if int(row['bytes']) != p.stat().st_size or row['sha256']!=h.hexdigest():
            errors.append('MISMATCH: '+str(rel))
print('Checked',count,'files.')
if errors:
    print('\n'.join(errors)); sys.exit(2)
print('PASS: all archived file sizes and SHA-256 hashes match.')
