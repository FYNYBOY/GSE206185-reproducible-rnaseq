#!/usr/bin/env python3
import csv
import re
import sys
from pathlib import Path
import yaml

def validate(config_path):
    cfg = yaml.safe_load(Path(config_path).read_text())
    with open(cfg['samples'], newline='') as fh:
        reader = csv.DictReader(fh)
        required = {'sample_id', 'sra_run', 'condition', 'layout'}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError('Sample sheet missing required columns')
        rows = list(reader)
    if not rows:
        raise ValueError('Sample sheet empty')
    for field in ('sample_id', 'sra_run'):
        vals = [r[field].strip() for r in rows]
        if not all(vals) or len(vals) != len(set(vals)):
            raise ValueError(f'Missing or duplicate {field}')
    for r in rows:
        if r['layout'] != 'single':
            raise ValueError('Only single-end FASTQ supported in v0.2')
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', r['sra_run']):
            raise ValueError('Unsafe run ID')
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_.]*', r['condition']):
            raise ValueError('Invalid condition name')
    if cfg['analysis']['design'].replace(' ', '') != '~condition':
        raise ValueError('Only ~ condition is supported')
    levels = {r['condition'] for r in rows}
    if cfg['analysis']['reference_level'] not in levels:
        raise ValueError('Unknown reference condition')
    if not cfg['analysis']['contrasts']:
        raise ValueError('No contrasts')
    for a, b in cfg['analysis']['contrasts']:
        if a not in levels or b not in levels or a == b:
            raise ValueError(f'Invalid contrast {a} versus {b}')
    return rows

if __name__ == '__main__':
    validate(sys.argv[1])
    dest = Path(sys.argv[2]); dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text('validated\n')
