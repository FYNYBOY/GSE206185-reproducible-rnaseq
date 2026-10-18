#!/usr/bin/env python3
"""Add-only collector for REAL WSL RNA-seq validation files.

This script never edits the GSE206185 primary repository files or source analyses.
Run from anywhere, after copying validation_2026/ into an actual git checkout.
Requires Python >=3.9; standard library only.

Examples:
    python3 validation_2026/scripts/collect_results.py --dry-run
    python3 validation_2026/scripts/collect_results.py
"""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import sys

SUBDIR = Path(__file__).resolve().parent.parent
ROOT = SUBDIR.parent
MAX_BYTES = 45 * 1024 * 1024
OK_EXT = {'.r','.rmd','.py','.sh','.csv','.tsv','.txt','.md','.json','.yml','.yaml','.rds','.rdata','.log','.smk','.cff'}
OK_NAMES = {'Snakefile','Makefile'}
DENY = ('password','passwd','secret','credential','apikey','api_key','token','private_key','id_rsa','ssh_key')

BENCH_REQUIRED = [
    'benchmark/GSE206185_camera/GSE206185_CAMERA_final_sensitivity_evidence.csv',
    'benchmark/GSE206185_camera/GSE206185_CAMERA_estimated_correlation.csv',
    'benchmark/GSE206185_camera/GSE206185_CAMERA_correlation_sensitivity.csv',
    'benchmark/GSE206185_camera/GSE206185_final_reciprocal_pathway_evidence.csv',
    'benchmark/reciprocal_null/GSE206185_null_simulations.csv',
    'benchmark/reciprocal_null/GSE206185_null_statistical_summary.csv',
    'benchmark/reciprocal_effect_size/GSE206185_correction_fraction.csv',
    'benchmark/reciprocal_sensitivity/GSE206185_reciprocal_threshold_sensitivity.csv',
    'benchmark/comparison/GSE188706_manuscript_benchmark_summary.md',
    'results/pathways/GSE188706_Hallmark_gene_sets.rds',
]
INDEP_REQUIRED = [
    'workflow/scripts/hallmark_fgsea.R',
    'results/analysis/dds.rds',
    'results/analysis/Y537S_DMSO_vs_WT_DMSO.csv',
    'results/analysis/Y537S_OTX015_vs_Y537S_DMSO.csv',
    'results/reversal/all_genes_reversal_analysis_annotated.csv',
    'results/enrichment/hallmark_fgsea_mutation.csv',
    'results/enrichment/hallmark_fgsea_treatment.csv',
    'results/enrichment/hallmark_fgsea_comparison_validation.csv',
]
BENCH_GLOBS = (
    'benchmark/**/*', 'results/**/*', 'workflow/scripts/**/*',
    'scripts/**/*', 'config/**/*', 'envs/**/*', 'software/**/*',
    'data/metadata/**/*', 'Snakefile', 'README.md'
)
INDEP_GLOBS = (
    'workflow/**/*','config/**/*','envs/**/*','software/**/*',
    'results/enrichment/*hallmark*', 'results/analysis/dds.rds',
    'results/analysis/Y537S_DMSO_vs_WT_DMSO.csv',
    'results/analysis/Y537S_OTX015_vs_Y537S_DMSO.csv',
    'results/reversal/all_genes_reversal_analysis_annotated.csv',
    'results/validation/**/*', 'Snakefile', 'README.md'
)


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def allowed(path, source):
    if not path.is_file() or path.is_symlink():
        return False
    if not path.resolve().is_relative_to(source):
        return False
    rel = path.relative_to(source)
    if any(p.startswith('.') for p in rel.parts):
        return False
    if any(k in path.name.lower() for k in DENY):
        return False
    if path.suffix.lower() not in OK_EXT and path.name not in OK_NAMES:
        return False
    if path.stat().st_size > MAX_BYTES:
        return False
    return True


def files_under(source, patterns):
    found = set()
    for glob in patterns:
        found.update(p for p in source.glob(glob) if allowed(p, source))
    return sorted(found)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--benchmark-root', type=Path, default=Path.home()/'rnaseq_methods/GSE206185_External_Validation_Benchmark')
    parser.add_argument('--independent-root', type=Path, default=Path.home()/'rnaseq_methods/GSE206185_Snakemake_Independent_Reproduction')
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args()
    bench = args.benchmark_root.expanduser().resolve()
    indep = args.independent_root.expanduser().resolve()
    if SUBDIR.name != 'validation_2026':
        parser.error('This script must live inside validation_2026/scripts.')
    if not bench.is_dir() or not indep.is_dir():
        parser.error(f'Source workspace missing. Benchmark: {bench.is_dir()}, independent: {indep.is_dir()}')
    if (SUBDIR == bench or SUBDIR.is_relative_to(bench) or
        SUBDIR == indep or SUBDIR.is_relative_to(indep)):
        parser.error('Place validation_2026 outside the source workspaces.')
    if not (ROOT/'.git').exists():
        print('NOTICE: Parent folder is not recognized as a Git working checkout; collection can still be reviewed locally.')
    if (SUBDIR/'new_validation').exists() or (SUBDIR/'independent_reproduction').exists() or (SUBDIR/'FILES_SHA256.tsv').exists():
        parser.error('Deposit target already contains collected data/manifest. Refusing to overwrite anything.')
    if (SUBDIR/'INCOMPLETE_DO_NOT_DEPOSIT.txt').exists():
        parser.error('Prior incomplete marker found; review before retrying.')

    missing = []
    for label, source, needed in [('new_validation',bench,BENCH_REQUIRED),('independent_reproduction',indep,INDEP_REQUIRED)]:
        for rel in needed:
            p = source/rel
            if not p.is_file() or not allowed(p,source):
                missing.append(f'{label}/{rel}')
    plan = [('new_validation',bench,files_under(bench,BENCH_GLOBS)),
            ('independent_reproduction',indep,files_under(indep,INDEP_GLOBS))]
    count = sum(len(x[2]) for x in plan)
    size = sum(p.stat().st_size for _,_,ps in plan for p in ps)
    print('=== GSE206185 post-review publication deposit (add-only) ===')
    print('Repository folder:', ROOT)
    print('New folder:', SUBDIR)
    print('Benchmark workspace:', bench)
    print('Independent reproduction:', indep)
    print('Candidate files:', count, '| bytes:', format(size, ','))
    print('Missing mandatory outputs:',len(missing))
    for f in missing: print(' MISSING:',f)
    if args.dry_run:
        print('DRY RUN: nothing copied or changed.')
        return 2 if missing else 0
    if missing:
        print('STOP: incomplete mandatory source files. No files copied.')
        return 2
    if not count:
        print('STOP: no source files found')
        return 2
    # Every target must be novel. Reject collisions before writing any files.
    for label, source, paths in plan:
        for p in paths:
            dest = SUBDIR/label/p.relative_to(source)
            if dest.exists():
                parser.error(f'Existing destination; refusing overwrite: {dest}')
    manifest = []
    for label, source, paths in plan:
        for p in paths:
            dst = SUBDIR/label/p.relative_to(source)
            dst.parent.mkdir(parents=True,exist_ok=True)
            # Exclusive create refuses overwrites even if files appear during processing.
            with p.open('rb') as inp, dst.open('xb') as out:
                shutil.copyfileobj(inp,out)
            shutil.copystat(p,dst)
            manifest.append((str(dst.relative_to(SUBDIR)), dst.stat().st_size,digest(dst)))
    for helper in (SUBDIR/'scripts').glob('*'):
        if helper.is_file() and not helper.name.startswith('.'):
            manifest.append((str(helper.relative_to(SUBDIR)),helper.stat().st_size,digest(helper)))
    manifest.sort()
    with (SUBDIR/'FILES_SHA256.tsv').open('x',encoding='utf-8',newline='') as f:
        writer=csv.writer(f,delimiter='\t')
        writer.writerow(('relative_path','bytes','sha256'))
        writer.writerows(manifest)
    print('COPIED:',count,'source files into NEW subdirectories only.')
    print('Created checksum manifest:',SUBDIR/'FILES_SHA256.tsv')
    print('Next: python3 validation_2026/scripts/verify_checksums.py')
    print('WARNING: review files for privacy/licensing and source completeness before publishing.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
