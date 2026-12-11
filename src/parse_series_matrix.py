"""Parse a GEO series matrix into an expression matrix and a clinical table.

Deliberately does no cleaning beyond type coercion: everything downstream should be
able to see exactly what GEO shipped.
"""
import gzip, re, sys, pandas as pd, numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]   # project root; works on any machine (fix for D19)

def parse(path):
    meta_char, geo_acc, titles = [], None, None
    rows, in_table = [], False
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('!series_matrix_table_begin'):
                in_table = True; continue
            if line.startswith('!series_matrix_table_end'):
                in_table = False; continue
            if in_table:
                rows.append(line.split('\t')); continue
            if line.startswith('!Sample_characteristics_ch1'):
                meta_char.append([c.strip('"') for c in line.split('\t')[1:]])
            elif line.startswith('!Sample_geo_accession'):
                geo_acc = [c.strip('"') for c in line.split('\t')[1:]]
            elif line.startswith('!Sample_title'):
                titles = [c.strip('"') for c in line.split('\t')[1:]]

    header = [c.strip('"') for c in rows[0]]
    samples = header[1:]
    expr = pd.DataFrame(
        [r[1:] for r in rows[1:]],
        index=[r[0].strip('"') for r in rows[1:]],
        columns=samples,
    ).apply(pd.to_numeric, errors='coerce')
    expr.index.name = 'probe'

    # Each characteristics line is one variable, written as "name: value" per sample.
    clin = pd.DataFrame(index=samples)
    for vals in meta_char:
        names = {v.split(':', 1)[0].strip() for v in vals if ':' in v}
        if len(names) != 1:
            continue                      # heterogeneous line, skip rather than guess
        name = names.pop()
        clin[name] = [v.split(':', 1)[1].strip() if ':' in v else np.nan for v in vals]
    if geo_acc: clin.insert(0, 'geo_accession', geo_acc)
    if titles:  clin.insert(1, 'sample_title', titles)
    clin.index.name = 'sample'
    for c in clin.columns:
        conv = pd.to_numeric(clin[c], errors='coerce')
        if conv.notna().sum() >= 0.9 * clin[c].notna().sum() and clin[c].notna().sum() > 0:
            clin[c] = conv
    return expr, clin

if __name__ == '__main__':
    src, tag = sys.argv[1], sys.argv[2]
    expr, clin = parse(src)
    expr.to_parquet(ROOT / 'data' / f'{tag}_expr.parquet')
    clin.to_csv(ROOT / 'data' / f'{tag}_clinical.csv')
    print(f'{tag}: expression {expr.shape[0]} probes x {expr.shape[1]} samples')
    print(f'{tag}: clinical  {clin.shape[0]} samples x {clin.shape[1]} variables')
    print('clinical columns:', list(clin.columns))
