"""QC report for GSE7390 (TRANSBIG).

Revised 6 Oct 2026 for decisions DEC-2 (primary endpoint = TDM, DMFS sensitivity) and
DEC-3 (keep and flag the 2 internally inconsistent records). Paths are relative to the
project root (fix for defect D19: the original script hard-coded a cloud-container path).
Every published value checked here is taken from Desmedt et al. 2007, Clin Cancer Res
13:3207-14 (reading card notes/papers/04_Desmedt_2007_TRANSBIG.md).
"""
from pathlib import Path
import pandas as pd, numpy as np

ROOT = Path(__file__).resolve().parents[1]
clin = pd.read_csv(ROOT / 'data' / 'GSE7390_clinical.csv', index_col=0)
expr_path = ROOT / 'data' / 'GSE7390_expr.parquet'
expr = pd.read_parquet(expr_path) if expr_path.exists() else None

L = []
def p(s=''): L.append(str(s)); print(s)
def check(label, ours, published):
    p(f'- {label}: ours {ours} | published {published} | {"MATCH" if ours == published else "MISMATCH"}')

p('# GSE7390 (TRANSBIG) — QC report'); p()
p('Revised 6 Oct 2026: primary endpoint TDM (DEC-2), inconsistent records flagged (DEC-3).'); p()
if expr is not None:
    p(f'Expression: {expr.shape[0]} probes x {expr.shape[1]} samples')
    p(f'Sample IDs aligned between expression and clinical: {list(expr.columns) == list(clin.index)}')
else:
    p('Expression: parquet not present. Regenerate with src/parse_series_matrix.py (not stored, 42 MB).')
p(f'Clinical:   {clin.shape[0]} samples x {clin.shape[1]} variables'); p()

p('## Verification against Desmedt et al. 2007 (values from the paper, page refs in the reading card)')
check('n', len(clin), 198)
if expr is not None: check('probes (U133A)', expr.shape[0], 22283)
check('all node-negative', set(clin['node'].unique()) == {0}, True)
hosp = clin['hospital'].value_counts().to_dict()
check('per-hospital n (GUY,IGR,JRH,KAR,RH)',
      [hosp.get(h) for h in ['GUY','IGR','JRH','KAR','RH']], [36, 50, 24, 51, 37])
vr = clin['veridex_risk'].value_counts().to_dict()
check('76-gene risk Poor/Good', (vr.get('Poor'), vr.get('Good')), (143, 55))
ra = clin['risk_AOL'].value_counts().to_dict()
check('Adjuvant! clinical risk high/low', (ra.get(1), ra.get(0)), (152, 46))
CUT5, CUT10 = 5*365.25, 10*365.25
t, e = clin['t.tdm'], clin['e.tdm']
check('TDM events (all follow-up)', int(e.sum()), 51)
check('TDM events within 5 y', int(((e == 1) & (t <= CUT5)).sum()), 35)
check('TDM events within 10 y', int(((e == 1) & (t <= CUT10)).sum()), 41)
p()

p('## Endpoints (DEC-2)')
p('PRIMARY: time to distant metastasis, t.tdm / e.tdm (the endpoint used by Desmedt 2007).')
p('SENSITIVITY: DMFS, t.dmfs / e.dmfs. Counts metastasis OR death, so it adds deaths without metastasis.')
for tcol, ecol, name in [('t.tdm','e.tdm','TDM (primary)'), ('t.dmfs','e.dmfs','DMFS (sensitivity)'),
                         ('t.rfs','e.rfs','RFS'), ('t.os','e.os','OS')]:
    tt, ee = clin[tcol], clin[ecol]
    p(f'{name:20s} events {int(ee.sum()):3d}/{len(ee)} ({100*ee.mean():.1f}%)  max follow-up {tt.max():.0f} d')
diff = clin[clin['e.dmfs'] != clin['e.tdm']]
p(f'Patients whose event status differs between DMFS and TDM: {len(diff)}')
p(f'  of which DMFS event, no TDM event, and dead (e.os = 1): '
  f'{int(((diff["e.dmfs"] == 1) & (diff["e.tdm"] == 0) & (diff["e.os"] == 1)).sum())}')
p()

p('## The 5-year binary outcome, by endpoint')
for tcol, ecol, name in [('t.tdm','e.tdm','TDM (primary)'), ('t.dmfs','e.dmfs','DMFS (sensitivity)')]:
    tt, ee = clin[tcol], clin[ecol]
    ev = int(((tt <= CUT5) & (ee == 1)).sum()); free = int((tt > CUT5).sum())
    cens = int(((tt <= CUT5) & (ee == 0)).sum())
    p(f'{name}: event within 5 y {ev} | no event by 5 y (followed beyond 5 y) {free} | '
      f'censored before 5 y {cens} | analysable {ev+free}/{len(tt)} | event rate {100*ev/(ev+free):.1f}%')
p('Survival models on the full follow-up are primary. The binary outcome is a sensitivity analysis (censoring is not neutral).')
p()

p('## Flagged records (DEC-3: kept in all analyses; one sensitivity analysis excludes them)')
flags = pd.DataFrame(index=clin.index)
flags['flag_inconsistent'] = 0
flags['flag_reason'] = ''
a = (clin['e.dmfs'] == 1) & (clin['e.tdm'] == 0) & (clin['e.os'] == 0)
b = (clin['e.tdm'] == 1) & (clin['e.dmfs'] == 0)
flags.loc[a, 'flag_inconsistent'] = 1
flags.loc[a, 'flag_reason'] = 'DMFS event but no TDM event and alive (e.os=0): DMFS event unexplained'
flags.loc[b, 'flag_inconsistent'] = 1
flags.loc[b, 'flag_reason'] = 'TDM event but no DMFS event: DMFS should include every metastasis'
for sid, r in flags[flags.flag_inconsistent == 1].iterrows():
    p(f'- {sid}: {r.flag_reason}')
p(f'Total flagged: {int(flags.flag_inconsistent.sum())} (expected 2: GSM178000, GSM178052)')
flags.to_csv(ROOT / 'data' / 'GSE7390_flags.csv')
p('Flags written to data/GSE7390_flags.csv. The clinical file itself is unchanged.')

(ROOT / 'out' / 'qc_GSE7390.md').write_text('\n'.join(L) + '\n')
