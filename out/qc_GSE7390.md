# GSE7390 (TRANSBIG) — QC report

Revised 6 Oct 2026: primary endpoint TDM (DEC-2), inconsistent records flagged (DEC-3).

Expression: 22283 probes x 198 samples
Sample IDs aligned between expression and clinical: True
Clinical:   198 samples x 29 variables

## Verification against Desmedt et al. 2007 (values from the paper, page refs in the reading card)
- n: ours 198 | published 198 | MATCH
- probes (U133A): ours 22283 | published 22283 | MATCH
- all node-negative: ours True | published True | MATCH
- per-hospital n (GUY,IGR,JRH,KAR,RH): ours [36, 50, 24, 51, 37] | published [36, 50, 24, 51, 37] | MATCH
- 76-gene risk Poor/Good: ours (143, 55) | published (143, 55) | MATCH
- Adjuvant! clinical risk high/low: ours (151, 47) | published (152, 46) | MISMATCH
- TDM events (all follow-up): ours 51 | published 51 | MATCH
- TDM events within 5 y: ours 35 | published 35 | MATCH
- TDM events within 10 y: ours 41 | published 41 | MATCH

## Endpoints (DEC-2)
PRIMARY: time to distant metastasis, t.tdm / e.tdm (the endpoint used by Desmedt 2007).
SENSITIVITY: DMFS, t.dmfs / e.dmfs. Counts metastasis OR death, so it adds deaths without metastasis.
TDM (primary)        events  51/198 (25.8%)  max follow-up 9108 d
DMFS (sensitivity)   events  62/198 (31.3%)  max follow-up 9108 d
RFS                  events  91/198 (46.0%)  max follow-up 8711 d
OS                   events  56/198 (28.3%)  max follow-up 9108 d
Patients whose event status differs between DMFS and TDM: 13
  of which DMFS event, no TDM event, and dead (e.os = 1): 11

## The 5-year binary outcome, by endpoint
TDM (primary): event within 5 y 35 | no event by 5 y (followed beyond 5 y) 154 | censored before 5 y 9 | analysable 189/198 | event rate 18.5%
DMFS (sensitivity): event within 5 y 36 | no event by 5 y (followed beyond 5 y) 154 | censored before 5 y 8 | analysable 190/198 | event rate 18.9%
Survival models on the full follow-up are primary. The binary outcome is a sensitivity analysis (censoring is not neutral).

## Flagged records (DEC-3: kept in all analyses; one sensitivity analysis excludes them)
- GSM178000: DMFS event but no TDM event and alive (e.os=0): DMFS event unexplained
- GSM178052: TDM event but no DMFS event: DMFS should include every metastasis
Total flagged: 2 (expected 2: GSM178000, GSM178052)
Flags written to data/GSE7390_flags.csv. The clinical file itself is unchanged.
