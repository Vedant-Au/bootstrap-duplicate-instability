# Data

No data are stored in this repository.

## GSE7390 (analysis cohort)

1. Download `GSE7390_series_matrix.txt.gz` from the Gene Expression Omnibus (accession GSE7390) into `data_raw/`.
2. Parse it and run the quality-control report:

```bash
python3 src/parse_series_matrix.py data_raw/GSE7390_series_matrix.txt.gz GSE7390   # -> data/GSE7390_expr.parquet, data/GSE7390_clinical.csv
python3 src/qc_gse7390.py                                                          # -> out/qc_GSE7390.md, data/GSE7390_flags.csv
```

The parser does no cleaning beyond type coercion. The analysis cohort (196 of 198 patients) and the outcome (time to distant metastasis; 5-year horizon) are defined in the protocol, §4–§5.

## GUSTO-I (code check only)

`src/g1a_gusto.py` and `src/g1b_gusto.py` reproduce published results of Riley and Collins (2023) on GUSTO-I. They read `gusto_frank.dta` from the supplementary code archive of that paper, expected at `papers/1_gap_and_killchecks/N5_Riley_2023_suppCode.zip`. The archive is available from the journal's website and is not redistributed here.
