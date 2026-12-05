# Published ABAQS tables

Derived CSV copies of the component columns of the supplementary tables of

Liu R, Shabalov I, Salamov A, Grigoriev IV, Haridas S. ABAQS: a comprehensive
scoring method for assessing genome annotation quality. Bioinformatics 2026,
42(12), btag832. doi:10.1093/bioinformatics/btag832

The article footer states that the work is a US Government work in the public
domain in the US. The publisher's xlsx and docx files are not part of this
repository.

## Files

| CSV | Source | Rows | Content |
|---|---|---|---|
| `S1A.csv` | `SupplementaryTableS1.xlsx`, sheet "A (MycoCosm Data)" | 1,573 | portal ID, components, ABAQS |
| `S1B.csv` | `SupplementaryTableS1.xlsx`, sheet "B (PhycoCosm Data)" | 171 | same columns, filtered annotations |
| `S4.csv` | `SupplementaryTableS4.xlsx`, sheet "supTable4" | 93 | PLD score, ABAQS, PLD_noTEData, ABAQS_noTEData |
| `S5.csv` | `SupplementaryTableS5.xlsx`, sheet "subTable5" | 88 | components and ABAQS, published (unfiltered) PhycoCosm annotations |

Column mapping used by `tests/test_published_tables.py`:

| Column | Meaning |
|---|---|
| `Completeness` | BUSCO complete, as a fraction (C) |
| `Fraction of allelic genes` | raw BUSCO duplicated, as a fraction (D) |
| `PLD` | protein length distribution factor |
| `Fraction of Incomplete Genes` | incomplete gene models; G = 1 minus this value |
| `Fraction of TE genes` | TE factor |
| `Fraction of Isoforms` | isoform factor (I) |
| `ABAQS` | published score |

`ABAQS = sqrt(PLD * G) / (1 + 0.5 * (TE + I + D/(1+D) + 1 - C))`

## Regenerating

```bash
python3 tests/published/export_tables.py
```

The script reads `btag832_supplementary_data/*.xlsx` in the repository root
(or `--source DIR`), strips whitespace from header cells, keeps the identifier
column and the columns listed above, and writes numbers with full precision.
It needs `openpyxl`. With `--all-columns` it writes every column of each
sheet, for inspection only.

## Known error in the publication

Table S3 (`SupplementaryTableS3.xlsx`, sheet "supTable3") has two swapped
headers: the column `D_Score.bin5` holds the PLD score and the column
`PLD.bin5` holds the D score. `JS_divergence.bin5` is correct. Table S3 is
not exported here; apply the swap when using it.

## Status

`tests/test_published_tables.py` is skipped while the CSV files are absent.
