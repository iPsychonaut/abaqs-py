# ABAQS (Python)

**Accuracy-Based Annotation Quality Score**: a Python 3 port of the original **ABAQS** tool
developed for the LBL/JGI MycoCosm annotation-quality workflow.

ABAQS scores the quality of a eukaryotic genome annotation from its GFF3 or GTF file, the
soft-masked assembly, Pfam domain annotations and BUSCO completeness. It reports six counts,
seven factors and one composite score, once for the annotation as given and once after
removing transposable-element models and all but the longest isoform.

This port follows upstream ABAQS at commit
[`cbfe3c3`](https://github.com/mycocosm-lbl/abaqs/commit/cbfe3c3b9d0f778df0b2bdb61149f4a31bf46ad1)
(2026-12-08). On the synthetic test genome in this repository its output is byte-identical to
the output of the upstream Java program built from that commit. On six real genomes
(JGI `Aalte1`, `Altalt1`, `Neucr2`, `Sclci1`, `Mycoli1` and `Hanuv1`) every row of the result
table and all intermediate values agree with the upstream program built from the commit
before it, `3059a80` (2026-11-17). `cbfe3c3` changes only how the BUSCO and InterProScan
commands are started and the default of `-wd`, which those runs do not use.
The seventh genome of the test matrix (`Alaesc1`) was not run because its input files are
archived at JGI. See [Validation](#validation) and
[PARITY_REPORT.md](PARITY_REPORT.md).

## Relationship to the original ABAQS

The original ABAQS implementation is maintained at
[mycocosm-lbl/abaqs](https://github.com/mycocosm-lbl/abaqs). The original ABAQS software
and scoring methodology were developed by the original LBL/JGI MycoCosm authors. This
repository is a Python port/refactor intended to reproduce that behavior and make the
tool easier to install, test, and integrate into Python-centered annotation workflows.

This repository is not an official LBL/JGI, Lawrence Berkeley National Laboratory,
University of California, U.S. Department of Energy, or MycoCosm release. Those names
are used only to identify the provenance of the original ABAQS tool and should not be
interpreted as endorsement of this Python port.

## Table of Contents

1. [Relationship to the original ABAQS](#relationship-to-the-original-abaqs)
2. [Installation](#installation)
3. [Usage](#usage)
4. [Inputs](#inputs)
5. [Options](#options)
6. [Interpreting the results](#interpreting-the-results)
7. [BUSCO data](#busco-data)
8. [Differences from upstream](#differences-from-upstream)
9. [Validation](#validation)
10. [Attribution and license](#attribution-and-license)

---

## Installation

ABAQS itself is pure Python and uses the standard library only. compleasm and BUSCO are
optional: they are only run with `--busco-auto-run` (compleasm needs **miniprot**) or through
`-bcl`. The reproducible path is a conda/mamba environment:

```bash
# 1. Environment with the native tools ABAQS shells out to
mamba create -n abaqs -c conda-forge -c bioconda python=3.12 miniprot pandas pip
conda activate abaqs

# 2. ABAQS itself
pip install git+https://github.com/iPsychonaut/abaqs-py.git

# 3. compleasm, installed as its self-contained script.
#    (It is not on PyPI, and the bioconda recipe's sepp/pasta/dendropy pins do not solve;
#     compleasm's only real runtime dependency is miniprot, already installed above.)
curl -fsSL https://raw.githubusercontent.com/huangnengCSU/compleasm/v0.2.6/compleasm.py \
     -o "$CONDA_PREFIX/bin/compleasm" && chmod +x "$CONDA_PREFIX/bin/compleasm"

# 4. (optional) BUSCO as a fallback completeness engine for --busco-auto-run
# mamba install -n abaqs -c conda-forge -c bioconda busco
```

> The `pip install` requires the corrected `build-backend` in this repo
> (`setuptools.build_meta`). Installing an older revision will fail with
> `Cannot import 'setuptools.backends.legacy'`.

Steps 3 and 4 can be skipped when BUSCO data is passed with `-ib` or `-ibf`.

A one-shot setup script that also builds the Java reference at the pinned upstream commit
lives in [`tests/parity/setup_env.sh`](tests/parity/setup_env.sh).

---

## Usage

```bash
abaqs -ig annotation.gff3.gz \
      -is assembly.masked.fasta.gz \
      -id interproscan.tsv.gz \
      -ibf short_summary.specific.fungi_odb10.proteins.txt \
      -o results.tsv
```

JGI MycoCosm files identify proteins by the `proteinId` attribute, not by the mRNA ID:

```bash
abaqs -ig Altalt1_GeneCatalog_20170627.gff3.gz \
      -is Altalt1_AssemblyScaffolds_Repeatmasked.fasta.gz \
      -id Altalt1_GeneCatalog_proteins_20170627_IPR.tab.gz \
      -mg 'attributes:proteinId:.*->{0}' \
      -ibf short_summary.txt \
      -o results.tsv
```

Run `abaqs --help` for all options. Short and long option names and their defaults are those
of the upstream Java program.

### Output

A tab-separated report with two blocks of 14 rows. The first block describes the annotation
as given. The second describes it after removing transposable-element models and all but the
longest isoform of each isoform group. `-og` writes that filtered annotation.

A file whose name ends in `.gz`, in any letter case, is read or written through gzip, as
upstream does. That holds for every input file and for the outputs of `-o`, `-og` and `-op`.

This is the output for the synthetic test genome in `tests/fixtures/data` (a deliberately
poor annotation), run without BUSCO data:

```
ABAQS from input:	'synth1.gff3'
before filtering

Total records:	83
Total genes:	77
Total scaffolds:	4
Total proteins:	78
Total proteins with domains:	17
Total unique domains:	6
Protein lengths distribution factor:	0.2876
Incomplete genes factor:	0.6154
Transposable elements factor:	0.1026
Isoforms count:	20
Isoforms factor:	0.2564
BUSCO duplicated factor:	0.0000
BUSCO complete factor:	1.0000
ABAQS score:	0.3567

ABAQS after filtering

Total records:	60
Total genes:	54
Total scaffolds:	2
Total proteins:	51
Total proteins with domains:	10
Total unique domains:	4
Protein lengths distribution factor:	0.2917
Incomplete genes factor:	0.7059
Transposable elements factor:	0.0000
Isoforms count:	2
Isoforms factor:	0.0392
BUSCO duplicated factor:	0.0000
BUSCO complete factor:	1.0000
ABAQS score:	0.4450
```

Log lines go to stderr, in the layout of upstream: level, date, time, logger name, thread id
and message, separated by `|`.

```
INFO|2026-12-09|16:09:22.298|ABAQS|1|Starting ABAQS version '1.0'
WARNING|2026-12-09|16:09:22.301|ABAQS|1|Ignored unrecognized GFF/GTF record: '###'
INFO|2026-12-09|16:09:22.371|ABAQS|1|All done, time:PT0.073256143S
```

The log has the lines of the upstream log, in the same order: one warning for every annotation
line that is ignored (comments, `###`), the record counts by type, the proteins written with
`-op` that do not look like protein sequences (a stop codon inside, for example), and the run
time. With `-v` it also lists every model called a transposable element, every incomplete
model, every isoform group and the progress of the isoform mapping. Level names are those of
Java (`SEVERE` for an error).

### Exit status

The exit status is that of the upstream program.

| Status | Meaning |
|---|---|
| 0 | The run finished. |
| 255 | The command line cannot be parsed (no `-ig`, unknown option, option without its value), or the run stopped with a message for the user: no scaffolds, a failed BUSCO or InterProScan command, no BUSCO output file. In the second case the message is the only line on stderr that is not a log line. |
| 1 | Any other error, with a traceback: a file that does not exist, an option value that is not a number, an unknown `-mf` name. |

### Python API

```python
from abaqs.scoring import compute_abaqs, print_result

result = compute_abaqs("annotation.gff3",
                       input_scaffolds_fasta="assembly.masked.fasta",
                       input_domains="interproscan.tsv",
                       busco_file="short_summary.txt")
print(result.before.abaqs_score, result.after.abaqs_score)
print_result(result)
```

`compute_abaqs` raises `abaqs.scoring.ErrorExitException` in the cases where the command ends
with the status 255 and a message. `abaqs.__version__` is the package version; `abaqs --version`
also names the upstream commit the port follows.

The functions log through the `logging` module (loggers `abaqs.scoring`, `abaqs.sequence`) and
set no handler. The upstream line layout is `abaqs.cli.JavaLogFormatter`, which the command
installs; the line "All done, time:..." is written by the command, not by `compute_abaqs`.

---

## Inputs

1. **Gene models (`-ig`)**, required. GFF3, GenBank-style GFF3 or GTF, plain or `.gz`. A file
   whose name contains `.gtf` is read as GTF. Only protein-coding models are scored: mRNA
   records with a gene parent and at least one CDS.

2. **Assembly FASTA (`-is`)**. Required unless the GFF3 file has an embedded `##FASTA`
   section. It should be soft-masked by a repeat masker: the fraction of masked CDS bases
   decides whether a model without domains, or with only suspected TE domains, is called a
   transposable element. Low-complexity repeats are best left unmasked, for example with
   RepeatMasker `-nolow`.

3. **Pfam domains (`-id`, or `-icl` to run InterProScan)**. The default pattern reads
   InterProScan TSV output (analysis `Pfam`) and JGI `*_IPR.tab` tables (`HMMPfam`). Use `-md`
   for other layouts. Upstream ABAQS stops with an error when neither `-id` nor `-icl` is
   given. This port continues without domains and logs a warning; every model is then judged
   by the no-domain masking rule alone.

4. **BUSCO data (`-ib`, `-ibf`, or `-bcl` to run BUSCO)**. See [BUSCO data](#busco-data).
   Without it the BUSCO factors are 1 (complete) and 0 (duplicated).

5. **Protein FASTA (`-ip`)**, optional. Without it proteins are translated from the CDS
   features with the genetic code given by `-g`.

The protein ID of a model links it to the domains table and to the protein FASTA. By default
it is the ID of the mRNA record (`-mg id:`). To take it from an attribute, use
`-mg 'attributes:NAME:.*->{0}'`.

---

## Options

| Option | Default | Meaning |
|---|---|---|
| `-ig`, `--input-gff` | required | GFF3 or GTF annotation |
| `-is`, `--input-scaffolds-fasta` | | soft-masked assembly FASTA |
| `-ip`, `--input-proteins-fasta` | | protein FASTA; CDS are translated if omitted |
| `-id`, `--input-domains` | | domains table |
| `-icl`, `--interpro-command-line` | | command that runs InterProScan when `-id` is not given |
| `-ib`, `--busco-data` | | BUSCO summary string |
| `-ibf`, `--busco-data-file` | | BUSCO `short_summary*.txt`, or compleasm `summary.txt` |
| `-bcl`, `--busco-command-line` | | command that runs BUSCO on the proteins |
| `-wd`, `--working-dir` | `$TMPDIR` if set, else `.` | folder for `-icl` and `-bcl` files; `$[working-dir]` in a command is replaced by its `interpro` or `busco` subfolder. BUSCO is started inside the `busco` subfolder with `--in` as an absolute path and `--out_path`; InterProScan is started in the working directory with `--tempdir`. Both tools write to the output of `abaqs` and get no input |
| `-ite`, `-ise` | bundled lists | TE and suspected TE Pfam lists |
| `-ilr` | bundled file | reference protein length distribution |
| `-igc` | bundled file | NCBI `gc.prt` genetic codes |
| `-o`, `--output` | stdout | result table |
| `-og`, `--output-gff` | | annotation left after filtering; GFF3 or GTF by file name |
| `-op`, `--output-proteins-fasta` | | proteins used for scoring |
| `-fw`, `--fasta-width` | `70` | line width of written FASTA |
| `-mg`, `--gff3-protein-id-mapper` | `id:` | protein ID of an mRNA record |
| `-mp`, `--protein-fasta-protein-id-mapper` | `.+proteinId\s*=\s*(\d+).*->{1}` | protein ID of a FASTA record |
| `-md`, `--domains-protein-id-mapper` | Pfam TSV pattern | regex with named groups `id` and `domain` |
| `-g`, `--gene-code` | `1` | NCBI genetic code |
| `-io`, `--isoforms-min-overlap` | `0.25` | CDS-span overlap above which two models are isoforms |
| `-mf`, `--masker-function` | `TO_LOWER_CASE` | how masked bases are marked: `TO_LOWER_CASE`, `TO_N` or `TO_DOT` |
| `-ndc`, `--no-domain-masked-cutoff` | `0.20` | masked CDS fraction above which a model without domains is a TE |
| `-sdc`, `--suspected-domain-masked-cutoff` | `0.90` | masked CDS fraction above which a model with only suspected TE domains is a TE |
| `-plb`, `--protein-length-binning` | `5` | protein length bin size |
| `-v`, `--verbose` | off | log per-model decisions |
| `-vo`, `--verbose-output-folder` | | folder for `bins.tsv` and `computations.tsv` |

Options that upstream does not have:

| Option | Default | Meaning |
|---|---|---|
| `--busco-auto-run` | off | look for, or run, compleasm or BUSCO when no BUSCO data is given |
| `--busco-lineage` | `eukaryota_odb10` | lineage for `--busco-auto-run` |
| `--busco-threads` | `4` | threads for `--busco-auto-run` |
| `--fix-busco-counts` | off | read `-ib` values without `%` as counts; upstream divides them by 100 |
| `--fix-internal-stops` | off | call a model with an internal stop codon incomplete; upstream does so only when the stop codon is the first residue |
| `--fix-zero-cds` | off | leave mRNAs without CDS out of isoform detection; upstream gives them an empty span that can hide an overlapping pair |
| `--fix-isoform-ties` | off | among isoforms of equal protein length keep the lowest mRNA id; upstream keeps the first in Java hash order |
| `--shuffle-seed` | | diagnostic: shuffle the feature order of the isoform overlap mapping |

`--no-busco-auto-run` from earlier versions is still accepted and changes nothing.

The four `--fix-*` options change results relative to upstream. Without them the output is
the upstream output.

---

## Interpreting the results

`ABAQS = sqrt(PLD * G) / (1 + 0.5 * (TE + I + D/(1+D) + 1 - C))`

| Output row | Meaning |
|---|---|
| `Total records` | Records read from the annotation, including the `##FASTA` marker. |
| `Total genes` | Top-level records of the annotation. |
| `Total scaffolds` | Scaffolds of the assembly; after filtering, scaffolds that still carry a record. |
| `Total proteins` | Protein-coding models that are scored. |
| `Total proteins with domains` | Scored models with at least one Pfam domain. A very low value points to a domains table that is incomplete or not parsed; check `-md` and `-mg`. |
| `Total unique domains` | Distinct Pfam domains on the scored models. |
| `Protein lengths distribution factor` | PLD. Compares the protein length distribution of the non-TE models with a reference distribution. 1 is best. |
| `Incomplete genes factor` | G. Fraction of models that are complete: a start (M, or a `start_codon` feature) and a stop (`*`, or a `stop_codon` feature). 1 is best. |
| `Transposable elements factor` | TE. Fraction of models called transposable elements by domain content and CDS masking. 0 is best. |
| `Isoforms count` | Number of isoform groups. |
| `Isoforms factor` | I. Isoform groups divided by scored models. 0 is best. |
| `BUSCO duplicated factor` | `D/(1+D)`, with D the duplicated BUSCO fraction. 0 is best. |
| `BUSCO complete factor` | C. Complete BUSCO fraction. 1 is best. |
| `ABAQS score` | Composite score. 1 is best. |

A model is called a transposable element when it has a domain from the TE list; or it has no
domain and more than `-ndc` of its CDS is masked; or all its domains are on the suspected
list and more than `-sdc` of its CDS is masked.

---

## BUSCO data

The BUSCO factors come from the first of these that is given:

1. `-ib "C:..%[S:..%,D:..%],F:..%,M:..%,n:758"`, a BUSCO summary string.
2. `-ibf FILE`, a BUSCO `short_summary*.txt`. A file named `summary.txt`, or with
   `compleasm` in its name, is read as compleasm output (a Python extension).
3. `-bcl COMMAND`, which runs BUSCO in protein mode on the proteins. Give an absolute
   working directory with it (`-wd /abs/path`, or `TMPDIR` set to an absolute path). With a
   relative one, which includes the default `.` when `TMPDIR` is not set, BUSCO writes its
   result where the program does not look and the run stops with "No BUSCO output file
   produced". Upstream `cbfe3c3` does the same.
4. With `--busco-auto-run` only: output found beside the `-is` file in
   `<basename>_<lineage>_compleasm/summary.txt` or
   `<basename>_<lineage>_busco/short_summary*.txt`; otherwise a run of **compleasm** on the
   assembly; if that fails, a run of **BUSCO**.

If none applies, completeness is 1 and duplication is 0, as in upstream.

`--busco-auto-run` is off by default because it can change the score relative to the
upstream program for the same command line. Before this version it was on by default.

---

## Differences from upstream

Default behaviour follows upstream `cbfe3c3`, including behaviour that looks unintended
(an internal stop codon does not make a model incomplete; `-ib` values without `%` are divided
by 100; `TO_DOT` behaves like `TO_N`). The differences are:

- Log lines go to stderr; upstream writes them to stdout. Layout, level names and messages
  are those of upstream, line for line, with these exceptions: the four lines on the Java
  runtime that upstream writes with `-v` are four lines on the Python interpreter here
  (`Python Runtime: ...`); in "Processed N(P%) features" the count N can differ by a few
  features; record types with equal counts and some of the lines "is isoform, will be removed"
  can come in another order. The last three depend on JVM identity hash codes in upstream and
  change from one upstream run to the next.
- `-h`, `--help` and `--version` exist only here. On a command line error the usage and the
  message are those of argparse, on stderr; the exit status is 255 as in upstream.
- Without `-id` and `-icl` this port continues with no domains; upstream stops with an error.
- On inputs where upstream stops with an exception (a coding model without protein, a CDS
  outside its scaffold, a missing scaffold, a first CDS without phase) this port stops with an
  error message that names the record.
- `-mg` also accepts a bare attribute name, for example `-mg proteinId`.
- compleasm support, `--busco-auto-run`, `--shuffle-seed` and the corrections
  `--fix-busco-counts`, `--fix-internal-stops`, `--fix-zero-cds` and `--fix-isoform-ties`
  are additions, all off by default.

[PARITY_REPORT.md](PARITY_REPORT.md) has the details.

---

## Validation

```bash
python -m pip install pytest
python -m pytest tests -q
```

The tests need no Java and no genome data. Some of them start `bash` scripts or the commands
`true` and `false` in place of the external tools, and four read the peak memory of a child
process with `os.wait4`. On a system without these, such as Windows outside WSL, those tests
are skipped and the rest run.

- **Differential tests.** `tests/fixtures/generate_fixtures.py` writes a small synthetic
  genome as GFF3, GFF3 with embedded FASTA, GTF and GenBank-style GFF3. The upstream jar,
  built from `cbfe3c3`, was run on 22 argument sets; its outputs are stored under
  `tests/fixtures/expected/java-cbfe3c3`. `tests/test_parity_goldens.py` runs this port with
  the same arguments. The result table, `bins.tsv`, `computations.tsv` and the `-og` file are
  byte-identical, and the sets of TE models, incomplete models, isoform groups and retained
  models are the same in both passes.
- **Unit tests** for the composite score, the PLD factor, the TE and incomplete rules,
  isoform selection, translation, the mappers and the parsers.
- **Published tables.** `tests/test_published_tables.py` recomputes the ABAQS score of the
  supplementary tables of the ABAQS paper (doi:10.1093/bioinformatics/btag832) from their
  component columns: 1,832 rows of tables S1A, S1B and S5, and the no-TE variant of 88 rows
  of table S4, all within 1e-6. The tables are stored as CSV files exported with
  `tests/published/export_tables.py`; see [tests/published/README.md](tests/published/README.md).

- **Six real genomes.** `tests/parity/run_parity.sh` with the same fixed BUSCO string for
  both programs, against the upstream jar built from `3059a80`. In every run all 28 rows of the result table are identical, `bins.tsv` and
  `computations.tsv` agree within 1e-9, and the per-model sets are the same.
  - JGI `Aalte1` (12,290 gene models): 24 TE models, 81 incomplete models, no isoforms,
    12,266 retained models.
  - JGI `Altalt1` (13,086 gene models): 19 TE models, 665 incomplete models, no isoforms,
    13,067 retained models.
  - JGI `Neucr2` (10,785 gene models, converted from the portal's GFF2 gene catalog):
    118 TE models, 4 incomplete models, 898 isoform groups, 9,616 retained models.
  - JGI `Sclci1` (21,012 gene models, converted from GFF2): 7,482 TE models, 4,541 incomplete
    models, no isoforms, 13,530 retained models.
  - JGI `Mycoli1` (97,030 gene models, converted from GFF2): 3,484 TE models, 22,674
    incomplete models, no isoforms, 93,546 retained models.
  - JGI `Hanuv1` (4,061 gene models): 14 TE models, 112 incomplete models, no isoforms,
    4,047 retained models.

- **Two public genomes.** *Neurospora crassa* NC12 and *Drosophila melanogaster* BDGP6.54
  from Ensembl, with a synthetic domains table. Neurospora agrees with the upstream jar.
  On Drosophila, where many transcripts share a CDS span, the upstream result depends on
  JVM hash order and changes with `-v`; abaqs-py agrees with a build of upstream in which
  two hash collections are insertion-ordered. See section 6 of
  [PARITY_REPORT.md](PARITY_REPORT.md).

- **Published per-genome numbers (report only).** The six genomes were also run with their
  own BUSCO 5.0.0 results in six configurations each; Java and abaqs-py agree in all 36
  runs. Against Table S1 of the paper the default configuration reproduces the score within
  0.0006 for `Aalte1`, `Altalt1` and `Hanuv1` and within 0.003 for `Mycoli1`; `Neucr2` and
  `Sclci1` are not reproduced, because the published TE, isoform and incomplete fractions
  differ from what upstream at the pinned commit computes. Details are in section 11 of
  [PARITY_REPORT.md](PARITY_REPORT.md).

Not done: `Alaesc1`, the seventh genome of the test matrix, whose input files are archived at
JGI. The Altalt1 comparison shown in earlier versions of this file was made
against upstream code from May 2026 and no longer applies.

### Comparing with the Java program on a real genome

```bash
bash tests/parity/setup_env.sh
```

```bash
RAW_DIR=/path/to/jgi/files GENOME=Altalt1 bash tests/parity/run_parity.sh
```

`setup_env.sh` checks out upstream at the pinned commit and builds the jar. `run_parity.sh`
runs both programs with the same arguments and compares the result table, the `-vo` files,
the per-model decisions from the logs and the `-og` files. `BUSCO_SUMMARY=FILE` passes a
BUSCO summary to both; `EXTRA_ARGS` adds further options; `GFF3`, `SCAFFOLDS` and `DOMAINS`
name the input files directly when they do not follow the JGI naming. `run_all_tests.sh`
adds a third run with compleasm. `run_target_c.sh` repeats the comparison in six
configurations (old and new reference distribution, `-sdc` NaN, 0.50 and 0.90) and prints
the components next to the genome's row in the published tables; it needs `GENOME` and
`BUSCO_SUMMARY`. `run_phase6.sh` takes the same inputs, runs each program 10 times and
reports wall time, peak memory and whether the outputs are identical between runs, then
counts the models whose classification changes under each `--fix-*` option.

Older portals publish the gene catalog only as GFF2 (`<portal>_GeneCatalog_genes_<date>.gff.gz`),
which neither program reads. Convert it first and pass the result as `GFF3`:

```bash
python3 tests/parity/jgi_gff2_to_gff3.py IN.gff.gz OUT.gff3.gz
```

Example inputs: the public JGI MycoCosm genome *Alternaria alternata* MPI-PUGE-AT-0064 v1.0
(portal `Altalt1`). The files are not redistributed here. JGI data requires a free account and
is subject to the JGI Data Use Policy.

| File | MycoCosm location | Role |
|---|---|---|
| `Altalt1_GeneCatalog_20170627.gff3.gz` | Annotation ▸ Filtered Models (best) ▸ Genes | GFF3 (`-ig`) |
| `Altalt1_AssemblyScaffolds_Repeatmasked.fasta.gz` | Assembly ▸ Genome Assembly (masked) | soft-masked scaffolds (`-is`) |
| `Altalt1_GeneCatalog_proteins_20170627_IPR.tab.gz` | Annotation ▸ Filtered Models (best) ▸ Functional Annotations ▸ InterPro | Pfam/InterPro domains (`-id`) |
| `Altalt1_GeneCatalog_proteins_20170627.aa.fasta.gz` *(optional)* | Annotation ▸ Filtered Models (best) ▸ Proteins | pre-translated proteins (`-ip`) |

Keep all inputs from the same Filtered Models (best) set so that protein IDs line up between
the GFF3 file and the domains table.

---

## Attribution and license

abaqs-py is a Python port/refactor of the original ABAQS tool from the LBL/JGI MycoCosm
ecosystem. The original ABAQS scoring methodology and Java reference implementation are
the work of the original ABAQS authors.

The original ABAQS repository is:

- https://github.com/mycocosm-lbl/abaqs

The original ABAQS license permits redistribution and modification, but requires that
redistributions retain the original copyright notice, license conditions, disclaimer, and
no-endorsement clause. The original license also contains an additional enhancement-grant
clause. See [LICENSE](LICENSE) for the retained original ABAQS license notice and the
additional abaqs-py copyright notice.

abaqs-py adds:

- a Python 3 implementation,
- Python packaging,
- parity tests against the original Java implementation,
- compleasm support,
- BUSCO fallback/discovery logic,
- repository-specific test harnesses and documentation.

This repository is not an official LBL/JGI, Lawrence Berkeley National Laboratory,
University of California, U.S. Department of Energy, or MycoCosm release. Those names
may not be used to endorse or promote this project without specific prior written
permission.
