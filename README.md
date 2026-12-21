# ABAQS (Python)

**Accuracy-Based Annotation Quality Score**: a Python 3 port of the original **ABAQS** tool
developed for the LBL/JGI MycoCosm annotation-quality workflow.

ABAQS scores the quality of a eukaryotic genome annotation from its GFF3 or GTF file, the
soft-masked assembly, Pfam domain annotations and BUSCO completeness. It reports six counts,
seven factors and one composite score, once for the annotation as given and once after
removing transposable-element models and all but the longest isoform.

This checkout targets [ABAQS v1.1.0](https://github.com/mycocosm-lbl/abaqs/releases/tag/v1.1.0)
([`d10ff7d`](https://github.com/mycocosm-lbl/abaqs/commit/d10ff7d7a6f924d23cae83939dfe91a98883980c)).
The Python package version is separate. All 24 reference cases and 38 additional checks
matched the release. With equal overlap candidates, Java's traversal order can change
which transcripts survive and both scores. Use [`--stable-overlaps`](#optional-safeguards)
when you need repeatable grouping across reordered model blocks. See the
[comparison and reproducer](PARITY_REPORT.md).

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

ABAQS uses Python 3.9 or newer and the standard library at runtime. Pip handles
the build dependencies, including setuptools 77.0.3 or newer. To install this checkout,
run the following commands from the folder containing `pyproject.toml`.

```bash
python -m pip install .
abaqs --version
```

Precomputed inputs require no external tools. The optional example below sets up
an environment for `--busco-auto-run`. Only explicit external commands or auto-run
launch other analysis programs.

```bash
# 1. Environment with the native tools ABAQS shells out to
mamba create -n abaqs -c conda-forge -c bioconda python=3.12 miniprot pandas pip
conda activate abaqs

# 2. ABAQS itself
python -m pip install .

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

Run `abaqs --help` for the option list. The short switch `-h` is an unknown option
in Java v1.1.0 and returns status 255 here too.

### Moving from ABAQS-py 2.1.0

| If your script used | Use in this checkout |
|---|---|
| `abaqs ... > result.tsv` | `abaqs ... -o result.tsv`. Logs now go to stdout. Use `--log-to-stderr` to keep a clean stdout table with ordinary file inputs. |
| `-ibf summary.txt` for **compleasm** | `--compleasm-summary summary.txt` or `compleasm_summary=` in Python. `-ibf` and `busco_file=` always select native BUSCO. |
| `-mg proteinId` | `-mg attributes:proteinId` or the explicit Python shortcut `--gff3-protein-id-attribute proteinId`. |
| Blank GFF3 attribute parts, leading spaces or a lone dot | Correct the attribute list or opt in with `--lenient-gff3-attributes`. Trailing semicolons are accepted by default. |
| A later flag overriding an earlier one | Supply one value per option. The **first** occurrence wins, including mixed short and long aliases. Later numeric values and domain patterns must still parse. |
| `-h` | `--help`. Use `--version` for the package version and Java target. |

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

Logs go to stdout by default. Without `-o`, the result table shares that stream.
Each log record contains the level, date, time, logger name, thread ID and message.

```
INFO|2026-12-09|16:09:22.298|ABAQS|1|Starting ABAQS version '1.1'
WARNING|2026-12-09|16:09:22.301|ABAQS|1|Ignored unrecognized GFF/GTF record: '###'
INFO|2026-12-09|16:09:22.371|ABAQS|1|All done, time:PT0.073256143S
```

The log includes one warning for every annotation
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
   for other layouts. With neither `-id` nor `-icl`, both v1.1.0 and this port warn,
   continue with an empty domain map and apply the no-domain masking rule.

4. **BUSCO data (`-ib`, `-ibf`, or `-bcl` to run BUSCO)**. See [BUSCO data](#busco-data).
   Without it the BUSCO factors are 1 (complete) and 0 (duplicated).

5. **Protein FASTA (`-ip`)**, optional. Without it proteins are translated from the CDS
   features with the genetic code given by `-g`.

The protein ID of a model links it to the domains table and to the protein FASTA. By default
it is the ID of the mRNA record (`-mg id:`). The bare names `id`, `seqid`, `source`
and `attributes` select columns. Bare `attributes` uses `proteinId`. For any other
attribute use `-mg attributes:NAME`. The Python API also accepts
`gff3_protein_id_attr="NAME"`. With `-ip`, the translation table ID is unused.

**Check both mappings when supplying proteins.** As in Java, a FASTA header that
fails `-mp` can overwrite the previous unmatched entry. A missing GFF key can then
retrieve that protein for multiple models. For one-to-one mappings,
[`--strict-protein-ids`](#optional-safeguards) detects these problems before
writing proteins or invoking external tools.

---

## Options

For `-mg` and `-mp`, mapper flags go between `<<` and `->`, for example
`-mg 'id::(\w+)<<UN->{1}'`. `UN` enables Unicode character classes, `UC`
enables Unicode case folding with `CI`, and `UL` limits line endings to LF.
`CE` matches supported canonical spellings while preserving the original
capture text. `-md` accepts a regular expression with named groups `id` and
`domain`. Use leading inline flags such as `(?U)` there. The transformer
syntax `<<FLAGS->template` applies only to `-mg` and `-mp`.


| Option | Default | Meaning |
|---|---|---|
| `-ig`, `--input-gff` | required | GFF3 or GTF annotation |
| `-is`, `--input-scaffolds-fasta` | | soft-masked assembly FASTA |
| `-ip`, `--input-proteins-fasta` | | protein FASTA; CDS are translated if omitted |
| `-id`, `--input-domains` | | domains table |
| `-icl`, `--interpro-command-line` | | command that runs InterProScan when `-id` is not given |
| `-ib`, `--busco-data` | | BUSCO summary string |
| `-ibf`, `--busco-data-file` | | native BUSCO summary under any file name |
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
| `-vo`, `--verbose-output-folder` | | create this folder and write second-pass `bins.tsv` and `computations.tsv`, even without `-v` |

The following Python extensions require explicit selection.

| Option | Default | Meaning |
|---|---|---|
| `--help`, `--version` | off | print usage or versions and exit |
| `--log-to-stderr` | off | route the program log to stderr |
| `--lenient-gff3-attributes` | off | use the earlier tolerant GFF3 parser (API `lenient_gff3_attributes=True`) |
| `--compleasm-summary FILE` | off | read a precomputed compleasm summary |
| `--gff3-protein-id-attribute NAME` | off | select an attribute by its bare name, mutually exclusive with `-mg` |
| `--busco-auto-run` | off | look for, or run, compleasm or BUSCO when no BUSCO data is given |
| `--busco-lineage` | `eukaryota_odb10` | lineage for `--busco-auto-run` |
| `--busco-threads` | `4` | threads for `--busco-auto-run` |
| `--fix-busco-counts` | off | read `-ib` values without `%` as counts; upstream divides them by 100 |
| `--fix-internal-stops` | off | call a model with an internal stop codon incomplete; upstream does so only when the stop codon is the first residue |
| `--fix-zero-cds` | off | leave mRNAs without CDS out of isoform detection; upstream gives them an empty span that can hide an overlapping pair |
| `--fix-isoform-ties` | off | among isoforms of equal protein length keep the lowest mRNA id; upstream keeps the first in Java hash order |
| `--stable-overlaps` | off | order candidates by transcript ID before matching and use the lowest ID to break equal-length ties |
| `--strict-protein-ids` | off | check mapped FASTA and coding transcript IDs before scoring |
| `--strict-busco-output` | off | isolate an explicit `-bcl` run and check its summary |
| `--shuffle-seed` | | diagnostic: shuffle the feature order of the isoform overlap mapping |

`--no-busco-auto-run` from earlier versions is still accepted and changes nothing.

Leave Python extensions unset when comparing with the Java release.

### Optional safeguards

All three are off by default. For example, to compare annotations that may list
the same models in different orders, run this from the source checkout.

```bash
python -m abaqs -ig tests/fixtures/data/tied1432.gff3 \
  -is tests/fixtures/data/synth1.fasta --stable-overlaps --strict-protein-ids
```

- **Repeatable grouping.** `--stable-overlaps` orders candidates before each
  round of greedy matching, using a case-insensitive natural sort on mRNA IDs
  with the original string as the final key. It includes `--fix-isoform-ties`
  for equal protein lengths. The filtered file keeps its source order. Use
  unique, nonempty, stable IDs and consistent protein mappings. Changing IDs
  or internal model structure can change the result. This option can change
  groups and scores, and cannot be combined with `--shuffle-seed`.
- **Protein mapping.** `--strict-protein-ids` rejects missing or duplicate mRNA
  IDs, blank or duplicate mapped FASTA keys and coding transcripts that share
  a mapped key or lack a protein sequence. Unique unused FASTA keys are allowed.
  Use only where a one-to-one mapping is intended. Check `-mg` and `-mp` if
  a run fails. With the default settings, an unmatched FASTA header can supply
  a protein for several unmapped transcripts.
- **BUSCO output.** Use `--strict-busco-output` with `-bcl` as the sole BUSCO
  source. Each run creates and retains an absolute `<working directory>/busco/run-*/`
  directory. It must contain one matching summary in `busco-output/`, with a
  positive group total. A link outside that run is rejected. Check the logged
  directory before removing old outputs. This option leaves `-icl` and `-ibf`
  unchanged.

The corresponding `compute_abaqs` keywords are `stable_overlaps=True`,
`strict_protein_ids=True` and `strict_busco_output=True`.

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

With standard options the first available source wins.

1. `-ib STRING` reads native inline values, for example `C:99.3%[S:98.9%,D:0.4%]`.
2. `-ibf FILE` reads native BUSCO counts even when the file is called `summary.txt`
   or contains `compleasm` in its name. A file lacking the expected total can produce `NaN`.
3. `-bcl COMMAND` runs BUSCO in protein mode. Use an absolute `-wd` or absolute
   `TMPDIR` to avoid the upstream relative-path issue. Use a clean output folder.
   The first eligible `short_summary.specific.*.txt` in directory traversal order wins.
   That order depends on the filesystem.

Use `--compleasm-summary FILE` as a separate source. Combining it with `-ib`, `-ibf`
or `-bcl` is an error. With no explicit source, `--busco-auto-run` enables discovery
beside `-is`, followed by compleasm and then BUSCO if needed. Without a source or
auto-run the factors default to completeness 1 and duplication 0.

---

## Differences from upstream

- Java can visit tied overlap candidates in different orders between runs, even when
  only `-v` changes. Python uses input order by default. Reordering the annotation
  can still change the groups. `--fix-isoform-ties` only affects selection **within**
  groups. The optional `--stable-overlaps` policy orders candidates before
  groups form. Exact agreement on ties still needs a shared rule in Java.
- The default preserves upstream behavior for `-ib` without `%` (divide by 100),
  internal stops, empty CDS spans, and `TO_DOT` (behaves like `TO_N`).
- The mapper supports named groups and references, Java literal quoting (`\Q…\E`),
  and tested cases of `UC`, `UN`, `UL` and `CE`. Python's `re` engine limits Java
  property classes, scoped flags and complex Unicode equivalence. Tested `CE`
  ranges and negated classes preserve the spelling of captured input.
  Results can depend on the runtime Unicode tables.
- The interpreter banner, tracebacks, help formatting and some parser diagnostics
  are Python-specific. Runtime, feature progress and some equal-key log orders vary.
  Normalized log comparisons are described in [PARITY_REPORT.md](PARITY_REPORT.md).

See [upstream issues and proposed fixes](UPSTREAM_FIXES.md) for the ordering
example, ID mapping and BUSCO risks, release metadata and open questions about
reproducing the published tables.

---

## Validation

Run from the project root. The regression suite uses local fixtures and saved Java
outputs. Some tests require POSIX tools or `os.wait4` and skip where unavailable.

```bash
python -m pip install pytest
python -m pytest tests -q
```

The [test workflow](.github/workflows/tests.yml) runs this suite on Ubuntu
with Python 3.9 and 3.12 using the saved Java outputs. It does not regenerate
those files or run external analysis tools. The suite includes the
[published component checks](tests/published/README.md), which test the formula
independently of the Java release comparison.

For a fresh comparison, use Bash, a JDK 21 build of the v1.1.0 JAR with dependencies
and a new output path without spaces. The [parity report](PARITY_REPORT.md) gives
the build commands and explains the 74 cases.

```bash
python tests/parity/compare_v1_1.py --jar /path/to/abaqs-jar-with-dependencies.jar --out parity-run
```

The release matched **64 of 74** cases. All ten differences involved tied
overlaps. A separate check of 211 mapper calls matched Java on both Python
versions. See [PARITY_REPORT.md](PARITY_REPORT.md) for commands and scope.

Read `parity-run/cases.tsv`. The default returns status 1 for **any** difference.
`--allow-overlap-differences` allows `review` rows at exit and still reports them.
The current reference files are under `tests/fixtures/expected/java-d10ff7d`.
The previous snapshot is retained for historical comparisons.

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
