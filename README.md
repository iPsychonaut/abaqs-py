# ABAQS (Python)

**Accuracy-Based Annotation Quality Score** — a Python 3 port/refactor of the original
**ABAQS** tool developed for the LBL/JGI MycoCosm annotation-quality workflow.

ABAQS scores the quality of a eukaryotic genome annotation from its GFF3, assembly,
protein-domain annotations, and BUSCO completeness. It reports separate **before-filtering**
and **after-filtering** blocks, each containing seven counts, six quality factors, and one
composite score.

This branch aligns selected behavior with upstream ABAQS **current main** at commit
[`3059a8040aebb99c9bdaa0d5f2f1353057a4301d`](https://github.com/mycocosm-lbl/abaqs/commit/3059a8040aebb99c9bdaa0d5f2f1353057a4301d).
Phase 0 establishes the pinned scoring baseline, resources, output parsing, and tests;
Phase 1 adds grouped/iterative isoform handling, two-pass scoring, and filtered GFF3 output.
The repository retains **compleasm** support with automatic **BUSCO** fallback as a
Python-specific extension.

Validation is deliberately narrower than a general parity claim: on the checked-in
`two_isoforms` fixture, all reported metrics in both blocks match the pinned Java reference
exactly, and the filtered GFF3 is byte-identical (see [Validation](#validation)). This does
not establish parity for every input or current-main feature. See [PR_NOTES.md](PR_NOTES.md)
for the change inventory, intentional deviations, and remaining work.

## Relationship to the original ABAQS

The original ABAQS implementation is maintained at
[mycocosm-lbl/abaqs](https://github.com/mycocosm-lbl/abaqs). The original ABAQS software
and scoring methodology were developed by the original LBL/JGI MycoCosm authors. This
repository is a Python port/refactor intended to reproduce selected, explicitly identified
behavior and make the tool easier to install, test, and integrate into Python-centered
annotation workflows.

This repository is not an official LBL/JGI, Lawrence Berkeley National Laboratory,
University of California, U.S. Department of Energy, or MycoCosm release. Those names
are used only to identify the provenance of the original ABAQS tool and should not be
interpreted as endorsement of this Python port.

## Table of Contents

1. [Relationship to the original ABAQS](#relationship-to-the-original-abaqs)
2. [Installation](#installation)
3. [Usage](#usage)
4. [Input requirements and current-main scope](#input-requirements-and-current-main-scope)
5. [Interpreting the results](#interpreting-the-results)
6. [BUSCO completeness: compleasm by default, BUSCO as backup](#busco-completeness-compleasm-by-default-busco-as-backup)
7. [Validation](#validation)
8. [Optional integration test data](#optional-integration-test-data)
9. [Attribution and license](#attribution-and-license)

---

## Installation

ABAQS itself is pure-Python (stdlib + biopython). The optional BUSCO-completeness step uses
**compleasm** (which needs **miniprot**); BUSCO can be used as a fallback. The reproducible
path is a conda/mamba environment:

```bash
# 1. Environment with the native tools ABAQS shells out to
mamba create -n abaqs -c conda-forge -c bioconda python=3.12 miniprot biopython pandas pip
conda activate abaqs

# 2. ABAQS itself
pip install git+https://github.com/iPsychonaut/abaqs-py.git

# 3. compleasm — installed as its self-contained script.
#    (It is not on PyPI, and the bioconda recipe's sepp/pasta/dendropy pins do not solve;
#     compleasm's only real runtime dependency is miniprot, already installed above.)
curl -fsSL https://raw.githubusercontent.com/huangnengCSU/compleasm/v0.2.6/compleasm.py \
     -o "$CONDA_PREFIX/bin/compleasm" && chmod +x "$CONDA_PREFIX/bin/compleasm"

# 4. (optional) BUSCO as a fallback completeness engine
# mamba install -n abaqs -c conda-forge -c bioconda busco
```

> The `pip install` requires the corrected `build-backend` in this repo
> (`setuptools.build_meta`). Installing an older revision will fail with
> `Cannot import 'setuptools.backends.legacy'`.

A one-shot setup script that also builds the pinned Java reference and the differential-test
harness lives in [`tests/parity/setup_env.sh`](tests/parity/setup_env.sh). That setup script
installs system packages and external tools; it is not needed for the standard-library unit
tests or the checked-in fixture comparison below.

---

## Usage

```bash
abaqs -ig annotation.gff3.gz \
      -is assembly.fasta.gz \
      -id domains_IPR.tab.gz \
      -o results.tsv \
      -og filtered.gff3.gz
```

Only `-ig` (GFF3) is strictly required by the argument parser. Scoring additionally requires
either `-is` or an input GFF3 with an embedded `##FASTA` section. If proteins are not supplied
(`-ip`), they are translated from eligible gene→mRNA→CDS models. If a domains table is not
supplied (`-id`), ABAQS warns and uses an empty domain mapping; the masking-based no-domain
TE rule still applies.

BUSCO/compleasm auto-discovery and auto-run are enabled by default when neither `-ib` nor
`-ibf` is supplied. Use `--no-busco-auto-run` for a fixed-input run that must not invoke
external completeness tools. Run `abaqs --help` for the implemented flag list.

This is **not yet a drop-in replacement for every current-main Java option**. In particular,
GTF input/output, the current-main `id:` mapper/default, `-op`, `-bcl`, `-icl`, and `-wd` are
not implemented in this Phase 0/1 branch. The Python `-mg` default remains the legacy
`proteinId` attribute.

### Output

The results file or standard output contains two labeled blocks: `before filtering` and
`ABAQS after filtering`. Each block reports these 14 metrics in order:

```text
Total records
Total genes
Total scaffolds
Total proteins
Total proteins with domains
Total unique domains
Protein lengths distribution factor
Incomplete genes factor
Transposable elements factor
Isoforms count
Isoforms factor
BUSCO duplicated factor
BUSCO complete factor
ABAQS score
```

The corrected label `Protein lengths distribution factor` follows current main. The comparison
tools also accept the legacy misspelling `distrbution` when reading old one-block reports.

After the first pass, ABAQS removes detected transposable-element models and non-longest
members of isoform groups, then recomputes the annotation-derived metrics. BUSCO/compleasm
data are resolved once and reused, so the BUSCO complete and duplicated factors remain fixed
between the two blocks.

`-og/--output-gff` now writes the **post-filtering GFF3**, not an unfiltered copy of the
input. Removed mRNA subtrees and empty parent gene/mRNA records are pruned; surviving records
retain their attributes and hierarchy. Scaffolds are limited to those referenced by surviving
records, with a `##FASTA` section emitted when scaffolds remain. GTF output is not supported.

---

## Input requirements and current-main scope

Basic ABAQS scoring is designed around four major inputs:

1. **Assembly FASTA (`-is`)**
   - Required unless the GFF3 embeds a `##FASTA` section.
   - The assembly FASTA should generally be soft-masked with a repeat-masking program.
   - Low-complexity repeats are ideally ignored during repeat masking, for example, by
     running RepeatMasker with `-nolow` when appropriate.
   - Every scaffold referenced by a regular GFF3 record must be present; missing references
     fail before scoring rather than silently dropping proteins.

2. **Gene models in GFF3 format (`-ig`)**
   - This is the only strictly required CLI input.
   - This branch parses GFF3, not GTF.
   - The Python default extracts protein identifiers from the `proteinId` attribute. Use
     `-mg 'attributes:proteinId:.*->{0}'` for the explicit Java-style mapper form used by the
     reproducible fixture. Current-main `id:` mapping and its default are not yet supported.
   - Only coding gene→mRNA→CDS models are scored. Explicit `start_codon` and `stop_codon`
     features are recognized during incomplete-gene assessment.

3. **BUSCO or compleasm completeness data (`-ib` or `-ibf`)**
   - BUSCO data can be supplied directly as a summary string with `-ib`.
   - A BUSCO `short_summary*.txt` or compleasm `summary.txt` file can be supplied with
     `-ibf`.
   - `abaqs-py` can also discover or run compleasm/BUSCO automatically when assembly
     inputs and lineage settings are available.
   - This automatic workflow is a Python extension, not evidence of equivalence to the
     paper's BUSCO protocol or current-main external-command options.

4. **Protein-domain data (`-id`)**
   - Domain data are used for the transposable-element and domain-loading components.
   - The retained legacy default mapper expects tab-separated records whose source contains
     `HMMPfam`. If using InterProScan TSV output where the source field contains `Pfam`, use
     an appropriate `-md` mapper.
   - A missing domain file is handled as an empty mapping with a warning. This intentionally
     avoids pinned Java's no-domain null-pointer failure; it does not turn off no-domain TE
     detection through CDS masking.

Optional protein FASTA input can be supplied with `-ip`; both `>` and `;` record headers are
accepted, matching Java. If proteins are not supplied, `abaqs-py` translates proteins from CDS
features when possible, applying the phase of the transcriptionally first CDS on either strand.

The Phase 0/1 target is the pinned current-main scoring and GFF3 filtering behavior described
above. Broader parser, mapper, external-command, and output-option compatibility remains
Phase 2 work; broader real-data validation and specification reconciliation remain Phase 3
work.

---

## Interpreting the results

Each before/after block reports seven counts, six factors, and the final score.

| Output row | Meaning |
|---|---|
| `Total records` | Number of top-level parsed records after hierarchy construction, including retained metadata/FASTA markers; this is not a count of every GFF3 feature line. |
| `Total genes` | Count of top-level regular records. It is not restricted to single-isoform protein-coding genes. |
| `Total scaffolds` | Number of sequence records available for that filtering state. |
| `Total proteins` | Number of scored coding mRNA records; multiple isoforms can make this exceed the gene count before filtering. |
| `Total proteins with domains` | Number of scored records with at least one mapped domain. Very low values may indicate incomplete domain annotation or a domain-file parsing issue. |
| `Total unique domains` | Number of unique domain identifiers associated with scored records. |
| `Protein lengths distribution factor` | Protein-length distribution factor. Values closer to 1 are better; low values reduce the final ABAQS score. Detected TE proteins are excluded from this distribution. |
| `Incomplete genes factor` | One minus the proportion with missing starts/stops or internal stops. Protein case and explicit start/stop-codon features are handled. |
| `Transposable elements factor` | Proportion of scored models classified as TE-associated. Known TE domains are sufficient; suspected-only and no-domain masking rules also apply. Lower is better. |
| `Isoforms count` | Number of grouped/iteratively detected isoform groups represented by their retained longest model. |
| `Isoforms factor` | `Isoforms count / Total proteins` for the filtering state. Lower is better. |
| `BUSCO duplicated factor` | BUSCO-derived duplication transformed as `D/(1+D)`. |
| `BUSCO complete factor` | BUSCO- or compleasm-derived completeness estimate. |
| `ABAQS score` | Final composite ABAQS score on a 0–1 scale. |

---

## BUSCO completeness: compleasm by default, BUSCO as backup

ABAQS resolves the BUSCO `complete`/`duplicated` factors in this order; the first that
succeeds wins:

1. **`-ib "C:..%[S:..%,D:..%],...,n:758"`** — an explicit BUSCO summary string.
2. **`-ibf summary.txt`** — an explicit compleasm `summary.txt` or BUSCO `short_summary*.txt`
   (format auto-detected).
3. **Auto-discovery** next to `--input-scaffolds-fasta` (EGAP layout):
   `<basename>_<lineage>_compleasm/summary.txt`, then
   `<basename>_<lineage>_busco/short_summary*.txt`.
4. **Auto-run** (default): run **compleasm** on the assembly; **if that fails, run BUSCO**.
5. If nothing yields data, ABAQS warns and assumes `complete=1.0, duplicated=0.0`.

So out of the box ABAQS **runs compleasm by default and falls back to BUSCO**. Relevant flags:

| Flag | Default | Meaning |
|---|---|---|
| `--busco-lineage` | `eukaryota_odb10` | Lineage to discover/run (e.g. `fungi_odb10`) |
| `--busco-threads` | `4` | Threads passed to compleasm/BUSCO |
| `--no-busco-auto-run` | (off) | Disable discovery + auto-run; use only `-ib`/`-ibf` |
| `-ib` / `-ibf` | — | Provide BUSCO data directly (skips running anything) |

The ideal-value fallback can overestimate completeness and should not be presented as a
measured BUSCO result. Use explicit, fixed data for reproducible comparisons.

---

## Validation

### Reproducible `two_isoforms` fixture

The self-contained fixture in
[`tests/fixtures/two_isoforms/`](tests/fixtures/two_isoforms) compares this branch with
upstream Java commit `3059a8040aebb99c9bdaa0d5f2f1353057a4301d`. Its manifest records the
upstream revision, mapper, expected files, reference-distribution checksum, and OpenJDK
21.0.13 runtime. The input contains one gene with two isoforms and an explicit fixed BUSCO
summary; `domains.tsv` is intentionally empty so the pinned Java implementation can run
without its missing-domain-file failure.

All **14 metrics in each block** match Java exactly under the comparator's strict Tier 1 mode:

| Metric | Before filtering | After filtering |
|---|---:|---:|
| Total records | 3 | 3 |
| Total genes | 1 | 1 |
| Total scaffolds | 1 | 1 |
| Total proteins | 2 | 1 |
| Total proteins with domains | 0 | 0 |
| Total unique domains | 0 | 0 |
| Protein lengths distribution factor | 0.0073 | 0.0146 |
| Incomplete genes factor | 1.0000 | 1.0000 |
| Transposable elements factor | 0.0000 | 0.0000 |
| Isoforms count | 1 | 0 |
| Isoforms factor | 0.5000 | 0.0000 |
| BUSCO duplicated factor | 0.2000 | 0.2000 |
| BUSCO complete factor | 0.7500 | 0.7500 |
| ABAQS score | 0.0580 | 0.0987 |

The filtered GFF3 also matches the Java-generated expectation byte-for-byte. Strict metric
comparison does not compare the `ABAQS from input` header's path text, which naturally varies
with the invocation path.

This is reproducible evidence for a small synthetic GFF3 fixture, **not** a claim of exact
parity across real genomes, all current-main options, or the publication's complete method.
The previous unpinned, legacy single-block *Alternaria* result table is therefore not used as
validation evidence for this branch.

### Run the local checks

From the repository root:

```bash
python -m unittest discover -s tests -v
bash -n tests/parity/*.sh

fixture=tests/fixtures/two_isoforms
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
busco="$(cat "$fixture/busco.txt")"

python -m abaqs \
  -ig "$fixture/input.gff3" \
  -is "$fixture/assembly.fasta" \
  -ip "$fixture/proteins.fasta" \
  -id "$fixture/domains.tsv" \
  -mg 'attributes:proteinId:.*->{0}' \
  -ib "$busco" \
  --no-busco-auto-run \
  -o "$work/results.tsv" \
  -og "$work/filtered.gff3"

python tests/parity/compare_abaqs.py \
  --genome two_isoforms \
  --java "$fixture/expected-main.tsv" \
  --python "$work/results.tsv" \
  --java-rev 3059a8040aebb99c9bdaa0d5f2f1353057a4301d \
  --python-rev "$(git rev-parse HEAD)" \
  --strict \
  --report "$work/report.tsv"

diff -u "$fixture/expected-filtered.gff3" "$work/filtered.gff3"
```

At final documentation verification, the standard-library discovery command ran **35 tests,
all passing**, and every `tests/parity/*.sh` file passed `bash -n`. The fixture strict
comparison and filtered-GFF3 `diff` also passed. Shell syntax checks do not execute the
external Java/JGI/compleasm integration workflows.

For a fresh Java differential run, first use `tests/parity/setup_env.sh` to build the pinned
reference, then run the Java equivalent of the fixture command without
`--no-busco-auto-run`. Keep `-id "$fixture/domains.tsv"` for Java. The two-way and three-way
comparators understand current two-block output, compare `Isoforms count`, normalize grouped
integer formatting, and retain legacy one-block/label parsing for older reports.

### Optional JGI/compleasm integration

The larger differential harness remains available for integration testing:

```bash
bash tests/parity/setup_env.sh
RAW_DIR=/path/to/jgi/files bash tests/parity/run_all_tests.sh
```

This requires external downloads and tools. No new full-genome or compleasm integration result
is claimed by this documentation update.

---

## Optional integration test data

The optional integration scripts can use the public JGI MycoCosm genome
**_Alternaria alternata_ MPI-PUGE-AT-0064 v1.0** (portal **`Altalt1`**, project AP-1103619).
The files are **not redistributed here** (JGI data requires a free account and is subject to
the JGI Data Use Policy) — download them from the MycoCosm `Altalt1` portal:

| File | MycoCosm location | Role |
|---|---|---|
| `Altalt1_GeneCatalog_20170627.gff3.gz` | Annotation ▸ Filtered Models (best) ▸ Genes | GFF3 (`-ig`) |
| `Altalt1_AssemblyScaffolds_Repeatmasked.fasta.gz` | Assembly ▸ Genome Assembly (masked) | soft-masked scaffolds (`-is`) |
| `Altalt1_GeneCatalog_proteins_20170627_IPR.tab.gz` | Annotation ▸ Filtered Models (best) ▸ Functional Annotations ▸ InterPro | Pfam/InterPro domains (`-id`) |
| `Altalt1_GeneCatalog_proteins_20170627.aa.fasta.gz` *(optional)* | Annotation ▸ Filtered Models (best) ▸ Proteins | pre-translated proteins (`-ip`) |

Keep all inputs from the same **Filtered Models (best)** set so protein IDs line up across the
GFF3 and the domain table. These external data are not needed for the checked-in fixture or
standard-library test suite.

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
- differential and fixture-based tests against identified Java implementations,
- compleasm support,
- BUSCO fallback/discovery logic,
- repository-specific test harnesses and documentation.

This repository is not an official LBL/JGI, Lawrence Berkeley National Laboratory,
University of California, U.S. Department of Energy, or MycoCosm release. Those names
may not be used to endorse or promote this project without specific prior written
permission.
