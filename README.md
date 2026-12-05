# ABAQS (Python)

**Accuracy-Based Annotation Quality Score** — a Python 3 port/refactor of the original
**ABAQS** tool developed for the LBL/JGI MycoCosm annotation-quality workflow.

ABAQS scores the quality of a eukaryotic genome annotation from its GFF3 or GTF, assembly,
protein-domain annotations, and BUSCO completeness. It reports separate **before-filtering**
and **after-filtering** blocks, each containing seven counts, six quality factors, and one
composite score.

The compatibility target is upstream ABAQS current main at commit
[`3059a8040aebb99c9bdaa0d5f2f1353057a4301d`](https://github.com/mycocosm-lbl/abaqs/commit/3059a8040aebb99c9bdaa0d5f2f1353057a4301d).
Phases 0/1 established the pinned scoring baseline, biological resources, corrected CDS
translation, grouped/iterative isoform handling, two-pass scoring, and filtered GFF3 output.
The current Phase 2–3 work adds GTF and current-main mapper compatibility, optional external
InterProScan/BUSCO execution, protein and diagnostic outputs, and reproducibility/package
checks. The repository also retains **compleasm** support with automatic **BUSCO** fallback as
a Python-specific extension.

Validation is deliberately narrower than universal parity: 70 standard-library tests pass;
the six prior Phase 0/1 synthetic scenarios remain passing; and fresh pinned-Java comparisons
for GTF and current `id:`/modern-Pfam defaults show exact metric, protein, and filtered-output
agreement. External BUSCO/InterPro execution is tested with safe local stubs, not the real
scientific tools. See [PR_NOTES.md](PR_NOTES.md) for the current Phase 2–3 review and
[PHASE0_1_NOTES.md](PHASE0_1_NOTES.md) for the preserved scoring/filtering foundation.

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
4. [Input requirements and current-main compatibility](#input-requirements-and-current-main-compatibility)
5. [External commands and diagnostic outputs](#external-commands-and-diagnostic-outputs)
6. [Interpreting the results](#interpreting-the-results)
7. [BUSCO completeness: compleasm by default, BUSCO as backup](#busco-completeness-compleasm-by-default-busco-as-backup)
8. [Validation](#validation)
9. [Optional integration test data](#optional-integration-test-data)
10. [Attribution and license](#attribution-and-license)

---

## Installation

ABAQS core scoring, parsing, and command-line code use only the **Python standard library**;
Biopython is not required. Python 3.9 or newer is supported by the package metadata. The
optional compleasm workflow uses external **miniprot** and the compleasm script's runtime
requirements, including pandas. BUSCO can be used as a fallback. One reproducible environment
setup is:

```bash
# 1. Native tools and the runtime used by the optional compleasm script
mamba create -n abaqs -c conda-forge -c bioconda python=3.12 miniprot pandas pip
conda activate abaqs

# 2. ABAQS itself (no third-party Python runtime dependencies)
pip install git+https://github.com/iPsychonaut/abaqs-py.git

# 3. compleasm — installed as its self-contained script.
#    (It is not on PyPI, and the bioconda recipe's sepp/pasta/dendropy pins do not solve;
#     compleasm's only real native runtime dependency is miniprot, already installed above.)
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

GFF3 or GTF input is inferred from the input basename, case-insensitively; gzip is supported.
Filtered output is selected independently from the `-og` filename:

```bash
# GFF3 input and filtered GFF3 output
abaqs -ig annotation.gff3.gz \
      -is assembly.fasta.gz \
      -id domains_IPR.tab.gz \
      -o results.tsv \
      -og filtered.gff3.gz \
      -op proteins.fasta

# GTF input and filtered GTF output
abaqs -ig annotation.gtf.gz \
      -is assembly.fasta.gz \
      -id domains_Pfam.tsv \
      -o results.tsv \
      -og filtered.gtf.gz
```

Only `-ig` is strictly required by the argument parser. Scoring additionally requires either
`-is` or an input annotation with an embedded `##FASTA` section. If proteins are not supplied
(`-ip`), they are translated from eligible gene→mRNA/transcript→CDS models. If a domains table
is not supplied (`-id`), `-icl` can run InterProScan; without either, ABAQS warns and uses an
empty domain mapping. The masking-based no-domain TE rule still applies.

The `-mg` default is now current-main **`id:`**, which uses the mRNA/transcript record ID.
Legacy JGI inputs that key proteins and domains by a `proteinId` attribute must explicitly use:

```bash
-mg 'attributes:proteinId:.*->{0}'
```

The bare convenience form `-mg proteinId` is also supported. The default domain mapper accepts
modern `Pfam` and legacy `HMMPfam` records with non-whitespace protein IDs. Custom `-md`
patterns accept either Java named groups (`(?<id>...)`, `(?<domain>...)`) or Python named groups
(`(?P<id>...)`, `(?P<domain>...)`).

BUSCO resolution is explicit-string/file first, then optional `-bcl`, then the Python
compleasm/BUSCO auto workflow. Use `--no-busco-auto-run` for a fixed-input run that must not
invoke compleasm or its BUSCO fallback. Run `abaqs --help` for the complete implemented flags.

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

`-og/--output-gff` writes the **post-filtering annotation**, not an unfiltered copy of the
input. Removed mRNA/transcript subtrees and empty parents are pruned; surviving records retain
their hierarchy. GFF3 output limits scaffolds to surviving references and emits a `##FASTA`
section when scaffolds remain. GTF output omits metadata/FASTA sections and writes `mRNA` back
as `transcript`.

Current-main filtered-GTF behavior is preserved: gene and transcript rows carry `gene_id`, but
lower-level rows such as CDS currently carry `transcript_id` without `gene_id` after cloning.
The pinned Java/Python filtered-GTF fixture is byte-identical with this behavior. It is an
observed compatibility behavior, not a claim that this is ideal for every downstream GTF reader.

---

## Input requirements and current-main compatibility

Basic ABAQS scoring is designed around four major inputs:

1. **Assembly FASTA (`-is`)**
   - Required unless the input annotation embeds a `##FASTA` section.
   - The assembly FASTA should generally be soft-masked with a repeat-masking program.
   - Low-complexity repeats are ideally ignored during repeat masking, for example, by
     running RepeatMasker with `-nolow` when appropriate.
   - Every scaffold referenced by a regular record must be present; missing references fail
     before scoring rather than silently dropping proteins.

2. **Gene models in GFF3 or GTF (`-ig`)**
   - Format is inferred from the basename, including names such as `.gtf.gz`; GFF3 remains the
     default for non-GTF names.
   - GTF attributes, gene/transcript hierarchy, dotted transcript parent fallback, generated
     feature IDs, and `transcript`→internal-`mRNA` normalization are implemented.
   - GTF transcripts marked with a true-like `pseudo` attribute are excluded from coding-model
     scoring, as are transcripts without CDS features. This exclusion is format-specific.
   - Current-main GenBank feature types are recognized. Unknown feature types produce a warning
     and are ignored rather than retained as untyped scoring records.
   - The default protein-ID mapper is `id:`. Use the explicit legacy `proteinId` override above
     for older JGI fixtures and datasets.
   - Explicit `start_codon` and `stop_codon` features are recognized during incomplete-gene
     assessment.

3. **BUSCO or compleasm completeness data (`-ib`, `-ibf`, or `-bcl`)**
   - Supply a BUSCO summary string with `-ib`, or a BUSCO `short_summary*.txt` / compleasm
     `summary.txt` with `-ibf`.
   - If neither is present, `-bcl` runs the supplied external BUSCO command on proteins.
   - Otherwise the Python-specific compleasm/BUSCO discovery and auto-run workflow may be used.
   - These alternative workflows are not evidence of equivalence to the paper's BUSCO protocol.

4. **Protein-domain data (`-id` or `-icl`)**
   - `-id` takes precedence over `-icl` when both are supplied.
   - The default mapper handles modern `Pfam` and legacy `HMMPfam` tabular records, including
     non-whitespace IDs such as `jgi|...`; domain IDs are normalized for case-insensitive use.
   - Custom `-md` expressions accept Java and Python named-group syntax.
   - With no `-id`, `-icl` runs InterProScan and parses its generated Pfam TSV. Without either,
     the empty-domain warning path remains safe and no-domain CDS masking still applies.

Optional protein FASTA input (`-ip`) accepts both `>` and `;` record headers. Original source
IDs and descriptions are retained for downstream protein output. Internally translated records
use `geneID:mRNAID` as their descriptions.

The remaining Phase 3 questions are external acceptance and policy work, not hidden claims in
this document: real-data acceptance, real BUSCO/InterPro runs, the publication/current-code TE
threshold decision, reference provenance, scientific compleasm/BUSCO policy, and release/API
versioning.

---

## External commands and diagnostic outputs

### Protein output (`-op`)

`-op/--output-proteins-fasta` writes loaded or internally translated proteins before filtering,
with natural ID sorting and `-fw` line wrapping. A final `.gz` suffix produces gzip-compressed
output. Loaded proteins retain their original source IDs/descriptions; translated proteins use
descriptions such as `gene1:transcript1`. Normal protein output and BUSCO input retain stop
characters. Only the temporary InterProScan input has **all** `*` characters removed; records
empty after that removal are omitted.

### External tools (`-icl`, `-bcl`, `-wd`)

- `-wd/--working-dir` defaults to `.` and holds `interpro/` and/or `busco/` subdirectories.
- User commands execute from that top-level working directory, preserving Java-compatible
  relative executable and argument resolution. `${working-dir}` and `$[working-dir]` placeholders
  denote the relevant tool subdirectory.
- Command strings use POSIX `shlex` tokenization, so quotes, backslash escapes, and paths with
  spaces are honored. Commands run directly with `shell=False`: shell expansion, pipelines, and
  redirection are deliberately not interpreted.
- InterProScan receives appended `--applications Pfam --formats TSV` arguments and absolute
  input/output paths in `interpro/`.
- BUSCO receives appended `--mode prot --in <absolute-proteins-path> --out <absolute-output-path>
  --force`. Absolute generated paths correct the pinned Java relative-path/process-directory
  mismatch without changing where the user's own paths resolve.
- Nonzero exits include captured stdout/stderr; successful commands must still produce their
  expected output files. BUSCO summary selection is deterministic.

These paths are exercised with local test stubs. No real InterProScan or BUSCO execution is
claimed by the current validation.

### Diagnostics (`-vo`)

`-vo DIR` now writes `bins.tsv` and `computations.tsv`. The current two-pass implementation uses
the same filenames for both passes, so the **after-filtering second pass overwrites the first**.
The files therefore describe the filtered proteins, not both states side by side. This matches
the currently compared Java output but is a limitation to consider before changing the contract.

---

## Interpreting the results

Each before/after block reports seven counts, six factors, and the final score.

| Output row | Meaning |
|---|---|
| `Total records` | Number of top-level parsed records after hierarchy construction, including retained metadata/FASTA markers; this is not a count of every annotation feature line. |
| `Total genes` | Count of top-level regular records. It is not restricted to single-isoform protein-coding genes. |
| `Total scaffolds` | Number of sequence records available for that filtering state. |
| `Total proteins` | Number of scored coding mRNA/transcript records; multiple isoforms can make this exceed the gene count before filtering. |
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

ABAQS resolves BUSCO data in this order; the first available source wins:

1. **`-ib "C:..%[S:..%,D:..%],...,n:758"`** — an explicit BUSCO summary string.
2. **`-ibf summary.txt`** — an explicit compleasm `summary.txt` or BUSCO `short_summary*.txt`.
3. **`-bcl COMMAND`** — an explicit external BUSCO command, using the proteins and `-wd` layout
   described above.
4. **Auto-discovery** next to `--input-scaffolds-fasta` (EGAP layout):
   `<basename>_<lineage>_compleasm/summary.txt`, then
   `<basename>_<lineage>_busco/short_summary*.txt`.
5. **Auto-run** (default): run **compleasm** on the assembly; **if that fails, run BUSCO**.
6. If nothing yields data, ABAQS warns and assumes `complete=1.0, duplicated=0.0`.

Relevant Python auto-workflow flags:

| Flag | Default | Meaning |
|---|---|---|
| `--busco-lineage` | `eukaryota_odb10` | Lineage to discover/run (e.g. `fungi_odb10`) |
| `--busco-threads` | `4` | Threads passed to compleasm/BUSCO |
| `--no-busco-auto-run` | (off) | Disable discovery + auto-run; does not disable explicit `-bcl` |
| `-ib` / `-ibf` / `-bcl` | — | Provide or explicitly generate BUSCO data before auto-run |

The ideal-value fallback can overestimate completeness and should not be presented as a
measured BUSCO result. Use explicit, fixed data for reproducible comparisons. The preferred
scientific compleasm/BUSCO policy remains a Phase 3 acceptance question.

---

## Validation

### Checked-in `two_isoforms` fixture

The self-contained fixture in
[`tests/fixtures/two_isoforms/`](tests/fixtures/two_isoforms) compares against upstream Java
commit `3059a8040aebb99c9bdaa0d5f2f1353057a4301d`. Its manifest records the upstream revision,
legacy mapper override, expected files, reference-distribution checksum, and OpenJDK runtime.
The input contains one gene with two isoforms and a fixed BUSCO summary; `domains.tsv` is empty
so pinned Java avoids its missing-domain-file null-pointer failure.

All **14 metrics in each block** match Java exactly under strict Tier 1 comparison:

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
comparison does not compare the `ABAQS from input` header's path text, which varies with the
invocation path.

### Phase 2–3 differential and diagnostic evidence

Fresh runs against the actual pinned Java implementation add two format/workflow fixtures:

- **GTF/current `id:` default:** exact agreement for every metric in both result blocks, exact
  translated protein FASTA, and byte-identical filtered GTF. This fixture also records the
  lower-level `gene_id` omission described above.
- **Current `id:` plus modern Pfam defaults:** exact agreement for every metric in both blocks,
  exact protein FASTA, and byte-identical filtered GFF3. The two-model fixture exercises a
  known-TE domain and an unrelated domain without legacy mapper overrides.

The six prior Phase 0/1 synthetic Java/Python scenarios remain passing: the base two-isoform
case, both-strand CDS phase translation, transitive overlap grouping, nonoverlapping same-gene
transcripts, `NaN` overlap-threshold behavior, and the TE rule matrix. Their historical evidence
and intentional scoring deviations are preserved in
[PHASE0_1_NOTES.md](PHASE0_1_NOTES.md).

For the after-filtering `two_isoforms` diagnostics, Java and Python `bins.tsv` are exact. The
printed raw PLD factor is exactly `0.014617932766` in both. `Total diff` and `Total base` agree
to 12 decimal places and differ only in the final displayed digit (a nominal displayed delta of
`1e-12`); they are not claimed to be byte-identical floating-point accumulations.

A local wheel build, isolated installation, `ABAQS 1.0` version invocation, and imports of the
CLI, sequence, and external-tool modules also pass without third-party runtime dependencies.
The GitHub Actions configuration installs the package with `--no-deps`, checks `abaqs --version`,
runs test discovery, builds a wheel with `--no-deps`, and checks shell syntax. No hosted CI result
is claimed here.

These remain narrow, reproducible synthetic checks—not universal parity across genomes,
annotation flavors, external-tool versions, or the publication's complete scientific protocol.
No real JGI dataset, real BUSCO/InterPro execution, or author resolution of the TE threshold is
claimed.

### Run the local checks

From the repository root:

```bash
python -m unittest discover -s tests -v
bash -n tests/parity/*.sh

# Build an uninstalled wheel using the same no-dependency policy as CI
python -m pip wheel . --no-deps --wheel-dir dist

# Checked-in fixture regression; legacy mapper remains explicit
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

At final documentation verification, standard-library discovery ran **70 tests, all passing**,
and every `tests/parity/*.sh` file passed `bash -n`. Shell syntax checks and wheel builds do not
execute the external Java/JGI/compleasm/BUSCO/InterPro scientific workflows.

### Optional JGI/compleasm integration

The larger differential harness remains available for future acceptance testing:

```bash
bash tests/parity/setup_env.sh
RAW_DIR=/path/to/jgi/files bash tests/parity/run_all_tests.sh
```

This requires external downloads and tools. No new full-genome, real-compleasm, real-BUSCO, or
real-InterPro result is claimed by this documentation update.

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
annotation and domain table. Legacy `proteinId` datasets require the explicit `-mg` override.
These external data are not needed for the checked-in fixture or standard-library test suite.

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

- a standard-library Python 3 implementation,
- Python packaging and wheel checks,
- differential and fixture-based tests against identified Java implementations,
- compleasm support,
- BUSCO fallback/discovery logic,
- repository-specific test harnesses and documentation.

This repository is not an official LBL/JGI, Lawrence Berkeley National Laboratory,
University of California, U.S. Department of Energy, or MycoCosm release. Those names
may not be used to endorse or promote this project without specific prior written
permission.
