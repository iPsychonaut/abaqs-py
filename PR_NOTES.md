# PR notes: Phase 2–3 format, workflow, and reproducibility alignment

## Big picture for Ian

Hi Ian — the upstream ABAQS implementation has moved substantially since the early version
that `abaqs-py` originally followed. The goal of this work is a trustworthy Python
implementation of **explicit, testable current-main behavior**, so Python-centered workflows
do not silently use outdated parsing, scoring, or filtering rules. The goal is not to redefine
the ABAQS science.

The earlier branch established the verified foundation: it pinned the Java reference, updated
score-changing rules and resources, corrected CDS translation, and implemented modern
before/after filtering. Those Phase 0/1 decisions and differential results are preserved in
[PHASE0_1_NOTES.md](PHASE0_1_NOTES.md). This branch builds on that foundation with GTF and
current-main mapper compatibility, optional external-tool workflows, protein/diagnostic output,
and reproducibility/package checks.

The compatibility target remains upstream commit
[`3059a8040aebb99c9bdaa0d5f2f1353057a4301d`](https://github.com/mycocosm-lbl/abaqs/commit/3059a8040aebb99c9bdaa0d5f2f1353057a4301d).
Current usage and validation commands are in [README.md](README.md).

The evidence remains bounded: synthetic fixtures and safe command stubs establish specific
behaviors, not universal parity. Scientific workflow choices and unresolved upstream/paper
questions remain visible as follow-up work rather than being presented as settled.

## What this branch adds

### Annotation formats and types

- Parses GFF3 or GTF selected from the input basename, case-insensitively, including gzipped
  files. Non-GTF names retain the GFF3 path.
- Parses GTF `key "value"` attributes, builds gene/transcript hierarchies, handles the dotted
  transcript-ID parent fallback, generates feature IDs, and normalizes GTF `transcript` records
  to internal `mRNA` models.
- Excludes true-like GTF `pseudo` transcripts and noncoding transcripts from scoring through a
  format-aware coding predicate. GFF3 behavior is not silently subjected to the GTF pseudo rule.
- Recognizes the current-main GenBank feature-type additions. Unknown types now warn and are
  ignored in both formats rather than surviving as untyped regular records.
- Writes filtered GFF3 or GTF from `-og` using the output filename. GTF writes `transcript`
  instead of internal `mRNA` and omits metadata/FASTA output.

**Observed filtered-GTF compatibility caveat:** current-main cloning/output keeps `gene_id` on
gene and transcript rows, while lower-level rows such as CDS have `transcript_id` but no
`gene_id`. The Python output intentionally reproduces the observed pinned-Java result and the
filtered fixture is byte-identical. This may matter to downstream GTF consumers and should not
be “cleaned up” without an explicit compatibility decision.

### Current and legacy ID/domain mapping

- Changes `-mg` to the current-main default **`id:`**, using the mRNA/transcript record ID.
- Preserves legacy overrides: both `-mg proteinId` and
  `-mg 'attributes:proteinId:.*->{0}'` remain available. Existing checked-in fixtures use the
  explicit legacy override so their original contract remains reproducible.
- Updates the default domain mapper for modern `Pfam` records while retaining `HMMPfam`, allows
  non-whitespace protein IDs, and preserves case-insensitive Pfam normalization.
- Accepts Java `(?<id>...)` / `(?<domain>...)` and Python `(?P<id>...)` /
  `(?P<domain>...)` named groups in custom `-md` expressions. The conversion targets named
  groups without altering lookbehind syntax.
- Accepts both `>` and `;` protein-FASTA headers, matching the general Java FASTA reader.

### Protein identity and output

- Adds `source_id` preservation for loaded proteins so `-op` and diagnostic listings can retain
  the original FASTA ID even when a mapper produces a different scoring key.
- Writes loaded or translated proteins before filtering with `-op`, using natural ID order,
  `-fw` wrapping, and gzip output for case-insensitive final `.gz` destinations. A compute-level
  roundtrip test covers this output path.
- Uses `geneID:mRNAID` descriptions for internally translated proteins. The new GTF and modern
  default fixtures match Java protein FASTA exactly, including descriptions and stop characters.
- Keeps normal `-op` and BUSCO protein stops unchanged. All `*` characters are removed **only**
  from the temporary InterProScan input; records empty after removal are omitted there.

### External InterProScan/BUSCO workflows

- Implements `-op/--output-proteins-fasta`, `-bcl/--busco-command-line`,
  `-icl/--interpro-command-line`, and `-wd/--working-dir`; `-wd` defaults to `.`.
- Gives explicit `-id` precedence over `-icl`, and `-ib`/`-ibf` precedence over `-bcl`. The
  Python compleasm/BUSCO auto workflow remains later in the BUSCO resolution order.
- Creates `<working-dir>/interpro` and `<working-dir>/busco` as required and supports both
  `${working-dir}` and `$[working-dir]` placeholders.
- Uses POSIX `shlex` tokenization with quote/backslash handling, substitutes placeholders after
  tokenization, and executes with `shell=False`. Paths with spaces work; shell expansion,
  pipelines, and redirection are deliberately not executed.
- Runs user commands from the top-level working directory, preserving Java-compatible relative
  executable/argument resolution. Generated InterProScan and BUSCO input/output paths are absolute;
  this corrects the pinned Java BUSCO relative-path/process-directory mismatch without moving user
  paths into a tool subdirectory. Nonzero exits include captured stdout/stderr, and zero exits still
  require the expected output file.
- BUSCO summary discovery is deterministic and accepts only direct regular files with the expected
  specific summary name.

All external-command tests use **safe local stubs**. No real BUSCO or InterProScan execution,
compatibility with a particular tool release, or production cluster workflow is claimed.

### Diagnostics and two-pass behavior

- Makes `-vo DIR` functional by writing current-main-style `bins.tsv` and `computations.tsv`.
- Preserves current-main headers/formatting, including the existing `nosmalized count` label.
- **Current overwrite behavior:** both scoring passes use the same filenames, so the second,
  after-filtering pass overwrites the first. The resulting files describe the filtered proteins,
  not a two-state archive. This is documented as the current contract, not silently “fixed” in
  this branch.

### Standard-library packaging and CI configuration

- Removes the unused mandatory Biopython dependency. Core parsing, scoring, CLI, and external
  process orchestration are Python-standard-library code; optional compleasm/BUSCO/InterPro
  tools remain external environment concerns.
- Extends `.github/workflows/tests.yml` to install with `--no-deps`, run `abaqs --version`, run
  standard-library test discovery, build a wheel with `--no-deps`, and check shell syntax.
- A local wheel build, isolated installation, version invocation, and imports of the CLI,
  sequence, and external modules pass. This is not an observation of a hosted GitHub Actions
  run.

## Validation evidence

### Local validation on this branch

On this completed local branch, the following checks were run:

```bash
python -m unittest discover -s tests -v
bash -n tests/parity/*.sh
python -m pip wheel . --no-deps --wheel-dir dist
```

Observed result: **70 standard-library tests passed**. Every parity shell script passed syntax
checking. A local wheel built and installed into an isolated target, reported `ABAQS 1.0`, and
imported the new modules without third-party runtime dependencies.

The tests cover, among other cases, GTF hierarchy/output/pseudogenes, GenBank and unknown types,
current and legacy mappers, modern/custom domain patterns, semicolon FASTA, CLI forwarding,
source-ID/description output, quoted external commands and paths with spaces, failure
 diagnostics, stop-removal scope, integrated external stubs, and functional diagnostics.

### Six Phase 0/1 synthetic scenarios remain passing

The preserved [Phase 0/1 notes](PHASE0_1_NOTES.md) record six synthetic Java/Python scenarios:

1. The checked-in two-isoform before/after-filtering case.
2. Direct CDS translation with phase handling on both strands.
3. Transitively merged overlap-discovered isoforms.
4. Nonoverlapping same-gene transcripts remaining singleton groups.
5. `NaN` overlap-threshold behavior.
6. The TE matrix covering known domains, suspected-only threshold boundaries, mixed domains,
   and domain-free threshold boundaries.

Their exact metric results remain passing, with byte-identical filtered GFF3 where compared.
They remain synthetic evidence, not real-genome acceptance.

### Fresh actual-Java Phase 2 fixtures

Two new comparisons were replayed against the actual pinned Java JAR, not command stubs.

| Fixture | Metric evidence | Protein evidence | Filtered evidence |
|---|---|---|---|
| GTF with current `id:` default and first-CDS phase handling | Exact Tier 1 match for all 14 metrics in both blocks | Exact translated FASTA, including `gene:mRNA` description | Filtered GTF byte-identical, including lower-level `gene_id` omission |
| GFF3 with current `id:` and modern Pfam defaults | Exact Tier 1 match for all 14 metrics in both blocks | Exact translated FASTA | Filtered GFF3 byte-identical |

The modern-default case has two scored models: one known-TE Pfam and one unrelated Pfam. Both
blocks agree on counts and factors, including the before-filtering TE factor `0.5000` and the
after-filtering TE factor `0.0000`. This directly exercises the new defaults without a legacy
`-mg` or `-md` override.

Strict metric comparison excludes only the input-path header, whose text depends on invocation.
Protein and filtered annotation comparisons are literal byte comparisons.

### Diagnostic comparison

For the after-filtering checked-in two-isoform case:

- `bins.tsv` is byte-identical between Java and Python.
- Printed `Raw PLD factor` is exactly `0.014617932766` in both.
- The totals differ only in their last displayed decimal digit:

| Total | Java | Python |
|---|---:|---:|
| `Total diff` | 101.113688546732 | 101.113688546731 |
| `Total base` | 102.613688546732 | 102.613688546731 |

The totals therefore agree to 12 decimal places with a nominal displayed delta of `1e-12`.
This is not a claim of byte-identical floating-point accumulation. The compared diagnostics are
second-pass files because of the overwrite behavior documented above.

### Evidence boundaries

No claim is made here for:

- a hosted CI result;
- a real JGI dataset or general real-genome acceptance;
- real BUSCO, InterProScan, or compleasm execution in this Phase 2 validation;
- author/upstream resolution of the TE specification conflict;
- universal parity across all inputs, formats, scientific workflows, or future upstream commits.

## Intentional differences and review-sensitive behavior

The Phase 0/1 deviations still apply: safe missing-domain handling, corrected internal-stop
indexing, and deterministic equal-length isoform tie-breaking. See the
[historical deviations](PHASE0_1_NOTES.md#intentional-deviations-from-pinned-java) for their
scoring consequences.

Phase 2 adds these explicit workflow choices:

1. **No shell interpretation.** Quoted `shlex` tokenization and `shell=False` replace Java's
   literal-whitespace command splitting. This improves spaces/quoting behavior and avoids shell
   side effects, but shell pipelines/redirection are not supported command features.
2. **Corrected BUSCO generated paths.** User commands and arguments resolve from the top-level
   working directory, while Python uses absolute generated BUSCO input/output paths rather than
   reproducing the upstream relative-path mismatch.
3. **InterPro-only stop removal.** Normal scoring/output and BUSCO input retain stops; only the
   temporary InterPro input strips all stops, following the intended current-main workflow.
4. **Observed filtered-GTF attributes.** Lower-level `gene_id` omission is retained for pinned
   output compatibility and called out for reviewer attention.
5. **Second-pass `-vo` overwrite.** Current diagnostics represent after-filtering output only.

The Python compleasm-first auto workflow, BUSCO fallback, and ideal-value warning behavior remain
extensions/policy differences. They are not the publication's measured-BUSCO protocol.

## Remaining external Phase 3 work

These items are deliberately separate from the implemented format/workflow compatibility:

1. **Ian/upstream TE decision.** Resolve the paper's suspicious-only **>50%** masking statement
   versus current main's **0.90** default and separate no-domain **0.20** rule. The code follows
   pinned current main; no author resolution or paper-parity claim is made.
2. **Reference provenance.** Confirm whether the pinned current-main reference distribution is
   the publication's validated, non-organellar eukaryotic RefSeq-release construction. Checksum
   equality to current main does not establish that biological provenance.
3. **Real-data acceptance.** Select and run agreed JGI/other genomes and biologically complex
   GFF3/GTF cases; archive exact revisions, outputs, filtered annotations, and acceptance
   criteria. The optional JGI harness is not a completed acceptance run.
4. **Scientific compleasm/BUSCO policy.** Exercise real tools and decide lineage selection,
   genome-versus-protein workflow, failure handling, ideal-value fallback, and how alternatives
   should be labelled in scientific reports.
5. **Release/API/version review.** Review the two-result API, current defaults, output contracts,
   filtered-GTF and `-vo` limitations, version numbering, release notes, dependency metadata,
   and remaining license/package metadata before release.
6. **Extended differential matrix.** Carry forward shared-protein-ID cases, additional empty
   input/reference cases, and the optional legacy-May versus current-main comparison; these are
   not claimed by the current fixtures.

## Reviewer checklist

- [ ] Confirm current-main commit `3059a8040aebb99c9bdaa0d5f2f1353057a4301d` remains the intended
      compatibility target.
- [ ] Review GTF hierarchy generation, pseudogene exclusion, unknown-type handling, and filename
      inference on representative real annotations.
- [ ] Confirm the `id:` default is appropriate and that legacy datasets consistently use the
      documented `proteinId` override.
- [ ] Test custom Java/Python domain mappers against representative InterProScan outputs.
- [ ] Review `source_id` preservation and `gene:mRNA` translated-FASTA descriptions for downstream
      consumers.
- [ ] Decide whether observed lower-level filtered-GTF `gene_id` omission should remain a strict
      compatibility requirement.
- [ ] Review direct, no-shell external execution, placeholder substitution, corrected BUSCO paths,
      failure diagnostics, and InterPro-only stop removal.
- [ ] Decide whether `-vo` should keep second-pass overwrite behavior or gain separately named
      before/after files in a future contract.
- [ ] Run the 70-test suite, shell syntax checks, checked-in fixture comparison, and wheel checks.
- [ ] Treat actual-Java fixture parity and safe external stubs as narrow evidence, not real-tool
      or universal acceptance.
- [ ] Keep the five external Phase 3 decisions/work packages visible and separately owned.
