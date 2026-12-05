# PR notes: Phase 0/1 current-main alignment

## Summary

This branch aligns the Python port with a defined subset of upstream ABAQS current main at
[`3059a8040aebb99c9bdaa0d5f2f1353057a4301d`](https://github.com/mycocosm-lbl/abaqs/commit/3059a8040aebb99c9bdaa0d5f2f1353057a4301d).
The Python base was `229dcc78c010c14ab5c7c6f2eb1c5686d8f97931` when this branch was prepared.

- **Phase 0:** pin the Java target, update scoring resources/defaults and numerical behavior,
  correct the output metric label, make the differential harness two-block aware, and add
  self-contained tests and CI.
- **Phase 1:** implement grouped/iterative isoform detection, before/after filtering scores,
  and post-filtering GFF3 output.
- **Not claimed:** general exact parity, complete current-main CLI compatibility, GTF support,
  or exact reproduction of every publication protocol/result.

The existing compleasm-first workflow and BUSCO fallback remain Python-specific extensions;
they are not represented as upstream current-main features.

Requested reviewer: **Ian M. B. (`@iPsychonaut`)**.

## Files and behavior changes

| Area | Files | Current behavior |
|---|---|---|
| CLI | `abaqs/cli.py` | `-og` writes filtered GFF3 rather than reprinting parsed input. Help reflects filtered output, active no-domain detection, and the `0.90` suspected-only cutoff. |
| Scoring/API | `abaqs/scoring.py` | `compute_abaqs(...)` returns `ABAQSRunResult` with `before_filtering`, `after_filtering`, and `filtered_gff3`. Each `ABAQSResult` also carries `isoforms_count`. This replaces the former single-result API contract. |
| Two-pass pipeline | `abaqs/scoring.py` | Scores the original annotation, removes detected TE and non-longest isoform mRNAs, rebuilds gene records, and scores the filtered annotation. BUSCO data are computed/loaded once and reused. |
| Output contract | `abaqs/scoring.py` | Prints two 14-metric blocks, including `Isoforms count`, and uses the corrected `Protein lengths distribution factor` spelling. |
| BUSCO score | `abaqs/scoring.py` | Applies current-main/published `D/(1+D)` to the duplicated proportion during scoring; raw parsed BUSCO data remain reusable. For the fixture, raw `D=0.25` becomes `0.20`. |
| TE behavior | `abaqs/scoring.py`, `abaqs/data/transposable-elements-pfams.txt` | Activates no-domain CDS masking, uses the current-main `0.90` suspected-only default, excludes mixed suspected/other-domain models from the suspected-only branch, and adds `PF13391`. Missing domain input remains safe (see intentional deviations). |
| Reference resource | `abaqs/data/reference-proteins-length-distribution.tsv.gz` | Replaces the stale distribution with the pinned current-main resource; the expected compressed SHA-256 is `4f0d3b32c541aef48b5ac1fd70bd465479cde4efa40db6393d6e2a11705f9589`. |
| Translation | `abaqs/sequence.py`, `abaqs/scoring.py` | Applies the transcriptionally first CDS phase on both strands, translates only eligible coding mRNAs, rejects missing scaffolds clearly, and skips empty translations with a warning. |
| Incomplete genes | `abaqs/scoring.py`, `abaqs/sequence.py` | Handles case-insensitive proteins and explicit start/stop-codon features. Internal stops are actually inspected rather than copying the upstream indexing bug. |
| Filtering/sequence model | `abaqs/sequence.py` | Adds deep, non-mutating mRNA-subtree removal, empty-parent pruning, referenced-scaffold pruning, and `##FASTA` marker handling for filtered output. |
| Isoforms | `abaqs/isoforms.py`, `abaqs/scoring.py` | Seeds one singleton per scored mRNA of a multi-mRNA gene, merges singleton/groups only through qualifying overlap mappings, retains the longest protein in merged groups, and computes `Isoforms count / Total proteins`. Equal-length retention is deterministic (see deviations). |
| Input validation | `abaqs/scoring.py` | Validates all regular-record scaffold references before scoring rather than silently losing models. |
| Fixture tests | `tests/fixtures/two_isoforms/`, `tests/test_scoring_modern.py` | Checks both result blocks, the corrected label, `D/(1+D)`, isoform removal, missing-scaffold failure, and byte-exact filtered GFF3 against pinned Java expectations. |
| Unit tests | `tests/test_isoforms.py`, `tests/test_sequence_modern.py`, `tests/test_scoring_modern.py`, `tests/test_protein_fasta_headers.py` | Covers direct overlap merging, nonoverlapping singleton retention, transitive groups, strict and `NaN` thresholds, missing proteins, deterministic ties, CDS phases, deep-copy filtering, TE boundaries, internal stops, resource identity, and both protein-FASTA header forms. |
| Comparator tests | `tests/test_parity.py` | Covers separate before/after parsing, legacy labels/blocks, required numeric `Isoforms count`, three-way BUSCO informational behavior, and revision reporting. |
| Differential tools | `tests/parity/compare_abaqs.py`, `tests/parity/compare_three.py` | Compares both current blocks separately, supports legacy one-block reports, accepts the old PLD misspelling as an input alias, handles grouped integer counts, and records Java/Python revisions. |
| Reproducible harness | `tests/parity/config.sh`, `run_parity.sh`, `run_all_tests.sh`, `setup_env.sh` | Pins upstream to `3059a804…`, removes personal checkout paths, parameterizes repositories/output directories, and propagates revision labels into reports. |
| CI | `.github/workflows/tests.yml` | Runs standard-library test discovery and shell syntax checks on Python 3.9. This notes file does not claim a hosted CI run was observed. |
| Documentation | `README.md`, `PR_NOTES.md` | Replaces stale single-block/drop-in/general-parity descriptions with the implemented scope and reproducible evidence. |

## Validation evidence

### Local standard-library and shell checks

Commands run from the repository root:

```bash
python -m unittest discover -s tests -v
bash -n tests/parity/*.sh
git diff --check
```

Final observed results:

- **35 standard-library tests passed.**
- All parity shell scripts passed `bash -n` syntax checking.
- The final documentation diff is checked for whitespace errors with `git diff --check`.

These are local checks. No GitHub Actions result, full JGI run, or compleasm/BUSCO execution is
claimed here.

### Reproducible `two_isoforms` differential result

[`tests/fixtures/two_isoforms/manifest.json`](tests/fixtures/two_isoforms/manifest.json) pins:

- upstream repository `mycocosm-lbl/abaqs`;
- commit `3059a8040aebb99c9bdaa0d5f2f1353057a4301d`;
- mapper `attributes:proteinId:.*->{0}`;
- expected result and filtered-GFF3 files;
- reference-resource checksum and OpenJDK 21.0.13 provenance.

A fresh Java/Python fixture run passed `compare_abaqs.py --strict`: **all 14 metrics in the
before block and all 14 in the after block were exact Tier 1 matches**. The filtered Java and
Python GFF3 files also passed `diff -u` with no differences. The checked-in expected filtered
GFF3 likewise matches current Python output byte-for-byte.

| Metric | Before | After |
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

“Exact” applies to every parsed metric value and its displayed formatting. The comparator does
not include the `ABAQS from input` path header, which can legitimately differ between commands.
The filtered-GFF3 comparison is a literal file diff.

Five additional pinned-Java synthetic runs also passed strict Tier 1 comparison: direct CDS
translation with phase handling on both strands; transitively merged overlap-discovered isoforms;
nonoverlapping same-gene transcripts remaining singleton groups; `NaN` overlap-threshold behavior;
and six TE cases covering known domains, suspected-only threshold boundaries, mixed domains, and
domain-free threshold boundaries. Where filtered output was requested, Java and Python GFF3 files
were byte-identical. These are supplementary synthetic checks, not replacements for broader
real-data testing.

### Reproduce against the checked-in expectations

```bash
python -m unittest discover -s tests -v
bash -n tests/parity/*.sh

fixture=tests/fixtures/two_isoforms
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
busco="$(cat "$fixture/busco.txt")"
common=(
  -ig "$fixture/input.gff3"
  -is "$fixture/assembly.fasta"
  -ip "$fixture/proteins.fasta"
  -id "$fixture/domains.tsv"
  -mg 'attributes:proteinId:.*->{0}'
  -ib "$busco"
)

python -m abaqs "${common[@]}" --no-busco-auto-run \
  -o "$work/python.tsv" -og "$work/python-filtered.gff3"

python tests/parity/compare_abaqs.py \
  --genome two_isoforms \
  --java "$fixture/expected-main.tsv" --python "$work/python.tsv" \
  --java-rev 3059a8040aebb99c9bdaa0d5f2f1353057a4301d \
  --python-rev "$(git rev-parse HEAD)" \
  --strict --report "$work/python-vs-expected.tsv"

diff -u "$fixture/expected-filtered.gff3" "$work/python-filtered.gff3"
```

### Reproduce with a fresh pinned Java run

After `bash tests/parity/setup_env.sh` has built the reference, the following uses its configured
JAR. Keep the explicit empty `domains.tsv`: pinned Java currently fails with a null-pointer
exception when neither a domains file nor an InterPro command is supplied.

```bash
source tests/parity/config.sh
fixture=tests/fixtures/two_isoforms
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
busco="$(cat "$fixture/busco.txt")"
common=(
  -ig "$fixture/input.gff3"
  -is "$fixture/assembly.fasta"
  -ip "$fixture/proteins.fasta"
  -id "$fixture/domains.tsv"
  -mg 'attributes:proteinId:.*->{0}'
  -ib "$busco"
)

java -jar "$JAR" "${common[@]}" \
  -o "$work/java.tsv" -og "$work/java-filtered.gff3"
python -m abaqs "${common[@]}" --no-busco-auto-run \
  -o "$work/python.tsv" -og "$work/python-filtered.gff3"

python tests/parity/compare_abaqs.py \
  --genome two_isoforms \
  --java "$work/java.tsv" --python "$work/python.tsv" \
  --java-rev "$ABAQS_JAVA_REV" --python-rev "$(git rev-parse HEAD)" \
  --strict --report "$work/report.tsv"
diff -u "$work/java-filtered.gff3" "$work/python-filtered.gff3"
```

The old *Alternaria* single-block table has not been carried forward as proof for this branch:
its baseline was not pinned and its format predates the current two-block contract. The JGI and
compleasm scripts remain optional integration coverage, not a fresh validation result in this
PR.

## Intentional deviations from pinned Java

1. **Safe no-domain handling.** Python warns and uses an empty domain mapping when `-id` is
   absent instead of reproducing current main's null-pointer failure. The active no-domain CDS
   masking rule still runs, so this is not equivalent to disabling TE detection. The empty
   fixture `domains.tsv` is supplied to Java specifically to avoid that upstream failure during
   differential validation.
2. **Corrected internal-stop indexing.** Current main's loop checks `protein[0]` instead of
   `protein[index]`; Python checks the actual internal residues (`seq[1:-1]`). A protein with an
   internal stop can therefore be classified incomplete in Python when pinned Java misses it.
   The synthetic fixture does not exercise this deliberate difference.
3. **Deterministic equal-length isoform tie-break.** The longest protein is retained; equal
   lengths are resolved by the lexicographically smallest mRNA ID. This avoids depending on
   hash/GFF3/dictionary order, but tied cases may select a different representative from Java.
   The fixture uses different protein lengths and does not prove parity for ties.

The compleasm/BUSCO discovery, auto-run, fallback, and ideal-value warning behavior also remain
intentional Python workflow differences. They must not be interpreted as parity with upstream
`-bcl` protein-mode execution or the publication's BUSCO protocol.

## Known paper/current-main TE conflict

The 2026 paper, [“ABAQS: a comprehensive scoring method for assessing genome annotation
quality”](https://doi.org/10.1093/bioinformatics/btag832), states on PDF page 3 that a model
with only suspicious TE domains is considered TE when it is **>50% repeat-masked**. The pinned
current-main Java source instead defaults the suspected-only CDS-masking cutoff to **0.90**
and separately enables domain-free CDS masking at **0.20**.

This branch deliberately follows the **current-main code** (`-sdc 0.90`, `-ndc 0.20`), not the
printed 50% rule. It therefore does not claim simultaneous exact paper and current-main TE
parity. The upstream README's `-sdc = NaN` option-table entry is stale relative to the pinned
source and is not used as the behavioral authority here.

Author clarification or explicitly named/versioned `paper` and `current-main` profiles remain
necessary before presenting one unlabeled implementation as exact fidelity to both. The new
reference distribution is likewise verified against current main by checksum; its identity
with the paper's biological RefSeq-release construction is not independently established by
this PR.

## Remaining Phase 2 work

The following are **not supported or completed by this branch**:

- GTF parsing/writing and the associated parser strategy, including GTF IDs/parents,
  transcript mapping, and pseudogene handling.
- `id:` mapper support and a decision on adopting the current-main `id:` default; Python still
  defaults to `proteinId`.
- Current-main modern Pfam domain-regex alignment and Java-style named-group conversion for
  custom `-md` expressions, while retaining legacy `HMMPfam` coverage.
- `-op/--output-proteins-fasta`, `-bcl/--busco-command-line`,
  `-icl/--interpro-command-line`, and `-wd/--working-dir`, including working-directory command
  substitution and InterPro-input stop removal.
- Functional `-vo` diagnostic files; the option remains parsed but is not implemented by this
  branch.
- GenBank GFF types and warn-and-ignore unknown-type behavior.
- Broader edge-case tests such as shared protein IDs, additional empty inputs/reference cases,
  and the complete legacy-May versus current-main differential matrix.

## Remaining Phase 3 work

- Run and archive broader real-data comparisons, including the optional JGI `Altalt1` harness,
  biologically complex isoform loci, TE/masking cases, and current-main output/filter diffs.
- Exercise compleasm and BUSCO discovery/auto-run/fallback end to end and decide how to expose
  their scientific and compatibility policy, including the ideal-value fallback.
- Resolve the paper/current-main TE threshold conflict with upstream authors and establish the
  reference distribution's paper-level provenance before making publication-parity claims.
- Review/version the changed Python API and output contract, then address remaining packaging,
  dependency, and license-metadata cleanup identified during the audit.
- Turn the supported behavior and intentional deviations into a durable compatibility matrix
  so later phases cannot silently broaden parity claims.

## Reviewer checklist

- [ ] Confirm that the selected reference is upstream commit
      `3059a8040aebb99c9bdaa0d5f2f1353057a4301d`, not an unpinned moving `main` or `REL_0`.
- [ ] Review the `compute_abaqs` return-type change and downstream users of `ABAQSResult`,
      `print_result`, and the new two-block output.
- [ ] Verify the reference-resource SHA-256 and `PF13391` addition against the pinned source.
- [ ] Review grouped/iterative isoform semantics, the changed `Total proteins` meaning, and the
      `Isoforms count / Total proteins` denominator.
- [ ] Inspect filtered-GFF3 cloning for hierarchy/attribute preservation, empty-parent pruning,
      scaffold pruning, and `##FASTA` output.
- [ ] Explicitly accept or request follow-up changes for safe no-domain handling, corrected
      internal-stop indexing, and deterministic equal-length tie-breaking.
- [ ] Confirm that no documentation implies GTF, `id:`, `-op`, `-bcl`, `-icl`, `-wd`, functional
      `-vo`, general exact parity, or complete paper parity.
- [ ] Run the 35-test standard-library suite, `bash -n tests/parity/*.sh`, the strict fixture
      comparison, and the filtered-GFF3 diff using the commands above.
- [ ] Treat the `two_isoforms` result as fixture-specific evidence; require broader differential
      data before making general real-genome parity claims.
- [ ] Keep the paper's 50% suspicious-domain statement versus current main's 90% default visible
      until the specification conflict is resolved.
- [ ] Confirm revision labels in differential reports identify the actual Java and Python code
      under review.
