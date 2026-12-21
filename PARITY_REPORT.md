# ABAQS-py parity report

## ABAQS v1.1.0 comparison, 20 December 2026

The Python changes start from [ABAQS-py 2.1.0, `f4140b7`](https://github.com/iPsychonaut/abaqs-py/commit/f4140b7ed49b00787a32c56dd30b1e618934a95c).
The reference is the [Java v1.1.0 release](https://github.com/mycocosm-lbl/abaqs/releases/tag/v1.1.0)
at [`d10ff7d`](https://github.com/mycocosm-lbl/abaqs/commit/d10ff7d7a6f924d23cae83939dfe91a98883980c).
The package version remains separate from the Java banner (`1.1`).

**The unmodified Java release and Python agreed in 64 of 74 comparisons.**
All ten differences occurred with deliberately tied overlap candidates. Eight
also changed the filtered annotation. The counts below describe these specific
inputs and this JVM. They do not estimate the frequency of ties in real data.

| Cases | Java v1.1.0 matches | Separate ordered Java experiment |
|---|---:|---:|
| Repository reference cases, including both no-domain runs | 24 / 24 | 24 / 24 |
| Other checks, including one expected parsing failure | 26 / 26 | 26 / 26 |
| Additional sorting, regex, numeric and malformed-input cases | 12 / 12 | 12 / 12 |
| Tied overlaps, six orderings with and without `-v` | 2 / 12 | 12 / 12 |
| Total | **64 / 74** | **74 / 74** |

The regression suite passed **958 tests** on each of CPython 3.9.6 and 3.12.16.
The live comparison used CPython 3.12.16, Maven 3.9.11 and Temurin 21.0.13.1
on macOS arm64. The [reference build record](tests/fixtures/expected/java-d10ff7d/PROVENANCE.txt)
contains the exact release commit, JDK and local JAR digest. A rebuild can have
a different digest. Only the clean Java build supplied the saved reference files.

The [CI workflow](.github/workflows/tests.yml) runs pytest on Python 3.9 and
3.12 with the committed synthetic reference files. The counts above are local
results. See [UPSTREAM_FIXES.md](UPSTREAM_FIXES.md) for unresolved upstream issues.

### What changed

| Area | Default behavior and regression coverage |
|---|---|
| Release updates | `1.1` banner, new warning, no-domain scoring and creation of nested `-vo` folders even without `-v`. Each no-domain reference run scored 0.3612 before and 0.4501 after filtering. |
| Command line | Use the first occurrence across aliases. Validate later numeric values and domain patterns too. `-ib C:50% -ib C:100%` scores 0.2943 / 0.3574. Logs go to stdout, usage goes to stdout, diagnostics go to stderr, and `-h` exits 255. |
| Numeric syntax | Check the Java signed integer range, decimal and hexadecimal floats, suffixes, exponents, `NaN` and `Infinity`. The parser handles separate negative values such as `-io -1e-3`. |
| BUSCO | `-ibf` always parses native output, even under `summary.txt` or a name containing `compleasm`. Both renamed controls scored 0.3345 / 0.4134. `-bcl` takes the first matching file in directory order. |
| Mapping | Bare `id`, `seqid`, `source` and `attributes` are columns. Support Java literal quoting, tested pattern flags, unmatched headers and conditional group lookup. An unused `-g 999` works with `-ip`. |
| FASTA | Sort numeric runs by significant digits, including 4,301 digits, without changing Python's process-wide integer conversion limit. Check punctuation, zero padding, case and Unicode. |
| Annotation I/O | Match short-row failures, strand and record-type handling, GFF3 attribute splitting and JDK 21 score-column text such as `1.0E-4`. Test gzip format and contents. |
| Optional features | Explicit switches select compleasm, bare attributes, lenient GFF3 attributes and stderr logging. Discovery, automatic execution, four scoring corrections and order shuffling remain off by default. See the [migration table](README.md#moving-from-abaqs-py-210). |

### Additional coverage

The 12 new CLI cases include punctuation and large numeric IDs, a Unicode word,
a four-column gene row, a floating-point suffix, an invalid underscore, a
combining mark, a canonically equivalent character class, Unicode case folding,
a detached negative exponent, two unknown record types and a malformed
attribute list. Java v1.1.0 skips an unknown GFF3 type and fails on an unknown
GTF type. Bad numeric arguments can fail before the startup log.

[Mapper replay](tests/parity/compare_mapper_cases.py) sent 211 calls from 110
transformer definitions to the release JAR. Every returned value, including null
and the original spelling of captures, matched on both Python versions. This
test covers successful transformer compilation, including `CE` ranges,
negated classes, reordered combining marks and Hangul. With `CE`, a literal `é` can match
`e` plus a combining acute accent. A standalone `\u00E9` escape matches only
the encoded character. A positive bracket class handles the escape differently.

### Upstream decision needed for tied overlaps

[FeatureTrack.java](https://github.com/mycocosm-lbl/abaqs/blob/v1.1.0/src/main/java/org/mycocosm/abaqs/compare_tracks/FeatureTrack.java#L36-L87)
uses an unordered set for features and an unordered map for matches. Traversal
can change the grouping before a representative transcript is selected. Python
keeps input order for this step. `--fix-isoform-ties` acts later and cannot
repair a grouping difference. Changing verbosity should leave scores unchanged.

The [four-model example](tests/fixtures/data/tied1432.gff3) uses
[the existing synthetic assembly](tests/fixtures/data/synth1.fasta).

| Program | Verbose | Before | After | Retained mRNAs |
|---|---|---:|---:|---|
| Java v1.1.0 | Off | 0.1579 | 0.2268 | 1, 2, 4 |
| Java v1.1.0 | On | 0.1755 | 0.2748 | 1, 4 |
| Python | Either | 0.1755 | 0.2748 | 1, 4 |
| Ordered Java experiment | Either | 0.1755 | 0.2748 | 1, 4 |

In a separate copy of the Java tag, changing only `FeatureTrack.features`
from `HashSet` to `java.util.LinkedHashSet` and the local `mappedPairs`
from `HashMap` to `java.util.LinkedHashMap` reproduced Python on this matrix.
This is evidence for an upstream ordering fix. It preserves the insertion
order of a fixed file. A rule independent of input permutation would require
an additional tie policy from upstream. The Java experiment is excluded from
the Python package and its expected outputs.

### Optional safeguards and the paper

[Liu et al. (2026)](https://doi.org/10.1093/bioinformatics/btag832), section 2.3.1,
specify a strict overlap threshold above 25%. The discussion describes keeping
the longest representative. Neither section specifies the traversal order for
overlapping candidates or which equal-length representative to keep. The paper
also describes a masking threshold above 50% for suspicious TE domains.
The release default for `-sdc` is 0.90. The port keeps that default.

The opt-in `--stable-overlaps` policy orders mRNAs before matching in both
passes. It also resolves ties in protein length by ID. The
[permutation test](tests/test_stable_overlaps.py) checks 24 orders of four
model blocks in two formats, each with logging set to quiet and verbose.
The default produced three distinct pairs of scores across these 96 runs.
With stable ordering, every run kept mRNAs 1 and 4 and scored 0.1755 / 0.2748.
The filtered file still lists surviving models in source order. This separate
test of Python reproducibility does not enter the Java comparison totals.

The [published component checks](tests/test_published_tables.py) recomputed
1,573 S1A, 171 S1B, 88 S5 and 88 S4 scores from the repository's table exports.
All 1,920 absolute differences were below 0.000001. Five further S4 rows
lacked matching S5 components. These checks verify the score calculation.
Reproducing the original annotations and their component values requires the
corresponding genome inputs and settings.

### Other behaviors to raise upstream

- [Unmatched FASTA records](https://github.com/mycocosm-lbl/abaqs/blob/v1.1.0/src/main/java/org/mycocosm/abaqs/main/ABAQS.java#L1131-L1144)
  share a null key. The last one can be reused for multiple missing GFF keys.
  In `unmatched_both` both programs returned 0.0472 / 0.0677. A successful run
  can conceal an ID mismatch. For one-to-one mappings, `--strict-protein-ids`
  rejects blank or duplicate keys and missing sequences before external commands.
  An upstream error or warning would make this safer.
- [BUSCO output discovery](https://github.com/mycocosm-lbl/abaqs/blob/v1.1.0/src/main/java/org/mycocosm/abaqs/main/ABAQS.java#L785-L818)
  can select stale data when several summaries exist. Specify an absolute
  `-wd` and start with a clean directory. A unique result and consistent
  absolute paths would remove the ambiguity. The Python option
  `--strict-busco-output` isolates each `-bcl` invocation and requires one
  matching in-run summary with a positive group total.
- Preserve upstream handling of unmarked BUSCO counts, the first-residue stop
  check, empty CDS spans, equal-length representatives and `TO_DOT`. Any
  change to shared defaults needs an upstream decision.

### Reproduction

From the Python repository root, use a new temporary directory without spaces,
Bash, POSIX tools, Git, Maven, JDK 21 and a Python environment with pytest.

```bash
python -m pytest -q tests
work=$(mktemp -d)
git clone --depth 1 --branch v1.1.0 https://github.com/mycocosm-lbl/abaqs.git "$work/java"
git -C "$work/java" rev-parse HEAD
mvn -q -f "$work/java/pom.xml" package
jar="$work/java/target/abaqs-jar-with-dependencies.jar"
python tests/parity/compare_mapper_cases.py --jar "$jar"
python tests/parity/compare_v1_1.py --jar "$jar" --out "$work/release"
```

Verify the printed commit is `d10ff7d7a6f924d23cae83939dfe91a98883980c`.
The last command exited **1** in this run. Inspect `$work/release/cases.tsv`
and each case's `log.diff`, `argv.json`, streams and outputs. The default
rejects every difference. Use `--allow-overlap-differences` only to allow
`review` rows for the 12 ordering probes. Missing files, incomplete runs,
unexpected status codes and other mismatches still fail. Use a new output
directory for each invocation. Select `--suite original` for the original 62
or `--suite additional` for the 12 new checks. Both run by default. A change
in the log destination is reported separately from its normalized messages
and always fails the strict check.

The [runner](tests/parity/compare_v1_1.py) compares both result blocks,
filtered annotation bytes, saved intermediate tables, extra files, verbose
per-model events and [normalized messages](tests/parity/parity_events.py).
For gzip outputs it checks compression and decompressed bytes. Both programs
overwrite the intermediate tables on the second pass. Normalization handles
timestamps, runtime information, temporary paths, progress and specified
equal-key log ordering. The malformed row checks require status 1, the
offending record in stderr and no result files. A dash means no comparison
applies. To regenerate the Java references in a disposable checkout, use the
clean release JAR only.

```bash
python tests/parity/make_java_goldens.py --jar "$jar" --commit d10ff7d7a6f924d23cae83939dfe91a98883980c
```

**Scope.** The comparison uses synthetic fixtures and recording stand-ins for
BUSCO and InterProScan. A precomputed synthetic summary exercises the explicit
compleasm path. The real-genome panel below was not rerun against v1.1.0.
Python's regex engine cannot guarantee arbitrary Java pattern compatibility,
particularly property classes, scoped modifiers and complex canonical
equivalence. Interpreter banners, help layout and tracebacks differ.

---

# Historical results through ABAQS-py 2.1.0

The following dated sections describe earlier code and Java builds. References
to previous targets, log streams, defaults and no-domain failures apply to those
versions. The v1.1.0 comparison above supersedes those claims for this checkout.

Parity target: upstream Java ABAQS, https://github.com/mycocosm-lbl/abaqs,
commit `3059a8040aebb99c9bdaa0d5f2f1353057a4301d` (2026-11-17). Since
2026-12-09 the port also follows the next upstream commit,
`cbfe3c3b9d0f778df0b2bdb61149f4a31bf46ad1` (2026-12-08), which changes how
the two external commands are started (section 3, Upstream commit
`cbfe3c3`). Everything dated before that in this report was run against
`3059a80`.

Report date: 2026-12-05. Updated 2026-12-06: BUSCO auto-run is opt-in; `README.md` rewritten.
Updated 2026-12-07: Phase 5 results (section 11); Phase 6 started (section 12);
order dependence of upstream found on a public genome (section 6); abaqs-py
optimised without a change in any output (section 12); Phase 6 baseline
recorded for all six genomes (section 12); Target B repeated on the six
genomes with the optimised code: passes (section 12); timing of the
optimised code on the six genomes recorded (section 12).
Updated 2026-12-08: second optimisation round after a profile of Mycoli1
(section 12); the order dependence of upstream also appears on an enlarged
Neurospora input (section 6); Target B repeated on the six genomes with
the code of the second round: passes; timing of that code on the six
genomes recorded (section 12); third optimisation round after a second
profile of Mycoli1 (section 12); Target B repeated on the six genomes with
the code of the third round: passes; timing of that code on the six
genomes recorded, two passes (section 12); a parity defect in the
incomplete-gene rule found on a synthetic input and corrected (section 3,
Defect found on 2026-12-08); fourth, structural optimisation round
(section 12), measured in the development container only: Target B and
the timing on the six genomes are not yet run with that code.
Updated 2026-12-09: Target B repeated on the six genomes with the code of
the fourth round: passes; timing of that code on the six genomes recorded
(section 12); the synthetic input rebuilt at the sequence size of Mycoli1
and timed in the development container (section 12, end); Mycoli1
timed with its input files on the Linux file system instead of the
Windows drive: both programs are faster and abaqs-py takes 0.78 times
the Java time (section 12, end); the other five genomes timed the same
way: abaqs-py takes 0.30 to 0.78 times the Java time and 0.06 to 0.27
times the Java peak memory on the six genomes (section 12, end); upstream
commit `cbfe3c3` ported and the golden outputs regenerated with a jar
built from it (section 3); exit status and error output matched to
upstream (section 3, Exit status and error output); the statement about
log lines corrected and one log line matched to upstream (sections 5
and 7); package version raised to 2.0.0.
Updated 2026-12-09, after release 2.0.0: the six kinds of log lines that
only upstream wrote are ported, the log has upstream's line layout and
level names, and the log of every golden case is compared line by line
(section 7, Log lines; section 10, item 9). No output file changes.
Updated 2026-12-11: a parity defect in the rule for gzip file names found
and corrected, pinned by a new argument set (section 3, Defect found on
2026-12-11; section 10, item 10); tests that need POSIX tools are skipped
where those are missing, and the test fixtures are exempt from line-end
conversion (section 9); package version raised to 2.1.0.

## 1. Status

| Target | Criterion | Status |
|---|---|---|
| A, formula | composite reproduces published tables S1A, S1B, S5 and the S4 no-TE variant within 1e-6 | Passes. Run by Ian on 2026-12-06 at commit `c7f7e14` against CSVs exported from the publisher's xlsx files: 9 tests pass. S1A, S1B and S5 reproduce within 1e-6 (1,832 rows); the S4 no-TE variant reproduces within 1e-6 for the 88 S4 rows that have a row in S5; the raw-D guard passes. Five S4 rows have no published components (section 10, item 1). The derived CSVs are committed (`17d5230`, confirmed by Ian on 2026-12-06), so the test runs in every checkout. |
| B, upstream Java at `3059a80` | every row of both blocks identical at 4 decimals, intermediates within 1e-9, identical TE, incomplete, isoform and retained-mRNA sets | Passes on the synthetic fixtures (22 argument sets, section 3; one was added on 2026-12-08 with the correction of a defect in the incomplete-gene rule, one on 2026-12-11 with the correction of the rule for gzip file names) and on six real genomes, Aalte1, Altalt1, Neucr2, Sclci1, Mycoli1 and Hanuv1, with a fixed BUSCO string (section 3, Real genomes). Neucr2 has 898 isoform groups; Sclci1 has 7,482 TE models; Mycoli1 has 97,030 gene models and 22,674 incomplete models. The same six genomes also pass in the 36 runs of Phase 5, which use each genome's own BUSCO summary, both reference distributions and three `-sdc` values (section 11). The seventh genome of the matrix, Alaesc1, is not run: its inputs are archived at JGI (section 3). |
| C, published per-genome numbers | report only | Done for six genomes (section 11). The September reference distribution reproduces the published PLD; no `-sdc` value reproduces the published TE fraction. Published ABAQS is reproduced within 0.0006 for Aalte1, Altalt1 and Hanuv1, within 0.003 for Mycoli1, and not for Neucr2 and Sclci1. |

Phase 6 (improvement metrics) was started on 2026-12-07 (section 12): three
more correction flags, the measurement tools, test coverage, install
footprint, the baseline figures for the six JGI genomes and an optimisation
of abaqs-py that changes no output. At the baseline abaqs-py takes 1.16 to
2.71 times the Java time and 0.09 to 0.77 times the Java peak memory. The
optimised code passes Target B again on all six JGI genomes (run by Ian on
2026-12-07 at `aecbe1a`). With the optimised code abaqs-py takes 0.61 to
1.67 times the Java time and 0.07 to 0.54 times the Java peak memory: less
time than Java on Hanuv1 and Altalt1, the same within the spread of the
runs on Aalte1 and Neucr2, more on Sclci1 and Mycoli1.
A second optimisation round on 2026-12-08 (commit `834ea10`), guided by a
profile of Mycoli1, changes no output. Target B passes again on all six
JGI genomes with that code (run by Ian on 2026-12-08 at `5a501bc`).
abaqs-py is 1.21 to 1.42 times faster than after the first round and 2.22
to 2.89 times faster than at the baseline. It now takes 0.42 to 1.24 times
the Java time and 0.07 to 0.43 times the Java peak memory: less time than
Java on Hanuv1, Aalte1, Altalt1 and Neucr2, the same within the spread on
Sclci1, more on Mycoli1 (1.24 times).
A third round (commit `b2d5c99`), guided by a second profile of Mycoli1,
changes no output. Target B passes again on all six JGI genomes with that
code (run by Ian on 2026-12-08 at `83a87c1`). Timed twice in one session,
abaqs-py takes 0.36 to 1.17 times the Java time and 0.07 to 0.54 times
the Java peak memory: less time than Java on Hanuv1, Aalte1, Altalt1,
Neucr2 and Sclci1, more on Mycoli1 (1.17 times in both passes, against
1.24 after the second round). Both programs ran 4 to 11 % slower in the
second pass than in the first, so the gain of this round in seconds is
not fixed better than that; measured as the ratio to Java of the same
session it is 1.06 times on Mycoli1 and 1.08 to 1.23 times on the other
five genomes. abaqs-py is not faster than Java in general.
A fourth round (commit `d03675f`) changes the structure named after the
third: both passes read the record tree once, and the second pass no
longer works on a deep copy of it. No output changes. It is measured in
the development container only: abaqs-py is 1.25 to 1.55 times faster
than the code before it on four inputs and uses 10 to 27 % less peak
memory. On a synthetic input in the shape of Mycoli1 it takes 0.60 times
the Java time (0.94 before). Target B passes again on all six JGI
genomes with that code (run by Ian at `4ba0ad4`, reported 2026-12-09). Timed in
one session, abaqs-py takes 0.28 to 0.94 times the Java time and 0.06 to
0.41 times the Java peak memory: less time than Java on all six genomes,
including Mycoli1 (0.94 times, 28.74 s against 30.66 s; 1.17 after the
third round). The ranges of the two programs do not overlap on any
genome. Measured as the ratio to Java of the same session the round
gained 1.15 to 1.33 times, 1.25 times on Mycoli1, and peak memory fell
by 12 to 24 %. This holds for the timed configuration, GFF3 input
without `-v`, on these six genomes. In the single `-v` run of
`run_parity.sh` on Mycoli1 the two programs were level (31.02 s against
30.81 s). GTF input still runs the code of the third round.
All six-genome timings above were made with the input files on a Windows
drive mounted in WSL2 (`/mnt/c`). With the Mycoli1 inputs on the Linux
file system (one pass, reported 2026-12-09) Java takes 21.79 s and
abaqs-py 16.92 s, 0.78 times the Java time: the mount added about 9 s to
Java and about 12 s to abaqs-py. With the inputs of all six genomes on
the Linux file system abaqs-py takes 0.30 to 0.78 times the Java time
and 0.06 to 0.27 times the Java peak memory (section 12, end). These are
the figures without the cost of the mount.
Default behaviour was not changed for any improvement. Every option that can
change a result relative to upstream is off by default (`--busco-auto-run`,
`--fix-busco-counts`, `--fix-internal-stops`, `--fix-zero-cds`,
`--fix-isoform-ties`, `--shuffle-seed`; section 7).

## 2. Environment record

| Item | Value |
|---|---|
| Upstream commit | `3059a8040aebb99c9bdaa0d5f2f1353057a4301d` |
| Build command | `mvn -q -B clean package` |
| Jar | `target/abaqs-jar-with-dependencies.jar` |
| Jar SHA-256 | `9b70ea96c35732696384b2cfa7dad2b3c28a110c7622d63c31f57ba5b55736df` |
| `java -version` | openjdk version "21.0.13.1" 2026-11-17, OpenJDK Runtime Environment (build 21.0.13.1+2-1-24.04.1-Ubuntu), OpenJDK 64-Bit Server VM (mixed mode, sharing) |
| `mvn -version` | Apache Maven 3.9.11 |
| OS | Ubuntu 24.04, Linux x86_64 |
| Python | 3.13.18, pytest 9.1.1 |
| Upstream commit of the golden files since 2026-12-09 | `cbfe3c3b9d0f778df0b2bdb61149f4a31bf46ad1`, same build command, same Java and Maven |
| Jar SHA-256 at `cbfe3c3` | `7d49b33e951048946b6070aaf967d73446ae9fcd89610bf459f6c7fb289556c0` |

The jar SHA-256 depends on the build environment. `tests/parity/setup_env.sh`
now checks out the pinned commit and writes the same record to
`<abaqs-java>/target/abaqs-build-provenance.txt`. The golden files carry their
own record in `tests/fixtures/expected/java-cbfe3c3/PROVENANCE.txt` (until
2026-12-09 `java-3059a80`).

## 3. Target B on synthetic fixtures and real genomes

`tests/fixtures/generate_fixtures.py` writes a small soft-masked genome
(4 scaffolds, 77 genes, 78 coding mRNAs, list in `tests/fixtures/data/MODELS.tsv`)
as GFF3, GFF3 with embedded FASTA, GTF and GenBank-style GFF3, with InterProScan
and JGI style domain tables and a BUSCO summary. It contains multi-mRNA genes,
overlapping single-mRNA genes, 11 equal-length isoform ties, partial CDS with
non-zero phase on both strands, mRNAs without CDS, `start_codon` and
`stop_codon` features, and TE, suspected-only, mixed and no-domain models at
several masking levels. The generator is deterministic; the generated files are
committed.

`tests/parity/make_java_goldens.py` ran the upstream jar on every argument set
of `tests/fixtures/cases.json` and stored the outputs. `tests/test_parity_goldens.py`
runs abaqs-py with exactly the same arguments and compares.
No Java is needed to run the tests.

Result for all 22 argument sets:

| Check | Criterion in the handoff | Result |
|---|---|---|
| Result table, both blocks | identical at 4 decimals, integers identical | byte-identical file |
| `bins.tsv` | within 1e-9 | byte-identical |
| `computations.tsv` (12 decimals) | within 1e-9 | byte-identical |
| TE mRNA ids, per pass | identical sets | identical |
| Incomplete mRNA ids with protein sequence, per pass | identical sets | identical |
| Isoform groups, per pass | identical sets | identical |
| Retained mRNA ids in `-og` | identical sets | identical; the `-og` file is byte-identical (GFF3 to GFF3, GFF3 to GTF, GTF to GTF, GTF to GFF3) |
| `-op` proteins FASTA, `-fw` | not in the handoff | byte-identical |
| `-icl`, `-bcl`, `-wd` | not in the handoff | FASTA handed to each tool, the arguments each tool received and the result are identical (stand-in tools in `tests/fixtures/tools/`) |

Values produced by upstream Java and reproduced by abaqs-py (b = before
filtering, a = after filtering; id counts are for the first pass):

| Case | ABAQS b | ABAQS a | PLD b / a | Incomplete b / a | TE b / a | Isoforms b / a | TE ids | Incomplete ids | Isoform groups | Retained mRNA |
|---|---|---|---|---|---|---|---|---|---|---|
| `gff3_default` | 0.3345 | 0.4134 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gff3_embedded_fasta` | 0.3567 | 0.4450 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gff3_jgi_ids` | 0.3550 | 0.4427 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gff3_busco_counts_no_percent` | -0.2499 | -0.2461 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gff3_cutoffs_nan` | 0.3067 | 0.6165 | 0.3801 / 0.3801 | 0.6154 / 1.0000 | 0.8974 / 0.0000 | 0.2564 / 0.0000 | 70 | 30 | 20 | 9 |
| `gff3_cutoffs_paper` | 0.3336 | 0.4128 | 0.2889 / 0.2935 | 0.6154 / 0.7000 | 0.1154 / 0.0000 | 0.2564 / 0.0400 | 9 | 30 | 20 | 51 |
| `gff3_overlap_050_bin_20` | 0.1785 | 0.2128 | 0.0728 / 0.0744 | 0.6154 / 0.6667 | 0.1026 / 0.0000 | 0.2692 / 0.0926 | 8 | 30 | 21 | 55 |
| `gff3_overlap_005` | 0.3548 | 0.4429 | 0.2876 / 0.2916 | 0.6154 / 0.7000 | 0.1026 / 0.0000 | 0.2692 / 0.0400 | 8 | 30 | 21 | 51 |
| `gtf_default` | 0.3288 | 0.3753 | 0.2865 / 0.2915 | 0.6154 / 0.5833 | 0.1282 / 0.0000 | 0.2692 / 0.0417 | 10 | 30 | 21 | 49 |
| `genbank_gff3` | 0.4201 | 0.5168 | 0.3237 / 0.3265 | 0.7778 / 0.8182 | 0.2222 / 0.0000 | 0.1667 / 0.0000 | 4 | 4 | 3 | 11 |
| `gff3_masker_to_n` | 0.3612 | 0.4481 | 0.2854 / 0.2884 | 0.6154 / 0.7222 | 0.0641 / 0.0000 | 0.2564 / 0.0370 | 5 | 30 | 20 | 55 |
| `gff3_masker_to_dot` | 0.3612 | 0.4481 | 0.2854 / 0.2884 | 0.6154 / 0.7222 | 0.0641 / 0.0000 | 0.2564 / 0.0370 | 5 | 30 | 20 | 55 |
| `gff3_reference_f1123e3` | 0.3692 | 0.4606 | 0.3081 / 0.3125 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gff3_proteins_fasta` | 0.3567 | 0.4450 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gff3_gene_code_4` | 0.3046 | 0.3782 | 0.2876 / 0.2917 | 0.4487 / 0.5098 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 43 | 20 | 52 |
| `gff3_domains_mapper_custom` | 0.3567 | 0.4450 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gff3_to_gtf_output` | 0.3567 | 0.4450 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gtf_to_gff3_output` | 0.3503 | 0.4040 | 0.2865 / 0.2915 | 0.6154 / 0.5833 | 0.1282 / 0.0000 | 0.2692 / 0.0417 | 10 | 30 | 21 | 49 |
| `gff3_external_commands` | 0.3345 | 0.4134 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gff3_proteins_fasta_width_60` | 0.3567 | 0.4450 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |
| `gff3_leading_stop` | 0.0537 | 0.0537 | 0.0065 / 0.0065 | 0.4444 / 0.4444 | 0.0000 / 0.0000 | 0.0000 / 0.0000 | 0 | 5 | 0 | 9 |
| `gff3_gzip_upper_case_names` | 0.3567 | 0.4450 | 0.2876 / 0.2917 | 0.6154 / 0.7059 | 0.1026 / 0.0000 | 0.2564 / 0.0392 | 8 | 30 | 20 | 52 |

"Incomplete genes factor" in the result table is one minus the incomplete
fraction, so 0.6154 with 30 incomplete models of 78. `gff3_leading_stop`
runs on its own input of nine models (see the next subsection).
`gff3_gzip_upper_case_names` reads the inputs of `gff3_proteins_fasta`
from gzipped files named in upper case and gives the same numbers (see
Defect found on 2026-12-11).

### Defect found on 2026-12-08: proteins that begin with a stop codon

Until 2026-12-08 the port, this report and the README said that the stop
codon loop of `ABAQS.isIncomplete` never fires. That was wrong. The loop at
`3059a80` is

```java
for (int index=1;index<protein.length-1;index++) {
    if (protein[0]=='*') return true;
}
```

It tests the first residue at every position. It cannot see an internal
stop codon, but it does fire when the first residue is a stop codon and
the loop runs at least once, which needs three residues or more. Such a
protein fails the start test (first residue `M`) unless the mRNA has a
`start_codon` child. So upstream calls a model incomplete when it has a
`start_codon` child, passes the stop test (last residue `*` or a
`stop_codon` child), and its protein begins with `*` and has at least
three residues. The port called such a model complete.

How it was found: a synthetic input in the shape of Mycoli1 (97,030
one-mRNA models in the line format of the JGI converter, placed at
random on public Neurospora sequence), built in the container to time
abaqs-py against Java. A model placed at random begins with a stop codon
in about 3 of 64 cases. On that
input Java gave an incomplete genes factor of 0.7942 and the port 0.8302,
in the code of every commit up to `56e6cd0`.

Correction: `abaqs.scoring._is_incomplete` now returns incomplete in that
case. Pinned by the new argument set `gff3_leading_stop`: nine one-mRNA
models (`tests/fixtures/data/leading_stop.gff3`, each described in a
comment line) run through the pinned jar. Java calls five of the nine
incomplete:

| Model | Protein | `start_codon`, `stop_codon` children | Java |
|---|---|---|---|
| `mRNA_1` | `*AAA*` | both | incomplete (first residue is a stop, five residues) |
| `mRNA_2` | `*A` | both | complete (two residues, the loop does not run) |
| `mRNA_3` | `*AA` | both | incomplete (three residues) |
| `mRNA_4` | `MA*AA*` | both | complete (internal stop codon, not seen) |
| `mRNA_5` | `*AAA*` | none | incomplete (start test) |
| `mRNA_6` | `MAAA*` | both | complete |
| `mRNA_7` | `*AAA` | start only | incomplete (stop test) |
| `mRNA_8` | `*` | both | complete (one residue) |
| `mRNA_9` | `**A*` | both | incomplete (first residue is a stop) |

Before the correction the port called `mRNA_1`, `mRNA_3` and `mRNA_9`
complete. After it, all four output files of abaqs-py on the synthetic
97,030-model input are byte-identical to the Java files, and the other 20
argument sets and the two public genomes of section 12 give the same
bytes as before.

Effect on the results in this report: none. A model of this kind would
have shown as a difference in the incomplete-model sets, which
`run_parity.sh` compares, and those sets were identical in every run on
the six JGI genomes (section 3, Real genomes; the 36 runs of section 11;
the repeats of section 12). The six genomes contain no such model. The
published real-genome numbers of this report stand. What was wrong is the
description of upstream and the behaviour of the port on inputs that have
such models.

The same comparison runs live against a jar with `tests/parity/run_parity.sh`
(section 9). It was run on the fixture for the default arguments and for the
JGI id mapper with `-sdc NaN`; both gave Tier 1 identity and no differences in
the intermediate files or per-model sets.

### Upstream commit `cbfe3c3`

Upstream added one commit after the parity target: `cbfe3c3` (2026-12-08),
"Improved version of running interpro and busco + default location of
working folder in $TMPDIR". It changes `ABAQS.java` only (21 lines added,
6 removed) and no line of the scoring. Ported on 2026-12-09:

| Change in upstream | In abaqs-py |
|---|---|
| `-wd` has no default value; without it the working directory is `$TMPDIR` if that variable is set, else the current directory | same (`_default_working_dir`); an empty `TMPDIR` counts as set, as in Java |
| BUSCO is started inside `<wd>/busco` (before: in `<wd>`) with `--in` as an absolute path (before: a bare file name) and a new `--out_path <wd>/busco`; the log line names the folder | same |
| The BUSCO output folder is read as an absolute path, so the log line of the found file is absolute | same |
| InterProScan gets a new `--tempdir <wd>/interpro` | same |
| Both tools write to the output streams of the program and read from `/dev/null` (before: all three streams were pipes that the program did not use) | same; abaqs-py already let the tools write to its own streams, and now gives them no input |

One difference that existed before this commit was closed with it.
Upstream builds the paths it hands to the tools with `java.nio.file.Path`,
which keeps `.` components: with `-wd .` it passes `./busco` and
`./interpro/interpro-proteins.fasta`. The port used `pathlib`, which drops
them (`busco`). The files are the same, the text was not. The port now
builds the same text (`_java_path`, `_java_resolve`, `_java_absolute`).

Checks:

- A jar was built from `cbfe3c3` and all 21 golden argument sets were run
  again with it. Every golden file is identical to the one from `3059a80`
  except `extra.sha256` of `gff3_external_commands`, which holds the
  arguments the two stand-in tools received. The golden folder is now
  `tests/fixtures/expected/java-cbfe3c3`.
- The BUSCO stand-in (`tests/fixtures/tools/fake_busco.sh`) now records
  its arguments with the busco folder replaced by `<busco>`, because
  `--in` is an absolute path, and records whether it was started inside
  that folder.
- The jar and the port were run in six setups with a tool that records
  the folder it is started in, its arguments and the bytes on its input:
  absolute `-wd`; no `-wd` with `TMPDIR` unset; no `-wd` with `TMPDIR`
  set; `-wd ./`; a relative `-wd` with BUSCO only; a relative `-wd` with
  InterProScan. In the first five the start folder, the arguments, the
  empty input, the tool output on the program's output, the three log
  lines, the result table and the files written are identical. In the
  sixth both programs stop with "Interpro analisys failed, rc=1" (see
  section 8). `tests/test_external_commands.py` (22 tests) holds these
  setups with the values the jar gave.
- 433 tests passed with this commit.

Correction, 2026-12-09. The recording tool of these six setups wrote its
BUSCO result into the folder it was started in and did not read
`--out_path`. BUSCO 5 writes to `os.path.join(os.path.abspath(out_path),
out)` (`BuscoConfig.py`, `_expand_all_paths` and `_check_no_previous_run`
of BUSCO 5.0.0), so a relative `--out_path` is read from the folder BUSCO
runs in, which since `cbfe3c3` is `<wd>/busco`. The six setups were run
again with a tool that places its result in that way. The jar and the port
still agree in all six, but only two finish: an absolute `-wd`, and no
`-wd` with `TMPDIR` set to an absolute path. With no `-wd` and `TMPDIR`
unset, with `-wd ./` and with a relative `-wd`, the result lands in
`<wd>/busco/<wd>/busco/busco-output` and both programs stop with "No
BUSCO output file produced" (status 255). The stand-in of the golden case
(`fake_busco.sh`) and the tool of `tests/test_external_commands.py` now
place their result as BUSCO does; the golden files did not change (that
case passes an absolute `-wd`). Section 8 has the finding.

Not done: Target B on the six real genomes was run against the jar of
`3059a80` and is not repeated against a jar of `cbfe3c3`. Those runs pass
`-id` and `-ibf` or `-ib`; the working directory is read only by the two
external commands (`computeOrLoadBuscoData` and
`loadOrComputePfamDomains`), which are not reached then.

When a tool fails, upstream prints one line and exits with status 255.
abaqs-py printed a traceback and exited with status 1 until the change in
the next subsection.

### Exit status and error output

Changed on 2026-12-09. Before, abaqs-py ended with 2 on a command line
error (the argparse default) and with 1 and a traceback on every other
error. Upstream ends in three ways, read from `BatchHelper.runCli`,
`CliHelper.parseCli` and `ErrorExitException` and run with the jar of
`cbfe3c3` on the fixture:

| Kind | Upstream | abaqs-py before | abaqs-py now |
|---|---|---|---|
| commons-cli cannot parse the command line: no `-ig`, unknown option, option without its value | message on stderr, option table on stdout, `System.exit(-1)`: status 255 | argparse usage and message on stderr, status 2 | same text, status 255 |
| `ErrorExitException`: no scaffolds, "BUSCO analisys failed, rc=N", "Interpro analisys failed, rc=N", "No BUSCO output file produced" | the message alone on stderr, status 255 | traceback, status 1 | the message alone on stderr, status 255 |
| Any other exception: a file that does not exist, a tool that cannot be started, a gene code id that is not in the table | Java stack trace, status 1 | traceback, status 1 | unchanged |
| An option value that does not convert: `-g`, `-fw`, `-plb` not an integer, `-io`, `-ndc`, `-sdc` not a number, unknown `-mf` name | Java stack trace, status 1, before the first log line; values are converted in `runBatch` in a fixed order | argparse message, status 2 | traceback, status 1, before the first log line, same order |

Implementation: `scoring.ErrorExitException` (a `RuntimeError` with
`error_code` 255) is raised at the four places where upstream throws its
class of that name. `cli.run`, the entry point of the command, prints the
message and ends with the code; `cli.main` and `compute_abaqs` let the
exception pass. The parser ends with 255 on an error. The seven upstream
options above are no longer converted by argparse; `cli.main` converts
them after parsing, in the order of `ABAQS.runBatch`. The message of an
unknown `-mf` name is the upstream one ("accepted valuse").

Check: 26 command lines were run with both programs: 14 failures of the
first three kinds, among them every `ErrorExitException` site; 8 with a
value that does not convert, one of them with two such values; a BUSCO
string that cannot be read, which both programs accept; `-h`; no domains
and no InterProScan command; one run that succeeds. The exit status is
the same in 24. The
two others are deviations that section 7 lists: `-h` (upstream 255,
abaqs-py prints the help and ends with 0) and a run without `-id` and
`-icl` (upstream 1, abaqs-py 0). The text of a stack trace and of a
command line error is that of each language. `tests/test_error_exit.py`
(28 tests) holds the cases with the values the jar gave.

Not matched: Python `int` and `float` accept some texts that Java
`Integer.valueOf` and `Double.valueOf` reject, and the reverse (for
example `1_0` and a number with spaces around it in Python, `1d` in
Java). This is as before the change. Upstream builds the two id mappers
between the conversion of `-g` and that of `-io`; abaqs-py builds them
later, so with a bad mapper and a bad number the two programs can name
different errors. The status is 1 in both.

### Defect found on 2026-12-11: gzip file names

Upstream decides by the file name alone whether a file goes through
gzip. `FilesHelper` has

```java
public static final Pattern GZIP = Pattern.compile("(.+)\\.gz",Pattern.CASE_INSENSITIVE);
```

and `isGzip` is asked for every optionally gzipped input (annotation,
scaffolds, proteins, domains, BUSCO summary, gene code table, the two TE
lists, reference distribution) and for the three output files (`-o`,
`-og`, `-op`). The letter case of the ending does not matter.

The port differed in two places, in every release up to 2.0.0:

| Case | Upstream | abaqs-py up to 2.0.0 |
|---|---|---|
| Input file named `.GZ`, `.Gz` or `.gZ` (`-ig`, `-is`, `-ip`, `-id`, `-ibf`, `-ilr`, `-igc`, `-ite`, `-ise`) | read through gzip | opened as text: `UnicodeDecodeError`, exit status 1 |
| `-op` with a name ending in `.gz`, any letter case | written through gzip | written as plain text under that name |

Inputs named in lower case and the outputs `-o` and `-og` were handled
as upstream does.

How it was found: two open pull requests from another contributor
(pull requests 2 and 3 of the repository, an independent port to
`3059a80`) list behaviours of upstream. Each was run through `main` and
the jar of `cbfe3c3`. The result table and the filtered annotation of
the fixture `two_isoforms` of those pull requests, FASTA headers that
contain `;`, an annotation named `.GTF` in upper case, a GFF3 file in a
folder whose name contains `.gtf`, and protein sequences in lower case
all gave identical output. The two cases of the table did not.

Correction: `abaqs.sequence.is_gzip_name` is upstream's pattern;
`open_gzipped_or_plain` (every input) and the new `open_text_output`
(`-o`, `-og`, `-op`) use it.

Checks, against the jar of `cbfe3c3` on the fixture:

- Each of the nine input options with a file named in upper case, and
  `-igc` with one named in lower case: exit status 0 in both programs,
  result table and filtered annotation identical (ten runs).
- `-o r.TSV.GZ -og f.gff3.Gz -op p.fasta.GZ`: gzip files from both
  programs, identical after decompression.
- New argument set `gff3_gzip_upper_case_names`: annotation, scaffolds
  and domains from gzipped files named in upper case, `-op` to a name
  ending in `.FASTA.GZ`. All golden comparisons pass, the log line by
  line included. With the code of 2.0.0 the case stops with the error
  above.
- `tests/test_gzip_names.py`: the pattern, each input option on its own
  with `.gz` and `.GZ` against the plain file, the three outputs against
  their plain form, and `-op` to a `.GZ` name read back with `-ip`.

Effect on the results in this report: none. The real-genome runs used
input names ending in lower-case `.gz` or plain names, and none wrote
`-op` to a gzip name.

### Baseline before the port

abaqs-py at `229dcc7` against upstream Java on the fixture (`synth1.gff3`,
JGI domain table, `-ib 'C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758'`):

| Row | abaqs-py `229dcc7` | Java `3059a80`, before filtering |
|---|---|---|
| Total records | 82 | 83 |
| Protein lengths distribution factor | 0.3112 | 0.2876 |
| Incomplete genes factor | 0.5875 | 0.6154 |
| Transposable elements factor | 0.1250 | 0.1026 |
| Isoforms factor | 0.2500 | 0.2564 |
| ABAQS score | 0.3584 | 0.3550 |
| Second block | absent | present |

The Altalt1 baseline asked for in Phase 2 (abaqs-py at `229dcc7` against
Java) was not produced.

### Real genomes

Summary of the genome matrix of the handoff. "Pass" means: all 28 rows of
the result table identical as printed, `bins.tsv` and `computations.tsv`
within 1e-9, identical TE, incomplete, isoform and retained-mRNA sets.
Every run used the fixed `-ib` string, not the genome's BUSCO result.

| Portal | Organism | Gene models | Input | TE ids | Incomplete ids | Isoform groups | Result |
|---|---|---|---|---|---|---|---|
| Aalte1 | *Alternaria alternata* BMP0270 | 12,290 | GFF3 | 24 | 81 | 0 | pass |
| Altalt1 | *Alternaria alternata* MPI-PUGE-AT-0064 v1.0 | 13,086 | GFF3 | 19 | 665 | 0 | pass |
| Neucr2 | *Neurospora crassa* OR74A v2.0 | 10,785 | GFF2, converted | 118 | 4 | 898 | pass |
| Sclci1 | *Scleroderma citrinum* Foug A v1.0 | 21,012 | GFF2, converted | 7,482 | 4,541 | 0 | pass |
| Mycoli1 | *Mycena olivaceomarginata* | 97,030 | GFF2, converted | 3,484 | 22,674 | 0 | pass |
| Hanuv1 | *Hanseniaspora uvarum* AWRI3580 | 4,061 | GFF3 | 14 | 112 | 0 | pass |
| Alaesc1 | *Alaria esculenta* | | | | | | not run, blocked |

Alaesc1 is blocked by archived inputs at JGI. On 2026-12-07 the portal
listed `Alaesc1_AssemblyScaffolds_Repeatmasked.fasta.gz`,
`Alaesc1_GeneCatalog_proteins_20221109_IPR.tab.gz` and
`Alaesc1_ExternalModels_genes_20221109.gff3.gz` (the published annotation
the handoff asks for) as archived on tape; only
`Alaesc1_GeneCatalog_20221109.gff3.gz` was available. Restore requests had
failed twice for another portal on the same day (API 404, Globus 500), so
Ian decided to leave Alaesc1 unrun. The portal has an InterPro table for
the GeneCatalog proteins only, so the TE fraction of Table S5 (0.333) may
not be reproducible from portal files even after a restore. The TE-heavy
path that Alaesc1 was chosen for is covered by Sclci1 (7,482 TE models, TE
factor 0.3561).

Run by Ian on 2026-12-06 with `tests/parity/run_parity.sh`, abaqs-py at
`e70b0b3`, on WSL2 (Ubuntu 24.04). The jar was built on that machine by
`setup_env.sh` from a fresh clone at the pinned commit: OpenJDK 21.0.13.1,
Apache Maven 3.8.7, jar SHA-256
`85752a862cf5c56314d84cb00a5b9428c616201f04de0f40d43de244e832f020`.

Altalt1 (*Alternaria alternata* MPI-PUGE-AT-0064 v1.0). Inputs:
`Altalt1_GeneCatalog_20170627.gff3.gz`,
`Altalt1_AssemblyScaffolds_Repeatmasked.fasta.gz`,
`Altalt1_GeneCatalog_proteins_20170627_IPR.tab.gz`,
`-mg 'attributes:proteinId:.*->{0}'`, and the fixed string
`-ib 'C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758'` in place of a BUSCO
summary. Java and abaqs-py print the same value in every row:

| Row | Before filtering | After filtering |
|---|---|---|
| Total records | 13112 | 13093 |
| Total genes | 13086 | 13067 |
| Total scaffolds | 26 | 24 |
| Total proteins | 13086 | 13067 |
| Total proteins with domains | 8702 | 8698 |
| Total unique domains | 3579 | 3574 |
| Protein lengths distribution factor | 0.9116 | 0.9116 |
| Incomplete genes factor | 0.9745 | 0.9747 |
| Transposable elements factor | 0.0015 | 0.0000 |
| Isoforms count | 0 | 0 |
| Isoforms factor | 0.0000 | 0.0000 |
| BUSCO duplicated factor | 0.0040 | 0.0040 |
| BUSCO complete factor | 0.9930 | 0.9930 |
| ABAQS score | 0.9367 | 0.9374 |

| Comparison | Result |
|---|---|
| Result table, both blocks (28 rows) | identical as printed |
| `bins.tsv` | no difference beyond 1e-9 |
| `computations.tsv` | no difference beyond 1e-9 |
| TE mRNA ids | 19 and 19, identical sets |
| Incomplete mRNA ids | 665 and 665, identical sets |
| Isoform groups | 0 and 0 |
| Retained mRNA ids in `-og` | 13067 and 13067, identical sets |

Limits of this run: the BUSCO values are a fixed string, not the BUSCO
5.0.0 result of this genome, so the scores are not the published Altalt1
score (Target C). The gene catalog has no isoforms, so isoform selection
was not exercised by this genome. Runtime of this single run: Java 7.51 s,
abaqs-py 9.29 s.

Neucr2 (*Neurospora crassa* OR74A v2.0), run on 2026-12-07 with abaqs-py at
`ddbccb2` and the same jar. This portal publishes its filtered gene models
only as GFF2 (`Neucr2_GeneCatalog_genes_20130412.gff.gz`); the Broad GFF3
files of the portal are archived on tape and could not be obtained. The
GFF2 file was converted with `tests/parity/jgi_gff2_to_gff3.py` (10,785
models, each with CDS and a proteinId; one gene with one mRNA per model;
coordinates, strand, CDS phase and the `start_codon` and `stop_codon` lines
copied unchanged). Both programs read the same converted file. Other
inputs: `Neucr2_AssemblyScaffolds_Repeatmasked.fasta.gz`,
`Neucr2_GeneCatalog_proteins_20130412_IPR.tab.gz`,
`-mg 'attributes:proteinId:.*->{0}'` and the fixed `-ib` string above.
Java and abaqs-py print the same value in every row:

| Row | Before filtering | After filtering |
|---|---|---|
| Total records | 10787 | 9618 |
| Total genes | 10785 | 9616 |
| Total scaffolds | 20 | 7 |
| Total proteins | 10785 | 9616 |
| Total proteins with domains | 6110 | 5385 |
| Total unique domains | 2441 | 2438 |
| Protein lengths distribution factor | 1.0000 | 0.9999 |
| Incomplete genes factor | 0.9998 | 0.9998 |
| Transposable elements factor | 0.0109 | 0.0000 |
| Isoforms count | 898 | 0 |
| Isoforms factor | 0.0833 | 0.0000 |
| BUSCO duplicated factor | 0.0040 | 0.0040 |
| BUSCO complete factor | 0.9930 | 0.9930 |
| ABAQS score | 0.9499 | 0.9944 |

| Comparison | Result |
|---|---|
| Result table, both blocks (28 rows) | identical as printed |
| `bins.tsv` | no difference beyond 1e-9 |
| `computations.tsv` | no difference beyond 1e-9 |
| TE mRNA ids | 118 and 118, identical sets |
| Incomplete mRNA ids | 4 and 4, identical sets |
| Isoform groups | 898 and 898, identical |
| Retained mRNA ids in `-og` | 9616 and 9616, identical sets |

This run exercises isoform selection on real data. Limits: fixed BUSCO
string; input converted from GFF2, so it is not the file the paper used.
Table S1 lists an isoform fraction of 0.176 and ABAQS 0.8877 for Neucr2;
this run gives 0.0833 and 0.9499. The two are not comparable until the
run is repeated with the genome's BUSCO result, and the cause of the
isoform difference is not established (Target C). Runtime of this single
run: Java 5.16 s, abaqs-py 12.56 s.

Aalte1 (*Alternaria alternata* BMP0270), run on 2026-12-07 with abaqs-py at
`300cd88` and the same jar. Inputs: `Aalte1_GeneCatalog_20190828.gff3.gz`,
`Aalte1_AssemblyScaffolds_Repeatmasked.fasta.gz`,
`Aalte1_GeneCatalog_proteins_20190828_IPR.tab.gz` (unpacked by the browser
to `Aalte1_GeneModels_ExternalModels.gff3`, `Alternaria_alternata.allmasked`
and `domaininfo_ExternalModels.tab`), `-mg 'attributes:proteinId:.*->{0}'`
and the fixed `-ib` string above. Java and abaqs-py print the same value in
every row:

| Row | Before filtering | After filtering |
|---|---|---|
| Total records | 12423 | 12399 |
| Total genes | 12290 | 12266 |
| Total scaffolds | 178 | 129 |
| Total proteins | 12290 | 12266 |
| Total proteins with domains | 8492 | 8477 |
| Total unique domains | 3594 | 3578 |
| Protein lengths distribution factor | 0.9537 | 0.9537 |
| Incomplete genes factor | 0.9967 | 0.9967 |
| Transposable elements factor | 0.0020 | 0.0000 |
| Isoforms count | 0 | 0 |
| Isoforms factor | 0.0000 | 0.0000 |
| BUSCO duplicated factor | 0.0040 | 0.0040 |
| BUSCO complete factor | 0.9930 | 0.9930 |
| ABAQS score | 0.9687 | 0.9697 |

| Comparison | Result |
|---|---|
| Result table, both blocks (28 rows) | identical as printed |
| `bins.tsv` | no difference beyond 1e-9 |
| `computations.tsv` | no difference beyond 1e-9 |
| TE mRNA ids | 24 and 24, identical sets |
| Incomplete mRNA ids | 81 and 81, identical sets |
| Isoform groups | 0 and 0 |
| Retained mRNA ids in `-og` | 12266 and 12266, identical sets |

Limits: fixed BUSCO string; no isoforms in this gene catalog. The PLD
factor equals the Table S1 value for Aalte1 (0.953671) at 4 decimals. The
TE and incomplete fractions of Table S1 (0.000976 and 0.004638) differ
from this run (0.0020 and 0.0033); that comparison belongs to Target C.
Runtime of this single run: Java 4.84 s, abaqs-py 8.64 s.

Sclci1 (*Scleroderma citrinum* Foug A v1.0), run on 2026-12-07 with abaqs-py
at `ad34257` and the same jar. The portal publishes the gene catalog only
as GFF2; `Sclci1_GeneCatalog_genes_20120626.gff.gz` was converted with
`tests/parity/jgi_gff2_to_gff3.py` (21,012 models, each with CDS and a
proteinId). Other inputs: `Sclci1_AssemblyScaffolds_Repeatmasked.fasta.gz`,
`Sclci1_GeneCatalog_proteins_20120626_IPR.tab.gz`,
`-mg 'attributes:proteinId:.*->{0}'` and the fixed `-ib` string above.
Java and abaqs-py print the same value in every row:

| Row | Before filtering | After filtering |
|---|---|---|
| Total records | 21014 | 13532 |
| Total genes | 21012 | 13530 |
| Total scaffolds | 938 | 485 |
| Total proteins | 21012 | 13530 |
| Total proteins with domains | 6512 | 5958 |
| Total unique domains | 2291 | 2282 |
| Protein lengths distribution factor | 0.6634 | 0.6634 |
| Incomplete genes factor | 0.8352 | 0.9203 |
| Transposable elements factor | 0.3561 | 0.0000 |
| Isoforms count | 0 | 0 |
| Isoforms factor | 0.0000 | 0.0000 |
| BUSCO duplicated factor | 0.0040 | 0.0040 |
| BUSCO complete factor | 0.9930 | 0.9930 |
| ABAQS score | 0.6290 | 0.7771 |

| Comparison | Result |
|---|---|
| Result table, both blocks (28 rows) | identical as printed |
| `bins.tsv` | no difference beyond 1e-9 |
| `computations.tsv` | no difference beyond 1e-9 |
| TE mRNA ids | 7482 and 7482, identical sets |
| Incomplete mRNA ids | 4541 and 4541, identical sets |
| Isoform groups | 0 and 0 |
| Retained mRNA ids in `-og` | 13530 and 13530, identical sets |

This is the largest TE and incomplete sets compared so far. Limits: fixed
BUSCO string; input converted from GFF2. The converted file carries the
`start_codon` and `stop_codon` lines of the GFF2 file, and both programs
use such features in the incomplete-gene rule. Table S1 lists for Sclci1
PLD 0.5968, TE 0.0934, incomplete 0.3807, isoforms 0.0138 and ABAQS
0.5682; this run gives PLD 0.6634, TE 0.3561, an incomplete factor of
0.8352 and no isoforms. The causes are not established (Target C).
Runtime of this single run: Java 6.68 s, abaqs-py 16.95 s.

Mycoli1 (*Mycena olivaceomarginata*), run on 2026-12-07 with abaqs-py at
`5606130` and the same jar. `Mycoli1_GeneCatalog_genes_20171218.gff.gz`
(GFF2) was converted with `tests/parity/jgi_gff2_to_gff3.py` (97,030
models, each with CDS and a proteinId). Other inputs:
`Mycoli1_AssemblyScaffolds_Repeatmasked.fasta.gz`,
`Mycoli1_GeneCatalog_proteins_20171218_IPR.tab.gz`,
`-mg 'attributes:proteinId:.*->{0}'` and the fixed `-ib` string above.
Java and abaqs-py print the same value in every row:

| Row | Before filtering | After filtering |
|---|---|---|
| Total records | 97032 | 93548 |
| Total genes | 97030 | 93546 |
| Total scaffolds | 4040 | 3225 |
| Total proteins | 97030 | 93546 |
| Total proteins with domains | 27779 | 27419 |
| Total unique domains | 3466 | 3450 |
| Protein lengths distribution factor | 0.6487 | 0.6487 |
| Incomplete genes factor | 0.8811 | 0.8809 |
| Transposable elements factor | 0.0359 | 0.0000 |
| Isoforms count | 0 | 0 |
| Isoforms factor | 0.0000 | 0.0000 |
| BUSCO duplicated factor | 0.0040 | 0.0040 |
| BUSCO complete factor | 0.9930 | 0.9930 |
| ABAQS score | 0.7387 | 0.7518 |

| Comparison | Result |
|---|---|
| Result table, both blocks (28 rows) | identical as printed |
| `bins.tsv` | no difference beyond 1e-9 |
| `computations.tsv` | no difference beyond 1e-9 |
| TE mRNA ids | 3484 and 3484, identical sets |
| Incomplete mRNA ids | 22674 and 22674, identical sets |
| Isoform groups | 0 and 0 |
| Retained mRNA ids in `-og` | 93546 and 93546, identical sets |

This is the largest gene set compared so far. Limits: input converted from
GFF2; fixed BUSCO string, so the high BUSCO duplication for which this
genome is in the matrix (Table S1: D 0.212) is not exercised. Table S1
lists PLD 0.6475, TE 0.0303, incomplete 0.1297 and ABAQS 0.6690; this run
gives PLD 0.6487, TE 0.0359 and an incomplete factor of 0.8811 (Target C).
Runtime of this single run: Java 32.65 s, abaqs-py 89.78 s.

Hanuv1 (*Hanseniaspora uvarum* AWRI3580), run on 2026-12-07 with abaqs-py at
`ee0ee50` and the same jar. Inputs as unpacked from the portal downloads:
`Hanuv1.ExternalModels.gff3` (native GFF3 gene models),
`Hanseniaspora_uvarum_AWRI3580.allmasked` (repeat-masked assembly),
`domaininfo_ExternalModels.tab` (InterPro table),
`-mg 'attributes:proteinId:.*->{0}'` and the fixed `-ib` string above.
Java and abaqs-py print the same value in every row:

| Row | Before filtering | After filtering |
|---|---|---|
| Total records | 4080 | 4066 |
| Total genes | 4061 | 4047 |
| Total scaffolds | 18 | 16 |
| Total proteins | 4061 | 4047 |
| Total proteins with domains | 3118 | 3111 |
| Total unique domains | 2212 | 2206 |
| Protein lengths distribution factor | 1.0000 | 1.0000 |
| Incomplete genes factor | 0.9862 | 0.9862 |
| Transposable elements factor | 0.0034 | 0.0000 |
| Isoforms count | 0 | 0 |
| Isoforms factor | 0.0000 | 0.0000 |
| BUSCO duplicated factor | 0.0040 | 0.0040 |
| BUSCO complete factor | 0.9930 | 0.9930 |
| ABAQS score | 0.9860 | 0.9876 |

| Comparison | Result |
|---|---|
| Result table, both blocks (28 rows) | identical as printed |
| `bins.tsv` | no difference beyond 1e-9 |
| `computations.tsv` | no difference beyond 1e-9 |
| TE mRNA ids | 14 and 14, identical sets |
| Incomplete mRNA ids | 112 and 112, identical sets |
| Isoform groups | 0 and 0 |
| Retained mRNA ids in `-og` | 4047 and 4047, identical sets |

Limits: fixed BUSCO string, so the low completeness for which this genome
is in the matrix (Table S1: 0.803) is not exercised. PLD (1.0000) and the
incomplete fraction (1 - 0.9862 = 0.0138) equal the Table S1 values (1 and
0.013790) at 4 decimals; the TE fraction (0.0034) differs from Table S1
(0.002216) (Target C). Runtime of this single run: Java 2.42 s, abaqs-py
2.58 s.

## 4. Drift rows and their evidence

"Golden" means the differential test against Java output in
`tests/test_parity_goldens.py`; unit tests are in `tests/test_scoring_units.py`.

| # | Area | Evidence |
|---|---|---|
| 1 | BUSCO duplication term `D/(1+D)` | `test_composite_score_uses_d_over_one_plus_d`; golden `gff3_default`, `gff3_cutoffs_paper` (D = 11.9%) |
| 2 | Composite as a pure function | `abaqs.scoring.composite_score`; `test_composite_score_*`; ABAQS row of every golden; `tests/test_published_tables.py` (section 1) |
| 3 | Reference distribution | `test_bundled_reference_distribution_is_the_upstream_one` (7,093 records); golden `gff3_default` vs `gff3_reference_f1123e3` (old file through `-ilr`) |
| 4 | TE list | `test_bundled_te_lists` (147 known, 160 suspected) |
| 5 | TE rule | `test_te_rule`; TE id sets of every golden; `gff3_cutoffs_nan`, `gff3_cutoffs_paper`, `gff3_masker_*` |
| 6 | Suspected cutoff default 0.90 | `test_default_suspected_cutoff_is_090`; golden defaults |
| 7 | Isoform factor, iterative grouping | `test_longest_isoform_is_kept`, `test_equal_length_tie_follows_java_hashset_order`; isoform groups of every golden; `gff3_overlap_*` |
| 8 | Incomplete genes | `test_is_incomplete`, `test_incomplete_factor_uses_all_gene_records_as_denominator`; incomplete id sets of every golden; `gff3_gene_code_4` |
| 9 | Translation | `test_translation_*`; `-op` FASTA byte-identical to Java (`gff3_external_commands`, `gff3_proteins_fasta_width_60`); incomplete events carry the full protein sequence |
| 10 | Second pass | "after filtering" block and `-og` file of every golden; `test_filtered_clone_drops_empty_genes_and_unused_scaffolds` |
| 11 | Gene record creation | `test_coding_predicate_needs_gene_parent_and_cds`, `test_unknown_record_type_is_skipped_and_children_become_top_level`; count rows of every golden |
| 12 | GFF3, GTF, GenBank-style GFF | golden `gtf_default`, `genbank_gff3`, `gff3_to_gtf_output`, `gtf_to_gff3_output`; `test_gtf_parsing_*`, `test_parser_is_chosen_by_file_name` |
| 13 | Default `-mg` is `id:` | `test_gff_protein_id_mapper*`; golden defaults and `gff3_jgi_ids` |
| 14 | Default domains regex | `test_default_domains_mapper_reads_interproscan_and_jgi_lines`, `test_pattern_transformer_flags_named_groups_and_comment`; golden `gff3_jgi_ids`, `gff3_domains_mapper_custom` |
| 15 | Domain counts | rows "Total proteins with domains" and "Total unique domains" of every golden |
| 16 | Output format | result file byte-identical in every golden; `test_java_format_fixed_*` |
| 17 | `-icl`, `-bcl`, `-wd`, `-og`, `-vo` | golden `gff3_external_commands` (stand-in tools); `-og` and `-vo` in every golden |
| 18 | `bins.tsv`, `computations.tsv` | byte-identical in every golden |
| 19 | Overlap mapping | isoform groups of every golden, including the chain, nested, end-of-strand and tie models |

## 5. Upstream behaviour reproduced on purpose

Each item was confirmed against Java output on the fixture unless marked.

1. The incomplete-gene test never flags internal stop codons: its loop
   tests `protein[0]` at every position. The loop fires only for a protein
   of three or more residues whose first residue is a stop codon; with a
   `start_codon` child and a passed stop test such a model is incomplete
   (section 3, Defect found on 2026-12-08; golden `gff3_leading_stop`).
2. Incomplete, TE and isoform factors divide by the number of gene records.
3. BUSCO strings without `%` are divided by 100. `-ib 'C:720[S:630,D:90],...'`
   gives completeness 7.2 and a negative ABAQS score (-0.2499 on the fixture).
4. A BUSCO summary file without a total gives NaN factors. Read from code and
   unit-tested; not run against Java.
5. Every mRNA of a multi-mRNA gene starts as its own isoform set. Sets merge
   only when the overlap mapping reports the pair. A set that never merges
   still counts as one isoform group (`mRNA_25a`, `mRNA_25b`).
6. The overlap mapping ranks candidates with a reversed comparator, so a
   feature pairs with its lowest-overlap neighbour first. A model nested
   completely inside another is not called an isoform when a third model
   overlaps the outer one slightly (`mRNA_38`, `mRNA_39`, `mRNA_40`), and only
   two of three chained models are grouped (`mRNA_35`, `mRNA_36`, `mRNA_37`).
7. An mRNA without CDS gets the CDS span `Integer.MAX_VALUE..Integer.MIN_VALUE`.
   It sorts last on its scaffold and strand and hides an overlapping pair at
   the end of that strand (`mRNA_46`, `mRNA_47` not grouped; `mRNA_49`,
   `mRNA_50` grouped).
8. A non-TE model that overlaps a longer TE model is removed as a non-longest
   isoform, and the TE model is removed as TE; neither is in the filtered
   annotation (`mRNA_41`, `mRNA_42`).
9. `Total records` includes the `##FASTA` marker record.
10. `-mf TO_DOT` gives the same result as `-mf TO_N`.
11. `bins.tsv` and `computations.tsv` are written once per pass into the same
    folder; the files left on disk describe the second pass.
12. Numbers are printed like Java `%.4f`: half-up rounding of the shortest
    decimal representation. Python `%.4f` differs in some cases, for example
    0.30815 prints as 0.3082 in Java.
13. With `-v`, the log line "Total collected N mRNA records for analisys
    after filtering" shows the count before filtering: `ABAQS.java` line 388
    passes `geneRecords.size()`, not `filteredGeneRecords.size()`. The
    fixture gives 78 in both lines; 51 models are left. abaqs-py printed 51
    until 2026-12-09 and now prints 78. No result depends on it.

Items 1, 3 and 7 have an opt-in correction: `--fix-internal-stops`,
`--fix-busco-counts` and `--fix-zero-cds` (section 7). The default is the
upstream behaviour.

## 6. Tie cases and iteration order

The handoff expected equal-length isoform ties to be implementation dependent.
They are reproducible: Java picks the first element of a stable sort over the
iteration order of a `HashSet<GeneRecord>`, and the hash of a `GeneRecord`
derives from the hash of the mRNA id string. abaqs-py computes the same hash
and bucket order (`java_string_hash`, `java_hash_order`, `_JavaHashSet`). All
11 tie groups of the fixture (two-way, three-way, GFF3 and GTF) keep the same
mRNA as Java. No tie case is excluded from the pass set.
`--fix-isoform-ties` replaces the hash order with a rule that does not depend
on it: among isoforms of equal protein length the lowest mRNA id is kept
(section 7).

The same emulation orders the gene records map, the PLD maps and the scaffold
maps. This is why the intermediate files are byte-identical and not only
within 1e-9.

Limits of the emulation:

- Buckets that Java converts to trees (more than 8 colliding keys in a table
  of at least 64 buckets) are not modelled. With string ids this needs many
  ids that collide in the same bucket; a difference would show in the
  intermediate files of a real genome run.
- `FeatureTrack` in Java iterates a `HashSet` of objects with identity hash
  codes. That order is not defined and can change between JVM runs. abaqs-py
  uses GFF order. The order matters only when two candidate pairs have exactly
  the same overlap or two features have the same effective start.
  `--shuffle-seed N` replaces the order with a seeded shuffle; seeds 1 to 3
  changed no result on any fixture case. On real genomes this is the place
  where Java itself may not be reproducible.

### Order dependence of upstream, shown on a public genome

Found on 2026-12-07 while preparing public test genomes for Phase 6. The
upstream result is not a function of its inputs when several transcripts
have the same CDS span.

Input: *Drosophila melanogaster* BDGP6.54 from Ensembl release 63 (GFF3 and
soft-masked top-level FASTA), 30,802 coding mRNAs in 13,986 genes; 19,092
mRNAs share their CDS span with another mRNA. Ensembl leaves `ID` off exon
and UTR records, and both programs stop on a record without `ID`, so an
`ID` was added to those records. The domains table is synthetic
(`tests/parity/synthetic_domains.py`, seed 1). Same input files and BUSCO
string in every run, development container, OpenJDK 21.0.13.1:

| Run | Isoforms count before | Isoforms count after | ABAQS before | ABAQS after |
|---|---|---|---|---|
| Java `3059a80`, no `-v` (two runs, identical bytes) | 8,422 | 1,804 | 0.8581 | 0.9338 |
| Java `3059a80`, `-v -vo` | 8,430 | 1,817 | 0.8580 | 0.9333 |
| Java `3059a80`, JVM option `-XX:hashCode=0` | 8,417 | 1,802 | 0.8581 | 0.9338 |
| Java `3059a80`, JVM option `-XX:hashCode=2` | 8,465 | 1,850 | 0.8575 | 0.9325 |
| Java `3059a80` with the two collections below made insertion-ordered, `-v -vo` | 8,466 | 1,851 | 0.8575 | 0.9325 |
| abaqs-py, `-v -vo` | 8,466 | 1,851 | 0.8575 | 0.9325 |

Cause: `FeatureTrack.features` is a `HashSet<FeatureGeneric>` and
`mappedPairs` in `mapTwoTracksByPositionOverlap` is a
`HashMap<FeatureGeneric, FeaturePair>`. `FeatureGeneric` does not define
`hashCode`, so both iterate in the order of JVM identity hash codes. That
order decides which candidate is tried first when overlaps or starts are
equal. It changes with JVM options and with program options that have
nothing to do with the computation (`-v`). With a fixed command line on one
JVM the result repeated.

Check that the port itself is exact: a diagnostic build of upstream with
`new LinkedHashSet<>()` and `new LinkedHashMap<>()` in those two places, and
nothing else changed, agrees with abaqs-py in every row of both blocks, in
`bins.tsv` and `computations.tsv`, and in the sets of TE (1,183), incomplete
(328), isoform-group (10,317) and retained (14,770) models. abaqs-py uses
GFF order, which is what the insertion-ordered build uses. The diagnostic
build exists only in the development container and was not published.

Consequences:

- Target B as "identical to the upstream jar" cannot be met on an
  annotation of this kind, because the upstream jar does not agree with
  itself between `-v` and no `-v`. The pinned jar and abaqs-py differ here
  by 36 to 49 in the isoforms count (of about 8,450) and by up to 0.0013 in
  the score.
- The six JGI genomes and *Neurospora crassa* NC12 from Ensembl Fungi 63
  (10,813 mRNAs, 904 isoform groups, 1,334 mRNAs sharing a CDS span) pass
  against the pinned jar, so they do not reach this case.
- For annotations with many alternative transcripts, the reference for
  parity is the insertion-ordered build.

Second case, found on 2026-12-08. A large input was built for timing
(section 12): nine copies of the Neurospora NC12 annotation and assembly,
with scaffold and feature names given a suffix per copy (895,136 GFF
lines, 376 Mb, 97,317 proteins). One copy passes against the pinned jar.
The nine copies do not:

| Row, block after filtering | Java `3059a80` | abaqs-py | Java with insertion-ordered collections |
|---|---|---|---|
| Total records | 104,384 | 104,380 | 104,380 |
| Total genes | 93,650 | 93,646 | 93,646 |
| Total proteins | 85,163 | 85,159 | 85,159 |
| Total proteins with domains | 63,075 | 63,083 | 63,083 |
| Protein lengths distribution factor | 0.9942 | 0.9941 | 0.9941 |

The block before filtering and every other row are identical. 350
retained mRNAs are in the output of the pinned jar only and 346 in that of
abaqs-py only. The insertion-ordered build agrees with abaqs-py byte for
byte in the result table, `bins.tsv` and `computations.tsv`, and retains
the same mRNAs. Each copy has the content of the single-copy run that
passes, and making the two collections insertion-ordered removes the
difference, so it is the same order dependence as on Drosophila: with more
objects in the JVM the pinned jar picks differently between equal
candidates. Mycoli1 has about as many gene models (97,030) and passes
against the pinned jar; whether a real genome reaches this case depends on
how many of its transcripts tie, not on its size alone.

## 7. Deviations from upstream

| Deviation | Default | Reason |
|---|---|---|
| No `-id` and no `-icl`: Java stops with a NullPointerException in `loadOrComputePfamDomains`. abaqs-py continues with no domains and logs a warning. | on | Java gives no result to match. Kept from the earlier port. |
| Gene record without protein, isoform candidate that is not a gene record, CDS outside the scaffold, missing scaffold, phase `.` on the first CDS: Java stops with an exception. abaqs-py raises `ValueError` and names the record. | on | Same outcome (no result), clearer message. |
| Log lines go to stderr; Java writes them to stdout. Layout, level names and messages are those of upstream, line for line, with the exceptions listed below the table (Log lines). | on | Keeps stdout for the result table. |
| `-h`, `--help` and `--version`. Upstream has none of them and ends with 255 on `-h`. | on | Usual for a Python command. |
| Command line error: argparse usage and message, both on stderr. Upstream prints "Error parsing command line: ..." on stderr and its option table on stdout. The exit status is 255 in both. | on | Keeps stdout for the result table. |
| `-mg` also accepts a bare attribute name (`-mg proteinId`). | accepted | Old abaqs-py syntax. Java rejects it. |
| `--busco-auto-run`: BUSCO auto-discovery and auto-run (compleasm, then BUSCO) when no `-ib`, `-ibf` or `-bcl` is given. Without the flag missing BUSCO data means completeness 1 and duplication 0, as in Java. | off | Python extension. It was on by default before 2026-12-06; `--no-busco-auto-run` is still accepted and changes nothing. `tests/test_busco_auto_run.py`. |
| `--fix-busco-counts`: BUSCO strings without `%` are read as counts. | off | Correction of item 3 in section 5. |
| `--fix-internal-stops`: a model whose protein has a stop codon before its last position is incomplete. | off | Correction of item 1 in section 5. `tests/test_fix_flags.py`. |
| `--fix-zero-cds`: mRNAs without CDS are left out of isoform detection, so they cannot hide an overlapping pair. | off | Correction of item 7 in section 5. `tests/test_fix_flags.py`. |
| `--fix-isoform-ties`: among isoforms of equal protein length the lowest mRNA id is kept (numeric parts compared as numbers). | off | Tie-break that does not depend on Java hash order (section 6). The groups are the same; the kept member can differ. `tests/test_fix_flags.py`. |
| `--shuffle-seed`: diagnostic for order dependence. | off | Section 6. |

### Log lines

State before 2026-12-09 (release 2.0.0). Measured on the fixture with
`-v -vo -op -og` and the jar of `cbfe3c3`: upstream wrote 324 log lines,
abaqs-py 255. The 69 lines that only upstream wrote were of six kinds:

| Lines only upstream wrote | Count on the fixture | Source |
|---|---|---|
| Java runtime, VM, vendor and memory (with `-v`) | 4 | `ABAQS.java` line 1183 (`showJava`) |
| "Ignored unrecognized GFF/GTF record: '...'" for each empty line and each comment line that is not a directive | 2 | `GFF3Data.java` line 58 |
| "Top records counts by type", "All records counts by type" and one line per type | 13 | `ABAQS.java` lines 296 and 300 |
| "Processed N(P%) features, mapped: N" (with `-v`) | 4 | `FeatureTrack.java` line 58 |
| "Potentially invalid protein sequence", then the FASTA header and the sequence, for each protein that is not made of amino acid letters with at most one stop at the end, when proteins are written (`-op`, `-bcl`, `-icl`) | 45 | `ABAQS.java` line 1171 |
| "All done, time:..." | 1 | `ABAQS.java` line 457 |

The other 255 lines were the same in both programs as a set, in the same
order except for the 20 lines "mRNA id:'...' is isoform, will be
removed". The prefix of a line had another layout (one field for date
and time, `ERROR` where Java writes `SEVERE`).

Ported on 2026-12-09 (after release 2.0.0). abaqs-py now writes all six
kinds, in the same place, with the same level and text, and its lines
have upstream's layout: `INFO|2026-12-09|05:16:24.495|ABAQS|1|message`.
On the same fixture run both programs write 324 lines. What still
differs, and why:

| Difference | Reason |
|---|---|
| The four runtime lines describe the Python interpreter ("Python Runtime: CPython 3.13.18 (...)", "Python VM: ...", "Python Vendor: N/S", "Python Memory: UNLIMITED" or the address space limit in MiB). | There is no JVM. "N/S" is upstream's text for a property that is not set. |
| Date, time and the run time in the last line. | Run dependent in both programs. |
| "Processed N(P%) features": N and P can differ by a few features (82 against 81 on the fixture). N counts features that are taken up again after a displacement, and how often that happens depends on the iteration order of a `HashSet` with identity hash codes (section 6). Upstream gives 81, 82 or 83 for the same input in different runs. The number of mapped pairs is the same. | Undefined in upstream. |
| Record types with equal counts in the two lists of counts by type. Upstream groups by a `HashMap` keyed by an enum, whose hash is the identity hash; the order of such types changes with the command line. abaqs-py lists them in the order of `Gff3Type`. | Undefined in upstream. |
| Lines "mRNA id:'...' is isoform, will be removed": the groups whose longest records share a bucket of upstream's result map (`HashMap<GeneRecord, Set<GeneRecord>>`). Their order follows the insertion order, which goes back to the order of the mapped pairs, an identity hash order. abaqs-py reproduces the order of the buckets and the order inside each group; inside one bucket the groups can be swapped. On the fixture upstream itself gives three different orders over the 21 argument sets. | Undefined in upstream. |
| A line with fewer than eight columns and a known record type: upstream stops with an exception, abaqs-py drops the line and now logs it as ignored. | Deviation kept from the earlier port. |

Checks:

- Fixture, `-v -vo -op -og`: 324 lines in both logs; 317 are equal at
  the same position after date, time, runtime text, run time and the
  count of processed features are left out; the other 7 are type lines
  with equal counts (3) and isoform lines of groups in one bucket (4).
- Golden cases: the upstream log of each of the 21 argument sets is
  stored (`log.txt.gz`) and `tests/test_parity_goldens.py` compares the
  log of abaqs-py with it line by line. The two undefined orders are
  compared as `parity_events.comparable_log` describes: types with
  equal counts sorted, groups of one bucket sorted, and a check that the
  buckets come in rising order. All 21 pass. Without `-v` the logs of
  the 21 argument sets are equal line by line (run once by hand).
- Neurospora crassa (Ensembl, section 12): 21,588 lines in both logs
  with `-v -op`, equal under the same comparison; 1,063 isoform lines,
  of which 127 stand at another position (groups in one bucket).
- Drosophila melanogaster (Ensembl): the first 81,967 lines of both
  logs, everything before isoform detection, are equal at the same
  position. After that the isoform result itself differs between the
  programs for this genome (section 6), so the lines differ too.
- No output file changes: result table, filtered annotation, bins and
  computations of abaqs-py are byte-identical before and after the
  change on Neurospora, Drosophila and the large synthetic input.

Cost. Upstream writes one warning for every `###` line of a GFF3 file,
so abaqs-py now does too: 16,962 more lines on the Ensembl Drosophila
file, 1,366 more on Neurospora. Together with the count by type, which
walks the record tree once, this adds run time. Development container,
medians of five runs taken in turns, code before and after the change,
without `-v`:

| Input | Before, s | After, s | Log lines before | Log lines after |
|---|---|---|---|---|
| Neurospora | 1.47 (1.37 to 1.54) | 1.50 (1.48 to 1.61) | 1,366 | 2,732 |
| Drosophila | 6.44 (5.97 to 6.60) | 6.74 (6.59 to 6.94) | 16,964 | 33,926 |
| Large synthetic input | 13.01 (11.97 to 13.25) | 13.01 (12.75 to 13.14) | 12,078 | 24,156 |

With `-v` on Drosophila, three runs: 8.63 s (8.04 to 8.83) before, 8.95 s
(8.59 to 9.23) after. The Java hash order of the isoform groups is
computed with `-v` only; without `-v` nothing reads that order. The
timing on the six JGI genomes (section 12) is not repeated with this
code.

The comparison tools read the decisions from the log (TE, incomplete,
isoform groups) and compare them as sets, as before.

Public API changes: `compute_abaqs` returns `ABAQSResult` with `.before` and
`.after` (`ABAQSPassResult`); `print_result` writes the two-block table;
`gff3_protein_id_attr` is kept as a deprecated alias of
`gff3_protein_id_mapper`. Since 2026-12-09 `compute_abaqs` raises
`ErrorExitException` (a `RuntimeError`) where it raised `RuntimeError`
for a failed tool and `ValueError` for missing scaffolds.

## 8. Findings about upstream

Not changed in abaqs-py. Items 3, 6, 7, 8 and 10 of section 5 are candidates
for an upstream report. Others:

- Default arguments fail: without `-id` or `-icl` upstream stops with a
  NullPointerException (`ret.size()` on a null map).
- `-bcl` runs the tool in the working directory, passes `--in busco-proteins.fasta`
  as a bare file name and reads results from `<wd>/busco/busco-output`, while
  the FASTA is in `<wd>/busco/`. A plain `busco` executable does not find the
  input. It works when the command changes into `$[working-dir]`, as the
  docker example in the source does. Upstream changed this in `cbfe3c3`
  (section 3): the tool now runs in `<wd>/busco` and gets an absolute `--in`.
- Since `cbfe3c3`, the two external commands need an absolute working
  directory. BUSCO is started in `<wd>/busco` and gets `--out_path
  <wd>/busco` as given. BUSCO reads a relative `--out_path` from the
  folder it runs in, so it writes to `<wd>/busco/<wd>/busco/busco-output`,
  while the program reads `<wd>/busco/busco-output` and stops with "No
  BUSCO output file produced". This includes the default: without `-wd`
  and with `TMPDIR` unset the working directory is `.`, and `-bcl` fails
  after BUSCO has finished. InterProScan is started in `<wd>` and gets
  `--input`, `--outfile` and `--tempdir` relative to the folder the
  program runs in, so with a relative `-wd` other than `.` it looks for
  `<wd>/<wd>/interpro/...` and both programs stop with "Interpro analisys
  failed"; with `.` it works. An absolute `-wd`, or `TMPDIR` set to an
  absolute path, works with both. Shown with stand-in tools, the BUSCO
  one placing its result as the BUSCO 5.0.0 source does; not run with a
  real BUSCO or InterProScan. Corrected on 2026-12-09: this item said
  before that a run without `-wd` works.
- The upstream README gives NaN as the default of `-sdc`; the code uses 0.90.
- The paper describes a 50% masking threshold for suspected-only proteins and
  does not describe the 20% no-domain rule. `gff3_cutoffs_paper` records the
  Java result for `-sdc 0.5 -ndc 0.2`.
- With `-ndc NaN` every model without domains is called TE. `gff3_cutoffs_nan`
  (`-ndc NaN -sdc NaN`) calls 70 of 78 models TE; 61 of them have no domains.
- `pom.xml` sets `<release>11</release>`; the paper says Java 21 or later.
- The isoform result depends on JVM identity hash codes when several
  transcripts share a CDS span. On *Drosophila melanogaster* the isoform
  count changes between a run with `-v` and a run without (section 6,
  Order dependence). Two insertion-ordered collections in `FeatureTrack`
  remove the dependence.
- A GFF3 record without an `ID` attribute stops upstream ("Missing ID
  attribute"). Ensembl GFF3 files have exon and UTR records without `ID`.
  abaqs-py stops in the same way.
- With `-v` the log line "Total collected N mRNA records for analisys
  after filtering" shows the count before filtering (section 5, item 13).
- An option value that is not a number, or an unknown `-mf` name, ends
  upstream with a Java stack trace and status 1; a command line that
  commons-cli rejects ends with a message, the option table and status
  255 (section 3, Exit status and error output).

## 9. Reproducing

```bash
python3 -m pytest tests -q
```

573 tests pass, none is skipped (Linux). No Java needed.

Sixteen tests start `bash` scripts or the commands `true` and `false` in
place of the external tools (marker `posix_tools`, set in
`tests/conftest.py`), the 22 tests of `tests/test_external_commands.py`
do the same, and four tests of `tests/test_phase6_tools.py` read the peak
memory of a child process with `os.wait4`. On a system without these
they are skipped. Ian ran the suite of 2.0.0 plus the log port (`44da4d2`)
under Windows on 2026-12-11: 459 tests passed, 22 were skipped, and 41
failed or stopped in set-up. All 41 were of these kinds or compared a path
that the test itself had joined with `\`; none showed a defect of the
package. The skips and the path comparison were added after that run.
Ian ran the suite again under Windows with them (`1872790`): 530 passed,
42 were skipped, one failed. The failing test compared `bins.tsv` of the
new argument set byte for byte, and git had written that expected file
with CRLF line ends: `.gitattributes` set `* text=auto` and exempted
nothing. The older fixture files in that checkout had LF line ends from
an earlier checkout, which hid the problem; a fresh clone made with
`core.autocrlf=true` failed 23 tests. `tests/fixtures/**` is now `-text`.
In a fresh clone with `core.autocrlf=true`, made on Linux, all 573 tests
pass. Ian ran the suite under Windows with that change after refreshing
the fixture files: 531 passed, 42 were skipped, none failed.

An existing checkout under Windows keeps the files it has already
written. To refresh them, delete `tests/fixtures` and restore it with
`git checkout -- tests/fixtures`.

Line coverage of `abaqs/` (section 12):

```bash
python3 -m pip install coverage
```

```bash
python3 -m coverage run --source=abaqs -m pytest tests -q
```

```bash
python3 -m coverage report
```

For the current JAR and reference regeneration commands see
[Reproduction](#reproduction) above. Only regenerate the inputs in a disposable
checkout using `python3 tests/fixtures/generate_fixtures.py`.

`tests/fixtures/data/synth1.proteins.fasta` is the `-op` output of the upstream
jar for `gff3_default`; it is not written by the generator.

Real genome, Java against Python, with intermediate files and per-model sets:

```bash
RAW_DIR=/path/to/jgi/files GENOME=Altalt1 BUSCO_SUMMARY=/path/to/short_summary.txt bash tests/parity/run_parity.sh
```

`run_parity.sh` passes `-mg 'attributes:proteinId:.*->{0}'` by default, because
JGI domain tables use the `proteinId` attribute and the upstream default is now
the mRNA id. `EXTRA_ARGS` adds options to both tools, for example
`EXTRA_ARGS="-sdc NaN"` or `EXTRA_ARGS="-ilr /path/to/old-reference.tsv.gz"` for
Phase 5.

Target C, one genome in the six configurations of Phase 5 (March and September
reference distribution, `-sdc` NaN, 0.50 and 0.90), with the published row next
to the result:

```bash
GENOME=Neucr2 GFF3=... SCAFFOLDS=... DOMAINS=... BUSCO_SUMMARY=/path/to/short_summary.txt bash tests/parity/run_target_c.sh
```

The March file is `tests/fixtures/data/reference-proteins-length-distribution.f1123e3.tsv.gz`
(identical to upstream `7698d35` of 2026-03-10); the September file is the bundled
default (upstream `a1aefd7` of 2026-09-03).

Phase 6, one genome: 10 runs of each program (wall time, peak memory, output
digests), then abaqs-py without and with each correction flag:

```bash
GENOME=Neucr2 GFF3=... SCAFFOLDS=... DOMAINS=... BUSCO_SUMMARY=/path/to/short_summary.txt bash tests/parity/run_phase6.sh
```

Results go to `~/abaqs-parity/phase6/<genome>/`. `STEPS=metrics` or `STEPS=fixes`
runs one half; `RUNS` sets the number of runs per program.

A public genome without a domains table (section 12, Optimisation): write a
synthetic table, then run `run_parity.sh` with `GFF3_ID_MAPPER=` (empty, the
mRNA id):

```bash
python3 tests/parity/synthetic_domains.py annotation.gff3 domains.tsv
```

Published tables:

```bash
python3 tests/published/export_tables.py
```

```bash
python3 -m pytest tests/test_published_tables.py -q
```

## 10. Open items

1. Target A is closed except for 5 S4 rows. The S4 sheet has 93 rows: 88
   have a row in S5 (and in S1B under the same identifier) and are tested; 5
   (Chabra1, Cyapar1, Dunsal1_1, Pico_ML_1, Tetstr1) have no row in S1A, S1B
   or S5 and cannot be recomputed from published components.
2. Phase 4 on real genomes: six of seven pass (section 3). Open parts:
   - Alaesc1 is not run. Its repeat-masked assembly, InterPro table and
     published gene models are archived at JGI and need a restore request.
   - The runs of section 3 used a fixed BUSCO string. The 36 runs of
     section 11 use each genome's BUSCO 5.0.0 summary and pass.
   - Neucr2, Sclci1 and Mycoli1 were run on GFF2 gene catalogs converted
     with `tests/parity/jgi_gff2_to_gff3.py`.
     `Neucr2.filtered_proteins.BroadModels.gff3.gz` is archived at JGI.
3. Phase 5 is done for six genomes (section 11). Not established: which
   rule set produced the published TE, isoform and incomplete fractions
   (section 11, Open questions).
4. `README.md` was rewritten on 2026-12-06 at Ian's request, before the
   real-genome part of Phase 4. It states parity for the synthetic fixtures
   and for the six real genomes run (Aalte1, Altalt1, Neucr2, Sclci1,
   Mycoli1, Hanuv1).
5. The port was developed as one change and committed in a few logical
   commits, not one commit per drift row group. Section 4 maps each row to its
   tests.
6. Phase 6 (section 12). The baseline (wall time, peak memory,
   determinism, correction-flag counts, agreement with Table S1) is
   recorded for the six JGI genomes at `cffac69`. abaqs-py was profiled
   and optimised on 2026-12-07 and checked on the synthetic fixtures, on
   two public genomes and, with `run_parity.sh` at `aecbe1a`, on the six
   JGI genomes: all pass. The timing of the optimised code on the six
   genomes is recorded: after the first round abaqs-py was slower than
   Java on the two largest genomes (1.30 times on Sclci1, 1.67 times on
   Mycoli1). Ian profiled Mycoli1; a second round (`834ea10`, 2026-12-08)
   followed that profile. Target B passes on the six genomes with that
   code and its timing is recorded (run by Ian at `5a501bc`). Open part:
   abaqs-py is still slower than Java on Mycoli1 (1.24 times). Reading
   the scaffolds FASTA and building gene records, 13 % and 10 % of the
   Mycoli1 profile, were unchanged by that round. Ian profiled Mycoli1
   again at `5a501bc`; a third round (`b2d5c99`) followed. Target B passes
   on the six genomes with that code and its timing is recorded (run by
   Ian at `83a87c1`): abaqs-py takes less time than Java on five genomes
   and 1.17 times the Java time on Mycoli1. After three rounds no single
   stage dominated; the remaining time was work on the record tree, one
   Python object per GFF line. A fourth round (`d03675f`) changes that
   structure and is checked and timed in the development container
   (section 12, Optimisation, fourth round). Target B passes on the six
   genomes with that code and its timing is recorded (run by Ian at
   `4ba0ad4`): abaqs-py takes less time than Java on all six genomes,
   0.94 times the Java time on Mycoli1. The part that was open, abaqs-py
   slower than Java on Mycoli1, is closed for the timed configuration
   (GFF3 input, no `-v`). Not measured: GTF input, which still runs the
   code of the third round, and repeated runs with `-v`. All six
   genomes are also timed with their inputs on the Linux file system
   (section 12, end): 0.30 to 0.78 times the Java time.
7. Closed 2026-12-07: `pyproject.toml` declared `biopython>=1.79`, which
   no module of `abaqs/` imports. The dependency was removed at Ian's
   request (section 12, Install footprint).
8. Upstream commit `cbfe3c3` is ported (section 3). Open part: Target B
   on the six real genomes is not repeated against a jar of `cbfe3c3`
   (the commit does not touch the code those runs reach). Closed
   2026-12-09: the exit status and the form of the error output follow
   upstream (section 3, Exit status and error output).
9. Closed 2026-12-09: the six kinds of log lines that only upstream
   wrote are ported, and the lines "is isoform, will be removed" follow
   upstream's order where upstream defines one (section 7, Log lines).
   What cannot be matched is listed there: three orders or counts that
   depend on JVM identity hash codes, and the runtime lines.
10. Closed 2026-12-11: gzip file names are recognised as upstream does,
    in any letter case and for `-op` (section 3, Defect found on
    2026-12-11). The test suite also runs under Windows: 531 pass and
    42 are skipped (section 9).

## 11. Target C: comparison with Table S1

Report only. Nothing in this section gates the port.

### BUSCO inputs

BUSCO 5.0.0 (Bioconda build `py_1`, HMMER 3.4, Python 3.13) in proteins mode,
run by Ian on 2026-12-06. The input of each run is the protein set abaqs-py
translates from the GFF3 and writes with `-op`, which is the set `-bcl` hands
to BUSCO in both programs (all models, stop characters kept). BUSCO downloaded
the lineage datasets dated 2024-01-08.

| Genome | Lineage | n | C | S | D | Printed by BUSCO | Table S1 completeness | Table S1 allelic |
|---|---|---|---|---|---|---|---|---|
| Neucr2 | `fungi_odb10` | 758 | 758 | 695 | 63 | C:100.0%, D:8.3% | 1.000 | 0.083 |
| Sclci1 | `fungi_odb10` | 758 | 748 | 733 | 15 | C:98.7%, D:2.0% | 0.987 | 0.020 |
| Aalte1 | `fungi_odb10` | 758 | 752 | 750 | 2 | C:99.2%, D:0.3% | 0.992 | 0.001 |
| Altalt1 | `fungi_odb10` | 758 | 753 | 751 | 2 | C:99.4%, D:0.3% | 0.993 | 0.001 |
| Mycoli1 | `fungi_odb10` | 758 | 729 | 567 | 162 | C:96.2%, D:21.4% | 0.961 | 0.212 |
| Hanuv1 | `saccharomycetes_odb10` | 2137 | 1715 | 1711 | 4 | C:80.3%, D:0.2% | 0.803 | 0.003 |
| Hanuv1 | `fungi_odb10` | 758 | 496 | 494 | 2 | C:65.5%, D:0.3% | 0.803 | 0.003 |
| Hanuv1 | `ascomycota_odb10` | 1706 | 989 | 987 | 2 | C:58.0%, D:0.1% | 0.803 | 0.003 |

Findings:

- Neucr2 and Sclci1 reproduce both published BUSCO values exactly.
- Table S1 does not use one lineage for all genomes. Five genomes fit
  `fungi_odb10`. Hanuv1 fits `saccharomycetes_odb10` (0.803) and neither
  `fungi_odb10` (0.655) nor `ascomycota_odb10` (0.580). `--auto-lineage-euk`
  for every genome does not explain this, because it would not select
  `fungi_odb10` for Neurospora. How the lineage was chosen per genome is
  not known.
- Aalte1, Altalt1 and Mycoli1 differ from Table S1 by one duplicated group.
  The published values fit BUSCO's printed percentages with the same number
  of complete groups and one duplicated group fewer: Aalte1 S 751 and D 1
  (99.1% + 0.1% = 99.2%), Altalt1 S 752 and D 1 (99.2% + 0.1% = 99.3%),
  Mycoli1 S 568 and D 161 (74.9% + 21.2% = 96.1%). This is an inference from
  the rounded published values. The cause of the one-group difference is not
  established; candidates are the dataset revision, the HMMER version and
  the protein set (the paper may have used the JGI proteins file).
- The published completeness and allelic values look like the percentages
  BUSCO prints (one decimal; C is the sum of the rounded S and D). 0.961 for
  Mycoli1 cannot be a ratio of counts with n = 758 (728/758 = 0.960,
  729/758 = 0.962). With `-ibf` both programs compute the ratios from the
  counts, so a run with the summary file can differ from the printed
  percentage in the fourth decimal (Altalt1: 753/758 = 0.9934, printed
  99.4%).

The summary files are on Ian's machine, in `<genome>/busco_<genome>/` inside
the ignored per-genome folders; the Hanuv1 file that matches Table S1 is in
`Hanuv1/busco_Hanuv1_saccharomycetes/`.

### Components

Run by Ian on 2026-12-06 with `tests/parity/run_target_c.sh` at commit
`c6529fe`: per genome six configurations (March or September reference
distribution, `-sdc` NaN, 0.50 or 0.90), each run with Java `3059a80` and
abaqs-py on the same inputs and the genome's BUSCO summary from the table
above (Hanuv1: `saccharomycetes_odb10`).

Java against Python: all 36 runs pass the full comparison of
`run_parity.sh`, and both programs print the same value in all 84 cells of
every genome's table.

Values are fractions as in Table S1: incomplete is 1 minus the incomplete
genes factor, allelic is D/(1 - D) of the BUSCO duplicated factor. Both
carry the rounding of the four printed decimals.

Default configuration (September reference, `-sdc 0.90`) against Table S1:

| Genome | Source | Completeness | TE | Isoforms | PLD | Incomplete | Allelic | ABAQS |
|---|---|---|---|---|---|---|---|---|
| Aalte1 | Table S1 | 0.9920 | 0.0010 | 0.0000 | 0.9537 | 0.0046 | 0.0010 | 0.9695 |
| Aalte1 | before filtering | 0.9921 | 0.0020 | 0.0000 | 0.9537 | 0.0033 | 0.0026 | 0.9689 |
| Aalte1 | after filtering | 0.9921 | 0.0000 | 0.0000 | 0.9537 | 0.0033 | 0.0026 | 0.9699 |
| Altalt1 | Table S1 | 0.9930 | 0.0010 | 0.0014 | 0.9115 | 0.0255 | 0.0010 | 0.9376 |
| Altalt1 | before filtering | 0.9934 | 0.0015 | 0.0000 | 0.9116 | 0.0255 | 0.0026 | 0.9375 |
| Altalt1 | after filtering | 0.9934 | 0.0000 | 0.0000 | 0.9116 | 0.0253 | 0.0026 | 0.9383 |
| Hanuv1 | Table S1 | 0.8030 | 0.0022 | 0.0000 | 1.0000 | 0.0138 | 0.0030 | 0.9019 |
| Hanuv1 | before filtering | 0.8025 | 0.0034 | 0.0000 | 1.0000 | 0.0138 | 0.0019 | 0.9017 |
| Hanuv1 | after filtering | 0.8025 | 0.0000 | 0.0000 | 1.0000 | 0.0138 | 0.0019 | 0.9030 |
| Mycoli1 | Table S1 | 0.9610 | 0.0303 | 0.0000 | 0.6475 | 0.1297 | 0.2120 | 0.6690 |
| Mycoli1 | before filtering | 0.9617 | 0.0359 | 0.0000 | 0.6487 | 0.1189 | 0.2137 | 0.6719 |
| Mycoli1 | after filtering | 0.9617 | 0.0000 | 0.0000 | 0.6487 | 0.1191 | 0.2137 | 0.6828 |
| Neucr2 | Table S1 | 1.0000 | 0.0002 | 0.1760 | 1.0000 | 0.0003 | 0.0830 | 0.8877 |
| Neucr2 | before filtering | 1.0000 | 0.0109 | 0.0833 | 1.0000 | 0.0002 | 0.0831 | 0.9212 |
| Neucr2 | after filtering | 1.0000 | 0.0000 | 0.0000 | 0.9999 | 0.0002 | 0.0831 | 0.9629 |
| Sclci1 | Table S1 | 0.9870 | 0.0934 | 0.0138 | 0.5968 | 0.3807 | 0.0200 | 0.5682 |
| Sclci1 | before filtering | 0.9868 | 0.3561 | 0.0000 | 0.6634 | 0.1648 | 0.0198 | 0.6233 |
| Sclci1 | after filtering | 0.9868 | 0.0000 | 0.0000 | 0.6634 | 0.0797 | 0.0198 | 0.7688 |

Reference distribution. PLD before filtering at `-sdc 0.90`:

| Genome | March file | September file | Table S1 |
|---|---|---|---|
| Aalte1 | 1.0000 | 0.9537 | 0.9537 |
| Altalt1 | 0.9765 | 0.9116 | 0.9115 |
| Mycoli1 | 0.6949 | 0.6487 | 0.6475 |
| Sclci1 | 0.7107 | 0.6634 | 0.5968 |
| Hanuv1 | 1.0000 | 1.0000 | 1.0000 |
| Neucr2 | 1.0000 | 1.0000 | 1.0000 |

Suspected-TE cutoff. TE fraction before filtering (the same with both
reference files), and the model counts behind it. The published fractions
are whole numbers of models over the model totals of the files used here:

| Genome | Models | `-sdc NaN` | `-sdc 0.50` | `-sdc 0.90` | Table S1 | TE models at 0.90 | TE models in Table S1 |
|---|---|---|---|---|---|---|---|
| Aalte1 | 12,290 | 0.0319 | 0.0020 | 0.0020 | 0.0010 | 24 | 12 |
| Altalt1 | 13,086 | 0.0291 | 0.0015 | 0.0015 | 0.0010 | 19 | 13 |
| Hanuv1 | 4,061 | 0.0436 | 0.0037 | 0.0034 | 0.0022 | 14 | 9 |
| Neucr2 | 10,785 | 0.0694 | 0.0109 | 0.0109 | 0.0002 | 118 | 2 |
| Mycoli1 | 97,030 | 0.0617 | 0.0366 | 0.0359 | 0.0303 | 3,484 | 2,940 |
| Sclci1 | 21,012 | 0.3889 | 0.3592 | 0.3561 | 0.0934 | 7,482 | 1,963 |

Incomplete models before filtering:

| Genome | Gene models read from | This run | Table S1 |
|---|---|---|---|
| Altalt1 | GFF3 gene catalog | 334 | 334 |
| Hanuv1 | GFF3 external models | 56 | 56 |
| Aalte1 | GFF3 external models | 41 | 57 |
| Neucr2 | converted GFF2 | 2 | 3 |
| Mycoli1 | converted GFF2 | 11,535 | 12,585 |
| Sclci1 | converted GFF2 | 3,462 | 7,999 |

Findings:

- Reference distribution: the September file is the one behind the
  published PLD. It reproduces Aalte1 exactly and Altalt1 within 0.0001,
  and is within 0.0012 for Mycoli1; the March file is off by 0.05 to 0.07
  in all three. Hanuv1 and Neucr2 are 1.0000 with both files and do not
  discriminate. Sclci1 matches with neither.
- Suspected-TE cutoff: none of the three values reproduces the published
  TE fraction. `-sdc NaN` gives TE fractions from 2 times (Mycoli1) to several
  hundred times (Neucr2) the published ones and is ruled out as the published configuration under the TE rule
  of `3059a80`. `-sdc 0.50` and `-sdc 0.90` differ by at most 0.0031 and
  both give more TE models than Table S1 in every genome.
- The model totals are the published ones: every published TE and
  incomplete fraction is a whole number of models over the model total of
  the file used here, including the three converted GFF2 catalogs. The
  gene sets therefore appear to be the ones behind Table S1, and the
  differences to come from the rules, not from the inputs.
- Incomplete models: exact for Altalt1 and Hanuv1. Table S1 has more
  incomplete models in the other four. In the three converted catalogs the
  `start_codon` and `stop_codon` lines of the GFF2 file make a model
  complete in both programs, which lowers the count; whether that explains
  the whole difference is not tested. Aalte1 has no converted input, and
  its difference is explained (2026-12-07, section 12): with
  `--fix-internal-stops` abaqs-py counts 57 incomplete models, the
  published count. The flag adds 1 model in Sclci1 and none in Neucr2 and
  Mycoli1, so it does not explain the three converted catalogs.
- Isoforms: Table S1 has isoforms for Neucr2 (0.1760), Sclci1 (0.0138) and
  Altalt1 (0.0014). The runs find isoform groups only in Neucr2 (898 groups
  with 1,953 models; 898/10,785 = 0.0833). The published isoform fractions
  are not whole numbers of models over the model total, so they were
  computed over a different set or with a different rule.
- ABAQS: the default configuration, before filtering, is within 0.0006 of
  the published score for Aalte1, within 0.0001 for Altalt1, within 0.0002
  for Hanuv1 and within 0.0029 for Mycoli1. Neucr2 (0.9212 against 0.8877)
  and Sclci1 (0.6233 against 0.5682) are not reproduced; the first differs
  in isoforms and TE, the second in TE, incomplete models and PLD.
- Which block: the published TE fractions are not zero, so Table S1
  corresponds to the block before filtering.

### Open questions

Upstream changed the rules after the September reference file
(`a1aefd7`, 2026-09-03), which is one candidate for the differences above:

- `95d05e0` and `23bc083` (2026-10-01, "Fixed TE computations"): the
  default of `-sdc` changed from NaN to 0.90, the rule for models without
  domains (masked CDS above `-ndc`) was switched on, a suspected domain
  counts only when the model has no other domain, Pfam identifiers are
  compared in lower case, and PF13391 was added to the TE list.
- `9b5ede0` and `881e312` (2026-09-29 and 2026-09-30): isoform filtering
  and the duplication term D/(1 + D).
- `01c5a60` and `f9cde31` (2026-11-03 and 2026-11-04): translation of
  incomplete first CDS segments and the incomplete-gene rule.

The published scores use D/(1 + D) (Target A), which upstream has had
since 2026-09-29. Before 2026-10-01 the upstream TE rule counted every
model with a suspected domain, which gives more TE models than the
current rule, not fewer as in Table S1.

The Aalte1 count points to one rule (section 12): Table S1 appears to
count a model with an internal stop codon as incomplete. `f9cde31`
contains that rule (its code
comment reads "inner stop codon"), but its loop tests `protein[0]` at every
position, so `3059a80` does not apply it to internal stop codons
(section 5, item 1). Counting the
16 Aalte1 models with an internal stop codon gives the published 57.

Not established: whether Table S1 was produced by an earlier upstream
commit or by the MycoCosm implementation the tool was ported from. A run
of an earlier upstream commit on Aalte1 or Neucr2 would test the first.
None of this is a port defect: Java `3059a80` and abaqs-py agree in every
run.

The per-genome tables are on Ian's machine in
`~/abaqs-parity/target_c/<genome>/<genome>_target_c.tsv`.

## 12. Phase 6: improvement metrics

Started 2026-12-07. Done: the correction flags, the measurement tools, test
coverage, install footprint, the baseline for the six JGI genomes, and an
optimisation that changes no output, measured on two public genomes and on
the six JGI genomes.

### Rule

Default output stays the upstream output. The golden tests
(`tests/test_parity_goldens.py`) run without any flag and still pass
byte for byte; `tests/test_fix_flags.py::test_flags_are_off_by_default`
checks the defaults. Each correction is a separate flag, so its effect can
be counted on its own.

### Correction flags

| Flag | Upstream behaviour (section 5) | With the flag | Effect on the fixture (78 models) |
|---|---|---|---|
| `--fix-internal-stops` | item 1: an internal stop codon never makes a model incomplete (a stop codon as first residue can) | a stop codon before the last position makes the model incomplete | 1 more incomplete model (`mRNA_16`): 30 to 31 |
| `--fix-zero-cds` | item 7: an mRNA without CDS gets an empty span, sorts last on its strand and can hide an overlapping pair | mRNAs without CDS are left out of isoform detection | 1 more isoform group (`mRNA_46`, `mRNA_47`): 20 to 21; 1 more model removed |
| `--fix-isoform-ties` | section 6: among isoforms of equal protein length Java keeps the first in hash order | the lowest mRNA id is kept | same 20 groups; the kept member changes in 4 groups, so 8 models swap between kept and removed |
| `--fix-busco-counts` | item 3: `-ib` values without `%` are divided by 100 | values without `%` are read as counts | ABAQS before filtering -0.2499 without the flag, 0.3345 with it, which is the score from the summary file |

`--fix-busco-counts` cannot change the classification of a model. It matters
only when BUSCO data is given as a count string with `-ib`; with `-ibf` both
programs compute the ratios from the counts.

On the fixture, score before filtering: strict 0.3345, `--fix-internal-stops`
0.3310, `--fix-zero-cds` 0.3328, `--fix-isoform-ties` 0.3345 (the first pass
counts groups, not members), all three 0.3294. After filtering: 0.4134,
0.4076, 0.4175, 0.4357 and 0.4346. The fixture was built to contain these
cases; the numbers say nothing about how often they occur in real
annotations.

### How each metric is measured

| Metric | Method | Tool |
|---|---|---|
| Wall time | 10 runs per program with `-o`, `-og` and `-vo`; run 1 is reported on its own, the median of runs 2 to 6 is the warm figure. The file cache is not dropped before run 1 (that needs root), so run 1 is "cache state not controlled", not a cold figure. | `tests/parity/phase6_metrics.py` |
| Peak memory | maximum resident set size from the kernel's resource usage record (`wait4`), the figure `/usr/bin/time -v` prints; median of runs 2 to 6 | same |
| Determinism | SHA-256 of the result table, the filtered annotation, `bins.tsv` and `computations.tsv` of all 10 runs; the number of distinct digests per file is reported. Every abaqs-py run is a new process with a new string hash seed. | same |
| Correctness fixes | abaqs-py in process, without flags and with each flag; models whose incomplete, TE or removed status differs from the strict run | `tests/parity/fix_flag_effects.py` |
| Agreement with the paper | mean absolute difference to the genome's published row over completeness, TE, isoforms, PLD, incomplete and allelic, for the strict run and each flag | same |
| Test coverage | `coverage run --source=abaqs -m pytest tests` | section 9 |
| Install footprint | file and folder sizes after `pip wheel`, `pip install` into an empty virtual environment, and the upstream Maven build | below |

`tests/parity/run_phase6.sh` runs the first two tools for one genome. The
metrics output names the CPU, the memory, the Java and Python versions and the
abaqs-py commit.

### Wall time, peak memory and determinism

Baseline, abaqs-py commit `cffac69`, run by Ian on 2026-12-07 on his machine
(AMD Ryzen 7 5800H, 16 logical CPUs, 54.9 GiB, WSL2 kernel 6.6.87.2, OpenJDK
21.0.13.1, Python 3.14.3). Input files are on the Windows drive (`/mnt/c`);
the Altalt1 files are gzip files, the others are plain text. 10 runs per
program; "median" is the median of runs 2 to 6. Each genome ran with its
own BUSCO 5.0.0 summary file and default options.

| Genome | Gene models | Java first run (s) | Java median (s) | Java range (s) | Java peak (MiB) | abaqs-py first run (s) | abaqs-py median (s) | abaqs-py range (s) | abaqs-py peak (MiB) | Time, abaqs-py to Java | Memory, abaqs-py to Java | Distinct outputs, Java | Distinct outputs, abaqs-py |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Hanuv1 | 4,061 | 2.21 | 2.02 | 1.93 to 2.16 | 929 | 2.47 | 2.40 | 2.38 to 2.49 | 85 | 1.19 | 0.09 | 1, 1, 1, 1 | 1, 1, 1, 1 |
| Neucr2 | 10,785 | 4.57 | 4.87 | 4.77 to 5.16 | 1,829 | 9.74 | 10.03 | 9.86 to 10.10 | 362 | 2.06 | 0.20 | 1, 1, 1, 1 | 1, 1, 1, 1 |
| Aalte1 | 12,290 | 4.68 | 4.57 | 4.53 to 4.93 | 1,803 | 8.80 | 8.32 | 8.08 to 9.04 | 290 | 1.82 | 0.16 | 1, 1, 1, 1 | 1, 1, 1, 1 |
| Altalt1 | 13,086 | 7.30 | 7.36 | 7.06 to 8.19 | 1,389 | 9.02 | 8.56 | 8.34 to 8.88 | 316 | 1.16 | 0.23 | 1, 1, 1, 1 | 1, 1, 1, 1 |
| Sclci1 | 21,012 | 6.40 | 6.53 | 6.29 to 7.42 | 1,885 | 14.08 | 14.19 | 13.92 to 14.51 | 649 | 2.17 | 0.34 | 1, 1, 1, 1 | 1, 1, 1, 1 |
| Mycoli1 | 97,030 | 29.87 | 30.12 | 29.40 to 31.63 | 5,039 | 83.11 | 81.76 | 80.15 to 83.01 | 3,871 | 2.71 | 0.77 | 1, 1, 1, 1 | 1, 1, 1, 1 |

Rows are in order of the number of gene models. The ranges are those of
runs 2 to 6.

Reading the table:

- Time: at the baseline abaqs-py is slower than Java on all six genomes,
  from 1.16 times (Altalt1) to 2.71 times (Mycoli1). This is what the
  handoff expected. Leaving Altalt1 aside, the ratio is 1.19 on the
  smallest genome, 1.82 to 2.17 on the three genomes of 10,000 to 21,000
  models and 2.71 on the largest. Altalt1 is the only genome read from
  gzip files. Java takes 7.36 s on it against 4.57 s on Aalte1,
  an assembly of the same species with a similar number of models;
  abaqs-py takes 8.56 s against 8.32 s. Why Java is slower there was not
  examined. No speed improvement is claimed for these figures; they are
  the starting point for the optimisation below.
- Memory: abaqs-py has the lower peak on all six genomes, 0.09 to 0.77
  times the Java figure. Java ran with default JVM settings. Its peak
  resident size follows the default heap policy, which scales with the
  memory of the machine (54.9 GiB here), so the Java column is what the
  JVM took, not what the computation needs. It also varies between
  identical runs: over the 10 runs from 1,766 to 3,283 MiB on Sclci1 and
  from 4,625 to 6,369 MiB on Mycoli1. The abaqs-py figure is what the
  process needs and varies by at most 3 MiB between runs. On Mycoli1 that
  need is 3.9 GiB. The comparison is "as each program runs out of the
  box".
- Determinism: both programs wrote identical bytes in all 10 runs for all
  four output files on all six genomes.
- Java tie cases: Neucr2 is the only one of the six with isoform groups
  (898). Among isoforms of equal protein length Java keeps the first in
  hash order (section 6); under `--fix-isoform-ties` 482 Neucr2 models
  change between kept and removed (below), so the hash order decides
  there. The choice was the same in all 10 Java runs, and abaqs-py
  reproduces it. The order dependence found on Drosophila (section 6)
  appears between different option sets, not between repeats of one
  command, and none of the six JGI genomes shows it.

Synthetic fixture (78 gene models, 64 kb), in the development container
(Intel Xeon 2.30 GHz, 4 logical CPUs, 15.7 GiB, OpenJDK 21.0.13.1, Python
3.13.18), 10 runs each:

| Program | First run (s) | Median of runs 2 to 6 (s) | Range (s) | Median peak memory (MiB) | Distinct outputs (table, annotation, bins, computations) |
|---|---|---|---|---|---|
| Java | 0.38 | 0.33 | 0.32 to 0.42 | 91 | 1, 1, 1, 1 |
| abaqs-py | 0.14 | 0.14 | 0.14 to 0.17 | 23 | 1, 1, 1, 1 |

On an input this small the figures measure start-up (JVM against the Python
interpreter), not throughput. They do not predict the real-genome result.
Both programs wrote identical bytes in all 10 runs.

### Install footprint

Measured in the development container on 2026-12-07.

| | abaqs-py | Java ABAQS |
|---|---|---|
| Package | wheel `abaqs-1.0.0-py3-none-any.whl`: 72,911 bytes; 0.24 MiB installed | `abaqs-jar-with-dependencies.jar`: 1,208,502 bytes (`abaqs.jar` alone: 400,588 bytes) |
| Declared dependencies | none | 2: `commons-cli` 1.11.0 and `commons-lang3` 3.20.0, both inside the jar |
| Needed to run | Python 3.9 or later | a Java runtime |
| Needed to build | pip | a JDK and Maven. Here: OpenJDK 21 286 MiB, Maven 3.9.11 10.5 MiB, local Maven repository after the build 34.9 MiB (69 jars) |

Until 2026-12-07 `pyproject.toml` declared `biopython>=1.79`. No module of
`abaqs/` imports it; the code uses the standard library only. pip installed
2 packages for it (biopython 1.88 and numpy 2.5.5, 67 MiB), so the
installed size was about 68 MiB, of which 0.24 MiB was abaqs-py. The
dependency was removed at Ian's request. Check after the removal: the wheel
installed into an empty virtual environment with pytest only (no biopython,
no numpy), 301 tests pass. The optional compleasm and BUSCO runs keep their
own requirements (README, Installation).

### Test coverage

573 tests. Line coverage of `abaqs/`: 93 % (2,652 statements, 193 not run).
Before the optimisation tests were added it was 77 % with 301 tests; the
new tests run the command line in process on every golden argument set.

| Module | Statements | Not run | Coverage |
|---|---|---|---|
| `abaqs/__init__.py` | 1 | 0 | 100 % |
| `abaqs/cli.py` | 112 | 4 | 96 % |
| `abaqs/features.py` | 210 | 16 | 92 % |
| `abaqs/scoring.py` | 1,456 | 125 | 91 % |
| `abaqs/sequence.py` | 870 | 45 | 95 % |
| `abaqs/__main__.py` | 3 | 3 | 0 % |

`abaqs/__main__.py` and `abaqs.cli.run` are run by the tests only in child
processes, which this measurement does not follow. Upstream has no test suite (no `src/test` at
`3059a80`).

### Correctness fixes and agreement with the paper on real genomes

`run_phase6.sh` prints, per genome, the table of models that change
classification under each flag and the mean absolute difference to Table S1
for the strict run and each flag. Run by Ian on 2026-12-07 at `cffac69`.

Models whose classification differs from the strict run (incomplete in the
first pass, or removed by the filtering step):

| Genome | Gene models | `--fix-internal-stops`: incomplete changed | `--fix-zero-cds`: removed changed | `--fix-isoform-ties`: removed changed | All three: incomplete, removed changed |
|---|---|---|---|---|---|
| Hanuv1 | 4,061 | 0 | 0 | 0 | 0, 0 |
| Neucr2 | 10,785 | 0 | 0 | 482 | 0, 482 |
| Aalte1 | 12,290 | 16 | 0 | 0 | 16, 0 |
| Altalt1 | 13,086 | 0 | 0 | 0 | 0, 0 |
| Sclci1 | 21,012 | 1 | 0 | 0 | 1, 0 |
| Mycoli1 | 97,030 | 0 | 0 | 0 | 0, 0 |

No flag changes the TE status of a model in any genome.

Mean absolute difference to the published row over completeness, TE,
isoforms, PLD, incomplete and allelic, block before filtering:

| Genome | Table | Strict | `--fix-internal-stops` | `--fix-zero-cds` | `--fix-isoform-ties` | All three |
|---|---|---|---|---|---|---|
| Hanuv1 | S1A | 0.00047 | 0.00047 | 0.00047 | 0.00047 | 0.00047 |
| Neucr2 | S1A | 0.01728 | 0.01728 | 0.01728 | 0.01728 | 0.01728 |
| Aalte1 | S1A | 0.00068 | 0.00046 | 0.00068 | 0.00068 | 0.00046 |
| Altalt1 | S1A | 0.00066 | 0.00066 | 0.00066 | 0.00066 | 0.00066 |
| Sclci1 | S1A | 0.09323 | 0.09323 | 0.09323 | 0.09323 | 0.09323 |
| Mycoli1 | S1A | 0.00334 | 0.00334 | 0.00334 | 0.00334 | 0.00334 |

The same measure on the block after filtering, strict run: Hanuv1 0.00064,
Neucr2 0.02942, Aalte1 0.00069, Altalt1 0.00079, Sclci1 0.07920, Mycoli1
0.00743. With `--fix-internal-stops`: Aalte1 0.00047, Sclci1 0.07918; the
others do not change.

BUSCO summary given as a count string with `-ib` (score before filtering):

| Genome | String | From the summary file | Upstream reading | `--fix-busco-counts` |
|---|---|---|---|---|
| Hanuv1 | `C:1715[S:1711,D:4],F:23,M:399,n:2137` | 0.9017 | -0.1408 | 0.9017 |
| Neucr2 | `C:758[S:695,D:63],F:0,M:0,n:758` | 0.9212 | -0.4878 | 0.9212 |
| Aalte1 | `C:752[S:750,D:2],F:4,M:2,n:758` | 0.9689 | -0.4335 | 0.9689 |
| Altalt1 | `C:753[S:751,D:2],F:2,M:3,n:758` | 0.9375 | -0.4181 | 0.9375 |
| Sclci1 | `C:748[S:733,D:15],F:8,M:2,n:758` | 0.6233 | -0.3728 | 0.6233 |
| Mycoli1 | `C:729[S:567,D:162],F:11,M:18,n:758` | 0.6719 | -0.4159 | 0.6719 |

Findings:

- `--fix-internal-stops` changes 16 models in Aalte1, 1 in Sclci1 and none
  in the other four. In Aalte1 the incomplete count goes from 41 to 57,
  and 57 / 12,290 = 0.004637917 is the published fraction to the last
  printed digit (`tests/published/S1A.csv`). The counts agree; the sets
  cannot be compared, because the paper does not list the models. This
  indicates that Table S1 counts a model with an internal stop codon as
  incomplete. The composite does not follow: ABAQS before filtering goes from 0.9689
  to 0.9683 against the published 0.9695, because the TE fraction (0.0020
  against 0.0010) and the allelic fraction (0.0026 against 0.0010) still
  differ. In Sclci1 the count goes from 3,462 to 3,463 against the
  published 7,999.
- `--fix-zero-cds` changes no model in any of the six genomes. The case it
  corrects exists in the fixture; these six annotations do not contain it.
- `--fix-isoform-ties` changes 482 models in Neucr2 and none elsewhere,
  because no other genome has isoform groups. No component changes: the
  first pass counts groups, and the number of models removed stays 1,169.
  The flag changes which models are written to the filtered annotation,
  not the score.
- Agreement with Table S1: the only change at the precision shown is
  Aalte1 under `--fix-internal-stops` (0.00068 to 0.00046 before
  filtering). The flags do not explain the differences for Neucr2 and
  Sclci1 (section 11).
- BUSCO count string: the upstream reading gives a negative score for all
  six genomes (-0.14 to -0.49). With `--fix-busco-counts` the score equals
  the one from the summary file in all six.

### Optimisation

Done on 2026-12-07 in the development container, after the baseline. The
JGI files are not in the container, so two public genomes were used:

- *Neurospora crassa* NC12, Ensembl Fungi release 63: 10,813 coding mRNAs,
  41 Mb, 904 isoform groups;
- *Drosophila melanogaster* BDGP6.54, Ensembl release 63: 30,802 coding
  mRNAs, 144 Mb, 8,466 isoforms counted.

Both with `ID` added to records that lack it and a synthetic domains table
(`tests/parity/synthetic_domains.py`, seed 1; section 6).

Baseline: abaqs-py took 2.83 times the Java time on Neurospora and 4.22
times on Drosophila. This confirms the expectation of the handoff that pure
Python is slower, and by more than the baseline on the JGI genomes showed
(1.16 to 2.71 times, on another machine and Python version).

Profile (`cProfile`) of the baseline on Drosophila, share of the run:

| Part | What it did |
|---|---|
| Cyclic garbage collector, about half of the wall time | re-scanned several million live record objects; not visible in `cProfile`, measured by running once with the collector off (68 s to 33 s) |
| Isoform detection | cloned the whole annotation in every round (10 clones in the two passes) and scanned the whole isoform map on every merge |
| Translation | one slice, `upper()`, regular-expression match and dictionary lookup per codon |
| Masked CDS fraction | a Python-level loop over every CDS base |
| GFF3 reading and writing | unescaping and escaping character by character |

The handoff suggested prefix sums of masked bases and an interval index for
the overlap mapping. The profile did not point there: counting masked bases
per segment is now a C-level operation, and the overlap mapping itself was
under 2 % of the run.

Changes, none of which alters a result:

1. Isoform detection builds each round's overlap track from the list of
   mRNA records and the ids excluded so far instead of cloning the
   annotation. This is used when no mRNA has a gene or mRNA below it;
   otherwise the cloning path runs as before. Each isoform set keeps the
   keys that point at it, so a merge no longer scans the map.
2. The cyclic garbage collector is paused inside `compute_abaqs` and
   switched back on afterwards if it was on. Reference counting still
   frees everything that is not in a cycle. In the cloning path a
   collection is run after each round.
3. Translation upper-cases an ASCII sequence once and maps triplets through
   a cache; a codon missing from the table falls back to the old loop, which
   reports its position. Non-ASCII input uses the old loop.
4. Masked bases of an ASCII segment are counted with one byte operation;
   non-ASCII segments use the old loop.
5. Escaping, unescaping and position parsing take a fast path when there is
   nothing to escape, no `%`, or only decimal digits.
6. Records are collected by type without a callback, and the Java string
   hash is cached.

Checks after the changes (Phase 4 repeated):

- 330 tests passed at that commit. The golden tests compare with the upstream jar on 20
  argument sets, byte for byte. `tests/test_optimisations.py` compares
  every rewritten helper with a copy of the code it replaced on random
  input, and runs every golden argument set through both the new and the
  cloning path of isoform detection.
- Neurospora against the pinned jar and Drosophila against the
  insertion-ordered build (section 6): every row of both blocks identical,
  `bins.tsv` and `computations.tsv` identical, same TE, incomplete,
  isoform-group and retained sets.
- On both genomes the result table, the filtered annotation, `bins.tsv`,
  `computations.tsv` and the log are byte-identical to the output of the
  code before the changes.
- The six JGI genomes, run by Ian on 2026-12-07 at `aecbe1a` (the code of
  `abaqs/` is that of the optimisation commit `05b80f7`) with
  `run_parity.sh` and each genome's own BUSCO 5.0.0 summary: Hanuv1,
  Aalte1, Altalt1, Neucr2, Sclci1 and Mycoli1 all give "PASS: every row of
  both blocks is identical as printed". The comparison gives that verdict
  only when `bins.tsv` and `computations.tsv` agree within 1e-9 and the TE,
  incomplete, isoform-group and retained mRNA sets are identical as well.

Result, development container (Intel Xeon 2.30 GHz, 4 logical CPUs,
15.7 GiB, OpenJDK 21.0.13.1, Python 3.13.18), 10 runs per program, median
of runs 2 to 6, Java measured in the same session:

| Genome | Code | Java (s) | abaqs-py (s) | abaqs-py to Java | Java peak (MiB) | abaqs-py peak (MiB) | Distinct outputs in 10 runs, each program |
|---|---|---|---|---|---|---|---|
| Neurospora | before (`cffac69`) | 3.34 | 9.47 | 2.83 | 1,202 | 319 | 1 |
| Neurospora | after | 3.20 | 3.09 | 0.97 | 1,186 | 244 | 1 |
| Drosophila | before (`cffac69`) | 16.10 | 68.00 | 4.22 | 2,531 | 1,304 | 1 |
| Drosophila | after | 14.32 | 12.24 | 0.85 | 2,488 | 934 | 1 |

abaqs-py is 3.1 times faster than before on Neurospora and 5.6 times
faster on Drosophila, and uses less memory than before. After the changes
it takes about the same time as Java on Neurospora and less on Drosophila
in this container. That is two genomes on one machine with one Python
version.

Result on the six JGI genomes, run by Ian on 2026-12-07 on the machine of
the baseline (Python 3.14.3) at `aecbe1a`, 10 runs per program, median of
runs 2 to 6. "Before" is the baseline table above (`cffac69`); Java was
measured again in the same session as the optimised code.

| Genome | Gene models | Java before (s) | Java after (s) | abaqs-py before (s) | abaqs-py after (s) | abaqs-py range after (s) | abaqs-py before to after | abaqs-py to Java before | abaqs-py to Java after | abaqs-py peak before (MiB) | abaqs-py peak after (MiB) | Java peak after (MiB) | Memory, abaqs-py to Java after |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Hanuv1 | 4,061 | 2.02 | 2.14 | 2.40 | 1.31 | 1.28 to 1.33 | 1.83 | 1.19 | 0.61 | 85 | 66 | 939 | 0.07 |
| Neucr2 | 10,785 | 4.87 | 5.00 | 10.03 | 4.74 | 4.70 to 4.79 | 2.12 | 2.06 | 0.95 | 362 | 223 | 1,873 | 0.12 |
| Aalte1 | 12,290 | 4.57 | 4.69 | 8.32 | 4.61 | 4.53 to 4.63 | 1.80 | 1.82 | 0.98 | 290 | 214 | 1,807 | 0.12 |
| Altalt1 | 13,086 | 7.36 | 6.89 | 8.56 | 4.20 | 4.19 to 4.35 | 2.04 | 1.16 | 0.61 | 316 | 241 | 1,482 | 0.16 |
| Sclci1 | 21,012 | 6.53 | 6.07 | 14.19 | 7.87 | 7.76 to 7.96 | 1.80 | 2.17 | 1.30 | 649 | 434 | 1,901 | 0.23 |
| Mycoli1 | 97,030 | 30.12 | 29.80 | 81.76 | 49.66 | 49.36 to 50.26 | 1.65 | 2.71 | 1.67 | 3,871 | 2,649 | 4,925 | 0.54 |

Java ranges after, runs 2 to 6: Hanuv1 2.11 to 2.22 s, Neucr2 4.68 to
5.06 s, Aalte1 4.61 to 4.80 s, Altalt1 6.84 to 7.34 s, Sclci1 5.91 to
7.51 s, Mycoli1 29.38 to 31.21 s. Both programs wrote identical bytes in
all 10 runs for all four output files on all six genomes.

What the numbers show:

- abaqs-py is 1.65 to 2.12 times faster than before on every genome and
  its peak memory is 22 to 38 % lower.
- Against Java: abaqs-py now takes less time on Hanuv1 and Altalt1 (0.61
  times). On Neucr2 (0.95) and Aalte1 (0.98) the ranges of the two
  programs overlap, so no difference is claimed. On Sclci1 (1.30) and
  Mycoli1 (1.67) abaqs-py is still slower. It is not faster than Java in
  general.
- The Java time moved by up to 7 % between the two sessions (from 7 %
  down on Sclci1 to 6 % up on Hanuv1) although the jar did not change.
  Differences of that size between the tables are not meaningful.
- The gain is smaller than in the container (3.1 and 5.6 times). The
  machine, the Python version (3.14 against 3.13) and the genomes differ;
  which of them accounts for it was not examined.
- Peak memory of abaqs-py is below that of Java with default JVM settings
  on all six genomes (0.07 to 0.54 times). The caveat on the Java figure
  stated under the baseline table applies.

What was left in the profile after these changes: reading the GFF3 file
was the largest part (about 40 % on Drosophila), then isoform detection
and writing the filtered annotation. Mycoli1 was then profiled on Ian's
machine; the next subsection follows that profile.

### Optimisation, second round

Done on 2026-12-08, commit `834ea10`. Developed and first measured in the
development container; Target B and the timing on the six JGI genomes were
then run by Ian at `5a501bc`, which has the code of `834ea10` (the later
commit changes this report only).

Profile of Mycoli1, run by Ian on 2026-12-07 with `cProfile`, code of
`aecbe1a`, Python 3.14.3: 101.6 s under the profiler (49.7 s without it),
232 million calls.

| Part | Time under the profiler (s) | Share |
|---|---|---|
| Reading the GFF3 file (1,412,146 lines) | 33.4 | 33 % |
| Writing the filtered annotation and its FASTA section | 18.3 | 18 % |
| Reading the scaffolds FASTA | 13.5 | 13 % |
| The two passes (isoform detection 11.1 s) | 12.6 | 12 % |
| Building gene records | 10.0 | 10 % |
| Translation | 6.9 | 7 % |
| Cloning the annotation for the filtered copy | 3.6 | 4 % |
| Collection when the collector is switched back on | 2.3 | 2 % |

The profiler doubles the run time and overstates code that makes many
small calls. Every candidate change was therefore timed without the
profiler and kept only when it was faster. Inputs: the two public genomes
of the first round and a large input of the size of Mycoli1 (nine copies
of Neurospora NC12 with a name suffix per copy: 895,136 GFF lines, 376 Mb,
97,317 proteins; synthetic domains table). The large input is not a real
genome and has the repeat and isoform content of Neurospora, not of
Mycoli1.

Changes kept, none of which alters a result:

1. GFF3 line parsing takes a direct path for an ordinary line: comment
   patterns are tried only on lines that start with `#`, unescaping runs
   only when a `%` is present, decimal positions go through `int`, strand
   and type are dictionary lookups, and an attribute whose key is a plain
   identifier and whose value has no `=` is split without a pattern. Any
   other line goes through the code that was there before.
2. Writing the annotation in the GFF dialect assembles the lines of a
   record tree in one traversal and writes them with one call; the
   attributes column is put together directly when no value needs
   escaping. Other dialects, subclasses of the dialect and non-regular
   records use the previous record-by-record code, kept as
   `_write_generic`.
3. Translation forms codons from three strided slices and looks them up in
   the cache, without a regular expression.
4. The feature track reads the CDS minimum and maximum without sorting and
   shares one locus key per scaffold and strand.
5. The command-line entry (`abaqs`, `python -m abaqs`) is now
   `abaqs.cli.run`: it keeps the cyclic collector off for the process and
   freezes the surviving objects before exit, so the interpreter does not
   traverse the record trees once more (about 1 s on Drosophila, 2.5 s on
   the large input). `abaqs.cli.main` is unchanged for code that calls it
   and goes on running. The `abaqs` command picks this up after
   `pip install -e .` is run again.

Tried, timed and dropped, although the profile pointed at them:

| Candidate | Real time, before against after | Outcome |
|---|---|---|
| Block-wise FASTA reader | 1.09 s against 1.21 s on 376 Mb | slower; raised peak memory |
| FASTA output by joined slices | 0.67 s against 1.02 s | slower; raised peak memory |
| Record collection without recursion | 0.22 s against 0.27 s | slower |
| Shortcut for leaf records in collection by type | 0.20 s against 0.18 s | within the spread |
| `__slots__` on the record class | no gain in time, 4 % less memory | dropped: it removes the ability to set new attributes on a record |

Reading the scaffolds FASTA (13 % of the profile) and building gene
records (10 %) are therefore unchanged.

Checks:

- 338 tests passed at that commit. Eight new tests compare each rewritten helper with a
  copy of the code it replaced: 40,000 random GFF and GTF lines through
  both parsers, 3,000 random record trees through both writers, attribute
  parsing, strand and type lookup, segments, track features, and the two
  entry points in child processes. Ten deliberate defects put into the new
  code one at a time were each caught by the new tests.
- Neurospora and Drosophila: the result table, the filtered annotation,
  `bins.tsv`, `computations.tsv` and the log are byte-identical to the
  output of `cffac69`, the code before any optimisation.
- All three inputs: the four output files of `1a3ed97` and `834ea10` are
  identical.
- Neurospora against the pinned jar: result table, `bins.tsv` and
  `computations.tsv` byte-identical. The large input against the
  insertion-ordered build: the same three files byte-identical and the
  same retained mRNAs. The pinned jar itself differs on the large input
  and on Drosophila (section 6).
- The six JGI genomes, run by Ian on 2026-12-08 at `5a501bc` with
  `run_parity.sh` and each genome's own BUSCO 5.0.0 summary: Hanuv1,
  Aalte1, Altalt1, Neucr2, Sclci1 and Mycoli1 all give "PASS: every row of
  both blocks is identical as printed". `bins.tsv` and `computations.tsv`
  agree, and the TE, incomplete, isoform-group and retained mRNA sets are
  identical: Hanuv1 14, 112, 0, 4,047; Aalte1 24, 81, 0, 12,266; Altalt1
  19, 665, 0, 13,067; Neucr2 118, 4, 898, 9,616; Sclci1 7,482, 4,541, 0,
  13,530; Mycoli1 3,484, 22,674, 0, 93,546. These are the counts of the
  earlier runs (section 3).

Result, development container, `python -m abaqs` and `java -jar` as child
processes, 5 runs each, median of all 5 (no run discarded, unlike the
tables above), Java in the same session:

| Input | abaqs-py before, `1a3ed97` (s) | abaqs-py after, `834ea10` (s) | Before to after | Java (s) | abaqs-py to Java before | abaqs-py to Java after | abaqs-py peak before (MiB) | abaqs-py peak after (MiB) | Java peak (MiB) |
|---|---|---|---|---|---|---|---|---|---|
| Neurospora | 3.07 | 1.96 | 1.57 | 3.43 | 0.90 | 0.57 | 244 | 240 | 1,209 |
| Drosophila | 12.90 | 8.46 | 1.52 | 16.37 | 0.79 | 0.52 | 934 | 916 | 2,598 |
| Large input | 28.68 | 18.20 | 1.58 | 23.39 | 1.23 | 0.78 | 1,996 | 1,960 | 3,617 |

Ranges of the 5 runs (s): Neurospora 2.93 to 3.24 before, 1.92 to 2.18
after, Java 2.95 to 5.48; Drosophila 11.93 to 13.59, 8.09 to 9.02, Java
15.40 to 19.94; large input 26.30 to 30.12, 17.05 to 19.08, Java 22.00 to
25.87. The ranges of before and after do not overlap on any input.

Stages with changed code on the large input, one run each inside one
process: reading the GFF3 file 5.35 s to 3.22 s, translation 5.31 s to
2.92 s, writing the filtered annotation 3.23 s to 2.70 s.

What the numbers show:

- In the container abaqs-py is 1.5 to 1.6 times faster than after the
  first round on all three inputs. Peak memory is 1 to 2 % lower, which
  is no meaningful change.
- On the large input the code of the first round was slower than Java
  (1.23 times) and the code of this round is faster (0.78 times).
- The container figures are not figures for the JGI genomes. The first
  round gained 3.1 and 5.6 times in the container and 1.65 to 2.12 times
  on Ian's machine; the table below gives the second round on that
  machine.

Result on the six JGI genomes, run by Ian on 2026-12-08 on the machine of
the baseline (Python 3.14.3) at `5a501bc`, 10 runs per program, median of
runs 2 to 6. "Round 1" is the table of the first round above (`aecbe1a`);
"baseline" is `cffac69`. Java was measured again in the same session.

| Genome | Gene models | Java (s) | Java range (s) | abaqs-py round 1 (s) | abaqs-py round 2 (s) | abaqs-py range round 2 (s) | Round 1 to round 2 | Baseline to round 2 | abaqs-py to Java round 1 | abaqs-py to Java round 2 | abaqs-py peak round 1 (MiB) | abaqs-py peak round 2 (MiB) | Java peak (MiB) | Memory, abaqs-py to Java |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Hanuv1 | 4,061 | 2.02 | 1.94 to 2.08 | 1.31 | 1.08 | 1.05 to 1.10 | 1.21 | 2.22 | 0.61 | 0.54 | 66 | 66 | 941 | 0.07 |
| Neucr2 | 10,785 | 4.78 | 4.21 to 4.94 | 4.74 | 3.50 | 3.47 to 3.62 | 1.35 | 2.87 | 0.95 | 0.73 | 223 | 219 | 1,839 | 0.12 |
| Aalte1 | 12,290 | 4.45 | 4.17 to 4.68 | 4.61 | 3.27 | 3.20 to 3.43 | 1.41 | 2.54 | 0.98 | 0.74 | 214 | 211 | 1,808 | 0.12 |
| Altalt1 | 13,086 | 7.04 | 6.30 to 7.14 | 4.20 | 2.96 | 2.88 to 3.04 | 1.42 | 2.89 | 0.61 | 0.42 | 241 | 237 | 1,880 | 0.13 |
| Sclci1 | 21,012 | 5.87 | 5.86 to 6.45 | 7.87 | 5.67 | 5.65 to 5.85 | 1.39 | 2.50 | 1.30 | 0.97 | 434 | 425 | 1,881 | 0.23 |
| Mycoli1 | 97,030 | 29.49 | 28.45 to 30.43 | 49.66 | 36.50 | 35.50 to 37.43 | 1.36 | 2.24 | 1.67 | 1.24 | 2,649 | 2,597 | 5,984 | 0.43 |

Both programs wrote identical bytes in all 10 runs for all four output
files on all six genomes.

What the numbers show:

- abaqs-py is 1.21 to 1.42 times faster than after the first round on
  every genome, and 2.22 to 2.89 times faster than at the baseline. The
  gain of this round is smaller than in the container (1.5 to 1.6 times),
  as it was for the first round.
- Against Java: abaqs-py takes less time on Hanuv1 (0.54), Neucr2 (0.73),
  Aalte1 (0.74) and Altalt1 (0.42); the ranges of the two programs do not
  overlap on these four. On Sclci1 (0.97) the ranges are 0.01 s apart and
  the Java median moved by more than that between sessions, so no
  difference is claimed. On Mycoli1 abaqs-py is still slower, 1.24 times
  (36.50 s against 29.49 s). It is not faster than Java in general.
- The Java median moved by 6 % down to 2 % up against the session of the
  first round (Hanuv1 2.14 s to 2.02 s, Altalt1 6.89 s to 7.04 s) with the
  same jar.
- Peak memory of abaqs-py is unchanged by this round (0 to 2 % lower). It
  is 0.07 to 0.43 times that of Java with default JVM settings. The Java
  peak on Mycoli1 ranged from 4,949 to 6,351 MiB over runs 2 to 6, so the
  last ratio moves with the Java figure, not with abaqs-py.
- Not examined: where the remaining time on Mycoli1 goes after this
  round. The parts of the profile that this round left unchanged are
  reading the scaffolds FASTA and building gene records.

### Optimisation, third round

Done on 2026-12-08, commit `b2d5c99`. Measured first in the development
container; Target B and the timing on the six JGI genomes were then run
by Ian at `83a87c1`, which has the code of `b2d5c99`, and are recorded
below.

Profile of Mycoli1, run by Ian on 2026-12-08 with `cProfile` at `5a501bc`
(the code of the second round), Python 3.14.3: 77.6 s under the profiler
(36.5 s without it), 173 million calls.

| Part | Time under the profiler (s) | Share |
|---|---|---|
| Reading the GFF3 file (1,412,146 lines) | 21.6 | 28 % |
| Reading the scaffolds FASTA | 13.6 | 18 % |
| Writing the filtered annotation and its FASTA section | 11.8 | 15 % |
| The two passes (isoform detection 9.4 s) | 10.8 | 14 % |
| Building gene records | 9.9 | 13 % |
| Translation | 5.2 | 7 % |
| Cloning the annotation for the filtered copy | 3.6 | 5 % |

As before, every candidate was timed without the profiler on the two
public genomes and the large input, and kept only when it was faster.

Changes kept, none of which alters a result:

1. Translation works on the whole sequence. Three byte tables turn the
   bases at codon positions 1, 2 and 3 into the bit fields of a codon
   number; the three byte strings are combined as integers with OR, and a
   fourth table turns each codon number into its amino acid, or into 'x'
   when a base is not A, C, G or T. A codon that the table lacks, a table
   with an amino acid that is not one ASCII character, and non-ASCII input
   go through the previous code. 20,000 sequences of 1,500 bases: 0.46 s
   before, 0.08 s after.
2. The FASTA reader takes batches of whole lines. A batch without `>` and
   `;` holds sequence lines only and is joined with one replace; any
   other batch goes through the line-by-line code. 376 Mb: 1.12 to 1.25 s
   before, 0.77 to 0.81 s after, with no rise in peak memory.

Tried, timed and dropped:

| Candidate | Real time, before against after | Outcome |
|---|---|---|
| FASTA reader that cuts large blocks into whole records | 1.03 to 1.21 s against 1.43 to 1.52 s on 376 Mb | slower; peak 389 to 480 MiB. Second design of this kind that lost to the line reader |
| Ordinary-line case of the GFF3 parser written into the parse loop | 3.08 to 3.40 s against 2.92 to 3.22 s on 895,136 lines | ranges overlap; not worth a second copy of the parsing rules |

Reading the scaffolds FASTA is 18 % of the Mycoli1 profile and 4 % of the
real time of the large input in the container (0.8 s of 17.9 s). The
profiler charges its own cost per call to a loop that makes two small
calls per line. How much of that stage is reading from disk on the
machine of the JGI runs was not examined.

Real time by stage on the large input after this round, one run in one
process (17.9 s): the two passes 5.0 s (isoform detection 4.1 s), reading
the GFF3 file 3.5 s, writing the filtered annotation 2.8 s, building gene
records 2.6 s, translation 1.5 s (2.9 s before), reading the FASTA 0.8 s,
cloning 0.8 s, reading the domains table 0.7 s. No single part dominates;
what remains is work on the record tree, one Python object per GFF line.

Checks:

- 341 tests pass. Three new tests: translation of random ASCII
  sequences with all 27 genetic codes and of every triplet over eleven
  characters against the codon-by-codon code; tables with an amino acid
  outside ASCII; and 450 random FASTA files (plain and gzip, both line
  ends, `>` and `;` headers, text before the first header, illegal
  headers) through the new and the old reader at three batch sizes. Of 13
  deliberate defects put into the new code one at a time, 12 were caught;
  the thirteenth does not change any result (text before the first header
  is dropped either way).
- Neurospora and Drosophila: the result table, the filtered annotation,
  `bins.tsv`, `computations.tsv` and the log are byte-identical to the
  output of `cffac69`, the code before any optimisation.
- All three inputs: the four output files of `8f873cf` (second round) and
  `b2d5c99` are identical.
- Neurospora against the pinned jar: result table, `bins.tsv` and
  `computations.tsv` byte-identical.
- The six JGI genomes, run by Ian on 2026-12-08 at `83a87c1` with
  `run_parity.sh` and each genome's own BUSCO 5.0.0 summary: Hanuv1,
  Aalte1, Altalt1, Neucr2, Sclci1 and Mycoli1 all give "PASS: every row of
  both blocks is identical as printed". `bins.tsv` and `computations.tsv`
  agree, and the TE, incomplete, isoform-group and retained mRNA sets are
  identical, with the counts of the second round: Hanuv1 14, 112, 0,
  4,047; Aalte1 24, 81, 0, 12,266; Altalt1 19, 665, 0, 13,067; Neucr2 118,
  4, 898, 9,616; Sclci1 7,482, 4,541, 0, 13,530; Mycoli1 3,484, 22,674, 0,
  93,546.

Result, development container, `python -m abaqs` and `java -jar` as child
processes, 5 runs each, median of all 5, Java in the same session:

| Input | abaqs-py before, `8f873cf` (s) | abaqs-py after, `b2d5c99` (s) | Before to after | Java (s) | abaqs-py to Java after | abaqs-py peak before (MiB) | abaqs-py peak after (MiB) | Java peak (MiB) |
|---|---|---|---|---|---|---|---|---|
| Neurospora | 2.11 | 1.91 | 1.10 | 3.59 | 0.53 | 240 | 240 | 1,210 |
| Drosophila | 8.78 | 7.80 | 1.13 | 17.96 | 0.43 | 916 | 916 | 2,547 |
| Large input | 18.39 | 16.52 | 1.11 | 25.68 | 0.64 | 1,960 | 1,961 | 3,617 |

Ranges of the 5 runs (s): Neurospora 2.04 to 2.27 before, 1.82 to 2.01
after, Java 3.37 to 4.19; Drosophila 8.55 to 9.12, 7.69 to 8.04, Java
17.74 to 18.79; large input 18.30 to 18.78, 15.81 to 16.64, Java 24.61 to
25.73. The ranges of before and after do not overlap on any input.

What the numbers show:

- In the container abaqs-py is 1.10 to 1.13 times faster than after the
  second round. Peak memory is unchanged.
- The Java times of this session are higher than those of the second
  round (large input 25.68 s against 23.39 s; a repeat with nothing else
  running gave 26.45 s). The jar did not change. The ratios to Java in
  the two container tables are therefore not comparable with each other
  to better than about 10 %.
- The container figures are not figures for the JGI genomes; the tables
  below give this round on the machine of the JGI runs.

Result on the six JGI genomes, run by Ian on 2026-12-08 on the machine of
the baseline (Python 3.14.3) at `83a87c1`, 10 runs per program, median of
runs 2 to 6. The timing chain was run twice in one session, the second
pass directly after the first, into the same output folder; the files of
the first pass were overwritten and its figures are taken from the
terminal output. "Round 2" is the table of the second round above
(`5a501bc`). Java was measured again in each pass.

First pass:

| Genome | Gene models | Java (s) | Java range (s) | abaqs-py round 2 (s) | abaqs-py round 3 (s) | abaqs-py range round 3 (s) | Round 2 to round 3 | abaqs-py to Java round 2 | abaqs-py to Java round 3 | abaqs-py peak (MiB) | Java peak (MiB) | Memory, abaqs-py to Java |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Hanuv1 | 4,061 | 1.98 | 1.94 to 2.01 | 1.08 | 0.86 | 0.85 to 0.86 | 1.26 | 0.54 | 0.43 | 66 | 945 | 0.07 |
| Neucr2 | 10,785 | 4.63 | 4.11 to 4.70 | 3.50 | 3.00 | 2.82 to 3.03 | 1.17 | 0.73 | 0.65 | 219 | 1,836 | 0.12 |
| Aalte1 | 12,290 | 4.18 | 4.00 to 4.31 | 3.27 | 2.78 | 2.78 to 2.80 | 1.18 | 0.74 | 0.67 | 210 | 1,824 | 0.12 |
| Altalt1 | 13,086 | 6.75 | 6.20 to 6.85 | 2.96 | 2.45 | 2.44 to 2.46 | 1.21 | 0.42 | 0.36 | 237 | 1,795 | 0.13 |
| Sclci1 | 21,012 | 5.83 | 5.71 to 6.81 | 5.67 | 4.99 | 4.97 to 5.07 | 1.14 | 0.97 | 0.86 | 425 | 1,968 | 0.22 |
| Mycoli1 | 97,030 | 28.06 | 27.70 to 29.60 | 36.50 | 32.77 | 32.46 to 32.86 | 1.11 | 1.24 | 1.17 | 2,597 | 4,809 | 0.54 |

Second pass:

| Genome | Gene models | Java (s) | Java range (s) | abaqs-py round 2 (s) | abaqs-py round 3 (s) | abaqs-py range round 3 (s) | Round 2 to round 3 | abaqs-py to Java round 2 | abaqs-py to Java round 3 | abaqs-py peak (MiB) | Java peak (MiB) | Memory, abaqs-py to Java |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Hanuv1 | 4,061 | 2.09 | 2.07 to 2.15 | 1.08 | 0.94 | 0.92 to 0.96 | 1.15 | 0.54 | 0.45 | 66 | 959 | 0.07 |
| Neucr2 | 10,785 | 4.99 | 4.90 to 5.04 | 3.50 | 3.27 | 3.24 to 3.34 | 1.07 | 0.73 | 0.65 | 219 | 1,846 | 0.12 |
| Aalte1 | 12,290 | 4.57 | 4.52 to 4.64 | 3.27 | 3.04 | 3.02 to 3.10 | 1.08 | 0.74 | 0.66 | 210 | 1,814 | 0.12 |
| Altalt1 | 13,086 | 7.05 | 6.74 to 7.35 | 2.96 | 2.65 | 2.63 to 2.66 | 1.12 | 0.42 | 0.38 | 237 | 1,560 | 0.15 |
| Sclci1 | 21,012 | 6.23 | 6.21 to 6.33 | 5.67 | 5.56 | 5.53 to 5.62 | 1.02 | 0.97 | 0.89 | 425 | 1,830 | 0.23 |
| Mycoli1 | 97,030 | 30.74 | 30.38 to 32.11 | 36.50 | 36.05 | 35.87 to 36.29 | 1.01 | 1.24 | 1.17 | 2,597 | 5,044 | 0.51 |

Both programs wrote identical bytes in all 10 runs of each pass for all
four output files on all six genomes.

What the numbers show:

- The two passes ran the same code on the same inputs. In the second
  pass the Java medians are 4 to 10 % higher and the abaqs-py medians 8
  to 11 % higher than in the first. The cause was not examined. Times in
  seconds from different sessions on this machine are therefore not
  comparable to better than about 10 %, and the column "Round 2 to round
  3" carries that uncertainty: 1.11 to 1.26 times in the first pass, 1.01
  to 1.15 times in the second. The Java medians of the second round lie
  between those of the two passes.
- The ratio of abaqs-py to Java within one pass is the steadier figure:
  the two passes agree within 0.03 on every genome. By that ratio this
  round gained, computed from the medians, 1.06 times on Mycoli1 (1.24
  to 1.17 in both passes), 1.08 to 1.13 times on Sclci1, 1.10 to 1.11
  times on Aalte1, 1.12 to 1.13 times on Neucr2, 1.12 to 1.16 times on
  Altalt1 and 1.19 to 1.23 times on Hanuv1. That is in line with the
  container (1.10 to 1.13 times) except on Mycoli1, where it is smaller,
  and on Hanuv1, where it is larger.
- Against Java: abaqs-py takes less time on Hanuv1 (0.43, 0.45), Altalt1
  (0.36, 0.38), Neucr2 (0.65, 0.65), Aalte1 (0.67, 0.66) and Sclci1
  (0.86, 0.89); the ranges of the two programs do not overlap on these
  five in either pass. Sclci1 was level with Java after the second round.
  On Mycoli1 abaqs-py is still slower, 1.17 times in both passes (32.77 s
  against 28.06 s; 36.05 s against 30.74 s). It is not faster than Java
  in general.
- Peak memory of abaqs-py is unchanged by this round. It is 0.07 to 0.54
  times that of Java with default JVM settings. The Java peak on Mycoli1
  ranged from 4,709 to 6,384 MiB over runs 2 to 6 of the first pass and
  from 4,591 to 6,365 MiB in the second, so that ratio moves with the
  Java figure, not with abaqs-py.
- Over the three rounds the ratio to Java on Mycoli1 went from 2.71 at
  the baseline to 1.67, 1.24 and 1.17. Each round gained less than the
  one before. No stage dominates any more (see the stage times above);
  the remaining time is work on the record tree, one Python object per
  GFF line. Closing the rest on Mycoli1 would need a change of that
  structure and has not been attempted.

### Optimisation, fourth round

Done on 2026-12-08, commit `d03675f`. Measured first in the development
container; Target B and the timing on the six JGI genomes were then run
by Ian at `4ba0ad4`, which has the code of `d03675f`, and are recorded
below.

Aim: the part left after the third round, work on the record tree. The
code before this round (`bbb6ba3`, the third round plus the correction of
section 3) walked the tree several times per pass: once to find the
coding mRNAs, once per mRNA for its CDS records in translation, again
for the masked fraction, again for the gene's CDS span, again for exon
and CDS segments in isoform detection. For the second pass it made a deep
copy of the tree without the removed mRNAs and walked the copy the same
way.

Changes, none of which alters a result:

1. Layout. For an annotation of the usual shape the tree is walked once.
   The walk records, per top-level gene, its mRNA children, and per mRNA
   its CDS records, its exon and CDS segments and whether it is coding.
   Translation, the gene records and isoform detection read that layout.
2. Second pass without a copy. With the usual shape the filter of the
   second pass keeps or drops whole mRNAs and whole top-level records and
   changes nothing else. The layout of the second pass is therefore the
   first layout without the removed mRNAs, and the tree is not copied.
   The protein id and the masked fraction of an mRNA are computed in the
   first pass and reused. The TE rule is applied again in the second
   pass, so the log of a run with `-v` is the same as before.
3. Filtered annotation on demand. `filtered_gff` of the result makes the
   deep copy only when its records are read or when the output is GTF.
   GFF3 output is written from the original records: every record of the
   copy prints the same line as the record it was copied from.
4. GFF3 lines read in the parse loop. A feature line with nine columns,
   plain numbers, a known type and strand, and attributes of the form
   `key=value` is turned into a record without a call per line and per
   column. Any other line goes through `Gff3Record.from_line`, which also
   produces every warning and error message. The same idea was tried and
   dropped in the third round, where the ranges overlapped. This version
   also reads the attributes and wires the parents in the loop. Reading
   only, 5 runs each: 3.58 to 3.78 s against 3.10 to 3.30 s on the
   synthetic input, 2.83 to 2.96 s against 2.48 to 2.69 s on the large
   input, 1.71 to 1.77 s against 1.51 to 1.62 s on Drosophila. The ranges
   do not overlap. The cost is a second copy of the rules for usual
   lines; a test compares the two on random files.
5. The writer takes the text of type and strand from the enum members.
   The lookup tables keyed by enum member called the Python-level hash
   of the enum 2.7 million times per run on the synthetic input.

Where the previous code still runs, unchanged: GTF input; an annotation
with a gene or an mRNA anywhere except at the top level (gene, mRNA) or
directly below a top-level gene (mRNA); an annotation with a record that
is not a regular one below another record. `_read_layout` returns no
layout for these.

Synthetic input in the shape of Mycoli1. Mycoli1 itself cannot be read in
the container, and the large input used so far (an enlarged Neurospora)
has several mRNAs per gene and Ensembl line formats. A fourth input was
therefore generated: 97,030 genes with one mRNA each in the line format
of `jgi_gff2_to_gff3.py` (1,412,325 feature lines; Mycoli1 has
1,412,146), placed at random on 200 Mb of public Neurospora sequence
(repeated) in 4,039 scaffolds, 5 % of the models soft-masked, and a
domain table keyed by `proteinId`. Java calls 3,848 of its models TE and
keeps 93,182 (Mycoli1: 3,484 and 93,546). The models are placed at
random, so it is not Mycoli1: it has no isoform groups, and its proteins
are not real proteins. It is not committed. This input is what exposed
the defect of section 3. An earlier version of this paragraph called the
sequence random and gave its size as 203 Mb; 203 MB is the size of the
file. A second version with the sequence size of Mycoli1 is described at
the end of this section.

Tried or considered and not kept:

| Candidate | Finding |
|---|---|
| `__slots__` on the record class | 1.4 million records built in 0.58 s without and 0.71 s with slots on Python 3.13; 640 against 574 MiB. No gain in time |
| Keeping the input line of each record for the writer | not built: a kept line goes stale when a record is changed after reading |
| Several processes | not built: it would change what the wall time and peak memory of one process mean in the comparison with Java |
| Skipping interpreter shutdown | releasing memory after the computation takes 0.09 s on the synthetic input; nothing to gain |

Real time by stage on the synthetic input, one run in one process, before
(15.8 s) and after (10.5 s): the two passes 3.99 s to 1.60 s (isoform
detection 3.12 s to 0.74 s), building gene records 2.77 s to 1.28 s,
translation 1.36 s to 0.88 s, reading the GFF3 file 3.73 s to 3.35 s,
writing the filtered annotation 2.27 s to 2.19 s, copying the tree 1.04 s
to none; reading the layout takes 0.38 s and filtering it 0.09 s. After
this round reading the GFF3 file and writing the filtered annotation are
5.5 s of 10.5 s. Both are one step per line of the file.

Checks:

- 411 tests pass. 55 are new (`tests/test_layout.py`). Every golden
  argument set is run with the layout and with the previous code, with
  and without `-v`: the four output files and the log lines are equal.
  90 random annotations (genes with zero to three mRNAs, mRNAs without
  children, without CDS and with CDS below their exons, mRNAs and other
  records at the top level, records directly below a gene, repeated ids,
  and, in a third of them, genes and mRNAs below other records) give the
  same files, log lines and error messages on both paths; 58 take the
  layout, 26 do not, and 26 stop with the same error on both paths
  (inputs on which upstream fails). The gene
  records of both passes are compared field by field on 60 random
  annotations, the filtered annotation with the deep copy (records,
  parents, scaffolds, GFF3 and GTF text) for six sets of removed mRNAs,
  and the parse loop with line-by-line reading on 4,000 random files.
- Of 27 deliberate defects put into the new code one at a time, 22 were
  caught by the first version of these tests. The other five changed
  nothing that reaches an output file (the CDS span of a gene and its
  count of coding mRNAs, the coding flag of a top-level mRNA, a record
  with a parent in the top-level list, CDS below an exon). Tests were
  added for them; all 27 are now caught.
- Neurospora and Drosophila: the result table, the filtered annotation,
  `bins.tsv`, `computations.tsv` and the log are byte-identical to the
  output of `cffac69`, the code before any optimisation.
- All four inputs: the four output files of `bbb6ba3` and `d03675f` are
  identical. With `-v`, on Drosophila and the large input, the four
  files and the log (91,714 and 180,492 lines) are identical as well.
  `run_parity.sh` runs both programs with `-v`, so this is the path
  that Target B takes.
- Against the pinned jar with `run_parity.sh`: Neurospora and the
  synthetic input both give "PASS: every row of both blocks is identical
  as printed", with identical `bins.tsv`, `computations.tsv`, TE,
  incomplete, isoform-group and retained mRNA sets (Neurospora 337 TE
  models, 904 isoform groups, 9,455 retained; synthetic input 3,848 TE
  models, 93,182 retained). On the synthetic input the filtered
  annotation is byte-identical to the Java file.

Result, development container, `python -m abaqs` and `java -jar` as child
processes, 5 runs each, median of all 5, Java in the same session:

| Input | abaqs-py before, `bbb6ba3` (s) | abaqs-py after, `d03675f` (s) | Before to after | Java (s) | abaqs-py to Java before | abaqs-py to Java after | abaqs-py peak before (MiB) | abaqs-py peak after (MiB) | Java peak (MiB) |
|---|---|---|---|---|---|---|---|---|---|
| Neurospora | 1.93 | 1.40 | 1.38 | 3.50 | 0.55 | 0.40 | 239 | 198 | 1,245 |
| Drosophila | 7.74 | 6.17 | 1.25 | 16.92 | 0.46 | 0.36 | 916 | 822 | 2,485 |
| Large input | 16.20 | 12.01 | 1.35 | 24.51 | 0.66 | 0.49 | 1,961 | 1,604 | 3,622 |
| Synthetic, shape of Mycoli1 | 16.45 | 10.59 | 1.55 | 17.54 | 0.94 | 0.60 | 2,300 | 1,683 | 3,477 |

Ranges of the 5 runs (s): Neurospora 1.89 to 1.98 before, 1.34 to 1.42
after, Java 3.36 to 3.62; Drosophila 7.65 to 7.96, 5.93 to 6.35, Java
16.28 to 17.56; large input 15.60 to 16.36, 11.59 to 12.35, Java 22.82 to
26.23; synthetic input 15.94 to 17.14, 10.40 to 10.88, Java 17.18 to
17.82. The ranges of before and after do not overlap on any input.

What the numbers show:

- In the container abaqs-py is 1.25 to 1.55 times faster than the code
  before this round. The gain is largest on the input with one mRNA per
  gene and many lines per model, which is the shape of the JGI catalogs.
- Peak memory falls by 10 to 27 %, because the deep copy of the tree is
  no longer made. The first three rounds left it unchanged.
- On the synthetic input abaqs-py was level with Java before this round
  (0.94; the ranges 15.94 to 17.14 s and 17.18 to 17.82 s are 0.04 s
  apart) and takes 0.60 times the Java time after it.
- This does not show that abaqs-py is faster than Java on Mycoli1. The
  container favours abaqs-py against Java more than Ian's machine does:
  after the third round the ratio on the large input was 0.64 in the
  container while Mycoli1 stood at 1.17 on his machine. Each earlier
  round also gained less on Mycoli1 there than in the container (second
  round 1.36 against 1.5 to 1.6 times, third round 1.06 against 1.10 to
  1.13 times). To be level with Java on Mycoli1 this round has to gain
  1.17 times there. The gain in the container is 1.55 times on an input
  of that shape and 1.25 times at the least. The synthetic input is also
  not Mycoli1: its models are placed at random.
- The last point was written before the runs on the six JGI genomes.
  Their result follows.

The six JGI genomes, Target B, run by Ian at `4ba0ad4` (reported
2026-12-09) with
`run_parity.sh` and each genome's own BUSCO 5.0.0 summary: Hanuv1,
Aalte1, Altalt1, Neucr2, Sclci1 and Mycoli1 all give "PASS: every row of
both blocks is identical as printed". `bins.tsv` and `computations.tsv`
agree, and the TE, incomplete, isoform-group and retained mRNA sets are
identical, with the counts of the earlier rounds: Hanuv1 14, 112, 0,
4,047; Aalte1 24, 81, 0, 12,266; Altalt1 19, 665, 0, 13,067; Neucr2 118,
4, 898, 9,616; Sclci1 7,482, 4,541, 0, 13,530; Mycoli1 3,484, 22,674, 0,
93,546. These runs use `-v`, so they also cover the correction of
section 3 and the layout on the verbose path.

Timing on the six JGI genomes, run by Ian on the machine of the baseline
(Python 3.14.3) at `4ba0ad4`, reported 2026-12-09, 10 runs per program,
median of runs 2 to 6, one pass. "Round 3" gives the first and the second pass
of the third round (`83a87c1`). Java was measured again in this session.

| Genome | Gene models | Java (s) | Java range (s) | abaqs-py round 3 (s) | abaqs-py round 4 (s) | abaqs-py range round 4 (s) | abaqs-py to Java round 3 | abaqs-py to Java round 4 | Gain by ratio to Java | abaqs-py peak round 3 (MiB) | abaqs-py peak round 4 (MiB) | Java peak (MiB) | Memory, abaqs-py to Java |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Hanuv1 | 4,061 | 2.15 | 2.08 to 2.19 | 0.86, 0.94 | 0.81 | 0.80 to 0.82 | 0.43, 0.45 | 0.38 | 1.15 to 1.19 | 66 | 58 | 982 | 0.06 |
| Neucr2 | 10,785 | 5.01 | 4.63 to 5.21 | 3.00, 3.27 | 2.60 | 2.45 to 2.75 | 0.65, 0.65 | 0.52 | 1.25 to 1.26 | 219 | 179 | 1,771 | 0.10 |
| Aalte1 | 12,290 | 4.58 | 4.49 to 4.66 | 2.78, 3.04 | 2.42 | 2.42 to 2.51 | 0.67, 0.66 | 0.53 | 1.26 | 210 | 169 | 1,800 | 0.09 |
| Altalt1 | 13,086 | 7.00 | 6.67 to 7.66 | 2.45, 2.65 | 1.98 | 1.97 to 2.07 | 0.36, 0.38 | 0.28 | 1.28 to 1.33 | 237 | 187 | 1,557 | 0.12 |
| Sclci1 | 21,012 | 6.36 | 6.14 to 7.07 | 4.99, 5.56 | 4.36 | 4.18 to 4.42 | 0.86, 0.89 | 0.69 | 1.25 to 1.30 | 425 | 346 | 1,889 | 0.18 |
| Mycoli1 | 97,030 | 30.66 | 30.53 to 30.79 | 32.77, 36.05 | 28.74 | 28.32 to 28.78 | 1.17, 1.17 | 0.94 | 1.25 | 2,597 | 1,972 | 4,829 | 0.41 |

"Gain by ratio to Java" is the ratio of the third round divided by the
ratio of this round, computed from the medians, against each of the two
passes of the third round.

Both programs wrote identical bytes in all 10 runs for all four output
files on all six genomes.

What the numbers show:

- abaqs-py takes less time than Java on all six genomes: 0.28 to 0.94
  times the Java time. The ranges of the two programs over runs 2 to 6 do
  not overlap on any genome.
- Mycoli1: 28.74 s against 30.66 s, 0.94 times. Over runs 2 to 6
  abaqs-py took 28.32 to 28.78 s and Java 30.53 to 30.79 s. Over all 10
  runs the slowest abaqs-py run took 28.78 s and the fastest Java run
  29.80 s. After the third round the ratio was 1.17 in both passes. The
  difference to Java is 6 %; it comes from one pass in one session.
- The Java medians of this session are those of the second, slower pass
  of the third round within 3 % (Mycoli1 30.66 s against 30.74 s). Times
  in seconds are not comparable between sessions to better than about
  10 %, so the gain is given as the change of the ratio to Java: 1.25
  times on Mycoli1, 1.25 to 1.30 times on Sclci1, 1.28 to 1.33 times on
  Altalt1, 1.26 times on Aalte1, 1.25 to 1.26 times on Neucr2 and 1.15 to
  1.19 times on Hanuv1.
- The container gain was 1.25 to 1.55 times, and 1.55 times on the
  synthetic input in the shape of Mycoli1. On Mycoli1 itself the gain is
  1.25 times. As in the earlier rounds the gain on Ian's machine is
  smaller than in the container; the synthetic input overstated it.
- Peak memory of abaqs-py fell by 12 to 24 % (Hanuv1 66 to 58 MiB,
  Mycoli1 2,597 to 1,972 MiB). It is 0.06 to 0.41 times that of Java
  with default JVM settings. Against the baseline (`cffac69`) it is 32
  to 51 % lower.
- Over the four rounds the ratio to Java on Mycoli1 went from 2.71 at
  the baseline to 1.67, 1.24, 1.17 and 0.94. Measured as the change of
  that ratio, abaqs-py is 2.9 to 4.1 times faster than at the baseline on
  the six genomes (Mycoli1 2.9, Altalt1 4.1).
- What this does not show. The timed runs use GFF3 input without `-v`.
  With `-v`, one run of each program in `run_parity.sh`, Mycoli1 took
  31.02 s in abaqs-py and 30.81 s in Java: level, and one run is not a
  measurement. GTF input and annotations of unusual shape still run the
  code of the third round and were not timed. The comparison is with
  the JVM at default settings on one machine. It is a statement about
  these six genomes, not about every input.

Synthetic input at the size of Mycoli1 (2026-12-09). The synthetic input
of this round had the model count and line count of Mycoli1 but 200 Mb of
sequence. Mycoli1 has about 477 Mb: its first profile counted 8,186,466
writes to the filtered annotation, of which about 6.8 million are
sequence lines of 70 bases. Ian named the size as the likely main reason
why the synthetic input overstated the gain of the fourth round (1.55
times in the container against 1.25 times on Mycoli1). The input was
rebuilt to test that: 477 Mb of the same public sequence in 4,040
scaffolds with a wider spread of lengths, the models spread over the
whole sequence instead of packed into the first part of it, about 20 %
of the models without a start or a stop codon line (17 % before) and
4.5 % soft-masked (5 % before). It is not committed.

| | Mycoli1 | Synthetic, first version | Synthetic, second version |
|---|---|---|---|
| Sequence | about 477 Mb | 200 Mb | 477 Mb |
| Scaffolds, of which with retained models | 4,040, 3,225 | 4,039, 3,363 | 4,040, 3,355 |
| Gene models | 97,030 | 97,030 | 97,030 |
| Feature lines | 1,412,146 | 1,412,325 | 1,417,017 |
| Incomplete models | 22,674 | 19,966 | 22,566 |
| TE models | 3,484 | 3,848 | 3,508 |
| Retained models | 93,546 | 93,182 | 93,522 |
| Proteins with domains | 27,779 | 27,779 | 27,704 |
| abaqs-py peak before the fourth round (MiB) | 2,597 | 2,300 | 2,569 |
| abaqs-py peak after the fourth round (MiB) | 1,972 | 1,683 | 1,951 |
| Java peak (MiB) | 4,829 | 3,477 | 3,596 |

The Mycoli1 peaks are from Ian's machine (Python 3.14.3), the others from
the container (Python 3.13.18).

Checks on the second version: the four output files of `bbb6ba3` and of
the current code are identical; `run_parity.sh` against the pinned jar
gives "PASS: every row of both blocks is identical as printed", with
identical TE (3,508), incomplete, isoform-group (0) and retained (93,522)
mRNA sets; the filtered annotation is byte-identical to the Java file.

Result, development container, 5 runs each, median of all 5:

| Input | abaqs-py before, `bbb6ba3` (s) | abaqs-py after (s) | Before to after | Java (s) | abaqs-py to Java before | abaqs-py to Java after |
|---|---|---|---|---|---|---|
| Synthetic, first version (200 Mb) | 16.45 | 10.59 | 1.55 | 17.54 | 0.94 | 0.60 |
| Synthetic, second version (477 Mb) | 17.49 | 11.49 | 1.52 | 19.02 | 0.92 | 0.60 |
| Mycoli1, Ian's machine | 36.05 | 28.74 | 1.25 | 30.66 | 1.17 | 0.94 |

Ranges of the 5 runs on the second version (s): 17.29 to 17.82 before,
11.30 to 11.64 after, Java 18.72 to 19.52. The Mycoli1 row is from two
sessions (second pass of the third round, and the fourth round), whose
Java medians are 30.74 s and 30.66 s; its gain of 1.25 is the change of
the ratio to Java.

What the numbers show:

- The size accounts for the memory. On the second version the peak of
  abaqs-py is within 2 % of the Mycoli1 peak before and after the fourth
  round (2,569 against 2,597 MiB, 1,951 against 1,972 MiB). On the first
  version it was 11 to 15 % lower. The Java peak is not reproduced
  (3,596 against 4,829 MiB).
- The size does not account for the time. With 277 Mb more sequence the
  gain of the fourth round in the container is 1.52 times, against 1.55
  on the first version and 1.25 on Mycoli1. The second version takes
  0.9 s more than the first in abaqs-py and 1.5 s more in Java (two
  sessions in the container). In one run of the
  current code with timers on the stages, loading the scaffolds takes
  0.85 s and writing the filtered annotation with the sequence 2.74 s of
  12.8 s.
- The fourth round removes about the same time in both places: 6.0 s in
  the container and 7.3 s on Ian's machine. What it leaves is not the
  same: 11.49 s in the container against 28.74 s on Ian's machine, 2.5
  times as much, while Java takes 1.6 times as long there (30.66 s
  against 19.02 s). The work that the fourth round did not change, which
  is reading the two large input files, translation, building the gene
  records and writing the filtered annotation with the sequence, costs
  more on Ian's machine relative to the rest, so the same saving is a
  smaller share.
- Why that work costs more there is not established. The two places
  differ in processor, Python version (3.14.3 against 3.13.18) and file
  system. One candidate is the file system: the inputs on Ian's
  machine are on a Windows drive mounted in WSL2 (`/mnt/c`), and Mycoli1
  means reading about 600 MB through that mount (sizes of the synthetic
  files); the outputs of the timed runs go to the Linux home directory.
  In the second Mycoli1 profile reading the scaffolds took 13.6 s of
  77.6 s; the profiler inflates both figures. This can be tested by
  timing Mycoli1 with its input files on the Linux file system. That
  was done after this was written; the result follows.
- Not matched in the second version: the masked share of the sequence
  outside the models (not known here), real protein sequences, and the
  scaffold length distribution of Mycoli1, of which only the count and
  the number with retained models are known here.

Mycoli1 with its inputs on the Linux file system (run by Ian at
`4ba0ad4`, reported 2026-12-09). The Mycoli1 folder was copied from
`/mnt/c` to the Linux home directory and `run_phase6.sh` was run as
before: 10 runs of each program, median of runs 2 to 6, output in the
Linux home directory as in every earlier run.

| Inputs on | Java (s) | abaqs-py (s) | abaqs-py to Java | Java peak (MiB) | abaqs-py peak (MiB) | Peak, abaqs-py to Java |
|---|---|---|---|---|---|---|
| `/mnt/c`, session of the fourth round | 30.66 | 28.74 | 0.94 | 4,829 | 1,972 | 0.41 |
| Linux file system | 21.79 | 16.92 | 0.78 | 7,277 | 1,973 | 0.27 |

Ranges with the inputs on the Linux file system, runs 2 to 6: Java 20.26
to 21.88 s, abaqs-py 16.80 to 17.20 s. All 10 runs: Java 20.26 to
22.58 s, abaqs-py 16.80 to 17.55 s. Each program wrote identical bytes in
its 10 runs.

What the numbers show:

- The mount is a cause. Reading the inputs through `/mnt/c` added 8.9 s
  to Java and 11.8 s to abaqs-py, 29 % and 41 % of their times. These
  are two sessions, and sessions differ by up to about 10 %; the change
  is well beyond that.
- With the inputs on the Linux file system abaqs-py takes 0.78 times the
  Java time on Mycoli1, against 0.94 through the mount. The container
  figure on the synthetic input of the same size is 0.60. What remains
  between the two places (abaqs-py 16.92 s against 11.49 s, Java 21.79 s
  against 19.02 s) is not separated into processor, Python version and
  real against synthetic input.
- The mount costs abaqs-py more than Java (11.8 s against 8.9 s). Why is
  not examined.
- The Java peak is higher with the inputs on the Linux file system
  (median 7,277 MiB, runs 6,322 to 7,953 MiB, against 4,829 MiB). The
  JVM sizes its heap itself at default settings; why it grows is not
  examined. The abaqs-py peak is unchanged.
- Every six-genome timing in this report, the baseline and all four
  rounds, was made with the inputs on `/mnt/c`, so each includes the
  cost of the mount in both programs. The ratios hold for that setup.
  The other five genomes were timed with their inputs on the Linux
  file system afterwards; the result follows. No round is timed there
  before and after. If the
  fourth round saved the same 7.3 s there, its gain on Mycoli1 would be
  1.43 times; that is an estimate, not a measurement.

All six genomes with their inputs on the Linux file system (run by Ian
at `4ba0ad4`, reported 2026-12-09). The folders of the other five genomes
were copied to the Linux home directory in the same way, and the three
gzip files of Altalt1 from the Downloads folder on `/mnt/c`. Same
procedure: 10 runs of each program, median of runs 2 to 6. "Through the
mount" is the session of the fourth round above.

| Genome | Java through the mount (s) | Java, Linux file system (s) | Java difference | abaqs-py through the mount (s) | abaqs-py, Linux file system (s) | abaqs-py difference | abaqs-py to Java through the mount | abaqs-py to Java, Linux file system | Java peak, Linux file system (MiB) | abaqs-py peak, Linux file system (MiB) | Peak, abaqs-py to Java |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Hanuv1 | 2.15 | 1.99 | 0.16 (7 %) | 0.81 | 0.59 | 0.22 (27 %) | 0.38 | 0.30 | 991 | 58 | 0.06 |
| Neucr2 | 5.01 | 4.25 | 0.76 (15 %) | 2.60 | 1.70 | 0.90 (35 %) | 0.52 | 0.40 | 2,088 | 179 | 0.09 |
| Aalte1 | 4.58 | 4.10 | 0.48 (10 %) | 2.42 | 1.64 | 0.78 (32 %) | 0.53 | 0.40 | 2,026 | 169 | 0.08 |
| Altalt1 | 7.00 | 4.65 | 2.35 (34 %) | 1.98 | 1.88 | 0.10 (5 %) | 0.28 | 0.40 | 2,306 | 187 | 0.08 |
| Sclci1 | 6.36 | 4.95 | 1.41 (22 %) | 4.36 | 2.76 | 1.60 (37 %) | 0.69 | 0.56 | 2,326 | 346 | 0.15 |
| Mycoli1 | 30.66 | 21.79 | 8.87 (29 %) | 28.74 | 16.92 | 11.82 (41 %) | 0.94 | 0.78 | 7,277 | 1,973 | 0.27 |

Ranges with the inputs on the Linux file system, runs 2 to 6 (Java;
abaqs-py): Hanuv1 1.87 to 2.06 s; 0.59 to 0.60 s. Aalte1 3.99 to 4.23 s;
1.58 to 1.70 s. Altalt1 4.39 to 4.73 s; 1.87 to 2.01 s. Neucr2 3.88 to
4.51 s; 1.68 to 1.72 s. Sclci1 4.62 to 5.26 s; 2.61 to 2.82 s. Over all
10 runs the slowest abaqs-py run is faster than the fastest Java run on
every genome (Hanuv1 0.62 against 1.87 s, Aalte1 1.70 against 3.99 s,
Altalt1 2.01 against 4.39 s, Neucr2 1.75 against 3.72 s, Sclci1 2.89
against 4.62 s, Mycoli1 17.55 against 20.26 s). Each program wrote
identical bytes in its 10 runs on every genome.

What the numbers show:

- With the inputs on the Linux file system abaqs-py takes 0.30 to 0.78
  times the Java time and 0.06 to 0.27 times the Java peak memory on
  the six genomes. Through the mount the figures were 0.28 to 0.94 and
  0.06 to 0.41.
- The ratio to Java is lower without the mount on five genomes and
  higher on Altalt1 (0.40 against 0.28). Altalt1 is the one genome whose
  inputs are gzip files. There the mount cost Java 2.35 s and abaqs-py
  0.10 s. On the five genomes with plain input files it cost abaqs-py
  more than Java, in seconds and as a share. Why is not examined.
- The two sets are two sessions, and sessions differ by up to about
  10 %. The Java differences on Hanuv1 and Aalte1 (7 % and 10 %) and
  the abaqs-py difference on Altalt1 (5 %) are within that. The other
  differences are 15 to 41 %.
- The abaqs-py peak is the same in both sets. The Java peak is higher
  with the inputs on the Linux file system on five genomes (Hanuv1 is
  level): Aalte1 2,026 against 1,800 MiB, Altalt1 2,306 against 1,557,
  Neucr2 2,088 against 1,771, Sclci1 2,326 against 1,889, Mycoli1 7,277
  against 4,829. Java was run with default JVM settings; why its peak
  rises is not examined.
- In the Neucr2 session the Java time rose over the 10 runs, from 3.72 s
  in run 1 to 4.82 s in run 10; abaqs-py did not (1.75 s to 1.68 s). The
  median of runs 2 to 6 (4.25 s) lies inside that drift.
- Limits: one pass in one session per genome, GFF3 input without `-v`,
  JVM default settings, one machine. The baseline and the first three
  rounds are not timed with the inputs on the Linux file system, so the
  gain of each round without the mount is not measured.
