# Issues for upstream ABAQS

These observations concern [Java ABAQS v1.1.0](https://github.com/mycocosm-lbl/abaqs/releases/tag/v1.1.0)
at `d10ff7d7a6f924d23cae83939dfe91a98883980c`. The Python port follows the
released behavior by default. The [parity report](PARITY_REPORT.md) gives the
current evidence and separates it from earlier experiments.

## 1. Identity-hash and iteration-order nondeterminism

`FeatureTrack.features` is a `HashSet<FeatureGeneric>` and `mappedPairs` is a
`HashMap<FeatureGeneric, FeaturePair>`. `FeatureGeneric` does not define `hashCode`, so JVM
identity hashes affect iteration order. Where CDS spans, starts or overlap values tie, this can
change isoform groups, retained models, scores and log order. On the documented Drosophila
example, adding `-v` changed the result. JVM hash-code settings changed it too. Equal-count
record-type logging has a separate enum identity-hash order dependence.

Upstream should use deterministic collection ordering and explicit, total tie-breakers wherever
a choice affects output. Replacing the two feature collections with insertion-ordered collections
removed the demonstrated Drosophila discrepancy, but all result-affecting ties should be audited.

abaqs-py uses input order for the affected feature traversal by default. `--fix-isoform-ties` only chooses
the lowest mRNA id among equal-length members of an isoform group. It cannot resolve
upstream's identity-hash dependence. `--shuffle-seed` is an optional diagnostic. Exact byte parity with every upstream run is therefore not a well-defined acceptance
criterion for inputs that reach these ties.

In the current [four-model case](tests/fixtures/data/tied1432.gff3), the Java
release retained three mRNAs in quiet mode and two in verbose mode. The scores
after filtering were 0.2268 and 0.2748. In a separate Java build, insertion order
for both collections yielded 74 matches in 74 cases. That experiment establishes
repeatability for the tested input order. Stability across different permutations
requires an explicit tie policy. Python now offers [`--stable-overlaps`](README.md#optional-safeguards)
to sort candidates and resolve equal lengths by mRNA ID. All 96 checks on
permutations of this example agreed with each other. Upstream still needs
to choose and document the shared policy.

## 2. Stale upstream documentation, version metadata and stated defaults

The release includes four discrepancies.

- `ABAQS.VERSION` and the startup log say `1.1`, but the upstream README title still says
  `Version 1.0` and `pom.xml` still says `1.0.0-SNAPSHOT`.
- The upstream README gives `-sdc` as `NaN (always TE)`, while the code default is `0.90`.
- The upstream README says the working directory defaults to `.`. Since `cbfe3c3`, the code uses
  `$TMPDIR` when set and otherwise `.`.
- The POM compiles with `<release>11</release>`. The [paper](https://doi.org/10.1093/bioinformatics/btag832)
  specifies JDK 21 or newer and Maven for building ABAQS. This comparison used
  JDK 21. Upstream should distinguish supported build and runtime versions.

The Python package has its own release number.

## 3. Internal-stop test checks the first residue repeatedly

`ABAQS.isIncomplete` contains a loop over internal positions but tests `protein[0] == '*'` on
every iteration. It therefore misses actual internal stop codons. It can instead flag a protein
whose **first** residue is `*` when the loop executes and the other start/stop tests pass.

Upstream should test `protein[index]`, then pin leading, internal and terminal stop cases in its
own tests. abaqs-py preserves the current behaviour by default. `--fix-internal-stops` is the
opt-in correction.

## 4. BUSCO values without `%` are treated as percentages

The `BUSCO_CATEGORY` expression makes the percent group optional. When `%` is absent, that group
participates as an empty string. The later percentage test expects a null to distinguish counts
from percentages, so values without `%` take the same path as percentages and are divided by
`100.0` instead of by BUSCO group total `n`.
For example, count-like input such as `C:720[S:630,D:90],...,n:758` can yield factors above 1
and a negative composite score.

Upstream should distinguish percentages from counts explicitly and define how rounded summary
percentages should be handled. abaqs-py preserves the current reading by default.
`--fix-busco-counts` interprets values without `%` as counts only when requested.

## 5. There is no universal paper-reproduction recipe

Matching the published formula from published component columns is not the same as reproducing
every published per-genome result. In the historical six-genome study documented in
`PARITY_REPORT.md`, Java and abaqs-py agreed with each other, but the default results did not
reproduce Table S1 for Neucr2 and Sclci1. Other genomes showed smaller TE, incomplete, isoform,
PLD or BUSCO differences. Tested `-sdc` values and the available reference distributions did not
provide one configuration that reproduced all rows.

Upstream should publish the exact code revision, gene-model and assembly inputs, reference
distribution, cutoff values, BUSCO version/lineage/dataset, protein set and filtering block used
for each paper table, and clarify the denominator and grouping rule for published isoform
fractions. Until then, failure to reproduce a paper row is not by itself evidence of a Python
port defect, and no opt-in Python flag should be presented as a universal paper-compatible mode.

## 6. Missing identifiers can reuse a protein

The [FASTA loader](https://github.com/mycocosm-lbl/abaqs/blob/v1.1.0/src/main/java/org/mycocosm/abaqs/main/ABAQS.java#L1131-L1144)
stores unmatched headers under the same null key. A later unmatched GFF lookup
can return the last such record for multiple models. Both programs completed the
`unmatched_both` case with scores 0.0472 and 0.0677. Warn or fail when mapping
leaves unresolved IDs. In Python, opt into `--strict-protein-ids` when each
coding transcript should have a distinct protein key. It also rejects
duplicate mapped FASTA keys and missing or empty sequences.

## 7. BUSCO output discovery depends on paths and directory order

When multiple matching summaries exist, Java takes the first the filesystem
returns. A relative `-wd` can resolve differently in the external command.
Select only a summary from the current run and resolve paths consistently.
Use an absolute working directory with clean output in the meantime.
Python's `--strict-busco-output` isolates each explicit `-bcl` run and checks
that it produced exactly one local summary with a positive total.

## 8. Unknown GTF types throw a null-pointer exception

The GTF parser accesses an unknown feature type before testing it for null.
The GFF3 parser warns and skips an unknown type instead. Define whether GTF
should skip or reject the row, and emit a diagnostic naming the row and type.
Python currently preserves the GTF failure and identifies the offending record.

## 9. Other defaults requiring a decision

Models without CDS can affect overlap mapping. `--fix-zero-cds` omits them on
request. `TO_DOT` currently behaves like `TO_N`. Define the intended behavior
and add regression tests upstream before changing either shared default.

## Resolved in v1.1.0

### Missing domain input

Before `9713665`, omitting both `-id` and `-icl` caused a null-map failure. Upstream v1.1.0 now
logs a warning and returns an empty domain map. Domain counts are zero and the no-domain masking
rule still applies. Two reference cases cover this behavior.

## Python portability limits

These limitations do not require an upstream Java fix. They are disclosed so they are not
mistaken for a guarantee of full regex compatibility.

- `CE`/`CANON_EQ` now supports the tested negated classes and ranges, including
  decomposed input. The [mapper tests](tests/test_mapper_parity.py) check
  original capture text. General Java property classes, scoped modifiers and
  arbitrary combinations of regex features remain outside this guarantee.
- Unicode case folding and character classes use the Python runtime's Unicode tables rather than
  the Java runtime's tables. Results for characters whose classification differs between those
  tables must be validated with the chosen runtime.
