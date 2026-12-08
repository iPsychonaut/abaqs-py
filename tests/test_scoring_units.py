"""Unit tests for the pieces of the port that carry upstream behaviour.

Expected values marked "Java" were produced with OpenJDK 21.0.13.1.
"""
from __future__ import annotations

import io
import math
import random

import pytest

from abaqs import scoring
from abaqs.scoring import (
    BuscoData, GeneRecord, ProteinRecord, composite_score, java_format_fixed,
)
from abaqs.sequence import (
    GFF3Data, GffParserSupport, Gff3RecordFilteringResult, Gff3Type,
    java_hash_order, java_string_hash, load_default_gene_codes,
)


# ---------------------------------------------------------------------------
# Composite score (drift rows 1, 2)
# ---------------------------------------------------------------------------

def test_composite_score_formula():
    pld, g, te, iso, d, c = 0.9, 0.8, 0.05, 0.02, 0.119, 0.95
    expected = math.sqrt(pld * g) / (1 + 0.5 * (te + iso + d / (1 + d) + (1 - c)))
    assert composite_score(pld, g, te, iso, d, c) == pytest.approx(expected, abs=1e-15)


def test_composite_score_uses_d_over_one_plus_d():
    with_raw_d = math.sqrt(1.0) / (1 + 0.5 * 0.5)
    assert composite_score(1.0, 1.0, 0.0, 0.0, 0.5, 1.0) != pytest.approx(with_raw_d)
    assert composite_score(1.0, 1.0, 0.0, 0.0, 0.5, 1.0) == pytest.approx(1 / (1 + 0.5 * (0.5 / 1.5)))


def test_composite_score_perfect_annotation_is_one():
    assert composite_score(1.0, 1.0, 0.0, 0.0, 0.0, 1.0) == 1.0


def test_composite_score_nan_propagates():
    assert math.isnan(composite_score(float('nan'), 1.0, 0.0, 0.0, 0.0, 1.0))


# ---------------------------------------------------------------------------
# Protein length distribution
# ---------------------------------------------------------------------------

def _weighted_mean(dist):
    return sum((k + 0.5) * v for k, v in dist.items() if k > 0)


@pytest.mark.parametrize("seed", range(20))
def test_pld_factor_equals_min_one_ratio_of_means(seed):
    """PLD = clamp(1 - sum((k+.5)(ref-org)) / sum((k+.5)ref)) = min(1, M_org / M_ref)."""
    rng = random.Random(seed)
    n_ref, n_org = rng.randint(5, 400), rng.randint(5, 400)
    ref = {k: rng.random() for k in range(n_ref)}
    total = sum(ref.values())
    ref = {k: v / total for k, v in ref.items()}
    org = {k: rng.random() for k in range(n_org)}
    total = sum(org.values())
    org = {k: v / total for k, v in org.items()}
    factor, raw, _diff, _base = scoring._compute_protein_length_distribution_factor(org, ref)
    expected = min(1.0, _weighted_mean(org) / _weighted_mean(ref))
    assert factor == pytest.approx(expected, abs=1e-12)
    assert raw == pytest.approx(_weighted_mean(org) / _weighted_mean(ref), abs=1e-12)


def test_pld_factor_ignores_key_zero_and_clamps():
    factor, raw, _d, _b = scoring._compute_protein_length_distribution_factor(
        {0: 0.5, 10: 0.5}, {0: 0.9, 2: 0.1})
    assert raw == pytest.approx((10.5 * 0.5) / (2.5 * 0.1))
    assert factor == 1.0


def test_pld_factor_when_reference_has_no_weight():
    # Java arithmetic: 1 - (-1.5 / 0.0) is +Infinity, which the clamp turns into 1.0
    factor, raw, _d, _b = scoring._compute_protein_length_distribution_factor({1: 1.0}, {})
    assert math.isinf(raw) and factor == 1.0
    # 0.0 / 0.0 is NaN, and NaN passes through the clamp
    factor, _raw, _d, _b = scoring._compute_protein_length_distribution_factor({0: 1.0}, {0: 1.0})
    assert math.isnan(factor)


def test_organism_distribution_bins():
    proteins = [ProteinRecord(f"p{n}", None, "A" * n) for n in (4, 5, 9, 10, 23)]
    dist = scoring._compute_organism_protein_length_distribution(proteins, 5)
    assert dist == {0: 0.2, 1: 0.4, 2: 0.2, 3: 0.0, 4: 0.2}


def test_organism_distribution_needs_a_protein():
    with pytest.raises(ValueError):
        scoring._compute_organism_protein_length_distribution([], 5)


def test_bundled_reference_distribution_is_the_upstream_one():
    ref = scoring._load_reference_protein_length_distribution(None)
    assert len(ref) == 7093
    assert sum(ref.values()) == pytest.approx(1.0, abs=1e-9)


def test_reference_lines_must_match_completely(tmp_path):
    path = tmp_path / "ref.tsv"
    path.write_text("# comment 1 2\nLength\tAverage\n1\t3.0\n2\t1.0 \n3 1e0\n")
    ref = scoring._load_reference_protein_length_distribution(str(path))
    assert ref == {1: 0.75, 3: 0.25}      # the line with a trailing blank is skipped


# ---------------------------------------------------------------------------
# Bundled resources (drift rows 3, 4)
# ---------------------------------------------------------------------------

def test_bundled_te_lists():
    te = scoring._load_te_domains('transposable elements', None, 'transposable-elements-pfams.txt')
    suspected = scoring._load_te_domains('suspected transposable elements', None,
                                         'suspected-transposable-elements-pfams.txt')
    assert len(te) == 147
    assert 'pf13391' in te
    assert len(suspected) == 160
    assert all(d == d.lower() for d in te | suspected)


# ---------------------------------------------------------------------------
# Java formatting and hash order
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("value, expected", [
    (1.00005, "1.0001"),          # Java; Python '%.4f' also gives 1.0001
    (1234.56785, "1234.5679"),    # Java; Python '%.4f' gives 1234.5678
    (0.30815, "0.3082"),          # Java; Python '%.4f' gives 0.3081
    (0.99995, "1.0000"),
    (2.5e-5, "0.0000"),
    (5e-5, "0.0001"),
    (-4e-5, "-0.0000"),
    (0.6153846153846154, "0.6154"),
    (float('nan'), "NaN"),
    (float('inf'), "Infinity"),
])
def test_java_format_fixed_matches_java(value, expected):
    assert java_format_fixed(value, 4) == expected


def test_java_format_fixed_other_precisions():
    assert java_format_fixed(1 / 3, 12) == "0.333333333333"
    assert java_format_fixed(0.6153846153846154, 6) == "0.615385"


def test_java_string_hash_matches_java():
    assert java_string_hash("mRNA_24a") == (-1250361448) & 0xFFFFFFFF
    assert java_string_hash("scaffold_10") == (-1005629688) & 0xFFFFFFFF
    assert java_string_hash("") == 0


def test_java_hash_order_small_integer_keys_are_ascending():
    keys = [7, 3, 11, 0, 5]
    assert java_hash_order(keys, lambda k: k) == sorted(keys)


def test_java_hash_order_uses_bucket_then_insertion_order():
    # capacity 16: 17 and 1 share bucket 1, 16 and 0 share bucket 0
    assert java_hash_order([17, 16, 1, 0], lambda k: k) == [16, 0, 17, 1]


# ---------------------------------------------------------------------------
# BUSCO (drift row 2 and the B1 quirk)
# ---------------------------------------------------------------------------

def test_busco_string_with_percent():
    b = BuscoData.of("C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758")
    assert (b.complete, b.single_copy, b.duplicated) == (99.3 / 100.0, 98.9 / 100.0, 0.4 / 100.0)
    assert b.total_groups == 758


def test_busco_string_without_percent_is_divided_by_100_like_upstream():
    b = BuscoData.of("C:720[S:630,D:90],F:18,M:20,n:758")
    assert (b.complete, b.duplicated) == (7.2, 0.9)


def test_busco_string_without_percent_with_fix_flag():
    b = BuscoData.of("C:720[S:630,D:90],F:18,M:20,n:758", fix_counts=True)
    assert b.complete == pytest.approx(720 / 758)
    assert b.duplicated == pytest.approx(90 / 758)


def test_busco_file_without_total_gives_nan(tmp_path):
    path = tmp_path / "short_summary.txt"
    path.write_text("\t752\tComplete BUSCOs (C)\n\t1\tComplete and duplicated BUSCOs (D)\n")
    b = BuscoData.of_file(str(path))
    assert math.isinf(b.complete) and math.isinf(b.duplicated)


# ---------------------------------------------------------------------------
# Mappers (drift rows 13, 14)
# ---------------------------------------------------------------------------

GFF_ONE_GENE = (
    "##gff-version 3\n"
    "s1\tsrc\tgene\t1\t9\t.\t+\t.\tID=g1;proteinId=77\n"
    "s1\tsrc\tmRNA\t1\t9\t.\t+\t.\tID=m1;Parent=g1;proteinId=42;Name=jgi|X|42\n"
    "s1\tsrc\tCDS\t1\t9\t.\t+\t0\tID=c1;Parent=m1\n"
)


def _one_mrna():
    data = GFF3Data.parse(io.StringIO(GFF_ONE_GENE))
    return data.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)[0]


@pytest.mark.parametrize("definition, expected", [
    ("id:", "m1"),                                   # upstream default
    ("attributes:proteinId:.*->{0}", "42"),          # previous upstream default
    ("attributes:Name:jgi\\|\\w+\\|(\\d+)->p{1}", "p42"),
    ("seqid::(.*)->{1}_x", "s1_x"),
    ("source", None),                                # bare name: attribute "source", absent
    ("proteinId", "42"),                             # bare attribute name (Python extension)
    ("attributes:missing:.*->{0}", None),
    ("attributes:proteinId:(\\d)->{1}", None),       # pattern must match the whole value
])
def test_gff_protein_id_mapper(definition, expected):
    assert scoring._make_gff3_protein_id_mapper(definition)(_one_mrna()) == expected


def test_gff_protein_id_mapper_rejects_unknown_column():
    with pytest.raises(ValueError):
        scoring._make_gff3_protein_id_mapper("phase:x")


def test_fasta_protein_id_mapper_default_and_null_description():
    mapper = scoring._make_fasta_protein_id_mapper()
    assert mapper("jgi|Nitpal1|781|CE780_67", "proteinId=781 transcriptId=781") == "781"
    assert mapper("jgi|Nitpal1|781|CE780_67", None) is None
    # upstream matches "id null" when there is no description
    assert scoring._make_fasta_protein_id_mapper("(\\S+) null->{1}")("abc", None) == "abc"


def test_pattern_transformer_flags_named_groups_and_comment():
    t = scoring._compile_pattern_transformer("ABC(?<n>\\d+)<<CI->x-{n}//-- comment")
    assert t("abc12") == "x-12"
    assert t("abd12") is None
    assert scoring._compile_pattern_transformer("xyz->")("xyz") is None


def test_default_domains_mapper_reads_interproscan_and_jgi_lines():
    pattern = scoring.compile_java_regex(scoring.DEFAULT_DOMAINS_MAPPER, scoring.re.IGNORECASE)
    m = pattern.fullmatch("P51587\t14086411a2cdf1c4cba63020e1622579\t3418\tPfam\tPF09103\tBRCA2\t2670\t2799\t7.9E-43\tT\t15-03-2013")
    assert (m.group('id'), m.group('domain')) == ("P51587", "PF09103")
    assert pattern.fullmatch("P51587\tx\t3418\tSMART\tSM00220\tdesc\t1\t2\t1e-5\tT\t15-03-2013") is None


# ---------------------------------------------------------------------------
# TE rule (drift rows 5, 6)
# ---------------------------------------------------------------------------

TE, SUSPECTED = {"pf00078"}, {"pf00023"}


@pytest.mark.parametrize("domains, masked, ndc, sdc, expected", [
    (["pf00078", "pf00069"], 0.0, 0.2, 0.9, True),     # a. TE domain wins
    (None, 0.21, 0.2, 0.9, True),                      # b. no domains, masked above cutoff
    (None, 0.20, 0.2, 0.9, False),                     # b. strict comparison
    ([], 0.5, 0.2, 0.9, True),                         # empty set counts as no domains
    (None, 0.0, float('nan'), 0.9, True),              # b. NaN cutoff: always TE
    (["pf00023"], 0.91, 0.2, 0.9, True),               # c. only suspected, masked above cutoff
    (["pf00023"], 0.90, 0.2, 0.9, False),              # c. strict comparison
    (["pf00023"], 0.0, 0.2, float('nan'), True),       # c. NaN cutoff: always TE
    (["pf00023", "pf00069"], 1.0, 0.2, 0.9, False),    # c. another domain cancels it
    (["pf00069"], 1.0, 0.2, 0.9, False),               # domains present: rule b does not apply
    (None, float('nan'), 0.2, 0.9, False),             # NaN masking never exceeds a cutoff
])
def test_te_rule(domains, masked, ndc, sdc, expected):
    assert scoring._is_transposable_element(_one_mrna(), domains, masked, TE, SUSPECTED, ndc, sdc) is expected


def test_default_suspected_cutoff_is_090():
    assert scoring.DEFAULT_SUSPECTED_DOMAINS_MASKED_CUTOFF == 0.90
    assert scoring.DEFAULT_NO_DOMAINS_CDS_MASKED_CUTOFF == 0.20


def test_masker_to_dot_behaves_like_to_n():
    assert scoring._resolve_masker("TO_DOT") == "TO_N"
    assert scoring._resolve_masker("to_lower_case") == "TO_LOWER_CASE"
    with pytest.raises(ValueError):
        scoring._resolve_masker("to_x")


# ---------------------------------------------------------------------------
# Incomplete genes (drift row 8)
# ---------------------------------------------------------------------------

def _gene_record(sequence, extra_children=()):
    text = GFF_ONE_GENE + "".join(
        f"s1\tsrc\t{kind}\t1\t3\t.\t+\t.\tID={kind}1;Parent=m1\n" for kind in extra_children)
    data = GFF3Data.parse(io.StringIO(text))
    mrna = data.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)[0]
    return GeneRecord(mrna, 1, 1, 9, ProteinRecord("m1", None, sequence), None, 0.0, False)


@pytest.mark.parametrize("sequence, children, incomplete", [
    ("MAAA*", (), False),
    ("maaa*", (), False),                       # compared in upper case
    ("MAAA", (), True),                         # no stop
    ("AAAA*", (), True),                        # no start
    ("MA*AA*", (), False),                      # internal stop is NOT flagged (upstream quirk)
    # The upstream loop tests the first residue: a leading stop is flagged
    # when the protein has at least three residues.
    ("*AAA*", ("start_codon",), True),
    ("*AA", ("start_codon", "stop_codon"), True),
    ("*A", ("start_codon", "stop_codon"), False),
    ("*", ("start_codon",), False),
    ("**A*", ("start_codon",), True),
    ("*AAA*", (), True),                        # no start
    ("AAAA", ("start_codon", "stop_codon"), False),
    ("AAAA*", ("start_codon",), False),
    ("MAAA", ("stop_codon",), False),
    ("AAAA", ("stop_codon",), True),
])
def test_is_incomplete(sequence, children, incomplete):
    assert scoring._is_incomplete(_gene_record(sequence, children)) is incomplete


def test_incomplete_factor_uses_all_gene_records_as_denominator():
    records = {"a": _gene_record("MAAA*"), "b": _gene_record("AAAA"), "c": _gene_record("")}
    records["c"].protein = None       # not tested, still in the denominator
    factor, ids = scoring._compute_incomplete_genes_factor(records)
    assert factor == pytest.approx(1 - 1 / 3)
    assert ids == ["m1"]


# ---------------------------------------------------------------------------
# Isoform selection (drift rows 7, 19)
# ---------------------------------------------------------------------------

def _named_record(mrna_id, length):
    text = GFF_ONE_GENE.replace("ID=m1;", f"ID={mrna_id};").replace("Parent=m1", f"Parent={mrna_id}")
    data = GFF3Data.parse(io.StringIO(text))
    mrna = data.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)[0]
    return GeneRecord(mrna, 1, 1, 9, ProteinRecord(mrna_id, None, "M" * length), None, 0.0, False)


def test_longest_isoform_is_kept():
    group = scoring._JavaHashSet([_named_record("a", 10), _named_record("b", 30), _named_record("c", 20)])
    selected = scoring._select_isoforms_to_remove(group)
    assert selected.longest.mrna.id == "b"
    assert selected.others.ids() == {"a", "c"}


def test_equal_length_tie_follows_java_hashset_order():
    """Java (OpenJDK 21) keeps mRNA_24a of the pair mRNA_24a / mRNA_24b in the
    gff3_default fixture; the insertion order does not matter because the two
    records fall into different buckets."""
    a, b = _named_record("mRNA_24a", 150), _named_record("mRNA_24b", 150)
    for members in ([a, b], [b, a]):
        selected = scoring._select_isoforms_to_remove(scoring._JavaHashSet(members))
        assert selected.longest.mrna.id == "mRNA_24a"


def test_isoform_without_protein_is_an_error():
    rec = _named_record("a", 10)
    rec.protein = None
    with pytest.raises(ValueError):
        scoring._select_isoforms_to_remove(scoring._JavaHashSet([rec, _named_record("b", 5)]))


# ---------------------------------------------------------------------------
# Translation and parsing (drift rows 9, 11, 12, 15)
# ---------------------------------------------------------------------------

def _translate(gff_text, seq):
    data = GFF3Data.parse(io.StringIO(gff_text))
    mrna = data.get_records_by_predicate(lambda r: r.type == Gff3Type.mRNA)[0]
    return mrna.get_translated_aminoacid_sequence(seq, load_default_gene_codes()[1])


def test_translation_skips_phase_of_first_cds_on_plus_strand():
    gff = ("s1\tx\tgene\t1\t12\t.\t+\t.\tID=g\n"
           "s1\tx\tmRNA\t1\t12\t.\t+\t.\tID=m;Parent=g\n"
           "s1\tx\tCDS\t1\t12\t.\t+\t2\tID=c;Parent=m\n")
    protein, overhang = _translate(gff, "CCATGGCTTAAA")
    assert protein == "MA*"
    assert overhang == "A"


def test_translation_skips_phase_of_last_cds_on_minus_strand():
    gff = ("s1\tx\tgene\t1\t20\t.\t-\t.\tID=g\n"
           "s1\tx\tmRNA\t1\t20\t.\t-\t.\tID=m;Parent=g\n"
           "s1\tx\tCDS\t1\t6\t.\t-\t0\tID=c1;Parent=m\n"
           "s1\tx\tCDS\t11\t17\t.\t-\t1\tID=c2;Parent=m\n")
    #            1234567890123456 7
    seq = "TTAAGC" + "NNNN" + "AGCCATG" + "NNN"
    # minus strand: revcomp(TTAAGC + AGCCATG) = CATGGCT GCTTAA, skip 1 -> ATG GCT GCT TAA
    protein, overhang = _translate(gff, seq)
    assert protein == "MAA*"
    assert not overhang


def test_translation_without_phase_is_an_error_like_upstream():
    gff = ("s1\tx\tgene\t1\t9\t.\t+\t.\tID=g\n"
           "s1\tx\tmRNA\t1\t9\t.\t+\t.\tID=m;Parent=g\n"
           "s1\tx\tCDS\t1\t9\t.\t+\t.\tID=c;Parent=m\n")
    with pytest.raises(ValueError):
        _translate(gff, "ATGGCTTAA")


def test_coding_predicate_needs_gene_parent_and_cds():
    gff = ("s1\tx\tgene\t1\t9\t.\t+\t.\tID=g1\n"
           "s1\tx\tmRNA\t1\t9\t.\t+\t.\tID=m1;Parent=g1\n"
           "s1\tx\tCDS\t1\t9\t.\t+\t0\tID=c1;Parent=m1\n"
           "s1\tx\tgene\t20\t29\t.\t+\t.\tID=g2\n"
           "s1\tx\tmRNA\t20\t29\t.\t+\t.\tID=m2;Parent=g2\n"
           "s1\tx\texon\t20\t29\t.\t+\t.\tID=e2;Parent=m2\n"
           "s1\tx\tmRNA\t40\t49\t.\t+\t.\tID=m3\n"
           "s1\tx\tCDS\t40\t49\t.\t+\t0\tID=c3;Parent=m3\n")
    data = GFF3Data.parse(io.StringIO(gff))
    coding = data.get_records_by_predicate(GffParserSupport.gff().gene_coding_predicate())
    assert [r.id for r in coding] == ["m1"]


def test_gtf_parsing_builds_gene_transcript_hierarchy_and_skips_pseudo():
    gtf = ('s1\tx\tgene\t1\t9\t.\t+\t.\tgene_id "g1";\n'
           's1\tx\ttranscript\t1\t9\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
           's1\tx\tCDS\t1\t9\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
           's1\tx\tgene\t20\t29\t.\t+\t.\tgene_id "g2";\n'
           's1\tx\ttranscript\t20\t29\t.\t+\t.\tgene_id "g2"; transcript_id "t2"; pseudo "true";\n'
           's1\tx\tCDS\t20\t29\t.\t+\t0\tgene_id "g2"; transcript_id "t2";\n')
    support = GffParserSupport.gtf()
    data = GFF3Data.parse(io.StringIO(gtf), support)
    assert [r.id for r in data.records] == ["g1", "g2"]
    assert data.records[0].children[0].type == Gff3Type.mRNA
    assert [r.id for r in data.get_records_by_predicate(support.gene_coding_predicate())] == ["t1"]


def test_parser_is_chosen_by_file_name():
    assert GffParserSupport.infer_from_file_name("x/annot.GTF.gz").name == "gtf"
    assert GffParserSupport.infer_from_file_name("x/annot.gff3.gz").name == "gff"


def test_unknown_record_type_is_skipped_and_children_become_top_level():
    gff = ("s1\tx\tlnc_RNA\t1\t9\t.\t+\t.\tID=l1\n"
           "s1\tx\texon\t1\t9\t.\t+\t.\tID=e1;Parent=l1\n")
    data = GFF3Data.parse(io.StringIO(gff))
    assert [(r.type, r.id) for r in data.records] == [(Gff3Type.exon, "e1")]


def test_replace_scaffolds_adds_a_fasta_marker_record():
    data = GFF3Data.parse(io.StringIO(GFF_ONE_GENE))
    before = len(data.records)
    replaced = data.replace_scaffolds({"s1": "ACGTACGTA"})
    assert len(replaced.records) == before + 1


def test_filtered_clone_drops_empty_genes_and_unused_scaffolds():
    gff = (GFF_ONE_GENE
           + "s2\tsrc\tgene\t1\t9\t.\t+\t.\tID=g2\n"
           + "s2\tsrc\tmRNA\t1\t9\t.\t+\t.\tID=m2;Parent=g2\n"
           + "s2\tsrc\tCDS\t1\t9\t.\t+\t0\tID=c2;Parent=m2\n")
    data = GFF3Data.parse(io.StringIO(gff)).replace_scaffolds({"s1": "A" * 9, "s2": "A" * 9})
    clone = data.clone_with_record_predicate(scoring._filter_by_mrna_ids_to_exclude({"m2"}))
    assert [r.id for r in clone.records if r.type == Gff3Type.gene] == ["g1"]
    assert set(clone.scaffolds) == {"s1"}
    assert Gff3RecordFilteringResult.rejected is not None
