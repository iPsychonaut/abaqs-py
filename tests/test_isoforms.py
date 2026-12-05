import io
import unittest
from types import SimpleNamespace
from unittest.mock import patch

from abaqs.features import FeaturePair, TrackToTrackMapping
from abaqs.isoforms import detect_isoforms
from abaqs.sequence import GFF3Data, Gff3Type


def make_gff3(genes):
    lines = ["##gff-version 3"]
    for gene_id, mrnas in genes:
        gene_start = min(mrna[1] for mrna in mrnas)
        gene_end = max(mrna[2] for mrna in mrnas)
        lines.append(
            f"ctg\ttest\tgene\t{gene_start}\t{gene_end}\t.\t+\t.\tID={gene_id}"
        )
        for mrna_id, start, end in mrnas:
            lines.append(
                f"ctg\ttest\tmRNA\t{start}\t{end}\t.\t+\t.\t"
                f"ID={mrna_id};Parent={gene_id}"
            )
            lines.append(
                f"ctg\ttest\tCDS\t{start}\t{end}\t.\t+\t0\t"
                f"ID={mrna_id}.cds;Parent={mrna_id}"
            )
    return GFF3Data.parse(io.StringIO("\n".join(lines) + "\n"))


def make_gene_records(gff3, protein_lengths):
    mrnas = {
        record.id: record
        for record in gff3.get_records_by_predicate(
            lambda record: record.type == Gff3Type.mRNA
        )
    }
    return {
        mrna_id: SimpleNamespace(
            mrna=mrnas[mrna_id],
            protein=(
                None
                if length is None
                else SimpleNamespace(sequence="A" * length)
            ),
        )
        for mrna_id, length in protein_lengths.items()
    }


class DetectIsoformsTest(unittest.TestCase):
    def test_direct_overlapping_gff3_isoforms_merge(self):
        gff3 = make_gff3([
            ("gene1", [("a", 100, 200), ("b", 100, 200)]),
        ])
        records = make_gene_records(gff3, {"a": 10, "b": 30})

        self.assertEqual(
            detect_isoforms(gff3, records, 0.8),
            {"b": {"a"}},
        )

    def test_direct_nonoverlapping_gff3_isoforms_remain_singletons(self):
        gff3 = make_gff3([
            ("gene1", [("a", 100, 200), ("b", 400, 500)]),
        ])
        records = make_gene_records(gff3, {"a": 10, "b": 30})

        self.assertEqual(
            detect_isoforms(gff3, records, 0.8),
            {"a": set(), "b": set()},
        )

    def test_new_overlap_group_is_discovered(self):
        gff3 = make_gff3([
            ("gene1", [("a", 100, 200)]),
            ("gene2", [("b", 150, 250)]),
        ])
        records = make_gene_records(gff3, {"a": 10, "b": 20})

        self.assertEqual(
            detect_isoforms(gff3, records, 0.3),
            {"b": {"a"}},
        )

    def test_transitive_overlap_groups_merge(self):
        gff3 = make_gff3([
            ("gene1", [("a", 100, 200)]),
            ("gene2", [("b", 150, 250)]),
            ("gene3", [("c", 225, 275)]),
        ])
        records = make_gene_records(gff3, {"a": 10, "b": 30, "c": 20})

        self.assertEqual(
            detect_isoforms(gff3, records, 0.15),
            {"b": {"a", "c"}},
        )

    def test_longest_protein_is_retained(self):
        gff3 = make_gff3([
            ("gene1", [("a", 100, 200), ("b", 100, 200), ("c", 100, 200)]),
        ])
        records = make_gene_records(gff3, {"a": 10, "b": 40, "c": 20})

        self.assertEqual(
            detect_isoforms(gff3, records, 0.8),
            {"b": {"a", "c"}},
        )

    def test_no_isoforms_for_nonoverlapping_single_mrna_genes(self):
        gff3 = make_gff3([
            ("gene1", [("a", 100, 200)]),
            ("gene2", [("b", 300, 400)]),
        ])
        records = make_gene_records(gff3, {"a": 10, "b": 20})

        self.assertEqual(detect_isoforms(gff3, records, 0.1), {})

    def test_overlap_must_be_strictly_above_threshold(self):
        gff3 = make_gff3([
            ("gene1", [("a", 1, 100)]),
            ("gene2", [("b", 51, 150)]),
        ])
        records = make_gene_records(gff3, {"a": 10, "b": 20})

        self.assertEqual(detect_isoforms(gff3, records, 0.5), {})

    def test_nan_overlap_does_not_merge(self):
        gff3 = make_gff3([
            ("gene1", [("a", 100, 200)]),
            ("gene2", [("b", 100, 200)]),
        ])
        records = make_gene_records(gff3, {"a": 10, "b": 20})
        nan_mapping = TrackToTrackMapping(
            [FeaturePair(
                SimpleNamespace(name="a"),
                SimpleNamespace(name="b"),
                float("nan"),
            )],
            set(),
            set(),
        )
        empty_mapping = TrackToTrackMapping([], set(), set())

        with patch(
                "abaqs.isoforms.FeatureTrack.map_two_tracks_by_position_overlap",
                side_effect=[nan_mapping, empty_mapping]) as map_tracks:
            self.assertEqual(detect_isoforms(gff3, records, 0.1), {})
        self.assertEqual(map_tracks.call_count, 1)

    def test_unscored_mrna_is_not_seeded(self):
        gff3 = make_gff3([
            ("gene1", [("a", 100, 200), ("b", 300, 400)]),
        ])
        records = make_gene_records(gff3, {"a": 10})

        self.assertEqual(detect_isoforms(gff3, records, 0.1), {"a": set()})

    def test_empty_proteins_use_id_tie_break(self):
        gff3 = make_gff3([
            ("gene1", [("b", 100, 200), ("a", 100, 200)]),
        ])
        records = make_gene_records(gff3, {"a": 0, "b": 0})

        self.assertEqual(
            detect_isoforms(gff3, records, 0.1),
            {"a": {"b"}},
        )

    def test_missing_protein_raises_clear_error(self):
        gff3 = make_gff3([
            ("gene1", [("a", 100, 200), ("b", 300, 400)]),
        ])
        records = make_gene_records(gff3, {"a": None, "b": 10})

        with self.assertRaisesRegex(
                ValueError, "Scored mRNA 'a' has no protein record"):
            detect_isoforms(gff3, records, 0.1)


if __name__ == "__main__":
    unittest.main()
