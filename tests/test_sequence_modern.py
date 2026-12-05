import math
import unittest
from io import StringIO

from abaqs.sequence import (
    DEFAULT_GENE_CODE,
    GFF3Data,
    Gff3Record,
    Gff3RecordCategory,
    Gff3Type,
    Strand,
    load_default_gene_codes,
)


def _record(id_, type_, start, end, strand=Strand.plus, phase=-1):
    return Gff3Record._regular(
        id_, 'scaffold', 'test', type_, start, end, math.nan,
        strand, phase, {Gff3Record.ATTRIBUTE_ID: id_},
    )


class CDSPhaseTranslationTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.code = load_default_gene_codes()[DEFAULT_GENE_CODE]

    def test_plus_strand_removes_phase_one_from_first_cds(self):
        mrna = _record('mrna', Gff3Type.mRNA, 1, 10)
        cds = _record('cds', Gff3Type.CDS, 1, 10, phase=1)
        cds._set_parent(mrna)

        self.assertEqual(
            ('MK*', None),
            mrna.get_translated_aminoacid_sequence('CATGAAATAA', self.code),
        )

    def test_missing_phase_raises_instead_of_slicing_from_the_end(self):
        mrna = _record('mrna', Gff3Type.mRNA, 1, 9)
        _record('cds', Gff3Type.CDS, 1, 9, phase=-1)._set_parent(mrna)
        with self.assertRaisesRegex(ValueError, 'Invalid phase -1'):
            mrna.get_translated_aminoacid_sequence('ATGAAATAA', self.code)

    def test_minus_strand_uses_genomically_last_cds_phase(self):
        mrna = _record(
            'mrna', Gff3Type.mRNA, 1, 15, strand=Strand.minus,
        )
        genomic_first = _record(
            'cds-low', Gff3Type.CDS, 1, 4, strand=Strand.minus, phase=0,
        )
        genomic_last = _record(
            'cds-high', Gff3Type.CDS, 10, 15, strand=Strand.minus, phase=1,
        )
        genomic_first._set_parent(mrna)
        genomic_last._set_parent(mrna)

        # Genomic concatenation is TTATTTCATG. Reverse complementation gives
        # CATGAAATAA; only the high-coordinate CDS phase removes the first C.
        scaffold = 'TTAT' + 'GGGGG' + 'TTCATG'
        self.assertEqual(
            ('MK*', None),
            mrna.get_translated_aminoacid_sequence(scaffold, self.code),
        )

    def test_multiple_cds_are_sorted_concatenated_and_keep_overhang(self):
        mrna = _record('mrna', Gff3Type.mRNA, 1, 11)
        genomic_last = _record('cds-high', Gff3Type.CDS, 10, 11, phase=2)
        genomic_first = _record('cds-low', Gff3Type.CDS, 1, 6, phase=0)
        genomic_last._set_parent(mrna)
        genomic_first._set_parent(mrna)

        # Sorted CDS bases are ATGAAATA. The later CDS phase must not be
        # applied independently, and the final TA remains an overhang.
        scaffold = 'ATGAAA' + 'GGG' + 'TA'
        self.assertEqual(
            ('MK', 'TA'),
            mrna.get_translated_aminoacid_sequence(scaffold, self.code),
        )


class CloneWithoutMRNAsTest(unittest.TestCase):

    def test_filtered_copy_prunes_parents_and_scaffolds_without_mutation(self):
        source = StringIO('''\
##gff-version 3
scaf1\ttest\tgene\t1\t100\t.\t+\t.\tID=gene1;Name=One
scaf1\ttest\tmRNA\t1\t50\t.\t+\t.\tID=drop1;Parent=gene1
scaf1\ttest\tCDS\t1\t9\t.\t+\t0\tID=cds_drop1;Parent=drop1;Note=remove
scaf1\ttest\tmRNA\t51\t100\t.\t+\t.\tID=keep1;Parent=gene1;Name=Kept transcript
scaf1\ttest\tCDS\t51\t59\t.\t+\t0\tID=cds_keep1;Parent=keep1;Note=kept
scaf2\ttest\tgene\t1\t50\t.\t+\t.\tID=gene2;Name=Two
scaf2\ttest\tmRNA\t1\t50\t.\t+\t.\tID=drop2;Parent=gene2
scaf2\ttest\tCDS\t1\t9\t.\t+\t0\tID=cds_drop2;Parent=drop2
scaf3\ttest\tgene\t1\t50\t.\t+\t.\tID=gene3;Name=Three
scaf3\ttest\tmRNA\t1\t50\t.\t+\t.\tID=empty;Parent=gene3
##FASTA
>scaf1
AAAA
>scaf2
CCCC
>scaf3
GGGG
>unused
TTTT
''')
        original = GFF3Data.parse(source)
        original_by_id = {
            record.id: record
            for record in original.get_records_by_predicate(lambda rec: rec.id)
        }
        original_gene1 = original_by_id['gene1']
        original_keep = original_by_id['keep1']
        original_cds = original_by_id['cds_keep1']

        filtered = original.clone_without_mrnas({'drop1', 'drop2'})

        filtered_by_id = {
            record.id: record
            for record in filtered.get_records_by_predicate(lambda rec: rec.id)
        }
        self.assertEqual({'gene1', 'keep1', 'cds_keep1'}, set(filtered_by_id))
        self.assertEqual({'scaf1': 'AAAA'}, filtered.scaffolds)
        self.assertEqual(
            {'gene1', 'drop1', 'cds_drop1', 'keep1', 'cds_keep1',
             'gene2', 'drop2', 'cds_drop2', 'gene3', 'empty'},
            set(original_by_id),
        )
        self.assertEqual(
            {'scaf1': 'AAAA', 'scaf2': 'CCCC',
             'scaf3': 'GGGG', 'unused': 'TTTT'},
            original.scaffolds,
        )
        self.assertEqual(['drop1', 'keep1'],
                         [child.id for child in original_gene1.children])

        filtered_gene = filtered_by_id['gene1']
        filtered_keep = filtered_by_id['keep1']
        filtered_cds = filtered_by_id['cds_keep1']
        self.assertIsNone(filtered_gene.parent)
        self.assertIs(filtered_gene, filtered_keep.parent)
        self.assertIs(filtered_keep, filtered_cds.parent)
        self.assertEqual([filtered_keep], filtered_gene.children)
        self.assertEqual([filtered_cds], filtered_keep.children)

        for id_ in filtered_by_id:
            self.assertIsNot(original_by_id[id_], filtered_by_id[id_])
            self.assertIsNot(original_by_id[id_].attributes,
                             filtered_by_id[id_].attributes)
            self.assertEqual(original_by_id[id_].attributes,
                             filtered_by_id[id_].attributes)

        original_meta = original.records[0]
        filtered_meta = filtered.records[0]
        self.assertEqual(Gff3RecordCategory.meta, filtered_meta.category)
        self.assertEqual(('gff-version', '3'),
                         (filtered_meta.meta_key, filtered_meta.meta_val))
        self.assertIsNot(original_meta, filtered_meta)
        self.assertEqual(1, sum(
            record.category == Gff3RecordCategory.fasta
            for record in filtered.records
        ))

        filtered_gene.attributes['Name'] = 'Changed'
        filtered_keep.attributes['Name'] = 'Changed'
        filtered_cds.start = 52
        filtered.scaffolds['scaf1'] = 'TTTT'
        self.assertEqual('One', original_gene1.attributes['Name'])
        self.assertEqual('Kept transcript', original_keep.attributes['Name'])
        self.assertEqual(51, original_cds.start)
        self.assertEqual('AAAA', original.scaffolds['scaf1'])

    def test_external_scaffolds_gain_marker_in_filtered_output(self):
        original = GFF3Data.parse(StringIO('''\
scaf1\ttest\tgene\t1\t3\t.\t+\t.\tID=gene1
scaf1\ttest\tmRNA\t1\t3\t.\t+\t.\tID=keep1;Parent=gene1
scaf1\ttest\tCDS\t1\t3\t.\t+\t0\tID=cds1;Parent=keep1
''')).replace_scaffolds({'scaf1': 'ATG', 'unused': 'CCC'})

        filtered = original.clone_without_mrnas(set())

        self.assertEqual({'scaf1': 'ATG'}, filtered.scaffolds)
        self.assertEqual(1, sum(
            record.category == Gff3RecordCategory.fasta
            for record in filtered.records
        ))
        self.assertTrue(any(
            record.category == Gff3RecordCategory.fasta
            for record in original.records
        ))
        output = StringIO()
        filtered.write_all(output)
        self.assertIn('##FASTA\n>scaf1\nATG\n', output.getvalue())
        self.assertNotIn('>unused', output.getvalue())


if __name__ == '__main__':
    unittest.main()
