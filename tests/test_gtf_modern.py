import gzip
import tempfile
import unittest
from io import StringIO
from pathlib import Path

from abaqs.sequence import (
    GFF3Data,
    Gff3Record,
    Gff3Type,
    is_coding_mrna,
    is_gtf_filename,
    parse_annotation_file,
    parse_gff3_file,
)


def _line(type_, attributes, start=1, end=9, phase='.'):
    return f'chr1\ttest\t{type_}\t{start}\t{end}\t.\t+\t{phase}\t{attributes}\n'


class GTFParsingTest(unittest.TestCase):

    def test_attributes_normalization_hierarchy_and_generated_ids(self):
        data = GFF3Data.parse(StringIO(
            _line('gene', 'gene_id "gene1"; gene_name "Gene%20One";', 1, 30)
            + _line('transcript',
                    'gene_id "gene1"; transcript_id "tx1"; pseudo "false";',
                    1, 30)
            + _line('exon', 'gene_id "gene1"; transcript_id "tx1";', 1, 9)
            + _line('exon', 'gene_id "gene1"; transcript_id "tx1";', 20, 30)
            + _line('CDS', 'gene_id "gene1"; transcript_id "tx1";', 1, 9, '1')
        ), gtf=True)

        self.assertEqual(1, len(data.records))
        gene = data.records[0]
        self.assertEqual(Gff3Type.gene, gene.type)
        self.assertEqual('gene1', gene.id)
        self.assertEqual('Gene One', gene.attributes['gene_name'])
        self.assertEqual(1, len(gene.children))
        transcript = gene.children[0]
        self.assertEqual(Gff3Type.mRNA, transcript.type)
        self.assertEqual('tx1', transcript.id)
        self.assertIs(gene, transcript.parent)
        self.assertEqual([Gff3Type.exon, Gff3Type.exon, Gff3Type.CDS],
                         [child.type for child in transcript.children])
        exon_numbers = [int(child.id.rsplit('_', 1)[1])
                        for child in transcript.children[:2]]
        self.assertEqual(exon_numbers[0] + 1, exon_numbers[1])
        self.assertTrue(all(child.id.startswith('exon_')
                            for child in transcript.children[:2]))
        self.assertTrue(transcript.children[2].id.startswith('CDS_'))
        self.assertEqual(1, transcript.children[2].phase)
        self.assertTrue(all(child.parent is transcript
                            for child in transcript.children))

    def test_dotted_transcript_id_supplies_missing_parent(self):
        data = GFF3Data.parse(StringIO(
            _line('gene', 'gene_id "gene1";')
            + _line('transcript', 'transcript_id "gene1.tx1";')
            + _line('CDS', 'transcript_id "gene1.tx1";', phase='0')
        ), gtf=True)

        self.assertEqual(['gene1'], [record.id for record in data.records])
        transcript = data.records[0].children[0]
        self.assertEqual('gene1.tx1', transcript.id)
        self.assertIs(data.records[0], transcript.parent)

    def test_explicit_id_takes_precedence_over_gtf_fallback(self):
        record = Gff3Record.from_line(
            _line('transcript', 'ID "chosen"; transcript_id "fallback";'),
            gtf=True,
        )
        self.assertEqual('chosen', record.id)
        self.assertEqual(Gff3Type.mRNA, record.type)

    def test_missing_transcript_parent_is_an_error(self):
        with self.assertRaisesRegex(ValueError, 'Unable to get parent id'):
            GFF3Data.parse(StringIO(
                _line('gene', 'gene_id "gene1";')
                + _line('transcript', 'transcript_id "tx1";')
            ), gtf=True)


class CodingPredicateTest(unittest.TestCase):

    def setUp(self):
        self.data = GFF3Data.parse(StringIO(
            _line('gene', 'gene_id "coding";')
            + _line('transcript', 'gene_id "coding"; transcript_id "tx";')
            + _line('CDS', 'gene_id "coding"; transcript_id "tx";', phase='0')
            + _line('gene', 'gene_id "pseudo";')
            + _line('transcript',
                    'gene_id "pseudo"; transcript_id "pseudo.tx"; pseudo "yes";')
            + _line('CDS', 'gene_id "pseudo"; transcript_id "pseudo.tx";', phase='0')
            + _line('gene', 'gene_id "noncoding";')
            + _line('transcript',
                    'gene_id "noncoding"; transcript_id "noncoding.tx";')
            + _line('exon',
                    'gene_id "noncoding"; transcript_id "noncoding.tx";')
        ), gtf=True)

    def test_gtf_excludes_pseudogene_and_noncoding_transcripts(self):
        records = self.data.get_records_by_predicate(
            lambda record: is_coding_mrna(record, gtf=True)
        )
        self.assertEqual(['tx'], [record.id for record in records])

    def test_gff_predicate_does_not_apply_gtf_pseudo_exclusion(self):
        records = self.data.get_records_by_predicate(is_coding_mrna)
        self.assertEqual(['tx', 'pseudo.tx'], [record.id for record in records])


class ModernTypeTest(unittest.TestCase):

    def test_current_genbank_types_are_regular_records(self):
        names = (
            'transcript', 'long_terminal_repeat', 'snoRNA',
            'origin_of_replication', 'centromere', 'pseudogene',
            'regulatory_region', 'ncRNA', 'telomere', 'antisense_RNA',
            'region', 'telomerase_RNA', 'sequence_feature', 'snRNA',
            'SRP_RNA', 'RNase_P_RNA', 'RNase_MRP_RNA',
        )
        for name in names:
            with self.subTest(name=name):
                record = Gff3Record.from_line(_line(name, 'ID=feature'))
                self.assertIsNotNone(record)
                self.assertEqual(name, record.type.value)

    def test_unknown_types_warn_and_are_ignored(self):
        for gtf in (False, True):
            with self.subTest(gtf=gtf):
                with self.assertLogs('abaqs.sequence', level='WARNING') as logs:
                    data = GFF3Data.parse(
                        StringIO(_line('not_a_feature', 'ID=unknown')),
                        gtf=gtf,
                    )
                self.assertEqual([], data.records)
                self.assertIn('not_a_feature', '\n'.join(logs.output))


class GTFOutputAndDispatchTest(unittest.TestCase):

    def test_gtf_output_roundtrip_and_default_gff_output(self):
        source = GFF3Data.parse(StringIO(
            '##gff-version 3\n'
            + _line('gene', 'gene_id "gene1";')
            + _line('transcript', 'gene_id "gene1"; transcript_id "tx1";')
            + _line('exon', 'gene_id "gene1"; transcript_id "tx1";')
            + _line('CDS',
                    'gene_id "gene1"; transcript_id "tx1"; note "kept";',
                    phase='0')
        ), gtf=True)

        gtf_output = StringIO()
        source.write_all(gtf_output, gtf=True)
        text = gtf_output.getvalue()
        self.assertNotIn('##gff-version', text)
        self.assertNotIn('ID=', text)
        self.assertNotIn('Parent=', text)
        self.assertIn('\ttranscript\t', text)
        self.assertNotIn('\tmRNA\t', text)
        self.assertIn('gene_id "gene1"; transcript_id "tx1"', text)
        self.assertIn('note "kept"', text)

        reparsed = GFF3Data.parse(StringIO(text), gtf=True)
        gene = reparsed.records[0]
        transcript = gene.children[0]
        self.assertEqual(('gene1', 'tx1'), (gene.id, transcript.id))
        self.assertEqual([Gff3Type.exon, Gff3Type.CDS],
                         [child.type for child in transcript.children])
        self.assertEqual('kept', transcript.children[1].attributes['note'])

        gff_output = StringIO()
        source.write_all(gff_output)
        self.assertIn('##gff-version 3\n', gff_output.getvalue())
        self.assertIn('\tmRNA\t', gff_output.getvalue())
        self.assertIn('ID=tx1;Parent=gene1', gff_output.getvalue())

    def test_gtf_output_omits_fasta(self):
        data = GFF3Data.parse(StringIO(
            _line('gene', 'gene_id "gene1";')
            + _line('transcript', 'gene_id "gene1"; transcript_id "tx1";')
            + _line('CDS', 'gene_id "gene1"; transcript_id "tx1";', phase='0')
            + '##FASTA\n>chr1\nATG\n'
        ), gtf=True)
        output = StringIO()
        data.write_all(output, gtf=True)
        self.assertNotIn('FASTA', output.getvalue())
        self.assertNotIn('>chr1', output.getvalue())

    def test_filename_inference_is_case_insensitive_and_uses_basename(self):
        self.assertTrue(is_gtf_filename('annotations.gtf'))
        self.assertTrue(is_gtf_filename('annotations.GTF.gz'))
        self.assertTrue(is_gtf_filename('annotations.GtF.backup'))
        self.assertFalse(is_gtf_filename('/dir.gtf/annotations.gff3.gz'))
        self.assertFalse(is_gtf_filename('annotations.gff3.gz'))

    def test_parse_annotation_file_dispatches_gzipped_gtf(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'annotations.GTF.gz'
            with gzip.open(path, 'wt') as handle:
                handle.write(
                    _line('gene', 'gene_id "gene1";')
                    + _line('transcript',
                            'gene_id "gene1"; transcript_id "tx1";')
                    + _line('CDS',
                            'gene_id "gene1"; transcript_id "tx1";', phase='0')
                )
            data = parse_annotation_file(str(path))
        self.assertEqual(Gff3Type.mRNA, data.records[0].children[0].type)

    def test_parse_annotation_file_and_gff3_entrypoint_parse_gff3(self):
        source = _line('gene', 'ID=gene1') + _line(
            'mRNA', 'ID=tx1;Parent=gene1'
        ) + _line('CDS', 'ID=cds1;Parent=tx1', phase='0')
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'annotations.gff3'
            path.write_text(source)
            dispatched = parse_annotation_file(str(path))
            direct = parse_gff3_file(str(path))
        self.assertEqual('tx1', dispatched.records[0].children[0].id)
        self.assertEqual('tx1', direct.records[0].children[0].id)


if __name__ == '__main__':
    unittest.main()
