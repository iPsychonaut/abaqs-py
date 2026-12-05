import gzip
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

from abaqs.scoring import compute_abaqs
from abaqs.sequence import is_gtf_filename


class ProteinAndDiagnosticOutputTest(unittest.TestCase):
    def test_output_proteins_and_verbose_files(self):
        fixture = (Path(__file__).parent / "fixtures" / "two_isoforms")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            proteins = root / "proteins.fasta"
            diagnostics = root / "diagnostics"
            result = compute_abaqs(
                str(fixture / "input.gff3"),
                input_scaffolds_fasta=str(fixture / "assembly.fasta"),
                input_proteins_fasta=str(fixture / "proteins.fasta"),
                input_domains=str(fixture / "domains.tsv"),
                gff3_protein_id_attr="attributes:proteinId:.*->{0}",
                busco_string=(fixture / "busco.txt").read_text().strip(),
                busco_auto_run=False,
                output_proteins_fasta=str(proteins),
                verbose_output_folder=str(diagnostics),
            )
            self.assertEqual(1, result.after_filtering.total_proteins)
            self.assertEqual(
                (fixture / "proteins.fasta").read_text(), proteins.read_text())
            self.assertEqual(
                "bin\tstart\tend\tcount\tnosmalized count\tlist\n"
                "0\t0.000000\t5.000000\t0\t0.000000000000\t\n"
                "1\t5.000000\t10.000000\t1\t1.000000000000\tp2:5\n",
                (diagnostics / "bins.tsv").read_text(),
            )
            computations = (diagnostics / "computations.tsv").read_text()
            self.assertIn("Raw PLD factor:\t0.014617932766\n", computations)
            totals = {
                line.split("\t", 1)[0]: float(line.split("\t", 1)[1])
                for line in computations.splitlines()
                if line.startswith(("Total diff:", "Total base:"))
            }
            self.assertAlmostEqual(101.113688546732, totals["Total diff:"], places=9)
            self.assertAlmostEqual(102.613688546732, totals["Total base:"], places=9)


class IntegratedWorkflowTest(unittest.TestCase):
    def setUp(self):
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        self.root = Path(temp_dir.name)
        self.assembly = self.root / "assembly.fasta"
        self.assembly.write_text(">s1\nATGAAATAA\n>s2\nATGAAATAA\n")
        self.known = self.root / "known.txt"
        self.suspected = self.root / "suspected.txt"
        self.known.write_text("")
        self.suspected.write_text("")

    def test_external_interpro_and_busco_commands(self):
        gff = self.root / "input.gff3"
        gff.write_text("""##gff-version 3
s1	test	gene	1	9	.	+	.	ID=g1
s1	test	mRNA	1	9	.	+	.	ID=p1;Parent=g1
s1	test	CDS	1	9	.	+	0	ID=c1;Parent=p1
s2	test	gene	1	9	.	+	.	ID=g2
s2	test	mRNA	1	9	.	+	.	ID=p2;Parent=g2
s2	test	CDS	1	9	.	+	0	ID=c2;Parent=p2
""")
        stub = self.root / "tool stub.py"
        stub.write_text("""import pathlib, sys
args = sys.argv[1:]
if '--outfile' in args:
    output = pathlib.Path(args[args.index('--outfile') + 1])
    output.write_text(
        'p1 md5 100 Pfam PF9001 test 1 100 1e-20 T today\\n'
        'p2 md5 100 Pfam PF9002 test 1 100 1e-20 T today\\n')
elif '--out' in args:
    output = pathlib.Path(args[args.index('--out') + 1])
    output.mkdir(parents=True)
    (output / 'short_summary.specific.test.txt').write_text(
        '2 Complete BUSCOs (C)\\n2 Single-copy BUSCOs (S)\\n'
        '0 Duplicated BUSCOs (D)\\n0 Fragmented BUSCOs (F)\\n'
        '0 Missing BUSCOs (M)\\n2 Total BUSCO groups searched\\n')
else:
    raise SystemExit(2)
""")
        command = f'"{sys.executable}" "{stub}" ${{working-dir}}'
        work = self.root / "work dir"
        result = compute_abaqs(
            str(gff), input_scaffolds_fasta=str(self.assembly),
            te_domains_file=str(self.known),
            suspected_te_domains_file=str(self.suspected),
            interpro_command=command, busco_command=command,
            working_dir=str(work), busco_auto_run=False,
        )
        self.assertEqual(2, result.before_filtering.proteins_with_domains)
        self.assertEqual(1.0, result.before_filtering.busco_complete_factor)
        self.assertEqual(0.0, result.before_filtering.busco_duplicated_factor)
        interpro_fasta = work / "interpro" / "interpro-proteins.fasta"
        busco_fasta = work / "busco" / "busco-proteins.fasta"
        self.assertNotIn("*", interpro_fasta.read_text())
        self.assertIn("*", busco_fasta.read_text())
        self.assertIn(">p1 g1:p1", interpro_fasta.read_text())

    def test_gtf_scoring_and_filtered_output(self):
        gtf = self.root / "input.gtf"
        gtf.write_text(
            's1\ttest\tgene\t1\t10\t.\t+\t.\tgene_id "g1";\n'
            's1\ttest\ttranscript\t1\t10\t.\t+\t.\t'
            'gene_id "g1"; transcript_id "m1";\n'
            's1\ttest\tCDS\t1\t10\t.\t+\t1\t'
            'gene_id "g1"; transcript_id "m1";\n'
        )
        assembly = self.root / "phase-assembly.fasta"
        assembly.write_text(">s1\nCATGAAATAA\n")
        result = compute_abaqs(
            str(gtf), input_scaffolds_fasta=str(assembly),
            busco_string="C:100%[S:100%,D:0%],F:0%,M:0%,n:100",
            busco_auto_run=False,
        )
        self.assertTrue(is_gtf_filename(str(gtf)))
        self.assertEqual(1, result.before_filtering.total_proteins)
        self.assertEqual(1.0, result.before_filtering.incomplete_genes_factor)
        output = io.StringIO()
        result.filtered_gff3.write_all(output, gtf=True)
        self.assertEqual(
            's1\ttest\tgene\t1\t10\t.\t+\t.\tgene_id "g1"\n'
            's1\ttest\ttranscript\t1\t10\t.\t+\t.\t'
            'gene_id "g1"; transcript_id "m1"\n'
            's1\ttest\tCDS\t1\t10\t.\t+\t1\ttranscript_id "m1"\n',
            output.getvalue(),
        )


class ReviewRegressionTest(unittest.TestCase):
    def setUp(self):
        self.fixture = Path(__file__).parent / "fixtures" / "two_isoforms"

    def compute(self, output=None, busco_file=None):
        return compute_abaqs(
            str(self.fixture / "input.gff3"),
            input_scaffolds_fasta=str(self.fixture / "assembly.fasta"),
            input_proteins_fasta=str(self.fixture / "proteins.fasta"),
            input_domains=str(self.fixture / "domains.tsv"),
            gff3_protein_id_attr="attributes:proteinId:.*->{0}",
            busco_string=None if busco_file else (self.fixture / "busco.txt").read_text().strip(),
            busco_file=busco_file,
            busco_command="must-not-run",
            interpro_command="must-not-run",
            busco_auto_run=False,
            output_proteins_fasta=output,
        )

    def test_gzip_protein_output_roundtrip_through_compute(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "proteins.fasta.gz"
            self.compute(output=str(output))
            with gzip.open(output, "rt") as handle:
                text = handle.read()
        self.assertEqual(
            (self.fixture / "proteins.fasta").read_text(), text)

    def test_supplied_inputs_suppress_external_commands(self):
        with tempfile.TemporaryDirectory() as directory:
            summary = Path(directory) / "short_summary.txt"
            summary.write_text(
                "2 Complete BUSCOs (C)\n2 Single-copy BUSCOs (S)\n"
                "0 Duplicated BUSCOs (D)\n0 Fragmented BUSCOs (F)\n"
                "0 Missing BUSCOs (M)\n2 Total BUSCO groups searched\n")
            with mock.patch("abaqs.external.run_interproscan") as interpro, \
                    mock.patch("abaqs.external.run_busco") as busco:
                self.compute()
                self.compute(busco_file=str(summary))
        interpro.assert_not_called()
        busco.assert_not_called()


if __name__ == "__main__":
    unittest.main()
