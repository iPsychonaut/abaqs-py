import hashlib
import io
import math
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).parent / "parity"))
import compare_abaqs

from abaqs.cli import main as cli_main
from abaqs.scoring import (
    _compute_incomplete_genes_factor,
    _is_transposable_element,
    compute_abaqs,
    print_result,
)
from abaqs.sequence import Gff3Type


class CurrentTERulesTest(unittest.TestCase):
    def test_known_no_domain_and_suspected_only_rules(self):
        cases = [
            ("known TE", {"PF1"}, 0.0, True),
            ("unrelated domain", {"PF2"}, 1.0, False),
            ("suspected at strict threshold", {"PF3"}, 0.90, False),
            ("suspected above threshold", {"PF3"}, 0.91, True),
            ("suspected mixed with other", {"PF3", "PF2"}, 1.0, False),
            ("no domains at strict threshold", set(), 0.20, False),
            ("no domains above threshold", set(), 0.21, True),
            ("no domains below threshold", None, 0.19, False),
        ]
        for name, domains, masked, expected in cases:
            with self.subTest(name=name):
                self.assertEqual(
                    expected,
                    _is_transposable_element(
                        domains, masked, {"PF1"}, {"PF3"}, 0.20, 0.90),
                )

    def test_nan_cutoffs_retain_current_main_behavior(self):
        self.assertTrue(_is_transposable_element(
            None, 0.0, set(), set(), math.nan, 0.90))
        self.assertTrue(_is_transposable_element(
            {"PF3"}, 0.0, set(), {"PF3"}, 0.20, math.nan))


class IncompleteGenesTest(unittest.TestCase):
    @staticmethod
    def factor(sequence, children=()):
        protein = None if sequence is None else SimpleNamespace(sequence=sequence)
        record = SimpleNamespace(
            protein=protein,
            mrna=SimpleNamespace(children=list(children)),
        )
        return _compute_incomplete_genes_factor({"m1": record})

    def test_lowercase_start_and_stop_are_complete(self):
        self.assertEqual(1.0, self.factor("m*"))

    def test_missing_start_is_incomplete(self):
        self.assertEqual(0.0, self.factor("AAA*"))

    def test_internal_stop_is_incomplete(self):
        self.assertEqual(0.0, self.factor("M*A*"))

    def test_explicit_codon_features_can_supply_start_and_stop(self):
        children = [
            SimpleNamespace(type=Gff3Type.start_codon),
            SimpleNamespace(type=Gff3Type.stop_codon),
        ]
        self.assertEqual(1.0, self.factor("AAAA", children))


class CurrentResourcesTest(unittest.TestCase):
    def test_reference_matches_current_main(self):
        path = (Path(__file__).parent.parent / "abaqs" / "data"
                / "reference-proteins-length-distribution.tsv.gz")
        self.assertEqual(
            "4f0d3b32c541aef48b5ac1fd70bd465479cde4efa40db6393d6e2a11705f9589",
            hashlib.sha256(path.read_bytes()).hexdigest(),
        )

    def test_known_te_resource_contains_pf13391(self):
        path = (Path(__file__).parent.parent / "abaqs" / "data"
                / "transposable-elements-pfams.txt")
        self.assertIn('"PF13391"', path.read_text(encoding="utf-8"))


class ModernPipelineTest(unittest.TestCase):
    def setUp(self):
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        self.root = Path(temp_dir.name)
        self.fixture = Path(__file__).parent / "fixtures" / "two_isoforms"
        for name in ("input.gff3", "assembly.fasta", "proteins.fasta"):
            shutil.copyfile(self.fixture / name, self.root / name)
        self.gff = self.root / "input.gff3"
        self.fasta = self.root / "assembly.fasta"
        self.proteins = self.root / "proteins.fasta"
        self.busco = (self.fixture / "busco.txt").read_text(
            encoding="utf-8").strip()

    def compute(self):
        return compute_abaqs(
            str(self.gff),
            input_scaffolds_fasta=str(self.fasta),
            input_proteins_fasta=str(self.proteins),
            gff3_protein_id_attr="attributes:proteinId:.*->{0}",
            busco_string=self.busco,
            busco_auto_run=False,
        )

    def test_two_pass_scoring_and_output(self):
        result = self.compute()
        before = result.before_filtering
        after = result.after_filtering
        self.assertEqual(1, before.isoforms_count)
        self.assertEqual(0.5, before.isoforms_factor)
        self.assertEqual(0.2, before.busco_duplicated_factor)
        self.assertEqual(2, before.total_proteins)
        self.assertEqual(0, after.isoforms_count)
        self.assertEqual(0.0, after.isoforms_factor)
        self.assertEqual(1, after.total_proteins)
        self.assertEqual(before.busco_duplicated_factor,
                         after.busco_duplicated_factor)
        self.assertEqual(before.busco_complete_factor,
                         after.busco_complete_factor)
        remaining = {
            record.id for record in result.filtered_gff3.get_records_by_predicate(
                lambda record: record.id)
        }
        self.assertIn("m2", remaining)
        self.assertNotIn("m1", remaining)

        output = io.StringIO()
        print_result(result, str(self.gff), output)
        text = output.getvalue()
        self.assertIn("before filtering\n\n", text)
        self.assertIn("ABAQS after filtering\n\n", text)
        self.assertIn("Protein lengths distribution factor", text)
        self.assertNotIn("distrbution", text)
        self.assertEqual(2, text.count("Isoforms count:"))
        actual = self.root / "actual.tsv"
        actual.write_text(text, encoding="utf-8")
        self.assertEqual(
            compare_abaqs.parse(str(self.fixture / "expected-main.tsv")),
            compare_abaqs.parse(str(actual)),
        )

    def test_cli_writes_filtered_annotation(self):
        results = self.root / "results.tsv"
        filtered = self.root / "filtered.gff3"
        cli_main([
            "-ig", str(self.gff), "-is", str(self.fasta),
            "-ip", str(self.proteins), "-ib", self.busco,
            "-mg", "attributes:proteinId:.*->{0}",
            "--no-busco-auto-run", "-o", str(results), "-og", str(filtered),
        ])
        annotation = filtered.read_text(encoding="utf-8")
        self.assertIn("ID=m2", annotation)
        self.assertNotIn("ID=m1", annotation)
        self.assertIn("##FASTA\n>scaf\n", annotation)
        self.assertEqual(
            (self.fixture / "expected-filtered.gff3").read_text(encoding="utf-8"),
            annotation,
        )
        self.assertIn("before filtering", results.read_text(encoding="utf-8"))

    def test_missing_scaffold_fails_before_scoring(self):
        lines = []
        for line in self.gff.read_text(encoding="utf-8").splitlines():
            if line.startswith("scaf\t"):
                line = "missing\t" + line.split("\t", 1)[1]
            lines.append(line)
        self.gff.write_text("\n".join(lines) + "\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "missing from the assembly FASTA"):
            self.compute()


if __name__ == "__main__":
    unittest.main()
