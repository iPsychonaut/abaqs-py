import re
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from abaqs.scoring import (
    DEFAULT_GFF3_PROTEIN_ID_ATTR,
    _DEFAULT_DOMAINS_RE,
    _compile_java_compatible_pattern,
    _load_domains,
    _load_proteins_fasta,
    _make_fasta_protein_id_mapper,
    _make_gff3_protein_id_mapper,
)


class Gff3ProteinIdMapperTest(unittest.TestCase):
    def setUp(self):
        self.record = SimpleNamespace(
            id="transcript-1",
            seqid="scaffold-1",
            source="test",
            attributes={"proteinId": "123"},
        )

    def test_current_default_uses_record_id_column(self):
        self.assertEqual("id:", DEFAULT_GFF3_PROTEIN_ID_ATTR)
        self.assertEqual("transcript-1", _make_gff3_protein_id_mapper()(self.record))

    def test_legacy_attribute_mappers_remain_supported(self):
        for definition in ("proteinId", "attributes:proteinId:.*->{0}"):
            with self.subTest(definition=definition):
                mapper = _make_gff3_protein_id_mapper(definition)
                self.assertEqual("123", mapper(self.record))


class DomainMapperTest(unittest.TestCase):
    def setUp(self):
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        self.path = Path(temp_dir.name) / "domains.tsv"

    def load(self, text, pattern=_DEFAULT_DOMAINS_RE):
        self.path.write_text(text, encoding="utf-8")
        return _load_domains(str(self.path), pattern)

    def test_modern_pfam_default_mapper(self):
        line = (
            "P51587\t14086411a2cdf1c4cba63020e1622579\t3418\tPfam\t"
            "PF09103\tBRCA2\t2670\t2799\t7.9E-43\tT\t15-03-2013\n"
        )
        self.assertEqual({"P51587": {"PF09103"}}, self.load(line))

    def test_legacy_hmm_pfam_remains_supported(self):
        line = (
            "42\tabcdef\t100\tHMMPfam\tPF00001\tTest domain\t"
            "1\t50\t1E-5\tT\t01-01-2020\n"
        )
        self.assertEqual({"42": {"PF00001"}}, self.load(line))

    def test_default_mapper_accepts_non_whitespace_id(self):
        protein_id = "jgi|Nitpal1|781|CE780_67"
        line = (
            f"{protein_id}\tabcdef\t100\tPfam\tpf12345\tTest domain\t"
            "1\t50\t1E-5\tT\t01-01-2020\n"
        )
        self.assertEqual({protein_id: {"PF12345"}}, self.load(line))

    def test_custom_mappers_accept_java_and_python_named_groups(self):
        patterns = {
            "Java": r"(?<id>\S+)\s+(?<domain>[a-z]+\d+).*",
            "Python": r"(?P<id>\S+)\s+(?P<domain>[a-z]+\d+).*",
        }
        for syntax, definition in patterns.items():
            with self.subTest(syntax=syntax):
                pattern = _compile_java_compatible_pattern(definition, re.IGNORECASE)
                domains = self.load("protein|one\tpf00001 description\n", pattern)
                self.assertEqual({"protein|one": {"PF00001"}}, domains)


class ProteinFastaLoaderTest(unittest.TestCase):
    def test_semicolon_headers_match_java_fasta_reader(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "proteins.fasta"
            path.write_text(
                ">first proteinId=1\nMA\n;second proteinId=2\nMC\n",
                encoding="utf-8",
            )
            mapper = _make_fasta_protein_id_mapper(
                r".+proteinId\s*=\s*(\d+).*->{1}"
            )
            proteins = _load_proteins_fasta(str(path), mapper)

        self.assertEqual({"1", "2"}, set(proteins))
        self.assertEqual("MA", proteins["1"].sequence)
        self.assertEqual("MC", proteins["2"].sequence)
        self.assertEqual("proteinId=2", proteins["2"].extra)


if __name__ == "__main__":
    unittest.main()
