import tempfile
import unittest
from pathlib import Path

from abaqs.scoring import _load_proteins_fasta, _make_fasta_protein_id_mapper


class ProteinFastaHeaderTest(unittest.TestCase):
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
