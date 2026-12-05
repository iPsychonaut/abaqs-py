import unittest
from unittest.mock import patch

from abaqs.cli import _build_parser, main


class CliParserDefaultsTest(unittest.TestCase):
    def test_current_main_defaults(self):
        args = _build_parser().parse_args(["-ig", "input.gff3"])

        self.assertEqual("id:", args.gff3_protein_id_mapper)
        self.assertIsNone(args.output_proteins_fasta)
        self.assertIsNone(args.busco_command_line)
        self.assertIsNone(args.interpro_command_line)
        self.assertEqual(".", args.working_dir)
        self.assertIsNone(args.verbose_output_folder)


class CliForwardingTest(unittest.TestCase):
    def run_cli(self, *argv):
        with patch("abaqs.cli.compute_abaqs") as compute, \
                patch("abaqs.cli.print_result") as print_result:
            main(["-ig", "input.gff3", *argv])
            compute.assert_called_once()
            print_result.assert_called_once_with(compute.return_value, "input.gff3")
        return compute.call_args.kwargs

    def test_forwards_current_main_options(self):
        kwargs = self.run_cli(
            "-op", "proteins.fasta",
            "-bcl", "busco --in proteins.fasta",
            "-icl", "interproscan.sh --input proteins.fasta",
            "-wd", "work",
            "-vo", "verbose",
        )

        self.assertEqual("input.gff3", kwargs["input_gff3"])
        self.assertEqual("proteins.fasta", kwargs["output_proteins_fasta"])
        self.assertEqual("busco --in proteins.fasta", kwargs["busco_command"])
        self.assertEqual(
            "interproscan.sh --input proteins.fasta", kwargs["interpro_command"])
        self.assertEqual("work", kwargs["working_dir"])
        self.assertEqual("verbose", kwargs["verbose_output_folder"])
        self.assertEqual("id:", kwargs["gff3_protein_id_attr"])

    def test_forwards_explicit_legacy_mapper_override(self):
        kwargs = self.run_cli("-mg", "attributes:proteinId:.*->{0}")

        self.assertEqual(
            "attributes:proteinId:.*->{0}", kwargs["gff3_protein_id_attr"])


if __name__ == "__main__":
    unittest.main()
