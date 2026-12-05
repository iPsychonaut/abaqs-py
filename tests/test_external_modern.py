import json
import shlex
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from abaqs.external import (
    ExternalToolError,
    run_busco,
    run_interproscan,
    write_protein_fasta,
)


def _executable(path, body):
    path.write_text("#!/usr/bin/env python3\n" + body, encoding="utf-8")
    path.chmod(0o755)
    return path


class ExternalToolsTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name) / "root with spaces"
        self.bin = self.root / "bin"
        self.bin.mkdir(parents=True)
        self.root = self.root.resolve()
        self.proteins = {
            "p10": SimpleNamespace(sequence="AB*CDE*", extra="ten"),
            "p2": SimpleNamespace(sequence="A*BC**", extra="two"),
            "p1": SimpleNamespace(sequence="***", extra="only stops"),
        }
        self.interpro_stub = _executable(
            self.bin / "interpro stub",
            """\
import json
import os
import sys
from pathlib import Path
args = sys.argv[1:]
def option(name):
    return args[args.index(name) + 1]
Path(option('--record')).write_text(json.dumps({
    'args': args, 'cwd': os.getcwd(),
}), encoding='utf-8')
Path(option('--outfile')).write_text('p2\\tPF00002\\n', encoding='utf-8')
""",
        )
        self.busco_stub = _executable(
            self.bin / "busco stub",
            """\
import json
import os
import sys
from pathlib import Path
args = sys.argv[1:]
def option(name):
    return args[args.index(name) + 1]
Path(option('--record')).write_text(json.dumps({
    'args': args, 'cwd': os.getcwd(),
}), encoding='utf-8')
assert Path(option('--in')).is_file(), 'relative BUSCO input is not in cwd'
output = Path(option('--out'))
output.mkdir()
(output / 'short_summary.specific.z.txt').write_text('z', encoding='utf-8')
(output / 'short_summary.specific.a.txt').write_text('a', encoding='utf-8')
(output / 'short_summary.generic.a.txt').write_text('no', encoding='utf-8')
(output / 'short_summary.specific.0-directory.txt').mkdir()
""",
        )
        self.failure_stub = _executable(
            self.bin / "failure stub",
            """\
import sys
print('captured standard output')
print('captured standard error', file=sys.stderr)
sys.exit(7)
""",
        )
        self.no_output_stub = _executable(self.bin / "no-output stub", "")

    def test_write_protein_fasta_wraps_sorts_and_retains_stops(self):
        output = self.root / "normal.fasta"

        returned = write_protein_fasta(
            self.proteins, output, width=4, remove_stop_codons="none"
        )

        self.assertEqual(output, returned)
        self.assertEqual(
            ">p1 only stops\n***\n"
            ">p2 two\nA*BC\n**\n"
            ">p10 ten\nAB*C\nDE*\n",
            output.read_text(encoding="utf-8"),
        )

    def test_fasta_validates_width_and_stop_mode(self):
        for kwargs in ({"width": 0}, {"remove_stop_codons": "ending"}):
            with self.subTest(kwargs=kwargs):
                with self.assertRaises(ValueError):
                    write_protein_fasta(
                        self.proteins, self.root / "invalid.fasta", **kwargs
                    )

    def test_interpro_arguments_substitution_and_stop_removal(self):
        command = (
            f"{shlex.quote(str(self.interpro_stub))} "
            "--record \"${working-dir}/record.json\" "
            "--label 'two words; literal'"
        )

        output = run_interproscan(
            command, self.proteins, self.root / "work", fasta_width=4
        )

        tool_dir = self.root / "work" / "interpro"
        self.assertEqual(tool_dir / "interpro-domains.tsv", output)
        invocation = json.loads(
            (tool_dir / "record.json").read_text(encoding="utf-8")
        )
        self.assertEqual(str(tool_dir.parent), invocation["cwd"])
        self.assertEqual(
            [
                "--record", str(tool_dir / "record.json"),
                "--label", "two words; literal",
                "--applications", "Pfam", "--formats", "TSV",
                "--input", str(tool_dir / "interpro-proteins.fasta"),
                "--outfile", str(output),
            ],
            invocation["args"],
        )
        self.assertEqual(
            ">p2 two\nABC\n>p10 ten\nABCD\nE\n",
            (tool_dir / "interpro-proteins.fasta").read_text(encoding="utf-8"),
        )

    def test_busco_paths_stops_and_deterministic_summary_discovery(self):
        command = (
            f"{shlex.quote(str(self.busco_stub))} "
            "--record \"$[working-dir]/record.json\""
        )

        summary = run_busco(command, self.proteins, self.root / "work")

        tool_dir = self.root / "work" / "busco"
        output = tool_dir / "busco-output"
        self.assertEqual(output / "short_summary.specific.a.txt", summary)
        invocation = json.loads(
            (tool_dir / "record.json").read_text(encoding="utf-8")
        )
        self.assertEqual(str(tool_dir.parent), invocation["cwd"])
        self.assertEqual(
            [
                "--record", str(tool_dir / "record.json"),
                "--mode", "prot",
                "--in", str(tool_dir / "busco-proteins.fasta"),
                "--out", str(output),
                "--force",
            ],
            invocation["args"],
        )
        self.assertEqual(
            ">p1 only stops\n***\n"
            ">p2 two\nA*BC**\n"
            ">p10 ten\nAB*CDE*\n",
            (tool_dir / "busco-proteins.fasta").read_text(encoding="utf-8"),
        )

    def test_relative_executable_resolves_from_working_dir(self):
        work = self.root / "relative-work"
        work.mkdir()
        _executable(
            work / "relative-tool",
            """\
import sys
from pathlib import Path
args = sys.argv[1:]
if '--outfile' in args:
    Path(args[args.index('--outfile') + 1]).write_text('p2\\tPF00002\\n')
else:
    output = Path(args[args.index('--out') + 1])
    output.mkdir()
    (output / 'short_summary.specific.relative.txt').write_text('ok')
""",
        )
        interpro = run_interproscan("./relative-tool", self.proteins, work)
        busco = run_busco("./relative-tool", self.proteins, work)
        self.assertTrue(interpro.is_file())
        self.assertTrue(busco.is_file())

    def test_nonzero_exit_includes_captured_diagnostics(self):
        runners = (("InterProScan", run_interproscan), ("BUSCO", run_busco))
        for tool, runner in runners:
            with self.subTest(tool=tool):
                with self.assertRaises(ExternalToolError) as caught:
                    runner(
                        shlex.quote(str(self.failure_stub)),
                        self.proteins,
                        self.root / tool,
                    )
                message = str(caught.exception)
                self.assertIn(f"{tool} failed with exit code 7", message)
                self.assertIn("captured standard output", message)
                self.assertIn("captured standard error", message)

    def test_successful_commands_must_produce_expected_files(self):
        with self.assertRaisesRegex(ExternalToolError, "without producing"):
            run_interproscan(
                shlex.quote(str(self.no_output_stub)),
                self.proteins,
                self.root / "missing-interpro",
            )
        with self.assertRaises(FileNotFoundError):
            run_busco(
                shlex.quote(str(self.no_output_stub)),
                self.proteins,
                self.root / "missing-busco",
            )


if __name__ == "__main__":
    unittest.main()
