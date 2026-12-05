import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

PARITY_DIR = Path(__file__).parent / "parity"
sys.path.insert(0, str(PARITY_DIR))

import compare_abaqs
import compare_three


def metric_values(offset=0):
    values = {}
    for index, key in enumerate(compare_abaqs.ORDER):
        if key == "Isoforms count":
            values[key] = "1,234"
        elif key in compare_abaqs.INT_KEYS:
            values[key] = str(10 + index + offset)
        else:
            values[key] = f"{0.5 + index / 100:.4f}"
    return values


def output_block(block, values, legacy=False, legacy_label=False):
    lines = []
    if not legacy:
        lines.append("before filtering\n\n" if block == "before"
                     else "ABAQS after filtering\n\n")
    for key in compare_abaqs.ORDER:
        if key not in values or (legacy and key == "Isoforms count"):
            continue
        label = key
        if legacy_label and key == "Protein lengths distribution factor":
            label = "Protein lengths distrbution factor"
        lines.append(f"{label}:\t{values[key]}\n")
    return "".join(lines)


def current_output(before, after):
    return ("ABAQS from input:\t'input.gff3'\n"
            + output_block("before", before)
            + "\n"
            + output_block("after", after))


class ParityTests(unittest.TestCase):
    def setUp(self):
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        self.temp_dir = Path(temp_dir.name)

    def write(self, name, text):
        path = self.temp_dir / name
        path.write_text(text, encoding="utf-8")
        return path

    def run_main(self, module, args):
        stdout = io.StringIO()
        with mock.patch.object(sys, "argv", [module.__file__, *args]):
            with contextlib.redirect_stdout(stdout):
                code = module.main()
        return code

    def run_two_way(self, a_path, b_path, report_name="two-way.tsv"):
        report = self.temp_dir / report_name
        code = self.run_main(compare_abaqs, [
            "--java", str(a_path), "--python", str(b_path),
            "--report", str(report),
        ])
        return code, report.read_text(encoding="utf-8")

    def test_parse_separates_current_blocks(self):
        before = metric_values()
        after = metric_values(offset=20)
        path = self.write("current.tsv", current_output(before, after))

        blocks = compare_abaqs.parse(path)

        self.assertEqual(set(blocks), {"before", "after"})
        self.assertEqual(blocks["before"]["Total records"], "10")
        self.assertEqual(blocks["after"]["Total records"], "30")
        self.assertEqual(blocks["before"]["Isoforms count"], "1,234")
        self.assertIn("Protein lengths distribution factor", blocks["after"])

    def test_legacy_block_and_label_alias_compare(self):
        values = metric_values()
        a_path = self.write("legacy-a.tsv", output_block(
            "before", values, legacy=True, legacy_label=True))
        b_path = self.write("legacy-b.tsv", output_block(
            "before", values, legacy=True))

        blocks = compare_abaqs.parse(a_path)
        self.assertEqual(set(blocks), {"before"})
        self.assertEqual(
            blocks["before"]["Protein lengths distribution factor"], "0.5600")
        code, report = self.run_two_way(a_path, b_path)
        self.assertEqual(code, 0)
        self.assertIn("Isoforms count", report)
        self.assertIn("N/A", report)

    def test_two_way_compares_after_filtering_separately(self):
        before = metric_values()
        after_a = metric_values(offset=20)
        after_b = dict(after_a, **{"Total genes": "999"})
        a_path = self.write("a.tsv", current_output(before, after_a))
        b_path = self.write("b.tsv", current_output(before, after_b))

        code, report = self.run_two_way(a_path, b_path)

        self.assertEqual(code, 1)
        self.assertIn("before: Total genes", report)
        self.assertIn("after: Total genes", report)
        self.assertIn("FAIL", report)

    def test_isoforms_count_uses_numeric_comparison_and_is_required(self):
        before_a = metric_values()
        before_b = dict(before_a, **{"Isoforms count": "1234"})
        after = metric_values(offset=20)
        a_path = self.write("grouped-a.tsv", current_output(before_a, after))
        b_path = self.write("grouped-b.tsv", current_output(before_b, after))

        code, _ = self.run_two_way(a_path, b_path)
        self.assertEqual(code, 0)

        before_b["Isoforms count"] = "1,235"
        b_path.write_text(current_output(before_b, after), encoding="utf-8")
        code, report = self.run_two_way(a_path, b_path)
        self.assertEqual(code, 1)
        self.assertIn("before: Isoforms count", report)

        before_a.pop("Isoforms count")
        before_b.pop("Isoforms count")
        after.pop("Isoforms count")
        a_path.write_text(current_output(before_a, after), encoding="utf-8")
        b_path.write_text(current_output(before_b, after), encoding="utf-8")
        code, _ = self.run_two_way(a_path, b_path)
        self.assertEqual(code, 1)

    def test_three_way_allows_busco_changes_but_checks_isoforms_count(self):
        before = metric_values()
        after = metric_values(offset=20)
        changed_before = dict(before)
        changed_after = dict(after)
        for values, value in ((changed_before, "0.1111"),
                              (changed_after, "0.2222")):
            for key in compare_abaqs.BUSCO_INFO_KEYS:
                values[key] = value
        a_path = self.write("three-a.tsv", current_output(before, after))
        b_path = self.write("three-b.tsv", current_output(before, after))
        c_path = self.write("three-c.tsv", current_output(changed_before, changed_after))
        report = self.temp_dir / "three-way.tsv"
        args = [
            "--java", str(a_path), "--py-busco", str(b_path),
            "--py-compleasm", str(c_path), "--report", str(report),
        ]

        self.assertEqual(self.run_main(compare_three, args), 0)

        changed_after["Isoforms count"] = "1,235"
        c_path.write_text(current_output(changed_before, changed_after), encoding="utf-8")
        self.assertEqual(self.run_main(compare_three, args), 1)
        self.assertIn("after: Isoforms count", report.read_text(encoding="utf-8"))

    def test_report_headers_include_revisions(self):
        before = metric_values()
        after = metric_values(offset=20)
        a_path = self.write("revision-a.tsv", current_output(before, after))
        b_path = self.write("revision-b.tsv", current_output(before, after))
        two_report = self.temp_dir / "revision-two.tsv"

        code = self.run_main(compare_abaqs, [
            "--java", str(a_path), "--python", str(b_path),
            "--report", str(two_report),
            "--java-rev", "java-test", "--python-rev", "python-test+dirty",
        ])
        self.assertEqual(code, 0)
        self.assertIn("# revisions  java=java-test  python=python-test+dirty",
                      two_report.read_text(encoding="utf-8"))

        c_path = self.write("revision-c.tsv", current_output(before, after))
        three_report = self.temp_dir / "revision-three.tsv"
        code = self.run_main(compare_three, [
            "--java", str(a_path), "--py-busco", str(b_path),
            "--py-compleasm", str(c_path), "--report", str(three_report),
            "--java-rev", "java-three", "--python-rev", "python-three+dirty",
        ])
        self.assertEqual(code, 0)
        self.assertIn("# revisions  java=java-three  python=python-three+dirty",
                      three_report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
