"""tests/parity/target_c_table.py: Java, Python and the published row per component."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent

_spec = importlib.util.spec_from_file_location("target_c_table", ROOT / "parity" / "target_c_table.py")
table = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(table)

HEADER = ("portalID,Completeness,Fraction of TE genes,Fraction of Isoforms,PLD,"
          "Fraction of Incomplete Genes,Fraction of allelic genes,ABAQS\n")


def _result(pld, incomplete_factor, te, isoforms, duplicated_factor, complete, score) -> str:
    block = (
        "Total proteins:\t100\n"
        f"Protein lengths distribution factor:\t{pld:.4f}\n"
        f"Incomplete genes factor:\t{incomplete_factor:.4f}\n"
        f"Transposable elements factor:\t{te:.4f}\n"
        "Isoforms count:\t3\n"
        f"Isoforms factor:\t{isoforms:.4f}\n"
        f"BUSCO duplicated factor:\t{duplicated_factor:.4f}\n"
        f"BUSCO complete factor:\t{complete:.4f}\n"
        f"ABAQS score:\t{score:.4f}\n"
    )
    after = block.replace(f"Transposable elements factor:\t{te:.4f}", "Transposable elements factor:\t0.0000")
    return "ABAQS from input:\t'x.gff3'\nbefore filtering\n\n" + block + "\nABAQS after filtering\n\n" + after


@pytest.fixture
def layout(tmp_path):
    root = tmp_path / "out" / "Demo1"
    for name, pld in (("march_sdc0.90", 0.9000), ("september_sdc0.90", 0.8000)):
        folder = root / name
        folder.mkdir(parents=True)
        text = _result(pld, 0.9900, 0.0200, 0.0500, 0.0099, 0.9800, 0.9000)
        (folder / "Demo1_java.tsv").write_text(text)
        (folder / "Demo1_python.tsv").write_text(text)
    published = tmp_path / "published"
    published.mkdir()
    (published / "S1A.csv").write_text(HEADER + "Other1,1,0,0,1,0,0,1\nDemo1,0.98,0.02,0.05,0.8,0.01,0.01,0.9\n")
    (published / "S5.csv").write_text(HEADER + "Demo1,0.98,0.30,0.05,0.8,0.01,0.01,0.7\n")
    return root, published


def test_result_rows_become_published_columns():
    blocks = table.pe.parse_result_blocks(_result(0.9, 0.99, 0.02, 0.05, 0.0099, 0.98, 0.9))
    values = table.components(blocks["before"])
    assert values["Incomplete"] == pytest.approx(0.01)
    assert values["Allelic D"] == pytest.approx(0.0099 / (1 - 0.0099))
    assert values["TE"] == 0.02 and table.components(blocks["after"])["TE"] == 0.0


def test_published_rows_are_found_in_every_table(layout):
    _root, published = layout
    rows = table.published_rows("Demo1", published)
    assert list(rows) == ["S1A", "S5"]
    assert rows["S1A"]["pld"] == 0.8 and rows["S5"]["fraction of te genes"] == 0.30
    assert table.published_rows("Absent1", published) == {}


def test_distance_and_closest_configuration(layout):
    root, published = layout
    configurations = table.read_configurations(root, "Demo1")
    assert list(configurations) == ["march_sdc0.90", "september_sdc0.90"]
    rows = table.published_rows("Demo1", published)
    september = configurations["september_sdc0.90"]["python"]["before"]
    assert table.distance(september, rows["S1A"]) == pytest.approx(0.0, abs=1e-9)
    march = configurations["march_sdc0.90"]["python"]["before"]
    assert table.distance(march, rows["S1A"]) == pytest.approx(0.1)
    lines = table.closest(configurations, rows)
    assert "september_sdc0.90, before filtering" in lines[0]
    assert table.tool_differences(configurations) == []


def test_tool_differences_are_listed(layout):
    root, _published = layout
    path = root / "march_sdc0.90" / "Demo1_python.tsv"
    path.write_text(path.read_text().replace("ABAQS score:\t0.9000", "ABAQS score:\t0.9001"))
    cells = table.tool_differences(table.read_configurations(root, "Demo1"))
    assert cells == ["march_sdc0.90 before ABAQS: Java 0.9000, Python 0.9001",
                     "march_sdc0.90 after ABAQS: Java 0.9000, Python 0.9001"]


def test_main_writes_the_table(layout, capsys):
    root, published = layout
    assert table.main(["--genome", "Demo1", "--root", str(root), "--published", str(published)]) == 0
    printed = capsys.readouterr().out
    assert "| Table S1A | 0.9800 | 0.0200 | 0.0500 | 0.8000 | 0.0100 | 0.0100 | 0.9000 |" in printed
    assert "Java and Python print the same value in all 28 cells." in printed
    lines = (root / "Demo1_target_c.tsv").read_text().splitlines()
    assert lines[0].split("\t") == ["genome", "configuration", "block", "component", "java", "python",
                                    "S1A", "S5", "python_minus_S1A", "python_minus_S5"]
    assert len(lines) == 1 + 2 * 2 * 7
    assert lines[4].split("\t") == ["Demo1", "march_sdc0.90", "before", "PLD", "0.9000", "0.9000",
                                    "0.800000", "0.800000", "+0.100000", "+0.100000"]


def test_main_reports_missing_input(tmp_path, capsys):
    assert table.main(["--genome", "Demo1", "--root", str(tmp_path / "absent")]) == 2
    (tmp_path / "empty").mkdir()
    assert table.main(["--genome", "Demo1", "--root", str(tmp_path / "empty")]) == 2
    assert "no result tables" in capsys.readouterr().err
