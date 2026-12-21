"""Java numeric lexical rules for the upstream command-line options."""
from __future__ import annotations

import math
import os
from pathlib import Path
import subprocess
import sys

import pytest

from abaqs import cli, scoring

ROOT = Path(__file__).resolve().parent.parent


@pytest.mark.parametrize(("text", "expected"), [
    ("0", 0),
    ("+1", 1),
    ("-1", -1),
    ("00070", 70),
    ("2147483647", 2_147_483_647),
    ("-2147483648", -2_147_483_648),
    ("+0002147483647", 2_147_483_647),
    ("１２", 12),
    ("-١٢", -12),
])
def test_java_int_accepts_java_decimal_forms(text, expected):
    assert cli._java_int(text) == expected


def test_java_int_is_not_limited_by_python_string_digit_count():
    assert cli._java_int("0" * 5000 + "70") == 70
    assert cli._java_int("０" * 5000 + "70") == 70


@pytest.mark.parametrize("text", [
    "",
    " ",
    "+",
    "-",
    "7_0",
    "1.0",
    "1d",
    "0x10",
    " 1",
    "1 ",
    "1\n",
    "2147483648",
    "+2147483648",
    "-2147483649",
    "𝟙",  # A supplementary code point is two UTF-16 code units in Java.
])
def test_java_int_rejects_non_java_forms_and_int32_overflow(text):
    with pytest.raises(ValueError):
        cli._java_int(text)


@pytest.mark.parametrize(("text", "expected"), [
    ("0", 0.0),
    ("-1", -1.0),
    ("+1", 1.0),
    ("0.25d", 0.25),
    ("0.25D", 0.25),
    ("0.1f", 0.1),  # The suffix does not round through float32.
    ("1e-3F", 0.001),
    ("1E+3f", 1000.0),
    ("1", 1.0),
    ("1.", 1.0),
    (".5", 0.5),
    (".5e1", 5.0),
    ("1e3", 1000.0),
    ("1d", 1.0),
    ("\t 0.25 \r\n", 0.25),
    ("\x01\x1f0.25\x00", 0.25),
    ("0x1.8p1", 3.0),
    ("-0X.8P+2D", -2.0),
    ("0x1p2f", 4.0),
])
def test_java_float_accepts_java_decimal_and_hex_forms(text, expected):
    assert cli._java_float(text) == expected


@pytest.mark.parametrize("text", ["NaN", "+NaN", "-NaN", "\tNaN "])
def test_java_float_accepts_only_java_nan_spelling(text):
    assert math.isnan(cli._java_float(text))


@pytest.mark.parametrize(("text", "expected"), [
    ("Infinity", math.inf),
    ("+Infinity", math.inf),
    ("-Infinity", -math.inf),
    ("1e9999", math.inf),
    ("-1e9999", -math.inf),
    ("0x1p1024", math.inf),
    ("-0x1p1024", -math.inf),
])
def test_java_float_accepts_infinity_and_rounds_overflow(text, expected):
    assert cli._java_float(text) == expected


def test_java_float_preserves_negative_zero():
    assert math.copysign(1.0, cli._java_float("-0")) == -1.0


@pytest.mark.parametrize("text", [
    "",
    " ",
    "+",
    "-",
    ".",
    "7_0",
    "1_0.0",
    "1.0_0",
    "1e1_0",
    "inf",
    "+inf",
    "-inf",
    "infinity",
    "Infinityf",
    "nan",
    "NAN",
    "NaNd",
    "0x1",
    "0x1.0",
    "0x1p",
    "0x.p1",
    "1e",
    "1e+",
    "1fD",
    "1dd",
    "1,0",
    "１.０",
    "\u00a01.0\u00a0",  # Double trims only characters through U+0020.
])
def test_java_float_rejects_non_java_forms(text):
    with pytest.raises(ValueError):
        cli._java_float(text)


def _capture_conversion(monkeypatch, args=()):
    captured = {}

    def fake_compute(**kwargs):
        captured.update(kwargs)
        return object()

    monkeypatch.setattr(cli, "compute_abaqs", fake_compute)
    monkeypatch.setattr(cli, "print_result", lambda *args: None)
    cli.main(["-ig", "input.gff3", *args])
    return captured


def test_main_preserves_all_numeric_defaults(monkeypatch):
    captured = _capture_conversion(monkeypatch)
    assert captured["fasta_width"] == scoring.DEFAULT_FASTA_WIDTH
    assert captured["gene_code_id"] == scoring.DEFAULT_GENE_CODE_ID
    assert captured["isoforms_min_overlap"] == scoring.DEFAULT_ISOFORMS_MIN_OVERLAP
    assert captured["no_domain_cds_masked_cutoff"] == scoring.DEFAULT_NO_DOMAINS_CDS_MASKED_CUTOFF
    assert (captured["suspected_domain_masked_cutoff"] ==
            scoring.DEFAULT_SUSPECTED_DOMAINS_MASKED_CUTOFF)
    assert captured["protein_length_binning"] == scoring.DEFAULT_PROTEIN_LENGTH_BINNING


def test_main_uses_java_conversion_for_every_upstream_numeric_option(monkeypatch):
    captured = _capture_conversion(monkeypatch, [
        "-fw", "+70",
        "-g", "-1",
        "-io", "0.25d",
        "-ndc", "1e-3F",
        "-sdc", "NaN",
        "-plb", "0005",
    ])
    assert captured["fasta_width"] == 70
    assert captured["gene_code_id"] == -1
    assert captured["isoforms_min_overlap"] == 0.25
    assert captured["no_domain_cds_masked_cutoff"] == 0.001
    assert math.isnan(captured["suspected_domain_masked_cutoff"])
    assert captured["protein_length_binning"] == 5


@pytest.mark.parametrize(("option", "value"), [
    ("-fw", "7_0"),
    ("-g", "2147483648"),
    ("-plb", ""),
    ("-io", "inf"),
    ("-io", "-inf"),
    ("-ndc", "-1_0"),
    ("-ndc", "infinity"),
    ("-sdc", "1e_3"),
])
def test_invalid_java_numbers_exit_with_status_1(option, value):
    env = os.environ.copy()
    env["PYTHONPATH"] = str(ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    proc = subprocess.run(
        [sys.executable, "-m", "abaqs", "-ig", "not-read.gff3", option, value],
        cwd=ROOT, env=env, capture_output=True, text=True,
    )
    assert proc.returncode == 1
    assert proc.stdout == ""
    assert "Traceback (most recent call last):" in proc.stderr
    assert proc.stderr.splitlines()[-1].startswith("ValueError:")
    assert "|ABAQS|" not in proc.stderr


def test_negative_numeric_tokens_across_aliases_and_prefixes(monkeypatch):
    captured = _capture_conversion(monkeypatch, [
        "--isoforms-min", "-1e-3F", "-io", "0.8",
        "-ndc", "-0X.8P+2D", "--no-domain-masked-cutoff", "0.5",
        "--suspected-domain-masked-cutoff", "-Infinity",
        "-g", "-１２", "--gene-code", "+2",
    ])
    assert captured["isoforms_min_overlap"] == -0.001
    assert captured["no_domain_cds_masked_cutoff"] == -2.0
    assert captured["suspected_domain_masked_cutoff"] == -math.inf
    assert captured["gene_code_id"] == -12
    assert math.isnan(_capture_conversion(monkeypatch, ["-io", "-NaN"])["isoforms_min_overlap"])


def test_invalid_duplicate_converted_in_upstream_order(monkeypatch):
    with pytest.raises(ValueError, match="2147483648"):
        _capture_conversion(monkeypatch, [
            "-io", "-0.25f", "--isoforms-min-overlap", "-inf",
            "-g", "1", "--gene-code", "2147483648",
        ])
