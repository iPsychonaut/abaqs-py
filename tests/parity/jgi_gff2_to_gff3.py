#!/usr/bin/env python3
"""Convert a JGI GFF2 gene catalog to GFF3.

Older MycoCosm portals publish the filtered gene models only as GFF2
(``<portal>_GeneCatalog_genes_<date>.gff.gz``). Neither upstream ABAQS nor
abaqs-py reads GFF2. This script rewrites such a file as GFF3 so that both
programs can be run on the same converted file.

Input lines look like this (tab separated, attributes in GFF2 style)::

    Supercontig_1  JGI  exon         1151 1449 . - .  name "NCU10129T0"; transcriptId 411
    Supercontig_1  JGI  CDS          1436 1449 . - 2  name "NCU10129T0"; proteinId 1; exonNumber 2
    Supercontig_1  JGI  stop_codon   1436 1438 . - 0  name "NCU10129T0"

All lines with the same ``name`` form one model. Each model becomes one
``gene`` with one ``mRNA``, which is the layout of the GFF3 gene catalogs
JGI publishes for newer portals. The mRNA carries ``proteinId`` and
``transcriptId``, so ``-mg 'attributes:proteinId:.*->{0}'`` links it to the
JGI ``*_IPR.tab`` table. Coordinates, strand and the CDS phase column are
copied unchanged. ``start_codon`` and ``stop_codon`` lines are kept as
children of the mRNA; both programs use them in the incomplete-gene rule.

Nothing is inferred: models are not merged into loci, and no feature is
added except the gene and mRNA lines, whose extent is the extent of the
model's exon and CDS lines.

Usage:
    python3 tests/parity/jgi_gff2_to_gff3.py IN.gff[.gz] OUT.gff3[.gz]
"""
from __future__ import annotations

import gzip
import re
import sys
from pathlib import Path

FEATURE_TYPES = ("exon", "CDS", "start_codon", "stop_codon")
_ATTRIBUTE = re.compile(r'\s*(\w+)\s+(?:"([^"]*)"|([^;]*?))\s*(?:;|$)')
_ESCAPES = {"%": "%25", ";": "%3B", "=": "%3D", "&": "%26", ",": "%2C", "\t": "%09"}


class ConversionError(ValueError):
    pass


def _open(path, mode):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, mode + "t", encoding="utf-8", newline="\n")
    return open(path, mode, encoding="utf-8", newline="\n")


def parse_attributes(text: str) -> dict:
    """GFF2 attribute column: ``key "value"; key value; ...``."""
    return {m.group(1): m.group(2) if m.group(2) is not None else m.group(3)
            for m in _ATTRIBUTE.finditer(text)}


def _escape(value: str) -> str:
    return "".join(_ESCAPES.get(ch, ch) for ch in value)


def read_models(lines):
    """Group GFF2 lines by model name, in order of first appearance."""
    models = {}
    for number, line in enumerate(lines, 1):
        line = line.rstrip("\r\n")
        if not line or line.startswith("#"):
            continue
        columns = line.split("\t")
        if len(columns) != 9:
            raise ConversionError(f"line {number}: expected 9 tab-separated columns, found {len(columns)}")
        scaffold, source, ftype, start, end, _score, strand, phase, attributes = columns
        if ftype not in FEATURE_TYPES:
            raise ConversionError(f"line {number}: unexpected feature type '{ftype}'")
        fields = parse_attributes(attributes)
        name = fields.get("name")
        if not name:
            raise ConversionError(f"line {number}: no name attribute")
        model = models.setdefault(name, {"name": name, "scaffold": scaffold, "source": source,
                                         "strand": strand, "features": [],
                                         "proteinId": None, "transcriptId": None})
        if (scaffold, strand) != (model["scaffold"], model["strand"]):
            raise ConversionError(f"line {number}: model '{name}' is on more than one scaffold or strand")
        for key in ("proteinId", "transcriptId"):
            value = fields.get(key)
            if value is None:
                continue
            if model[key] not in (None, value):
                raise ConversionError(f"line {number}: model '{name}' has more than one {key}")
            model[key] = value
        model["features"].append((ftype, int(start), int(end), phase))
    return list(models.values())


def write_gff3(models, out, origin: str = "") -> None:
    out.write("##gff-version 3\n")
    out.write("# converted from a JGI GFF2 gene catalog by tests/parity/jgi_gff2_to_gff3.py\n")
    if origin:
        out.write(f"# source file: {origin}\n")
    for index, model in enumerate(models, 1):
        spans = [f for f in model["features"] if f[0] in ("exon", "CDS")] or model["features"]
        start = min(f[1] for f in spans)
        end = max(f[2] for f in spans)
        ids = "".join(f";{key}={_escape(model[key])}" for key in ("proteinId", "transcriptId")
                      if model[key] is not None)
        head = f"{model['scaffold']}\t{model['source']}"
        tail = f"{start}\t{end}\t.\t{model['strand']}\t."
        name = _escape(model["name"])
        out.write(f"{head}\tgene\t{tail}\tID=gene_{index};Name={name}{ids}\n")
        out.write(f"{head}\tmRNA\t{tail}\tID=mRNA_{index};Name={name};Parent=gene_{index}{ids}\n")
        # Transcript order: ascending on the plus strand, descending on the minus strand.
        reverse = model["strand"] == "-"
        counters = {}
        for ftype in FEATURE_TYPES:
            features = sorted((f for f in model["features"] if f[0] == ftype),
                              key=lambda f: f[1], reverse=reverse)
            for _ftype, fstart, fend, phase in features:
                counters[ftype] = counters.get(ftype, 0) + 1
                if ftype == "exon":
                    fid, column8 = f"exon_{index}_{counters[ftype]}", "."
                elif ftype == "CDS":
                    fid, column8 = f"CDS_{index}", phase
                else:
                    fid, column8 = f"{ftype.split('_')[0]}_{index}_{counters[ftype]}", phase
                out.write(f"{head}\t{ftype}\t{fstart}\t{fend}\t.\t{model['strand']}\t{column8}\t"
                          f"ID={fid};Parent=mRNA_{index}\n")


def convert(source, destination) -> dict:
    with _open(source, "r") as handle:
        models = read_models(handle)
    with _open(destination, "w") as out:
        write_gff3(models, out, Path(str(source)).name)
    counts = {ftype: sum(1 for m in models for f in m["features"] if f[0] == ftype)
              for ftype in FEATURE_TYPES}
    counts["models"] = len(models)
    counts["models with CDS"] = sum(1 for m in models if any(f[0] == "CDS" for f in m["features"]))
    counts["models without proteinId"] = sum(1 for m in models if m["proteinId"] is None)
    return counts


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        print(__doc__.strip().splitlines()[-1].strip(), file=sys.stderr)
        return 2
    try:
        counts = convert(argv[0], argv[1])
    except ConversionError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    for key, value in counts.items():
        print(f"{key}\t{value}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
