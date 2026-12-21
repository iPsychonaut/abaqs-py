"""Compare ABAQS v1.1.0 with the Python checkout on 24 reference and 50 edge cases.

Uses the repository's synthetic inputs and external command doubles on POSIX.
Each run needs a fresh output directory. See PARITY_REPORT.md for interpretation.
"""

import argparse
import csv
import difflib
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


def probes(data):
    """Independent changes to copies of the repository's public synthetic files."""
    a = ["-ig", "synth1.gff3", "-is", "synth1.fasta", "-id", "synth1.interpro.tsv"]
    b = ["-ig", "synth1.embedded.gff3", "-id", "synth1.interpro.tsv"]
    write = ["-op", "{tmp}/proteins.fasta"]
    p = {}
    p["new_vo_dir"] = a
    p["new_vo_dir_no_v"] = a
    busco = data / "short_summary.specific.synth_odb10.synth1.txt"
    for name in ("summary.txt", "compleasm_copy.txt"):
        shutil.copyfile(busco, data / name)
        p["busco_" + name[:-4]] = b + ["-ibf", name]
    p["busco_control"] = b + ["-ibf", busco.name]
    p["repeated_ib"] = b + ["-ib", "C:50%", "-ib", "C:100%"]
    p["quoted_pfam"] = b + ["-md", r"(?<id>\S+)\s+.*\s+\QPfam\E\s+(?<domain>PF\d+).*\s+.*"]
    for mapper in ("id", "id:", "attributes", "source", "seqid"):
        p["mapper_" + mapper.replace(":", "_colon")] = b + ["-mg", mapper]
    p["multiple_summaries"] = b + ["-wd", "{tmp}/wd", "-bcl", "true"]
    p["unused_code"] = a + ["-ip", "synth1.proteins.fasta", "-mp", r"(\S+)\s.*->{1}", "-g", "999"]
    p["unmatched_both"] = a + ["-ip", "synth1.proteins.fasta", "-mg", "attributes:missing"]
    original = (data / "synth1.proteins.fasta").read_text()
    (data / "orphan.fasta").write_text(original.rstrip() + "\n>orphan\nMA*\n")
    p["unmapped_extra"] = a + ["-ip", "orphan.fasta", "-mp", r"(mRNA_\S+)\s.*->{1}"] + write
    for name, ids in [("unicode_digits", ["p١٢", "p15"]), ("padded_ids", ["p01", "p1"])]:
        path = data / (name + ".fasta")
        path.write_text(original.rstrip() + "\n" + "".join(">" + i + "\nMA*\n" for i in ids))
        p[name] = a + ["-ip", path.name, "-mp", r"(\S+)\s.*->{1}"] + write
    gff = (data / "synth1.gff3").read_text()
    for name, ids in [
        ("over_long", ["t9223372036854775807", "t9223372036854775808", "t2", "t" + "9" * 30]),
        ("over_int_limit", ["t" + "9" * 4301, "t2"]),
        ("mixed_sort", [".a", "1"]),
    ]:
        updated = gff
        for i, value in enumerate(ids, 1):
            updated = re.sub(r"\bmRNA_" + str(i) + r"\b", value, updated)
        (data / (name + ".gff3")).write_text(updated)
        p[name] = ["-ig", name + ".gff3", "-is", "synth1.fasta"] + write
    (data / "short.gff3").write_text(
        gff.replace(
            "scaffold_1\tsynthetic\tgene",
            "scaffold_1\tsynthetic\tgene\t1\t2\t.\t+\nscaffold_1\tsynthetic\tgene",
            1,
        )
    )
    (data / "score.gff3").write_text(gff.replace("\t563\t0\t+", "\t563\t0.0001\t+", 1))
    p["short_record"] = ["-ig", "short.gff3"] + a[2:]
    p["decimal_gff"] = ["-ig", "score.gff3"] + a[2:]
    p["gzipped_results"] = a
    p["gzipped_annotation"] = a
    p["no_verbosity"] = a

    # Reuse the first synthetic gene as a template. Two records have equal spans.
    lines = gff.splitlines()
    header = lines[:7]
    groups = {}
    for i, (start, end) in enumerate([(201, 563), (201, 440), (201, 440), (474, 563)], 1):
        groups[i] = []
        for line in lines[7:11]:
            cols = line.split("\t")
            cols[3:5] = [str(start), str(end)]
            attrs = [k for k in cols[8].split(";") if k.startswith(("ID=", "Parent="))]
            cols[8] = ";".join(attrs).replace("_1", "_" + str(i))
            groups[i].append("\t".join(cols))
    for order in ("1234", "2314", "1432", "4123", "4231", "2134"):
        file = "tied" + order + ".gff3"
        body = [line for ix in order for line in groups[int(ix)]]
        (data / file).write_text("\n".join(header + body) + "\n")
        for mode in ("verbose", "quiet"):
            p["tied_" + order + "_" + mode] = ["-ig", file, "-is", "synth1.fasta"]
    return p


# Malformed files must fail on the intended line and leave no output.
BAD_ROWS = {
    "short_record": "scaffold_1\tsynthetic\tgene\t1\t2\t.\t+",
    "four_columns": "scaf\ttest\tgene\t1",
    "unknown_gtf": "scaffold_1\tsynthetic\twidget",
    "empty_attribute": "ID=gene_1;;Name=",
}


def additional_probes(data):
    """Five standalone release checks plus seven tests of edge behavior."""
    def model(name, identifiers, length, start_index=0):
        annotation = ["##gff-version 3"]
        proteins = []
        for i, identifier in enumerate(identifiers):
            index = i + start_index
            locus = f"{1 + i * 1000}\t{300 + i * 1000}\t.\t+"
            annotation.extend([
                f"scaf\ttest\tgene\t{locus}\t.\tID=g{index}",
                f"scaf\ttest\tmRNA\t{locus}\t.\tID={identifier};Parent=g{index}",
                f"scaf\ttest\tCDS\t{locus}\t0\tID=c{index};Parent={identifier}",
            ])
            proteins.append(f">{identifier} x\nMAAAA*")
        (data / (name + ".gff3")).write_text("\n".join(annotation) + "\n", encoding="utf8")
        (data / (name + ".fasta")).write_text(">scaf\n" + "N" * length + "\n")
        (data / (name + ".proteins.fasta")).write_text("\n".join(proteins) + "\n", encoding="utf8")
        return ["-ig", name + ".gff3", "-is", name + ".fasta", "-ip", name + ".proteins.fasta",
                "-mp", r"(\S+)\s.*->{1}"]

    numeric = model("numeric", ["9223372036854775808", "9223372036854775807",
                                "9" * 30, "!alpha", "1"], 6000)
    unicode_id = model("unicode", ["é"], 300, 1)
    decomposed = model("combining", ["e\u0301"], 300, 1)
    gff = (data / "synth1.gff3").read_text()
    (data / "malformed.gff3").write_text(gff + BAD_ROWS["four_columns"] + "\n")
    (data / "empty_attr.gff3").write_text(gff.replace("ID=gene_1;", "ID=gene_1;;", 1))
    for suffix in ("gff3", "gtf"):
        source = (data / ("synth1." + suffix)).read_text()
        (data / ("unknown." + suffix)).write_text(source + BAD_ROWS["unknown_gtf"] + "\n")
    fasta = ["-is", "synth1.fasta"]
    return {
        "punctuation_and_big_integers": numeric + ["-op", "{tmp}/proteins.fasta"],
        "unicode_word": unicode_id + ["-mg", r"id::(\w+)<<UN->{1}"],
        "four_columns": ["-ig", "malformed.gff3"] + fasta,
        "double_suffix": unicode_id + ["-io", "0.25d"],
        "underscore_width": unicode_id[:4] + ["-fw", "7_0"],
        "unicode_combining_word": decomposed + ["-mg", r"id::(\w+)<<UN->{1}"],
        "canonical_class": decomposed + ["-mg", "id::([éx])<<CE->{1}"],
        "unicode_case": unicode_id + ["-mg", "id::(É)<<UC,CI->{1}"],
        "negative_exponent": unicode_id + ["-io", "-1e-3"],
        "unknown_gff3": ["-ig", "unknown.gff3"] + fasta,
        "unknown_gtf": ["-ig", "unknown.gtf"] + fasta,
        "empty_attribute": ["-ig", "empty_attr.gff3"] + fasta,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--py-src", type=Path, default=Path(__file__).resolve().parents[2],
                    help="abaqs-py source root")
    ap.add_argument("--java", default="java")
    opt = ap.add_mutually_exclusive_group(required=True)
    opt.add_argument("--jar", type=Path, help="ABAQS jar with dependencies")
    opt.add_argument("--classpath", help="Absolute classpath if using javac directly")
    ap.add_argument("--out", type=Path, required=True, help="A new directory for all outputs")
    ap.add_argument("--allow-overlap-differences", action="store_true",
                    help="Keep reporting tied-overlap differences but allow them at exit.")
    ap.add_argument("--suite", choices=("all", "original", "additional"), default="all",
                    help="Run all 74 cases, the original 62 or the 12 additional checks.")
    cfg = ap.parse_args()
    root, out = cfg.py_src.resolve(), cfg.out.resolve()
    if any(char.isspace() for char in str(out)):
        ap.error("Use an output path without spaces for the external command fixtures.")
    if not (root / "abaqs/__main__.py").is_file():
        ap.error("The Python source root must contain abaqs/__main__.py.")
    if not (root / "tests/fixtures/cases.json").is_file():
        ap.error("The Python source root must contain tests/fixtures/cases.json.")
    if cfg.jar and not cfg.jar.is_file():
        ap.error("Expected a Java jar with dependencies.")
    out.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(root / "tests/parity"))
    import parity_events as pe

    data = out / "fixtures/data"
    shutil.copytree(root / "tests/fixtures/data", data)
    tools = out / "fixtures/tools"
    shutil.copytree(root / "tests/fixtures/tools", tools)
    manifest = json.loads((root / "tests/fixtures/cases.json").read_text())
    cases = {}
    if cfg.suite != "additional":
        cases.update(manifest["cases"])
        cases.update(probes(data))
    additional = additional_probes(data) if cfg.suite != "original" else {}
    cases.update(additional)
    env = dict(os.environ, PYTHONPATH=str(root), PYTHONDONTWRITEBYTECODE="1", LC_ALL="C")
    for key in ["JAVA_TOOL_OPTIONS", "_JAVA_OPTIONS", "JDK_JAVA_OPTIONS"]:
        env.pop(key, None)
    java = [cfg.java, "-Duser.language=en", "-Duser.country=US"]
    if cfg.jar:
        java += ["-jar", str(cfg.jar.resolve())]
    else:
        java += ["-cp", cfg.classpath, "org.mycocosm.abaqs.main.ABAQS"]
    commands = {"java": java, "python": [sys.executable, "-m", "abaqs"]}
    rows = []
    for name, args in cases.items():
        if name in additional:
            typ = "additional"
        elif name.startswith("tied_"):
            typ = "overlap_order"
        else:
            typ = "suite" if name in manifest["cases"] else "probe"
        ext = manifest.get("og_ext", {}).get(name) or (
            "gtf" if any(x.endswith(".gtf") for x in args) else "gff3"
        )
        annotation = "filtered." + ext + (".gz" if name == "gzipped_annotation" else "")
        result = "result.tsv" + (".gz" if name == "gzipped_results" else "")
        vo = "new/subdir/" if name.startswith("new_vo_dir") else ""
        verbose = name not in ("no_verbosity", "new_vo_dir_no_v") and not name.endswith("_quiet")
        files = {"result": result, "annotation": annotation}
        if name != "no_verbosity":
            files.update({"bins": vo + "bins.tsv", "computations": vo + "computations.tsv"})
        extra = list(manifest.get("extra_files", {}).get(name, []))
        if "-op" in args and not extra:
            extra += [args[args.index("-op") + 1].replace("{tmp}/", "")]
        row = {"group": typ, "case": name}
        logs, events, blobs = {}, {}, {}
        problems = []
        expected_rc = 1 if name in BAD_ROWS or name == "underscore_width" else 0
        for lang, prefix in commands.items():
            wd = out / name / lang
            wd.mkdir(parents=True)
            if name == "multiple_summaries":
                output = wd / "wd/busco/busco-output"
                output.mkdir(parents=True)
                for label, count in [("z", 50), ("b", 75), ("a", 100)]:
                    (output / ("short_summary.specific." + label + ".txt")).write_text(
                        f"{count} Complete BUSCOs (C)\n0 Complete and duplicated BUSCOs (D)\n"
                        "100 Total BUSCO groups searched\n"
                    )
            argv = [x.replace("{tmp}", str(wd)).replace("{tools}", str(tools)) for x in args]
            if verbose:
                argv += ["-v"]
            if name != "no_verbosity":
                argv += ["-vo", str(wd / vo)]
            argv += ["-og", str(wd / annotation), "-o", str(wd / result)]
            # Java uses the native locale to decode non-ASCII option values.
            process_env = env
            if any(not token.isascii() for token in argv):
                process_env = dict(env, LC_ALL="en_US.UTF-8" if sys.platform == "darwin" else "C.UTF-8")
            proc = subprocess.run(prefix + argv, cwd=data, env=process_env, capture_output=True, timeout=60)
            row[lang + "_rc"] = proc.returncode
            (wd / "argv.json").write_text(json.dumps(argv, indent=2))
            for key, stream in [("stdout", proc.stdout), ("stderr", proc.stderr)]:
                (wd / (key + ".log")).write_bytes(stream)
            # Record log routing separately so a stream change cannot hide
            # differences in the actual decisions of an older checkout.
            marker = b"Starting ABAQS version '1.1'"
            channel = ("stdout" if marker in proc.stdout else
                       "stderr" if marker in proc.stderr else "-")
            row[lang + "_log"] = channel
            log = (proc.stderr if channel == "stderr" else proc.stdout).decode("utf8", "replace")
            messages = pe.log_messages(log, {str(wd): "{tmp}", str(tools): "{tools}"})
            try:
                logs[lang] = pe.comparable_log(messages)
            except (KeyError, AssertionError):
                logs[lang] = messages
            events[lang] = pe.parse_java_log(log)
            blobs[lang] = {}
            for rel in list(files.values()) + extra:
                path = wd / rel
                if path.is_file():
                    raw = path.read_bytes()
                    blobs[lang][rel] = gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw
                    blobs[lang][rel + " format"] = raw.startswith(b"\x1f\x8b")
            if name.startswith("tied_") and (wd / annotation).exists():
                row[lang + "_retained"] = ",".join(pe.retained_mrna_ids(wd / annotation))
            else:
                row[lang + "_retained"] = "-"
            result_bytes = blobs[lang].get(result, b"")
            row[lang + "_scores"] = (
                "/".join(x.decode() for x in re.findall(rb"ABAQS score:\s*(\S+)", result_bytes))
                or "-"
            )

            if name == "underscore_width":
                if channel != "-" or b"7_0" not in proc.stderr or blobs[lang]:
                    problems.append(lang + ": invalid width did not fail before startup")
                continue
            if not logs[lang] or channel == "-":
                problems.append(lang + ": missing startup message")
            if name in BAD_ROWS:
                bad = BAD_ROWS[name].encode()
                if bad not in proc.stderr.replace(b"\\t", b"\t") or blobs[lang]:
                    problems.append(lang + ": malformed row did not stop parsing as expected")
            else:
                missing = [rel for rel in list(files.values()) + extra if not blobs[lang].get(rel)]
                if missing:
                    problems.append(lang + ": missing or empty " + ", ".join(missing))
                if row[lang + "_scores"].count("/") != 1 or "All done, time:" not in log:
                    problems.append(lang + ": incomplete output")
                if proc.stderr and channel != "stderr":
                    problems.append(lang + ": unexpected stderr")
                for rel in files.values():
                    if blobs[lang].get(rel + " format") != rel.lower().endswith(".gz"):
                        problems.append(lang + ": wrong file format for " + rel)

        def same(rel):
            return (
                rel in blobs["java"]
                and blobs["java"][rel] == blobs["python"].get(rel)
                and (blobs["java"].get(rel + " format") == blobs["python"].get(rel + " format"))
            )

        ok = row["java_rc"] == row["python_rc"] == 0
        for label in ("result", "annotation", "bins", "computations"):
            row[label] = (
                ("same" if same(files[label]) else "diff") if ok and label in files else "-"
            )
        row["extra"] = ("same" if all(map(same, extra)) else "diff") if ok and extra else "-"
        row["events"] = (
            ("same" if events["java"] == events["python"] else "diff") if ok and verbose else "-"
        )
        diff = list(
            difflib.unified_diff(
                logs["java"], logs["python"], fromfile="Java", tofile="Python", lineterm="", n=0
            )
        )
        (out / name / "log.diff").write_text("\n".join(diff) + "\n")
        row["normalized_log"] = "diff" if diff else "same"
        row["log_changes"] = sum(line.startswith(("+", "-")) for line in diff[2:])
        row["log_stream"] = "same" if row["java_log"] == row["python_log"] else "diff"
        row["problems"] = " | ".join(problems) or "-"
        if (problems or row["log_stream"] != "same"
                or row["java_rc"] != expected_rc or row["python_rc"] != expected_rc):
            row["verdict"] = "fail"
        elif "diff" in row.values():
            row["verdict"] = "review" if typ == "overlap_order" else "fail"
        else:
            row["verdict"] = "match"
        print(
            name,
            row["java_rc"],
            row["python_rc"],
            row["java_scores"],
            row["python_scores"],
            [k for k, v in row.items() if v == "diff"],
            row["log_changes"], row["problems"],
            flush=True,
        )
        rows.append(row)
    with (out / "cases.tsv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for verdict in ("match", "review", "fail"):
        print(verdict, sum(row["verdict"] == verdict for row in rows))
    accepted = {"match"}
    if cfg.allow_overlap_differences:
        accepted.add("review")
    return int(any(row["verdict"] not in accepted for row in rows))


if __name__ == "__main__":
    sys.exit(main())
