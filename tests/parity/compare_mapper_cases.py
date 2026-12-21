"""Replay the mapper tests through the Java PatternTransformer in a supplied JAR.

Requires pytest and a JDK with single-source-file execution. Only successful
transformer calls on string inputs are replayed. Python-specific error tests
remain part of the prerequisite pytest run.
"""
import argparse
import base64
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from abaqs import scoring  # noqa: E402

# Pass patterns and values as data so escapes, non-ASCII text, CR and LF
# survive the trip. A dash is distinct from the empty Base64 string.
JAVA = """
import org.mycocosm.framework.text.PatternTransformer;
import java.util.Base64;
import java.io.*;
import static java.nio.charset.StandardCharsets.UTF_8;

class Replay {
    static String decode(String token) {
        return new String(Base64.getDecoder().decode(token), UTF_8);
    }
    public static void main(String[] args) throws Exception {
        BufferedReader in = new BufferedReader(new InputStreamReader(System.in, UTF_8));
        for (String line; (line = in.readLine()) != null;) {
            String[] fields = line.split("\\t", -1);
            String result = PatternTransformer.of(decode(fields[0])).transform(decode(fields[1]));
            System.out.println(result == null ? "-" :
                Base64.getEncoder().encodeToString(result.getBytes(UTF_8)));
        }
    }
}
"""


def encode(value):
    return "-" if value is None else base64.b64encode(value.encode()).decode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    cases = []
    compile_transformer = scoring._compile_pattern_transformer

    def instrument(definition):
        transform = compile_transformer(definition)

        def record(text):
            result = transform(text)
            if text is not None:
                cases.append((definition, text, result))
            return result
        return record

    tests = [ROOT / "tests" / name for name in ("test_mapper_parity.py", "test_parity_edge_cases.py")]
    with patch.object(scoring, "_compile_pattern_transformer", instrument):
        if pytest.main(["-q", *map(str, tests)]) or not cases:
            return 1
    payload = "".join(f"{encode(expr)}\t{encode(text)}\n" for expr, text, _ in cases)
    with TemporaryDirectory() as tmp:
        source = Path(tmp) / "Replay.java"
        source.write_text(JAVA)
        proc = subprocess.run([args.java, "--class-path", str(args.jar.resolve()), str(source)],
                              input=payload, capture_output=True, text=True, timeout=90)
    results = proc.stdout.splitlines()
    if proc.returncode or len(results) != len(cases):
        print(f"Java returned {len(results)} rows for {len(cases)} cases.\n{proc.stderr}", file=sys.stderr)
        return 1
    mismatches = 0
    for result, (expr, text, expected) in zip(results, cases):
        if result != encode(expected):
            mismatches += 1
            print(f"Mismatch for pattern {expr!r} on input {text!r}")
    print(f"{len(cases)} calls, {len({case[0] for case in cases})} definitions, {mismatches} differences")
    return int(bool(mismatches))


if __name__ == "__main__":
    sys.exit(main())
