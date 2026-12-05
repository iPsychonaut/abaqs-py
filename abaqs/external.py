"""External InterProScan/BUSCO execution and protein FASTA output.

This module deliberately does not import :mod:`abaqs.scoring`: callers parse the
returned files. Command strings use POSIX :func:`shlex.split` rather than Java's
literal-whitespace split, so quotes and backslash escapes are honored but no
shell expansion, pipeline, or redirection is performed. Working-directory
placeholders are replaced *after* tokenization, preserving paths with spaces.
"""

from __future__ import annotations

import functools
import gzip
import logging
import re
import shlex
import subprocess
from pathlib import Path
from typing import Mapping, Union

log = logging.getLogger(__name__)

__all__ = [
    "ExternalToolError",
    "find_busco_summary",
    "run_busco",
    "run_interproscan",
    "write_protein_fasta",
]

_WORKING_DIR_RE = re.compile(
    r"\$(?:\{working-dir\}|\[working-dir\])", re.IGNORECASE
)
_BUSCO_SUMMARY_RE = re.compile(r"short_summary\.specific\..+\.txt", re.IGNORECASE)
_ID_PARTS_RE = re.compile(r"[0-9]+|[^0-9]+")


class ExternalToolError(RuntimeError):
    """An external command could not run or exited unsuccessfully."""


def _compare_ids(left: str, right: str) -> int:
    """Compare runs of digits numerically, like Java's dumpFasta ordering."""
    left_parts = _ID_PARTS_RE.findall(left)
    right_parts = _ID_PARTS_RE.findall(right)
    for a, b in zip(left_parts, right_parts):
        if a.isdigit() and b.isdigit():
            a, b = int(a), int(b)
        if a != b:
            return -1 if a < b else 1
    return (len(left_parts) > len(right_parts)) - (
        len(left_parts) < len(right_parts)
    )


def write_protein_fasta(
    proteins: Mapping[str, object],
    output_path: Union[str, Path],
    width: int = 70,
    remove_stop_codons: str = "none",
) -> Path:
    """Write proteins in natural ID order and return the output path.

    Mapping keys are FASTA IDs. Values are either sequence strings or objects
    with ``sequence`` and optional ``extra`` attributes (including scoring's
    ``ProteinRecord`` without importing it). ``remove_stop_codons`` is ``none``
    or ``all``; records empty after processing are omitted, as in Java.
    """
    if width < 1:
        raise ValueError("FASTA width must be at least 1")
    if remove_stop_codons not in ("none", "all"):
        raise ValueError("remove_stop_codons must be 'none' or 'all'")

    output = Path(output_path)
    records = [
        ((key if isinstance(value, str)
          else getattr(value, "source_id", None) or key), value)
        for key, value in proteins.items()
    ]
    opener = gzip.open if output.name.lower().endswith(".gz") else open
    with opener(output, "wt", encoding="utf-8", newline="\n") as out:
        for protein_id, value in sorted(
            records, key=lambda item: functools.cmp_to_key(_compare_ids)(item[0])
        ):
            sequence = value if isinstance(value, str) else value.sequence
            extra = "" if isinstance(value, str) else getattr(value, "extra", "")
            if remove_stop_codons == "all":
                sequence = sequence.replace("*", "")
            if not sequence:
                continue
            out.write(f">{protein_id}{f' {extra}' if extra else ''}\n")
            for start in range(0, len(sequence), width):
                out.write(sequence[start:start + width] + "\n")
    return output


def _command_tokens(command: str, tool_dir: Path) -> list:
    try:
        tokens = shlex.split(command, posix=True)
    except ValueError as exc:
        raise ValueError(f"Invalid external command: {exc}") from exc
    if not tokens:
        raise ValueError("External command must not be empty")
    return [_WORKING_DIR_RE.sub(str(tool_dir), token) for token in tokens]


def _run(command: str, tool: str, tool_dir: Path, process_dir: Path) -> None:
    tokens = _command_tokens(command, tool_dir)
    log.info("Running %s: %s", tool, shlex.join(tokens))
    try:
        result = subprocess.run(
            tokens,
            cwd=str(process_dir),
            shell=False,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
    except OSError as exc:
        raise ExternalToolError(f"Could not start {tool}: {exc}") from exc
    if result.returncode:
        message = (
            f"{tool} failed with exit code {result.returncode}: "
            f"{shlex.join(tokens)}"
        )
        if result.stdout:
            message += f"\nstdout:\n{result.stdout.rstrip()}"
        if result.stderr:
            message += f"\nstderr:\n{result.stderr.rstrip()}"
        raise ExternalToolError(message)


def _tool_dir(working_dir: Union[str, Path], name: str) -> Path:
    path = Path(working_dir).resolve() / name
    path.mkdir(parents=True, exist_ok=True)
    return path


def run_interproscan(
    command: str,
    proteins: Mapping[str, object],
    working_dir: Union[str, Path],
    fasta_width: int = 70,
) -> Path:
    """Run InterProScan and return its TSV; user paths resolve from working_dir.

    ``${working-dir}`` and ``$[working-dir]`` denote the InterPro subdirectory.
    Generated input/output paths are absolute. Stop characters are removed only
    from the temporary InterProScan input FASTA.
    """
    process_dir = Path(working_dir).resolve()
    tool_dir = _tool_dir(process_dir, "interpro")
    proteins_path = write_protein_fasta(
        proteins,
        tool_dir / "interpro-proteins.fasta",
        fasta_width,
        remove_stop_codons="all",
    )
    output = tool_dir / "interpro-domains.tsv"
    command += (
        " --applications Pfam --formats TSV --input "
        + shlex.quote(str(proteins_path))
        + " --outfile "
        + shlex.quote(str(output))
    )
    _run(command, "InterProScan", tool_dir, process_dir)
    if not output.is_file():
        raise ExternalToolError(
            f"InterProScan completed without producing {output}"
        )
    return output


def find_busco_summary(output_dir: Union[str, Path]) -> Path:
    """Return the lexically first direct BUSCO specific-summary regular file."""
    output = Path(output_dir)
    candidates = sorted(output.iterdir(), key=lambda path: path.name)
    for path in candidates:
        if path.is_file() and _BUSCO_SUMMARY_RE.fullmatch(path.name):
            return path
    raise FileNotFoundError(f"No BUSCO summary file found in {output}")


def run_busco(
    command: str,
    proteins: Mapping[str, object],
    working_dir: Union[str, Path],
    fasta_width: int = 70,
) -> Path:
    """Run BUSCO with user paths resolved from working_dir.

    Generated input/output paths are absolute, fixing upstream's relative-path
    mismatch without changing where the user's executable and arguments resolve.
    BUSCO input proteins retain stop characters.
    """
    process_dir = Path(working_dir).resolve()
    tool_dir = _tool_dir(process_dir, "busco")
    proteins_path = write_protein_fasta(
        proteins, tool_dir / "busco-proteins.fasta", fasta_width
    )
    output = tool_dir / "busco-output"
    command += (
        " --mode prot --in "
        + shlex.quote(str(proteins_path))
        + " --out "
        + shlex.quote(str(output))
        + " --force"
    )
    _run(command, "BUSCO", tool_dir, process_dir)
    return find_busco_summary(output)
