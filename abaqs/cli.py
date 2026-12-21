"""Command-line interface for ABAQS.

Mirrors the options of org.mycocosm.abaqs.main.ABAQS at upstream commit
d10ff7d (v1.1.0). Short and long option names and defaults are the same.

Exit status, as upstream:
  - 255 for a command line that cannot be parsed (missing ``-ig``, unknown
    option, option without its value) and for an ``ErrorExitException``
    (no scaffolds, a failed BUSCO or InterProScan run, no BUSCO output
    file). The second kind prints its message alone on stderr.
  - 1 for every other error, with a traceback. A value that is not a
    number (``-g abc``) or an unknown ``-mf`` name is of this kind:
    upstream converts option values after parsing, so ``main`` does too.

Log lines have upstream's layout (``INFO|2026-12-09|05:16:24.495|ABAQS|1|``
and the message) and upstream's level names (``SEVERE`` for an error).

Program logs go to stdout by default. Use --log-to-stderr to separate
them from a result table on stdout. Python-only options require explicit
selection. The Python interpreter supplies runtime and traceback details.
"""

from __future__ import annotations

import argparse
import gc
import logging
import re
import sys
import time

from abaqs import __version__
from abaqs.sequence import open_text_output
from abaqs.scoring import (
    DEFAULT_BUSCO_LINEAGE,
    DEFAULT_BUSCO_THREADS,
    DEFAULT_DOMAINS_MAPPER,
    DEFAULT_FASTA_WIDTH,
    DEFAULT_GENE_CODE_ID,
    DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER,
    DEFAULT_ISOFORMS_MIN_OVERLAP,
    DEFAULT_MASKER_FUNCTION,
    DEFAULT_NO_DOMAINS_CDS_MASKED_CUTOFF,
    DEFAULT_PROTEIN_FASTA_TO_PROTEIN_ID_MAPPER,
    DEFAULT_PROTEIN_LENGTH_BINNING,
    DEFAULT_SUSPECTED_DOMAINS_MASKED_CUTOFF,
    ErrorExitException,
    UPSTREAM_PARITY_COMMIT,
    VERSION,
    _resolve_masker,
    compile_java_regex,
    compute_abaqs,
    print_result,
)

class JavaLogFormatter(logging.Formatter):
    """The line layout of upstream's PlainFormatter: level, date, time with
    milliseconds, logger name and thread id, separated by ``|``, then the
    message. Name and thread id are always ``ABAQS`` and ``1`` upstream."""

    # java.util.logging names for the levels of the logging module.
    _LEVEL_NAMES = {logging.CRITICAL: 'SEVERE', logging.ERROR: 'SEVERE',
                    logging.WARNING: 'WARNING', logging.INFO: 'INFO',
                    logging.DEBUG: 'FINE'}

    def format(self, record: logging.LogRecord) -> str:
        level = self._LEVEL_NAMES.get(record.levelno, record.levelname)
        stamp = time.strftime('%Y-%m-%d|%H:%M:%S', time.localtime(record.created))
        text = f"{level}|{stamp}.{int(record.msecs) % 1000:03d}|ABAQS|1|{record.getMessage()}"
        if record.exc_info:
            text += '\n' + self.formatException(record.exc_info)
        return text


def java_duration(nanoseconds: int) -> str:
    """``java.time.Duration.toString()`` for a duration that is not negative:
    ``PT0.118859658S``, ``PT1M3.5S``, ``PT2H0.25S``, ``PT0S``."""
    seconds, fraction = divmod(nanoseconds, 1_000_000_000)
    hours, seconds = divmod(seconds, 3600)
    minutes, seconds = divmod(seconds, 60)
    text = 'PT'
    if hours:
        text += f'{hours}H'
    if minutes:
        text += f'{minutes}M'
    if seconds or fraction or text == 'PT':
        text += str(seconds)
        if fraction:
            text += '.' + f'{fraction:09d}'.rstrip('0')
        text += 'S'
    return text

log = logging.getLogger(__name__)

# Upstream ends with System.exit(-1) when commons-cli cannot parse the
# command line; argparse would end with 2.
COMMAND_LINE_ERROR_STATUS = 255


class _FirstValue(argparse.Action):
    """Commons CLI collects all occurrences, then ABAQS uses the first value."""

    def __call__(self, parser, namespace, values, option_string=None):
        supplied = vars(namespace).setdefault('_upstream_values', {})
        occurrences = supplied.setdefault(self.dest, [])
        if not occurrences:
            setattr(namespace, self.dest, values)
        occurrences.append(values)


_JAVA_FLOAT_RE = re.compile(r'''
    [+-]?(?:
        NaN | Infinity |
        (?:
            [0-9]+(?:\.[0-9]*)?(?:[eE][+-]?[0-9]+)?
          | \.[0-9]+(?:[eE][+-]?[0-9]+)?
          | 0[xX](?:[0-9a-fA-F]+(?:\.[0-9a-fA-F]*)?|\.[0-9a-fA-F]+)
            [pP][+-]?[0-9]+
        )[fFdD]?
    )
''', re.VERBOSE)
_JAVA_TRIM_CHARS = ''.join(map(chr, range(0x21)))


def _java_int(text: object) -> int:
    """Parse like ``Integer.valueOf(String)``, including int32 overflow."""
    text = str(text)
    negative = text.startswith('-')
    digits = text[1:] if text[:1] in ('+', '-') else text
    # Java calls Character.digit on each UTF-16 code unit, not on a code point.
    if not digits:
        raise ValueError(f"invalid literal for int() with base 10: {text!r}")
    limit = 2_147_483_648 if negative else 2_147_483_647
    value = 0
    for digit in digits:
        if ord(digit) > 0xffff or not digit.isdecimal():
            raise ValueError(f"invalid literal for int() with base 10: {text!r}")
        value = value * 10 + int(digit)
        if value > limit:
            raise ValueError(f"Java integer out of range: {text!r}")
    return -value if negative else value


def _java_float(text: object) -> float:
    """Parse like ``Double.valueOf(String)``, without Python-only forms."""
    text = str(text)
    value = text.strip(_JAVA_TRIM_CHARS)
    if _JAVA_FLOAT_RE.fullmatch(value) is None:
        raise ValueError(f"could not convert string to float: {text!r}")
    unsigned = value[1:] if value[:1] in ('+', '-') else value
    if unsigned == 'NaN':
        return float('nan')
    if unsigned == 'Infinity':
        return float(value)
    if value[-1] in 'fFdD':
        value = value[:-1]
    try:
        return float.fromhex(value) if 'x' in value.lower() else float(value)
    except OverflowError:
        # Java rounds hexadecimal floating-point overflow to infinity.
        return float('-inf') if value.startswith('-') else float('inf')


class _Parser(argparse.ArgumentParser):
    """Route usage to stdout and the command-line diagnostic to stderr."""

    def error(self, message: str):
        self.print_help(sys.stdout)
        missing = re.match(r'argument -([a-z]+)(?:/[^:]+)?: expected one argument', message)
        if missing:
            message = 'Missing argument for option: ' + missing.group(1)
        elif message.startswith('the following arguments are required: -ig'):
            message = 'Missing required option: ig'
        elif message.startswith('unrecognized arguments: '):
            message = 'Unrecognized option: ' + message.split(': ', 1)[1].split()[0]
        self.exit(COMMAND_LINE_ERROR_STATUS, f'Error parsing command line: {message}\n')


def _pct(text: str) -> str:
    """Escape ``%`` for argparse help strings."""
    return text.replace('%', '%%')


def _build_parser() -> argparse.ArgumentParser:
    p = _Parser(
        prog='abaqs', add_help=False, allow_abbrev=False,
        description='Accuracy-Based Annotation Quality Score (ABAQS), Python port',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument('--help', action='help', help='Show options and exit.')
    p.add_argument('--version', action='version',
                   version=(f'abaqs-py {__version__} (ABAQS {VERSION}, '
                            f'upstream commit {UPSTREAM_PARITY_COMMIT[:7]})'))

    upstream_names = ['--verbose']
    numeric_names = set()

    def upstream_value(*names, **kwargs):
        upstream_names.append(names[1])
        if kwargs.get('metavar') in ('INT', 'FLOAT'):
            numeric_names.update(names)
        p.add_argument(*names, action=_FirstValue, **kwargs)

    # ---- Required ----
    upstream_value('-ig', '--input-gff', required=True, metavar='FILE',
                   help='Input GFF3 or GTF file (plain or .gz). A file name that '
                        'contains ".gtf" is read as GTF.')

    # ---- Inputs ----
    upstream_value('-is', '--input-scaffolds-fasta', metavar='FILE',
                   help='Assembly FASTA (soft-masked, plain or .gz). May be omitted '
                        'if the GFF3 file has an embedded ##FASTA section.')
    upstream_value('-ip', '--input-proteins-fasta', metavar='FILE',
                   help='Proteins FASTA (plain or .gz). If omitted, CDS are translated.')
    upstream_value('-id', '--input-domains', metavar='FILE',
                   help='Domains file (plain or .gz), parsed with --domains-protein-id-mapper.')
    upstream_value('-icl', '--interpro-command-line', metavar='COMMAND',
                   help='Command line to run InterProScan when no --input-domains is given. '
                        '$[working-dir] is replaced by <working-dir>/interpro.')
    upstream_value('-ibf', '--busco-data-file', metavar='FILE',
                   help='Native BUSCO summary, regardless of its file name.')
    upstream_value('-ib', '--busco-data', metavar='STRING',
                   help=_pct("BUSCO summary string, e.g. "
                             "'C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758'. "
                             "Values are read as percentages."))
    upstream_value('-bcl', '--busco-command-line', metavar='COMMAND',
                   help='Command line to run BUSCO on the proteins when no BUSCO data is given. '
                        '$[working-dir] is replaced by <working-dir>/busco.')
    upstream_value('-ite', '--te-input-file', metavar='FILE',
                   help='Transposable-element Pfam list (bundled list if omitted)')
    upstream_value('-ise', '--suspected-te-input-file', metavar='FILE',
                   help='Suspected transposable-element Pfam list (bundled list if omitted)')
    upstream_value('-ilr', '--reference-protein-lengths-input-file', metavar='FILE',
                   help='Reference protein-length distribution (bundled data if omitted)')
    upstream_value('-igc', '--gene-code-input-file', metavar='FILE',
                   help='NCBI gc.prt genetic-code file (bundled file if omitted)')
    upstream_value('-wd', '--working-dir', default=None, metavar='DIR',
                   help='Working directory for --busco-command-line and '
                        '--interpro-command-line (default: $TMPDIR if it is set, '
                        'else the current directory)')

    # ---- Outputs ----
    upstream_value('-o', '--output', metavar='FILE',
                   help='Results file (default: stdout)')
    upstream_value('-og', '--output-gff', metavar='FILE',
                   help='Write the annotation left after filtering (transposable '
                        'elements and all but the longest isoform removed). GFF3 or '
                        'GTF by file name.')
    upstream_value('-op', '--output-proteins-fasta', metavar='FILE',
                   help='Write the proteins used for scoring as FASTA')
    upstream_value('-fw', '--fasta-width', default=DEFAULT_FASTA_WIDTH, metavar='INT',
                   help=f'FASTA line width for written files (default: {DEFAULT_FASTA_WIDTH})')

    # ---- Mappers ----
    upstream_value('-mg', '--gff3-protein-id-mapper',
                   default=DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER, metavar='SPEC',
                   help=("Protein id of an mRNA record: 'column:attribute:pattern->template' "
                         "with column one of id, seqid, source, attributes. "
                         f"Default '{DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER}' uses the mRNA id. "
                         "Bare id, seqid, source and attributes are column names."))
    upstream_value('-mp', '--protein-fasta-protein-id-mapper',
                   default=DEFAULT_PROTEIN_FASTA_TO_PROTEIN_ID_MAPPER, metavar='PATTERN',
                   help=_pct("Protein id of a protein FASTA record, 'regex->template' "
                             f"(default: {DEFAULT_PROTEIN_FASTA_TO_PROTEIN_ID_MAPPER})"))
    upstream_value('-md', '--domains-protein-id-mapper', metavar='PATTERN',
                   help=_pct("Regex with named groups 'id' and 'domain' for the domains "
                             f"file (default, case-insensitive: {DEFAULT_DOMAINS_MAPPER})"))

    # ---- Numeric tuning ----
    upstream_value('-g', '--gene-code', default=DEFAULT_GENE_CODE_ID, metavar='INT',
                   help=f'NCBI genetic code id (default: {DEFAULT_GENE_CODE_ID})')
    upstream_value('-io', '--isoforms-min-overlap',
                   default=DEFAULT_ISOFORMS_MIN_OVERLAP, metavar='FLOAT',
                   help=f'Minimum CDS-span overlap to call isoforms (default: {DEFAULT_ISOFORMS_MIN_OVERLAP})')
    upstream_value('-mf', '--masker-function', default=DEFAULT_MASKER_FUNCTION, metavar='NAME',
                   help='How masked bases are marked: TO_LOWER_CASE, TO_N or TO_DOT, also '
                        f'in lower case (default: {DEFAULT_MASKER_FUNCTION}). '
                        'As in upstream, TO_DOT behaves like TO_N.')
    upstream_value('-ndc', '--no-domain-masked-cutoff',
                   default=DEFAULT_NO_DOMAINS_CDS_MASKED_CUTOFF, metavar='FLOAT',
                   help='Masked-CDS cutoff for models without domains '
                        f'(default: {DEFAULT_NO_DOMAINS_CDS_MASKED_CUTOFF}; NaN: every such model is a TE)')
    upstream_value('-sdc', '--suspected-domain-masked-cutoff',
                   default=DEFAULT_SUSPECTED_DOMAINS_MASKED_CUTOFF, metavar='FLOAT',
                   help='Masked-CDS cutoff for models with only suspected TE domains '
                        f'(default: {DEFAULT_SUSPECTED_DOMAINS_MASKED_CUTOFF}; NaN: always TE)')
    upstream_value('-plb', '--protein-length-binning',
                   default=DEFAULT_PROTEIN_LENGTH_BINNING, metavar='INT',
                   help=f'Protein length bin size (default: {DEFAULT_PROTEIN_LENGTH_BINNING})')

    # ---- Verbosity ----
    p.add_argument('-v', '--verbose', action='store_true',
                   help='Log per-model decisions; without -vo also print the '
                        'intermediate tables to stdout')
    upstream_value('-vo', '--verbose-output-folder', metavar='DIR',
                   help='Write bins.tsv and computations.tsv (of the last pass) to this folder')

    # ---- Python extensions (not in upstream) ----
    ext = p.add_argument_group('Python extensions (not in upstream ABAQS)')
    ext.add_argument('--log-to-stderr', action='store_true',
                     help='Write the log to stderr instead of stdout.')
    ext.add_argument('--compleasm-summary', metavar='FILE',
                     help='Read a compleasm summary instead of a native BUSCO source.')
    ext.add_argument('--lenient-gff3-attributes', action='store_true',
                     help='Allow legacy GFF3 attributes with a dot, blank parts or extra spaces.')
    ext.add_argument('--gff3-protein-id-attribute', metavar='NAME',
                     help='Read a bare attribute name as the protein ID, e.g. proteinId.')
    ext.add_argument('--busco-auto-run', dest='busco_auto_run',
                     action='store_true', default=False,
                     help=("When no --busco-data, --busco-data-file or "
                           "--busco-command-line is given, look for "
                           "'<basename>_<lineage>_compleasm/summary.txt' and "
                           "'<basename>_<lineage>_busco/short_summary*.txt' beside "
                           "--input-scaffolds-fasta, then try to run compleasm, then "
                           "busco. Off by default: missing BUSCO data then means "
                           "complete=1.0, duplicated=0.0, as in upstream."))
    ext.add_argument('--no-busco-auto-run', dest='busco_auto_run',
                     action='store_false',
                     help='Deprecated. Auto-run is off by default; this flag changes nothing.')
    ext.add_argument('--busco-lineage', metavar='LINEAGE', default=DEFAULT_BUSCO_LINEAGE,
                     help=f'Lineage for --busco-auto-run (default: {DEFAULT_BUSCO_LINEAGE})')
    ext.add_argument('--busco-threads', type=int, metavar='INT', default=DEFAULT_BUSCO_THREADS,
                     help=f'Threads for --busco-auto-run (default: {DEFAULT_BUSCO_THREADS})')
    ext.add_argument('--strict-busco-output', action='store_true',
                     help='Use -bcl as the only BUSCO source. Run in a fresh absolute '
                          '<working-dir>/busco/run-*/ folder and require exactly one '
                          'short_summary.specific.*.txt from that run.')
    ext.add_argument('--fix-busco-counts', action='store_true',
                     help=_pct("Read --busco-data values without '%' as counts and divide "
                               "them by n. Upstream divides them by 100."))
    ext.add_argument('--fix-internal-stops', action='store_true',
                     help='Call a model incomplete when its protein has a stop codon '
                          'between the first and the last residue. Upstream never does.')
    ext.add_argument('--fix-zero-cds', action='store_true',
                     help='Leave mRNAs without CDS out of isoform detection. Upstream '
                          'gives them an empty CDS span, which can hide an overlapping pair.')
    ext.add_argument('--fix-isoform-ties', action='store_true',
                     help='Among isoforms of equal protein length keep the lowest mRNA id. '
                          'Upstream keeps the first one in hash order.')
    ext.add_argument('--stable-overlaps', action='store_true',
                     help='Order overlapping candidates by mRNA ID before matching. '
                          'Includes --fix-isoform-ties. Requires unique mRNA IDs.')
    ext.add_argument('--strict-protein-ids', action='store_true',
                     help='Reject blank or duplicate mapped IDs and coding transcripts '
                          'without a matching protein sequence.')
    ext.add_argument('--shuffle-seed', type=int, metavar='INT',
                     help='Shuffle the feature order of the isoform overlap mapping with '
                          'this seed. Diagnostic: results that change with the seed depend '
                          'on an order that upstream leaves undefined.')

    # Commons CLI allows unambiguous prefixes of the upstream long options.
    # Keep extensions out of prefix matching, especially switches that change scores.
    p.upstream_names = upstream_names
    p.numeric_names = numeric_names
    return p


def main(argv=None) -> None:
    parser = _build_parser()
    # Check Java's unsupported short help switch before argparse reports a missing -ig.
    argv = list(sys.argv[1:] if argv is None else argv)
    if '-h' in argv:
        parser.error('Unrecognized option: -h')
    normalized = []
    for i, token in enumerate(argv):
        if token == '--':
            normalized.extend(argv[i:])
            break
        if token.startswith('--'):
            key, sep, value = token.partition('=')
            matches = [name for name in parser.upstream_names if name.startswith(key)]
            if len(matches) == 1:
                token = matches[0] + sep + value
        # argparse treats -1e-3, -0x1p2 and -Infinity as options. Bind such
        # values explicitly while keeping conversion in Java's runBatch order.
        if (normalized and normalized[-1] in parser.numeric_names
                and re.match(r'-(?:[\d.]|inf|nan)', token, re.IGNORECASE)):
            normalized[-1] += '=' + token
        else:
            normalized.append(token)
    # ABAQS consumes only options, ignoring other positional arguments.
    args, remaining = parser.parse_known_args(normalized)
    for token in remaining:
        if token == '--':
            break
        if token.startswith('-') and token != '-':
            parser.error(f'Unrecognized option: {token}')

    if args.stable_overlaps and args.shuffle_seed is not None:
        parser.error('--stable-overlaps cannot be combined with --shuffle-seed')
    if args.compleasm_summary is not None and (
            args.busco_data is not None or args.busco_data_file is not None or
            args.busco_command_line is not None):
        parser.error('--compleasm-summary cannot be combined with -ib, -ibf or -bcl')
    if args.strict_busco_output and (
            not (args.busco_command_line or '').strip() or args.busco_data is not None or
            args.busco_data_file is not None or args.busco_auto_run):
        parser.error('--strict-busco-output requires -bcl as the only BUSCO source')
    if args.gff3_protein_id_attribute is not None and (
            'gff3_protein_id_mapper' in args._upstream_values or
            not args.gff3_protein_id_attribute or ':' in args.gff3_protein_id_attribute):
        parser.error('--gff3-protein-id-attribute takes one attribute name and replaces -mg')

    handler = logging.StreamHandler(sys.stderr if args.log_to_stderr else sys.stdout)
    handler.setFormatter(JavaLogFormatter())
    logging.basicConfig(level=logging.INFO, handlers=[handler])

    # Upstream converts option values after parsing, in this order
    # (ABAQS.runBatch). A value that does not convert ends the program
    # with an exception and the status 1, not as a command line error.
    def convert(name, converter):
        # The Java parser converts even the discarded later occurrences.
        values = args._upstream_values.get(name, [getattr(args, name)])
        return [converter(value) for value in values][0]

    fasta_width = convert('fasta_width', _java_int)
    gene_code = convert('gene_code', _java_int)
    if args.domains_protein_id_mapper is not None:
        convert('domains_protein_id_mapper', compile_java_regex)
    isoforms_min_overlap = convert('isoforms_min_overlap', _java_float)
    _resolve_masker(args.masker_function)
    no_domain_masked_cutoff = convert('no_domain_masked_cutoff', _java_float)
    suspected_domain_masked_cutoff = convert('suspected_domain_masked_cutoff', _java_float)
    protein_length_binning = convert('protein_length_binning', _java_int)

    started = time.monotonic_ns()
    result = compute_abaqs(
        input_gff3                     = args.input_gff,
        lenient_gff3_attributes        = args.lenient_gff3_attributes,
        input_scaffolds_fasta          = args.input_scaffolds_fasta,
        input_proteins_fasta           = args.input_proteins_fasta,
        input_domains                  = args.input_domains,
        busco_string                   = args.busco_data,
        busco_file                     = args.busco_data_file,
        compleasm_summary              = args.compleasm_summary,
        gff3_protein_id_attr           = args.gff3_protein_id_attribute,
        te_domains_file                = args.te_input_file,
        suspected_te_domains_file      = args.suspected_te_input_file,
        reference_pld_file             = args.reference_protein_lengths_input_file,
        gene_code_file                 = args.gene_code_input_file,
        gene_code_id                   = gene_code,
        gff3_protein_id_mapper         = args.gff3_protein_id_mapper,
        protein_fasta_id_pattern       = args.protein_fasta_protein_id_mapper,
        domains_pattern                = args.domains_protein_id_mapper,
        isoforms_min_overlap           = isoforms_min_overlap,
        masker_function                = args.masker_function,
        no_domain_cds_masked_cutoff    = no_domain_masked_cutoff,
        suspected_domain_masked_cutoff = suspected_domain_masked_cutoff,
        protein_length_binning         = protein_length_binning,
        busco_auto_run                 = args.busco_auto_run,
        busco_lineage                  = args.busco_lineage,
        busco_threads                  = args.busco_threads,
        verbose                        = args.verbose,
        verbose_output_folder          = args.verbose_output_folder,
        output_gff                     = args.output_gff,
        output_proteins_fasta          = args.output_proteins_fasta,
        fasta_width                    = fasta_width,
        working_dir                    = args.working_dir,
        busco_command                  = args.busco_command_line,
        strict_busco_output            = args.strict_busco_output,
        interpro_command               = args.interpro_command_line,
        fix_busco_counts               = args.fix_busco_counts,
        fix_internal_stops             = args.fix_internal_stops,
        fix_zero_cds                   = args.fix_zero_cds,
        fix_isoform_ties               = args.fix_isoform_ties,
        stable_overlaps                = args.stable_overlaps,
        strict_protein_ids             = args.strict_protein_ids,
        shuffle_seed                   = args.shuffle_seed,
    )

    if args.output is not None:
        with open_text_output(args.output) as fh:
            print_result(result, args.input_gff, fh)
    else:
        print_result(result, args.input_gff)
    log.info("All done, time:%s", java_duration(time.monotonic_ns() - started))


def run(argv=None) -> None:
    """Entry point of the ``abaqs`` command and of ``python -m abaqs``.

    ``main`` with the cyclic garbage collector off for the rest of the
    process. The process ends after ``main``, so collecting the record
    trees that became garbage is work without a use; reference counting
    still frees everything else. ``gc.freeze`` keeps the collection at
    interpreter shutdown from scanning what is left. Code that calls
    ``main`` in a process that goes on should not use this function.

    An ``ErrorExitException`` ends the process as upstream does: its
    message on stderr and the exit status 255. ``main`` lets it pass, so
    a caller of ``main`` sees the exception.
    """
    gc.disable()
    try:
        main(argv)
    except ErrorExitException as error:
        # BatchHelper.runCli: the message alone on stderr, then
        # System.exit(errorCode).
        sys.stdout.flush()
        print(error, file=sys.stderr)
        sys.exit(error.error_code)
    finally:
        gc.freeze()
