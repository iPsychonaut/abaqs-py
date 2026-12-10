"""Command-line interface for ABAQS.

Mirrors the options of org.mycocosm.abaqs.main.ABAQS at upstream commit
cbfe3c3. Short and long option names and defaults are the same.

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

Differences from upstream:
  - Log lines go to stderr (upstream writes them to stdout, mixed with the
    result table when no ``-o`` is given). With ``-v`` the four lines on
    the Java runtime are four lines on the Python interpreter.
  - On a command line error the usage and the message are those of
    argparse, both on stderr. Upstream prints its message on stderr and
    its option table on stdout.
  - ``-h``, ``--help`` and ``--version`` exist only here.
  - Options that upstream does not have: ``--busco-auto-run``,
    ``--busco-lineage``, ``--busco-threads`` (compleasm/BUSCO discovery and
    auto-run, a Python extension, off by default), ``--fix-busco-counts``
    and ``--shuffle-seed``. ``--no-busco-auto-run`` is accepted for old
    command lines and changes nothing.
"""

from __future__ import annotations

import argparse
import gc
import gzip
import logging
import sys
import time

from abaqs import __version__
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


class _Parser(argparse.ArgumentParser):
    """argparse with the exit status of upstream on a command line error."""

    def error(self, message: str):
        self.print_usage(sys.stderr)
        self.exit(COMMAND_LINE_ERROR_STATUS, f'{self.prog}: error: {message}\n')


def _pct(text: str) -> str:
    """Escape ``%`` for argparse help strings."""
    return text.replace('%', '%%')


def _build_parser() -> argparse.ArgumentParser:
    p = _Parser(
        prog='abaqs',
        description='Accuracy-Based Annotation Quality Score (ABAQS), Python port',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument('--version', action='version',
                   version=(f'abaqs-py {__version__} (ABAQS {VERSION}, '
                            f'upstream commit {UPSTREAM_PARITY_COMMIT[:7]})'))

    # ---- Required ----
    p.add_argument('-ig', '--input-gff', required=True, metavar='FILE',
                   help='Input GFF3 or GTF file (plain or .gz). A file name that '
                        'contains ".gtf" is read as GTF.')

    # ---- Inputs ----
    p.add_argument('-is', '--input-scaffolds-fasta', metavar='FILE',
                   help='Assembly FASTA (soft-masked, plain or .gz). May be omitted '
                        'if the GFF3 file has an embedded ##FASTA section.')
    p.add_argument('-ip', '--input-proteins-fasta', metavar='FILE',
                   help='Proteins FASTA (plain or .gz). If omitted, CDS are translated.')
    p.add_argument('-id', '--input-domains', metavar='FILE',
                   help='Domains file (plain or .gz), parsed with --domains-protein-id-mapper.')
    p.add_argument('-icl', '--interpro-command-line', metavar='COMMAND',
                   help='Command line to run InterProScan when no --input-domains is given. '
                        '$[working-dir] is replaced by <working-dir>/interpro.')
    p.add_argument('-ibf', '--busco-data-file', metavar='FILE',
                   help='BUSCO short_summary file, or a compleasm summary.txt '
                        '(detected by file name; compleasm is a Python extension).')
    p.add_argument('-ib', '--busco-data', metavar='STRING',
                   help=_pct("BUSCO summary string, e.g. "
                             "'C:99.3%[S:98.9%,D:0.4%],F:0.3%,M:0.4%,n:758'. "
                             "Values are read as percentages."))
    p.add_argument('-bcl', '--busco-command-line', metavar='COMMAND',
                   help='Command line to run BUSCO on the proteins when no BUSCO data is given. '
                        '$[working-dir] is replaced by <working-dir>/busco.')
    p.add_argument('-ite', '--te-input-file', metavar='FILE',
                   help='Transposable-element Pfam list (bundled list if omitted)')
    p.add_argument('-ise', '--suspected-te-input-file', metavar='FILE',
                   help='Suspected transposable-element Pfam list (bundled list if omitted)')
    p.add_argument('-ilr', '--reference-protein-lengths-input-file', metavar='FILE',
                   help='Reference protein-length distribution (bundled data if omitted)')
    p.add_argument('-igc', '--gene-code-input-file', metavar='FILE',
                   help='NCBI gc.prt genetic-code file (bundled file if omitted)')
    p.add_argument('-wd', '--working-dir', default=None, metavar='DIR',
                   help='Working directory for --busco-command-line and '
                        '--interpro-command-line (default: $TMPDIR if it is set, '
                        'else the current directory)')

    # ---- Outputs ----
    p.add_argument('-o', '--output', metavar='FILE',
                   help='Results file (default: stdout)')
    p.add_argument('-og', '--output-gff', metavar='FILE',
                   help='Write the annotation left after filtering (transposable '
                        'elements and all but the longest isoform removed). GFF3 or '
                        'GTF by file name.')
    p.add_argument('-op', '--output-proteins-fasta', metavar='FILE',
                   help='Write the proteins used for scoring as FASTA')
    p.add_argument('-fw', '--fasta-width', default=DEFAULT_FASTA_WIDTH, metavar='INT',
                   help=f'FASTA line width for written files (default: {DEFAULT_FASTA_WIDTH})')

    # ---- Mappers ----
    p.add_argument('-mg', '--gff3-protein-id-mapper',
                   default=DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER, metavar='SPEC',
                   help=("Protein id of an mRNA record: 'column:attribute:pattern->template' "
                         "with column one of id, seqid, source, attributes. "
                         f"Default '{DEFAULT_GFF3_TO_PROTEIN_ID_MAPPER}' uses the mRNA id. "
                         "A bare attribute name such as 'proteinId' is also accepted "
                         "(Python extension)."))
    p.add_argument('-mp', '--protein-fasta-protein-id-mapper',
                   default=DEFAULT_PROTEIN_FASTA_TO_PROTEIN_ID_MAPPER, metavar='PATTERN',
                   help=_pct("Protein id of a protein FASTA record, 'regex->template' "
                             f"(default: {DEFAULT_PROTEIN_FASTA_TO_PROTEIN_ID_MAPPER})"))
    p.add_argument('-md', '--domains-protein-id-mapper', metavar='PATTERN',
                   help=_pct("Regex with named groups 'id' and 'domain' for the domains "
                             f"file (default, case-insensitive: {DEFAULT_DOMAINS_MAPPER})"))

    # ---- Numeric tuning ----
    p.add_argument('-g', '--gene-code', default=DEFAULT_GENE_CODE_ID, metavar='INT',
                   help=f'NCBI genetic code id (default: {DEFAULT_GENE_CODE_ID})')
    p.add_argument('-io', '--isoforms-min-overlap',
                   default=DEFAULT_ISOFORMS_MIN_OVERLAP, metavar='FLOAT',
                   help=f'Minimum CDS-span overlap to call isoforms (default: {DEFAULT_ISOFORMS_MIN_OVERLAP})')
    p.add_argument('-mf', '--masker-function', default=DEFAULT_MASKER_FUNCTION, metavar='NAME',
                   help='How masked bases are marked: TO_LOWER_CASE, TO_N or TO_DOT, also '
                        f'in lower case (default: {DEFAULT_MASKER_FUNCTION}). '
                        'As in upstream, TO_DOT behaves like TO_N.')
    p.add_argument('-ndc', '--no-domain-masked-cutoff',
                   default=DEFAULT_NO_DOMAINS_CDS_MASKED_CUTOFF, metavar='FLOAT',
                   help='Masked-CDS cutoff for models without domains '
                        f'(default: {DEFAULT_NO_DOMAINS_CDS_MASKED_CUTOFF}; NaN: every such model is a TE)')
    p.add_argument('-sdc', '--suspected-domain-masked-cutoff',
                   default=DEFAULT_SUSPECTED_DOMAINS_MASKED_CUTOFF, metavar='FLOAT',
                   help='Masked-CDS cutoff for models with only suspected TE domains '
                        f'(default: {DEFAULT_SUSPECTED_DOMAINS_MASKED_CUTOFF}; NaN: always TE)')
    p.add_argument('-plb', '--protein-length-binning',
                   default=DEFAULT_PROTEIN_LENGTH_BINNING, metavar='INT',
                   help=f'Protein length bin size (default: {DEFAULT_PROTEIN_LENGTH_BINNING})')

    # ---- Verbosity ----
    p.add_argument('-v', '--verbose', action='store_true',
                   help='Log per-model decisions; without -vo also print the '
                        'intermediate tables to stdout')
    p.add_argument('-vo', '--verbose-output-folder', metavar='DIR',
                   help='Write bins.tsv and computations.tsv (of the last pass) to this folder')

    # ---- Python extensions (not in upstream) ----
    ext = p.add_argument_group('Python extensions (not in upstream ABAQS)')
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
    ext.add_argument('--shuffle-seed', type=int, metavar='INT',
                     help='Shuffle the feature order of the isoform overlap mapping with '
                          'this seed. Diagnostic: results that change with the seed depend '
                          'on an order that upstream leaves undefined.')

    return p


def main(argv=None) -> None:
    parser = _build_parser()
    args = parser.parse_args(argv)

    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(JavaLogFormatter())
    logging.basicConfig(level=logging.INFO, handlers=[handler])

    # Upstream converts option values after parsing, in this order
    # (ABAQS.runBatch). A value that does not convert ends the program
    # with an exception and the status 1, not as a command line error.
    fasta_width = int(args.fasta_width)
    gene_code = int(args.gene_code)
    isoforms_min_overlap = float(args.isoforms_min_overlap)
    _resolve_masker(args.masker_function)
    no_domain_masked_cutoff = float(args.no_domain_masked_cutoff)
    suspected_domain_masked_cutoff = float(args.suspected_domain_masked_cutoff)
    protein_length_binning = int(args.protein_length_binning)

    started = time.monotonic_ns()
    result = compute_abaqs(
        input_gff3                     = args.input_gff,
        input_scaffolds_fasta          = args.input_scaffolds_fasta,
        input_proteins_fasta           = args.input_proteins_fasta,
        input_domains                  = args.input_domains,
        busco_string                   = args.busco_data,
        busco_file                     = args.busco_data_file,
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
        interpro_command               = args.interpro_command_line,
        fix_busco_counts               = args.fix_busco_counts,
        fix_internal_stops             = args.fix_internal_stops,
        fix_zero_cds                   = args.fix_zero_cds,
        fix_isoform_ties               = args.fix_isoform_ties,
        shuffle_seed                   = args.shuffle_seed,
    )

    if args.output:
        opener = gzip.open if args.output.lower().endswith('.gz') else open
        with opener(args.output, 'wt', encoding='utf-8', newline='\n') as fh:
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
