"""Command line interface."""

from __future__ import annotations

import argparse
import logging
import re
from pathlib import Path

from taxseedo import __version__

LOG = logging.getLogger("taxseedo")

DESCRIPTION = """\
TaxSeedo classifies bacterial and fungal genomes, assemblies and reads by
counting taxon-unique 27 bp seeds (ATG + 24 nt) from the TaxSeedoDB database.
"""


def _add_db(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--db",
        metavar="PATH",
        help="TaxSeedoDB directory (default: $TAXSEEDO_DB or $TAXSEEDODB_DATA_PATH)",
    )


def _add_help(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        default=argparse.SUPPRESS,
        help="print debug messages",
    )
    parser.add_argument("-h", "--help", action="help", help="show this help message and exit")


def _subparser(subparsers, name: str, help_text: str) -> argparse.ArgumentParser:
    return subparsers.add_parser(
        name,
        help=help_text,
        description=help_text,
        add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )


def _classify_parser(subparsers) -> None:
    parser = _subparser(subparsers, "classify", "Classify genomes, assemblies or reads")
    inputs = parser.add_argument_group("input (one required)").add_mutually_exclusive_group(
        required=True
    )
    inputs.add_argument(
        "-i",
        "--input_file",
        nargs="+",
        metavar="FILE",
        help="FASTA/FASTQ file (gzip allowed), or two paired-end read files",
    )
    inputs.add_argument("--input_dir", metavar="DIR", help="classify every FASTA/FASTQ file in DIR")
    inputs.add_argument(
        "--batchfile",
        metavar="FILE",
        help="file with one path, or two tab-separated read paths, per line",
    )
    outputs = parser.add_argument_group("output (one required)").add_mutually_exclusive_group(
        required=True
    )
    outputs.add_argument("-o", "--output_file", metavar="FILE", help="CSV output path")
    outputs.add_argument("--output_dir", metavar="DIR", help="directory for per-sample outputs")

    kingdom = parser.add_argument_group("kingdom").add_mutually_exclusive_group()
    kingdom.set_defaults(kingdom=["bacteria"])
    kingdom.add_argument(
        "-b",
        "--bacteria",
        dest="kingdom",
        action="store_const",
        const=["bacteria"],
        help="search bacterial seeds (default)",
    )
    kingdom.add_argument(
        "-f",
        "--fungi",
        dest="kingdom",
        action="store_const",
        const=["fungi"],
        help="search fungal seeds",
    )
    kingdom.add_argument(
        "--all_kingdoms",
        dest="kingdom",
        action="store_const",
        const=["bacteria", "fungi"],
        help="search bacterial and fungal seeds",
    )

    rank = parser.add_argument_group("rank").add_mutually_exclusive_group()
    rank.set_defaults(rank="species")
    for flags, value, extra in (
        (("-g", "--genus"), "genus", ""),
        (("-sp", "--species"), "species", " (default)"),
        (("-st", "--strain"), "strain", ""),
    ):
        rank.add_argument(
            *flags,
            dest="rank",
            action="store_const",
            const=value,
            help=f"classify to {value} level{extra}",
        )

    file_format = parser.add_argument_group("input format").add_mutually_exclusive_group()
    file_format.add_argument(
        "-fa",
        "--fasta",
        dest="format",
        action="store_const",
        const="fasta",
        help="force FASTA (default: detected from the file)",
    )
    file_format.add_argument(
        "-fq",
        "--fastq",
        dest="format",
        action="store_const",
        const="fastq",
        help="force FASTQ (default: detected from the file)",
    )

    options = parser.add_argument_group("options")
    _add_db(options)
    options.add_argument(
        "--contig", action="store_true", help="classify each sequence (contig) separately"
    )
    options.add_argument(
        "--metagenomic", action="store_true", help="also draw a bubble plot of all hits"
    )
    options.add_argument(
        "--predict",
        action="store_true",
        help="estimate the probability the top hit is correct (experimental; needs scikit-learn)",
    )
    options.add_argument(
        "--min_count",
        type=int,
        default=50,
        metavar="N",
        help="report taxa with at least N of their unique seeds found (default: %(default)s)",
    )
    options.add_argument(
        "--min_ani",
        type=float,
        default=88.0,
        metavar="PCT",
        help=(
            "at species and strain level, report only taxa whose estimated ANI to the query "
            "is at least PCT; 0 reports all, and --contig ignores it (default: %(default)s)"
        ),
    )
    options.add_argument(
        "--prefix",
        default="taxseedo_results_",
        help=(
            "with --output_dir, name outputs PREFIX<sample>.csv "
            "(default: taxseedo_results_<sample>.csv)"
        ),
    )
    options.add_argument("--no_plot", action="store_true", help="only write the CSV")
    _add_help(options)


def _index_parser(subparsers) -> None:
    parser = _subparser(
        subparsers,
        "index",
        "Build the compact seed index used by classify (run once after downloading the database)",
    )
    options = parser.add_argument_group("options")
    _add_db(options)
    options.add_argument(
        "--kingdom",
        nargs="+",
        choices=["bacteria", "fungi"],
        help="kingdoms to index (default: all present)",
    )
    options.add_argument(
        "--rank",
        nargs="+",
        choices=["genus", "species", "strain"],
        help="ranks to index (default: all present)",
    )
    _add_help(options)


def _ani_parser(subparsers) -> None:
    parser = _subparser(subparsers, "ani", "Pairwise OrthoANI between genomes (needs BLAST+)")
    queries = parser.add_argument_group("queries (one required)").add_mutually_exclusive_group(
        required=True
    )
    queries.add_argument("-q", "--query_file", nargs="+", metavar="FILE", help="query genome(s)")
    queries.add_argument(
        "-ql", "--query_list", metavar="FILE", help="file with one query genome path per line"
    )
    references = parser.add_argument_group(
        "references (one required)"
    ).add_mutually_exclusive_group(required=True)
    references.add_argument(
        "-r", "--reference_file", nargs="+", metavar="FILE", help="reference genome(s)"
    )
    references.add_argument(
        "-rl",
        "--reference_list",
        metavar="FILE",
        help="file with one reference genome path per line",
    )
    options = parser.add_argument_group("options")
    options.add_argument("--output_dir", required=True, metavar="DIR", help="output directory")
    options.add_argument(
        "--suffix",
        default="output",
        help="results go to OUTPUT_DIR/ani_results_SUFFIX.tsv (default: %(default)s)",
    )
    options.add_argument("-c", "--cpus", type=int, default=1, help="CPUs to use (default: 1)")
    _add_help(options)


def _merge_parser(subparsers) -> None:
    parser = _subparser(subparsers, "merge", "Merge ANI results with GGDC dDDH results")
    options = parser.add_argument_group("options")
    options.add_argument(
        "--genome_dir", required=True, metavar="DIR", help="directory of the compared genomes"
    )
    options.add_argument(
        "--input_dir",
        required=True,
        metavar="DIR",
        help="directory containing ani_results_* and ggdc_results_* files",
    )
    options.add_argument("-o", "--output_file", required=True, metavar="FILE", help="output CSV")
    _add_help(options)


def _visualise_parser(subparsers) -> None:
    parser = _subparser(subparsers, "visualise", "Plot ANI against dDDH from `taxseedo merge`")
    options = parser.add_argument_group("options")
    options.add_argument(
        "-i", "--input_file", required=True, metavar="FILE", help="CSV from taxseedo merge"
    )
    options.add_argument(
        "-o", "--output_file", required=True, metavar="FILE", help="figure path (.png/.pdf/.svg)"
    )
    _add_help(options)


def build_parser() -> argparse.ArgumentParser:
    """Build the ``taxseedo`` argument parser."""
    parser = argparse.ArgumentParser(
        prog="taxseedo",
        description=DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("-V", "--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("-v", "--verbose", action="store_true", help="print debug messages")
    subparsers = parser.add_subparsers(dest="command", metavar="<command>", required=True)
    _classify_parser(subparsers)
    _index_parser(subparsers)
    _ani_parser(subparsers)
    _merge_parser(subparsers)
    _visualise_parser(subparsers)
    return parser


def _safe_name(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text.split()[0] if text.split() else text)


def run_classify(args: argparse.Namespace) -> None:
    """Classify each sample and write its CSV and plots."""
    # pylint: disable=import-outside-toplevel
    from taxseedo.classify import Classifier, write_csv
    from taxseedo.database import SeedDatabase
    from taxseedo.samples import collect_samples, output_stems

    if args.min_count < 1:
        raise ValueError("--min_count must be at least 1")
    if not 0 <= args.min_ani <= 100:
        raise ValueError("--min_ani must be between 0 and 100")
    samples = collect_samples(args.input_file, args.input_dir, args.batchfile)
    stems = output_stems(samples, args.output_dir, args.output_file, args.prefix)
    database = SeedDatabase.open(args.db)
    classifier = Classifier(database, args.kingdom, args.rank, args.min_count, args.min_ani)
    model = None
    if args.predict:
        from taxseedo.predict import ConfidenceModel

        model = ConfidenceModel(database.model_dir())
    for sample, stem in zip(samples, stems):
        results = classifier.classify_sample(sample, args.format, per_sequence=args.contig)
        write_csv(results, Path(f"{stem}.csv"), args.rank, per_sequence=args.contig)
        LOG.info("Wrote %s.csv", stem)
        _log_top_hits(results, args.min_count, args.min_ani, args.rank)
        if not args.no_plot:
            _plot(args, results, stem, model)


def _ani_text(hit) -> str:
    return "" if hit.estimated_ani is None else f", estimated ANI {hit.estimated_ani:.1f}%"


def _log_top_hits(results, min_count: int, min_ani: float, rank: str) -> None:
    for result in results:
        label = result.sample + (f" [{result.sequence}]" if result.sequence else "")
        top = result.top_hit
        if top is not None:
            LOG.info(
                "%s: top hit %s (%d unique seeds%s)", label, top.name, top.count, _ani_text(top)
            )
        elif result.below_min_ani:
            closest = result.below_min_ani[0]
            LOG.warning(
                "%s: unresolved at %s level; closest is %s (%d unique seeds%s, below --min_ani "
                "%g). Its %s may be missing from the database; try --%s or confirm with "
                "taxseedo ani.",
                label,
                rank,
                closest.name,
                closest.count,
                _ani_text(closest),
                min_ani,
                rank,
                "species" if rank == "strain" else "genus",
            )
        else:
            LOG.info("%s: no taxon reached %d unique seeds", label, min_count)


def _plot(args: argparse.Namespace, results, stem: Path, model) -> None:
    from taxseedo.plot import bubble_plot, donut_chart  # pylint: disable=import-outside-toplevel

    for result in results:
        if not result.hits:
            continue
        probability = model.probability(result.top_hit) if model else None
        if probability is not None:
            LOG.info("%s: P(top hit correct) = %.3f", result.sample, probability)
        suffix = f"_{_safe_name(result.sequence)}" if result.sequence else ""
        donut_chart(result.hits, Path(f"{stem}{suffix}.png"), args.rank, probability)
    if args.metagenomic:
        hits = [hit for result in results for hit in result.hits]
        if hits:
            bubble_plot(hits, Path(f"{stem}_bubble_plot.png"))


def run_index(args: argparse.Namespace) -> None:
    """Build compact indexes for the requested kingdoms and ranks."""
    from taxseedo.database import SeedDatabase  # pylint: disable=import-outside-toplevel

    database = SeedDatabase.open(args.db)
    targets = [
        (kingdom, rank)
        for kingdom, rank in database.available()
        if (not args.kingdom or kingdom in args.kingdom)
        and (not args.rank or rank in args.rank)
        and database.seed_file(kingdom, rank).is_file()
    ]
    if not targets:
        raise ValueError(f"No matching seed files found in {database.path / 'uniq'}")
    for kingdom, rank in targets:
        index = database.build_index(kingdom, rank)
        LOG.info(
            "Indexed %s %s: %d seeds, %d taxa", kingdom, rank, len(index), len(index.taxon_ids)
        )


def run_ani(args: argparse.Namespace) -> None:
    """Run pairwise OrthoANI."""
    # pylint: disable=import-outside-toplevel
    from taxseedo.ani import read_path_list
    from taxseedo.ani import run_ani as calculate

    queries = (
        [Path(p) for p in args.query_file] if args.query_file else read_path_list(args.query_list)
    )
    references = (
        [Path(p) for p in args.reference_file]
        if args.reference_file
        else read_path_list(args.reference_list)
    )
    output = Path(args.output_dir) / f"ani_results_{args.suffix}.tsv"
    calculate(queries, references, output, max(1, args.cpus))
    LOG.info("Wrote %s", output)


def run_merge(args: argparse.Namespace) -> None:
    """Merge ANI and dDDH results."""
    from taxseedo.merge import merge  # pylint: disable=import-outside-toplevel

    output = Path(args.output_file)
    if output.suffix.lower() != ".csv":
        output = output.with_name(output.name + ".csv")
    table = merge(args.genome_dir, args.input_dir, output)
    LOG.info("Wrote %d pairs to %s", len(table), output)


def run_visualise(args: argparse.Namespace) -> None:
    """Plot merged ANI and dDDH results."""
    from taxseedo.visualise import visualise  # pylint: disable=import-outside-toplevel

    visualise(args.input_file, args.output_file)


COMMANDS = {
    "classify": run_classify,
    "index": run_index,
    "ani": run_ani,
    "merge": run_merge,
    "visualise": run_visualise,
}


def _configure_logging(verbose: bool) -> None:
    if not LOG.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(
            logging.Formatter("%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")
        )
        LOG.addHandler(handler)
    LOG.setLevel(logging.DEBUG if verbose else logging.INFO)


def main(argv: list[str] | None = None) -> int:
    """Entry point for the ``taxseedo`` command."""
    parser = build_parser()
    args = parser.parse_args(argv)
    _configure_logging(args.verbose)
    try:
        COMMANDS[args.command](args)
    except KeyboardInterrupt:
        LOG.error("Interrupted")
        return 130
    except (OSError, ValueError, RuntimeError) as error:
        if args.verbose:
            LOG.exception("Failed")
        else:
            LOG.error("%s", error)
        return 1
    return 0
