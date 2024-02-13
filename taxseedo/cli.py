"""Module for command line interface"""

import argparse
from contextlib import contextmanager


@contextmanager
def subparser(parser, name, desc):
    """Subparser function"""
    yield parser.add_parser(
        name,
        conflict_handler="resolve",
        help=desc,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )


@contextmanager
def mutex_group(parser, required):
    """Mutually exclussive group"""
    group = parser.add_argument_group(
        f'mutually exclusive {"required" if required else "optional"} arguments'
    )
    yield group.add_mutually_exclusive_group(required=required)


@contextmanager
def arg_group(parser, name):
    """Argument group"""
    yield parser.add_argument_group(name)


def __input_file(group, required, help):
    group.add_argument("-i", "--input_file", required=required, nargs="+", help=help)


def __input_dir(group, required, help):
    group.add_argument("--input_dir", help=help)


def __batchfile(group):
    group.add_argument(
        "--batchfile",
        help="path to file containing genome file paths (tab-separated file for paired-end data)",
    )


def __query_file(group):
    group.add_argument(
        "-q", "--query_file", nargs="+", help="single query genome file path for ANI"
    )


def __reference_file(group):
    group.add_argument(
        "-r",
        "--reference_file",
        nargs="+",
        help="single reference genome file path for ANI",
    )


def __query_list(group):
    group.add_argument(
        "-ql",
        "--query_list",
        help="path to file containing query genome file path(s) for pairwise ANI",
    )


def __reference_list(group):
    group.add_argument(
        "-rl",
        "--reference_list",
        help="path to file containing reference genome file path(s) for pairwise ANI",
    )


def __genome_dir(group, required):
    group.add_argument(
        "--genome_dir",
        required=required,
        help="path to directory containing genome files used for pairwise ANI and dDDH analysis",
    )


def __output_file(group, required, help):
    group.add_argument("-o", "--output_file", required=required, type=str, help=help)


def __output_dir(group, required):
    group.add_argument(
        "--output_dir", required=required, type=str, help="directory to output files"
    )


def __archaea(group):
    group.add_argument(
        "-a",
        "--archaea",
        dest="kingdom",
        action="store_const",
        const=["archaea"],
        help="process archaeal query",
    )


def __bacteria(group):
    group.add_argument(
        "-b",
        "--bacteria",
        dest="kingdom",
        action="store_const",
        const=["bacteria"],
        help="process bacterial query (default: bacteria)",
    )


def __fungi(group):
    group.add_argument(
        "-f",
        "--fungi",
        dest="kingdom",
        action="store_const",
        const=["fungi"],
        help="process fungal query",
    )


def __all_kingdoms(group):
    group.add_argument(
        "--all_kingdoms",
        dest="kingdom",
        action="store_const",
        const=["bacteria", "fungi"],
        help="process query using all (super) kingdom (Archaea, Bacteria and Fungi) databases",
    )


def __strain(group):
    group.add_argument(
        "-st",
        "--strain",
        dest="rank",
        action="store_const",
        const="strain",
        help="search strain-level seed database",
    )


def __species(group):
    group.add_argument(
        "-sp",
        "--species",
        dest="rank",
        action="store_const",
        const="species",
        help="search species-level seed database (default: species)",
    )


def __genus(group):
    group.add_argument(
        "-g",
        "--genus",
        dest="rank",
        action="store_const",
        const="genus",
        help="search genus-level seed database",
    )


def __fasta(group):
    group.add_argument(
        "-fa",
        "--fasta",
        dest="format",
        action="store_const",
        const=["fasta"],
        help="fasta input file format (default: fasta and fastq)",
    )


def __fastq(group):
    group.add_argument(
        "-fq",
        "--fastq",
        dest="format",
        action="store_const",
        const=["fastq"],
        help="fastq input file format (default: fasta and fastq)",
    )


def __contig(group):
    group.add_argument(
        "--contig",
        dest="contig",
        action="store_true",
        help="partial assembly contig analysis",
    )


def __metagenomic(group):
    group.add_argument(
        "--metagenomic",
        dest="metagenomic",
        action="store_true",
        help="metagenomic analysis",
    )


def __predict(group):
    group.add_argument(
        "--predict",
        dest="predict",
        action="store_true",
        help="predict confidence of TaxSeedo top hit using machine learning model",
    )


def __prefix(group):
    group.add_argument(
        "--prefix",
        type=str,
        default="taxseedo_results_",
        help="prefix for all output files",
    )


def __suffix(group):
    group.add_argument(
        "--suffix",
        type=str,
        default="output",
        help="suffix for ANI output files ({output_dir}/ani_results_{suffix}.tsv)",
    )


def __cpus(group):
    group.add_argument(
        "-c", "--cpus", type=int, default=1, help="number of CPUs to use"
    )


def __help(group):
    group.add_argument("-h", "--help", action="help", help="show help message")


def get_main_parser():
    """Get main parser"""
    main_parser = argparse.ArgumentParser(prog="taxseedo", conflict_handler="resolve")
    sub_parsers = main_parser.add_subparsers(help="--", dest="subparser_name")
    with subparser(
        sub_parsers,
        "classify",
        "Classify genomes by through unique 27-mer seed markers",
    ) as parser:
        with mutex_group(parser, required=True) as group:
            __batchfile(group)
            __input_dir(
                group,
                required=False,
                help="path to directory containing genomic/metagenomic files in fasta/fastq format",
            )
            __input_file(
                group,
                required=False,
                help="path to genomic/metagenomic file(s) in fasta/fastq format (paired-end read files separated by a space)",
            )
        with mutex_group(parser, required=True) as group:
            __output_dir(group, required=False)
            __output_file(
                group,
                required=False,
                help="path to taxseedo classification output file",
            )
        with mutex_group(parser, required=False) as group:
            __archaea(group)
            __bacteria(group)
            __fungi(group)
            __all_kingdoms(group)
        with mutex_group(parser, required=False) as group:
            __genus(group)
            __species(group)
            __strain(group)
        with mutex_group(parser, required=False) as group:
            __fasta(group)
            __fastq(group)
        with arg_group(parser, "optional arguments") as group:
            __metagenomic(group)
            __contig(group)
            __predict(group)
            __prefix(group)
            __help(group)

    with subparser(
        sub_parsers, "ani", "Perform pairwise OrthoANI on genomes"
    ) as parser:
        with mutex_group(parser, required=True) as group:
            __query_file(group)
            __query_list(group)
        with mutex_group(parser, required=True) as group:
            __reference_file(group)
            __reference_list(group)
        with arg_group(parser, "required named arguments") as group:
            __output_dir(group, required=True)
        with arg_group(parser, "optional arguments") as group:
            __suffix(group)
            __cpus(group)
            __help(group)

    with subparser(
        sub_parsers,
        "merge",
        "Merges all GGDC output csv files and add ANI scores to respective pairwise comparison",
    ) as parser:
        with arg_group(parser, "required named arguments") as group:
            __genome_dir(group, required=True)
            __input_dir(
                group,
                required=True,
                help="path to directory containing ANI and dDDH result files",
            )
            __output_file(group, required=True, help="path to output csv file")
        with arg_group(parser, "optional arguments") as group:
            __help(group)

    with subparser(
        sub_parsers, "visualise", "Visualise pairwise distances of input genomes"
    ) as parser:
        with arg_group(parser, "required named arguments") as group:
            __input_file(
                group,
                required=True,
                help="path to csv file containing output from TaxSeedo merge",
            )
            __output_file(
                group,
                required=True,
                help="path to visualisation figure of ANI and dDDNA (.png)",
            )
        with arg_group(parser, "optional arguments") as group:
            __help(group)

    return main_parser
