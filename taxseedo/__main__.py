"""Module for __main__"""

import sys

from taxseedo import __author__, __copyright__, __version__
from taxseedo.cli import get_main_parser
from taxseedo.main import OptionsParser
from taxseedo.tools import get_latest_version


def print_help():
    """Print help output"""
    print(
        f"""

                    ...::: TaxSeedo v{__version__} :::...
Author(s): {__author__}

Description:
    This software identifies sequences (fasta or fastq format) based 
    on TaxSeedo's unique seeds database, either on a genus, species 
    or strain level, as well as on a bacterial or fungal level. 
    The seed hits are deposited in a user-specified folder (for 
    batchfile or input directory) or file path as a CSV file
    and as a pie chart.

Usage: taxseedo <method> <options> 

Information:
    -V, --version       Display the version of TaxSeedo and exit.
    -h,  --help         Print help.

Methods:
    classify            Determine the taxonomical classifcation of the genome or raw sequence data.
    ani                 Calculate the average nucleotide identity between two sequences or a matrix of sequences.
    dddh                Calculate the digital DNA-DNA hybridisation between two sequences or a matrix of sequences.
    merge               Merge the ANI results and dDDH results into one output.
    visualise           Visualise the ANI and dDDH results of the sample.
    
"""
    )


def main():
    """Main function for initiating software"""
    args = None
    if len(sys.argv) == 1:
        print_help()
        sys.exit(0)
    elif sys.argv[1] in {"-V", "--version"}:
        print(f"TaxSeedo version {__version__} {__copyright__} {__author__}")
        latest_ver = get_latest_version()
        if latest_ver and latest_ver != __version__:
            print(
                f"Note: There is a newer version of TaxSeedo available: v{latest_ver}"
            )
        sys.exit(0)
    elif sys.argv[1] in {"-h", "--h", "-help", "--help"}:
        print_help()
        sys.exit(0)
    else:
        args = get_main_parser().parse_args()
        ts_parser = OptionsParser(__version__)
        ts_parser.parse_options(args)
    try:
        print("Done")
    except SystemExit:
        print("Controlled exit resulting from early termination.")
        sys.exit(1)
    except KeyboardInterrupt:
        print("Controlled exit resulting from interrupt signal.")
        sys.exit(1)
    except Exception as e:
        error_message = "Uncontrolled exit resulting from an unexpected error.\n\n"
        error_message += "-" * 80 + "\n"
        error_message += f"EXCEPTION: {type(e).__name__}\n"
        error_message += f"MESSAGE: {e}\n"
        error_message += "-" * 80 + "\n\n"
        print(error_message)
        sys.exit(1)


if __name__ == "__main__":
    main()
