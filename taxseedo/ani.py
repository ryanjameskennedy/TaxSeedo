"""Module for calculating ANI"""

import re
import sys
import subprocess
from multiprocessing import Pool
from Bio.SeqIO import parse
import orthoani


class ANI:
    """
    Class to compute Average Nucleotide Identity (ANI) using OrthoANI algorithm.
    """

    def __init__(self, cpus=1):
        """
        Initialize ANI object with the number of CPUs to use for parallel processing.
        """
        self.cpus = max(cpus, 1)
        self.ani_version = self._get_ani_version()

    def _get_ani_version(self):
        """
        Get the version of OrthoANI installed.
        """
        version = None
        try:
            process = subprocess.Popen(
                ["orthoani", "-V"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                encoding="utf-8",
            )
            stdout, _ = process.communicate()
            version_match = re.search(r"\d+\.\d+\.\d+", stdout)
            if version_match:
                version = version_match.group(0)
        except FileNotFoundError:
            print(
                "ERROR: Unable to find OrthoANI executable. Please make sure OrthoANI is installed."
            )
            sys.exit(1)
        except Exception as e:
            print(f"ERROR: Unable to get OrthoANI version: {e}")
            sys.exit(1)
        return version

    def pairwise_ani(self, input_pair):
        """
        Compute pairwise ANI between two genomes.
        """
        query, reference = input_pair[0][0], input_pair[1][0]
        try:
            ani = (
                float(
                    orthoani.orthoani(parse(query, "fasta"), parse(reference, "fasta"))
                )
                * 100
            )
            ani_output = f"{query}\t{reference}\t{ani}"
            return ani_output
        except Exception as e:
            print(f"ERROR: An error occurred while computing ANI: {e}")
            return None

    def run(self, pairwise_list, output_fpath):
        """
        Run ANI computation on a list of pairwise genome files and write results to an output file.
        """
        with Pool(self.cpus) as pool:
            ani_list = pool.map(self.pairwise_ani, pairwise_list)
        ani_output = "\n".join(filter(None, ani_list))
        with open(output_fpath, "w+", encoding="utf-8") as fout:
            fout.write(ani_output)
