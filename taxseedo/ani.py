import re
import sys
import orthoani
import subprocess
from Bio.SeqIO import parse
from multiprocessing import Pool

class ANI(object):
    def __init__(self, cpus=1):
        self.cpus = max(cpus, 1)
        self.ani_version = self._get_ani_version()
    
    def _get_ani_version(self):
        version = None
        try:
            process = subprocess.Popen(['orthoani', '-V'], stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding='utf-8')
            stdout, stderr = process.communicate()
            version = re.search(r'\d.\d.\d', stdout).group(0)
        except:
            print("ERROR: Unable to get OrthoANI version. Please make sure OrthoANI is installed.")
            sys.exit(1)
        return version

    def pairwise_ani(self, input_pair):
        query, reference = input_pair[0][0], input_pair[1][0]
        #query_genome = parse(query, "fasta")
        #reference_genome = parse(reference, "fasta")
        ani = float(orthoani.orthoani(parse(query, "fasta"), parse(reference, "fasta")))*100
        ani_output = f"{query}\t{reference}\t{ani}"
        return ani_output

    def run(self, pairwise_list, output_fpath):
        with Pool(self.cpus) as pool:
            ani_list = pool.map(self.pairwise_ani, pairwise_list) #Execute the task in parallel producing a list of dictionaries containing
        ani_output = '\n'.join(map(str, ani_list)) 
        with open(output_fpath, 'w+') as fout:
            fout.write(ani_output)