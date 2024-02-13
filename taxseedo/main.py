"""Module for main.py"""

import os
import sys
import itertools

from taxseedo.classify import Classify
from taxseedo.ani import ANI
from taxseedo.merge import Merge
from taxseedo.visualise import Visualise

class OptionsParser:
    """Class for options/arguments parser"""
    def __init__(self, version):
        self.version = version
        self._check_python()

    def _check_python(self):
        if sys.version_info.major < 3:
            print('Python 2 is no longer supported.')
            sys.exit(1)

    def _verify_args(self, options):
        if not options.rank:
            print('No rank requested, using default (species). Specifiy using --genus or --species or --strain.')
            options.rank = 'species'
        if not options.kingdom:
            print('No kingdom requested, using default (bacteria). Specifiy using --bacteria or --fungi.')
            options.kingdom = ['bacteria']
        if not options.format:
            print('No file format requested, TaxSeedo will try both fasta and fastq.')
            options.format = ['fasta', 'fastq']

    def _traverse_input_dir(self, input_dir):
        return [[os.path.join(input_dir, filename)] for filename in os.listdir(input_dir)]

    def _iterate_basic_input(self, query_fpaths):
        valid_inputs = []
        for query_fpath in query_fpaths:
            if os.path.isfile(query_fpath):
                valid_inputs.append(query_fpath)
            else:
                print(f'ERROR: The genome file path {query_fpath} is invalid. Please enter a valid file path.')
        if len(valid_inputs) == 0:
            print('ERROR: No valid genomes/reads were provided.')
            sys.exit(1)
        return [valid_inputs]

    def _read_batchfile(self, batchfile):
        valid_inputs = []
        with open(batchfile, "rb", encoding="utf-8") as fin:
            for line_num, line in enumerate(fin):
                line_split = line.rstrip().split("\t")
                if len(line_split) == 1:
                    genome_fpath = line_split[0]
                    if os.path.isfile(genome_fpath):
                        valid_inputs.append(line_split)
                    else:
                        print(f'ERROR: The genome file path {genome_fpath} (line: {int(line_num)+1}) is invalid and was excluded from the analysis')
                elif len(line_split) == 2:
                    paired_reads = []
                    for read_fpath in line_split:
                        if os.path.isfile(read_fpath):
                            paired_reads.append(read_fpath)
                        else:
                            print(f'ERROR: The read file path {read_fpath} (line: {int(line_num)+1}) is invalid and was excluded from the analysis')
                    if len(paired_reads) > 0:
                        valid_inputs.append(paired_reads)
                else:
                    print('ERROR: The the batch file should only contain one or two filepaths separated by a tab per line. Please check the input tsv batch file.')
                    sys.exit(1)
        return valid_inputs

    def _input_to_process(self, **kwargs):
        input_files, valid_inputs = {}, []
        for input_type in kwargs:
            input_dir, batchfile, query_fpath = kwargs[input_type]
            if input_dir:
                valid_inputs = self._traverse_input_dir(input_dir)
            elif batchfile:
                valid_inputs = self._read_batchfile(batchfile)
            elif query_fpath:
                valid_inputs = self._iterate_basic_input(query_fpath)
            if len(valid_inputs) == 0:
                if input_dir:
                    print(f'ERROR: No genomes found in directory: {input_dir}')
                else:
                    print(f'ERROR: No genomes/reads found in batch file: {batchfile}')
                sys.exit(1)
            input_files[input_type] = valid_inputs

        return input_files

    def _get_output_fpaths(self, input_files, output_dir, output_file, prefix):
        output_fpaths = []
        if output_dir:
            output_dir = os.path.expanduser(output_dir)
            output_fpaths = [os.path.join(output_dir, prefix + os.path.basename(os.path.splitext(input_fpath)[0])) for query in input_files for input_fpath in query]
        elif output_file:
            if len(input_files) > 1:
                print(f'ERROR: You have input {len(input_files)} input_files and provided an outfile instead of an out directory. Use --outdir instead.')
                sys.exit(1)
            output_fpaths = [os.path.splitext(output_file)[0]]
        return output_fpaths

    def classify(self, options):
        """Call classify function"""
        self._verify_args(options) #check user has put in correct arguments
        input_files = self._input_to_process(query=[options.input_dir, options.batchfile, options.input_file])
        output_fpaths = self._get_output_fpaths(input_files["query"], options.output_dir, options.output_file, options.prefix)
        classify = Classify() #add multiprocessing
        classify.run(input_files["query"], options.format, options.contig, options.kingdom, options.rank, options.metagenomic, options.predict, output_fpaths)

    def ani(self, options):
        """Call ANI function"""
        input_files = self._input_to_process(query=[None, options.query_list, options.query_file], reference=[None, options.reference_list, options.reference_file])
        pairwise_list = list(itertools.product(input_files["query"], input_files["reference"]))
        output_fpath = os.path.join(options.output_dir, "ani_results_" + options.suffix + ".tsv")
        ani = ANI(options.cpus)
        ani.run(pairwise_list, output_fpath)

    def merge(self, options):
        """Call merge function"""
        output_fpath = os.path.splitext(options.output_file)[0]
        merge = Merge()
        merge.run(options.genome_dir, options.input_dir, output_fpath)

    def visualise(self, options):
        """Call visualise function"""
        output_fpath = os.path.splitext(options.output_file)[0]
        visualise = Visualise()
        visualise.run(options.input_file[0], output_fpath)

    def parse_options(self, options):
        """Parse subparser options"""
        if options.subparser_name == 'classify':
            self.classify(options)

        elif options.subparser_name == 'ani':
            self.ani(options)

        elif options.subparser_name == 'merge':
            self.merge(options)

        elif options.subparser_name == 'visualise':
            self.visualise(options)
