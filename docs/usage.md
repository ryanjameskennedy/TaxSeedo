# Usage

All commands are subcommands of `taxseedo`. Add `--help` to any of them for the full list of
options, or see the [command line reference](cli.md).

## Classifying sequences

### One genome or assembly

```bash
taxseedo classify -i genome.fasta -o results/genome.csv
```

This writes `results/genome.csv` and a donut chart `results/genome.png`. Bacteria and
species level are the defaults; choose others with `--fungi` or `--all_kingdoms` and
`--genus` or `--strain`.

FASTA and FASTQ are detected automatically, and files may be gzip-compressed. Use
`--fasta` or `--fastq` to force a format.

### Reads

Give one file for single-end reads or two for a pair. Both files of a pair are classified
together as one sample:

```bash
taxseedo classify -i S1_R1.fastq.gz S1_R2.fastq.gz -o results/S1.csv
```

Each seed is counted once however many reads contain it, so `Count` for a read set is close
to that of the assembled genome once depth reaches a few fold; `Seed hits` keeps the total.
At very low depth (below about 0.5×) fewer seeds are seen and `--min_count` may need
lowering.

### Many samples

Classify every FASTA/FASTQ file in a directory (one sample per file):

```bash
taxseedo classify --input_dir genomes/ --output_dir results/
```

or list samples in a batch file, one path per line, or two tab-separated paths for paired
reads. Blank lines and lines starting with `#` are ignored:

```text
# samples.tsv
genomes/isolate1.fasta
reads/S2_R1.fastq.gz	reads/S2_R2.fastq.gz
```

```bash
taxseedo classify --batchfile samples.tsv --output_dir results/
```

With `--output_dir`, outputs are named `<prefix><sample>.csv`; the prefix defaults to
`taxseedo_results_` and can be changed with `--prefix`.

### Contigs

`--contig` classifies every sequence of the input separately and adds a
`Sequence description` column to the CSV. A contig holds far fewer genes than a genome, so
lower `--min_count`. A contig carries only part of a genome, so no ANI is estimated and
`--min_ani` does not apply:

```bash
taxseedo classify -i assembly.fasta -o contigs.csv --contig --min_count 10
```

A donut chart is drawn for each contig with hits (`contigs_<contig id>.png`); use
`--no_plot` to skip them.

### Mixed samples

`--metagenomic` adds a bubble plot of every reported taxon (`<output>_bubble_plot.png`).
TaxSeedo does not estimate abundances; counts reflect how many unique gene starts of each
taxon were seen.

### Confidence of the top hit

`--predict` (experimental) adds the model's probability that the top hit is correct to the
donut chart and the log. It needs `pip install "taxseedo[predict]"` and a model in the
database, see [the confidence model](database.md#the-confidence-model). The model was
trained on counts that included repeated seeds; for assemblies these hardly differ from
the distinct counts TaxSeedo now reports, but for reads its probabilities are less reliable.
The estimated ANI is usually the better guide.

## Comparing genomes with ANI and dDDH

To check a classification against its closest relatives, compare the query with reference
genomes by average nucleotide identity (ANI) and digital DNA-DNA hybridisation (dDDH):

1. Collect the query and some reference genomes in one directory, for example four genomes
   of the top hit's species, three of other species in the same genus and two from another
   genus. NCBI assemblies must keep their `GCA_`/`GCF_` accession in the file name; their
   species is read from the first FASTA header.

2. Calculate pairwise OrthoANI (needs BLAST+):

   ```bash
   ls genomes/*.fna > genomes.txt
   taxseedo ani -ql genomes.txt -rl genomes.txt --output_dir results/ --cpus 8
   ```

3. Calculate pairwise dDDH with the [GGDC](https://ggdc.dsmz.de/) web service, for example
   with [ggdc-robot](https://github.com/andrewfrank/ggdc-robot), and save the
   `ggdc_results_*.csv` files in `results/`.

4. Merge the results. Pairs of NCBI assemblies whose species labels contradict their
   ANI/dDDH (above 96 % ANI or 70 % dDDH but different species, or below both but the same
   species) are dropped with a warning:

   ```bash
   taxseedo merge --genome_dir genomes/ --input_dir results/ -o merged.csv
   ```

5. Plot ANI against dDDH with the species boundaries:

   ```bash
   taxseedo visualise -i merged.csv -o distances.png
   ```
