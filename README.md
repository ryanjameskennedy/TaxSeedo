# TaxSeedo

[![CI](https://github.com/ryanjameskennedy/TaxSeedo/actions/workflows/ci.yml/badge.svg)](https://github.com/ryanjameskennedy/TaxSeedo/actions/workflows/ci.yml)
[![Documentation](https://readthedocs.org/projects/taxseedo/badge/?version=latest)](https://taxseedo.readthedocs.io)
[![PyPI](https://img.shields.io/pypi/v/taxseedo.svg)](https://pypi.org/project/taxseedo/)
[![License: GPL v3+](https://img.shields.io/badge/License-GPLv3%2B-blue.svg)](LICENSE)

TaxSeedo classifies bacterial and fungal genomes, assemblies and sequencing reads to
genus, species or strain level. Instead of indexing every k-mer of every reference genome, it
keeps one short marker per gene: the 24 nucleotides that follow each annotated start codon
(a 27 bp *seed* including the `ATG`). Only seeds that occur in a single taxon are kept, so a
query is classified by counting how many of each taxon's unique seeds it contains.

The reference database, [TaxSeedoDB](https://doi.org/10.5281/zenodo.25284719), is built from
the coding sequences of NCBI assemblies: type strains for bacteria (from RefSeq, or from GenBank
for species RefSeq lacks) and all annotated GenBank assemblies for fungi.

## Installation

TaxSeedo needs Python 3.10 or newer, up to 1.5 GB of memory and about 15 GB of free disk to
download the database
([requirements](https://taxseedo.readthedocs.io/en/latest/installation.html#requirements)).

```bash
pip install taxseedo
```

`taxseedo ani` also needs [BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html).
A conda environment with everything:

```bash
conda env create -f environment.yml
conda activate taxseedo
```

Or use the container image:

```bash
docker run --rm -v /path/to/TaxSeedoDB:/db -v "$PWD":/data ghcr.io/ryanjameskennedy/taxseedo \
    taxseedo classify -i genome.fasta -o results.csv
```

## Database

Download TaxSeedoDB 2026.12 from [Zenodo](https://doi.org/10.5281/zenodo.25284719). The archive
is 3.5 GB, unpacks to 11 GB and includes the search index:

```bash
curl -LO https://zenodo.org/records/25284719/files/taxseedodb-2026.12.tar.gz
mkdir taxseedodb-2026.12
tar -xzf taxseedodb-2026.12.tar.gz -C taxseedodb-2026.12
export TAXSEEDO_DB=$PWD/taxseedodb-2026.12
```

[Database](https://taxseedo.readthedocs.io/en/latest/database.html) describes how to check the
download and how to use a database you built yourself.

## Quick start

```bash
# Species-level classification of an assembly (bacteria by default)
taxseedo classify -i genome.fasta -o results.csv

# Paired-end reads, genus level, fungal database
taxseedo classify -i sample_R1.fastq.gz sample_R2.fastq.gz --genus --fungi -o results.csv

# Every file in a directory, one result per file, both kingdoms
taxseedo classify --input_dir genomes/ --output_dir results/ --all_kingdoms

# Classify each contig of an assembly separately
taxseedo classify -i assembly.fasta -o contigs.csv --contig --min_count 10
```

Each run writes a CSV of taxa with at least `--min_count` of their unique seeds found, with
an estimated ANI at species level, and a donut chart of the hits. A sample whose closest
species falls below `--min_ani` (88 % by default) is reported as unresolved at species
level, which usually means its species is not in the database.

A species call means "this species, or a close relative that is not in the database"
([why](https://taxseedo.readthedocs.io/en/latest/output.html#what-a-species-call-means)).
See the [documentation](https://taxseedo.readthedocs.io) for the output format, how the method
works and its limitations, and the ANI/dDDH comparison workflow (`taxseedo ani`, `merge` and
`visualise`).

| Command     | Purpose                                                          |
| ----------- | ---------------------------------------------------------------- |
| `classify`  | Classify genomes, assemblies or reads                            |
| `index`     | Build the compact seed index (downloaded databases include it)   |
| `ani`       | Pairwise OrthoANI between genomes                                |
| `merge`     | Combine ANI with GGDC digital DNA-DNA hybridisation results      |
| `visualise` | Plot ANI against dDDH with species boundaries                    |

## Citation

See [CITATION.cff](CITATION.cff). If you use TaxSeedoDB, also cite the database version you
used, for example TaxSeedoDB 2026.12
([doi:10.5281/zenodo.25284719](https://doi.org/10.5281/zenodo.25284719)).

## License

TaxSeedo is released under the [GNU General Public License v3.0](LICENSE) or (at your option)
any later version.
