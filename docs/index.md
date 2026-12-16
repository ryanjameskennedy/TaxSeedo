# TaxSeedo

TaxSeedo classifies bacterial and fungal genomes, assemblies and sequencing reads to genus,
species or strain level by counting *seeds*: the 24 nucleotides that follow a gene's `ATG`
start codon, kept only when they occur in a single taxon of the reference database.

Because it stores one marker per reference gene rather than every k-mer of every genome, the
index is small (about 12 bytes per seed) and classification of an assembly takes seconds on a
laptop.

```bash
pip install taxseedo
curl -LO https://zenodo.org/records/25284719/files/taxseedodb-2026.12.tar.gz
mkdir taxseedodb-2026.12 && tar -xzf taxseedodb-2026.12.tar.gz -C taxseedodb-2026.12
export TAXSEEDO_DB=$PWD/taxseedodb-2026.12
taxseedo classify -i genome.fasta -o results.csv
```

```{toctree}
:maxdepth: 2
:caption: User guide

installation
database
usage
output
method
```

```{toctree}
:maxdepth: 1
:caption: Reference

cli
api
changelog
contributing
```
