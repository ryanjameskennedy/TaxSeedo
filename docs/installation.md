# Installation

## Requirements

- **Python** 3.10 or newer, on Linux or macOS. Elsewhere, use the [Docker image](#docker).
- **Disk:** about 15 GB free while you download and unpack
  [TaxSeedoDB 2026.12](database.md#downloading-the-database). The archive is 3.5 GB and
  unpacks to 11 GB. Once it is unpacked you can delete the archive and, unless you will rebuild
  the index, the 8.2 GB `db/uniq/` directory, which leaves 2.5 GB.
- **Memory:** under 1 GB to classify. TaxSeedo itself uses about 150 MB, whatever the size of
  the input, because it reads sequences in batches. The index it searches is memory-mapped, so
  the part it reads is held in the operating system's file cache: about 0.4 GB for bacteria at
  species level and 0.7 GB for both kingdoms at genus level.
- **Building the index** is only needed for a database you built yourself. For both kingdoms
  it takes about 3 minutes and 6.4 GB of memory.
- **BLAST+** for `taxseedo ani` (see [conda](#conda)).

On an Apple M5 laptop with 32 GB of memory, TaxSeedo classifies a bacterial genome in one or
two seconds and 500 Mbp of reads in under ten, start-up included.

## pip

```bash
pip install taxseedo
```

## conda

`taxseedo ani` calls BLAST+ (`blastn` and `makeblastdb`), which pip cannot install. The
conda environment in the repository includes it:

```bash
curl -O https://raw.githubusercontent.com/ryanjameskennedy/TaxSeedo/master/environment.yml
conda env create -f environment.yml
conda activate taxseedo
```

## Docker

Images for `linux/amd64` and `linux/arm64` are published to the GitHub container registry,
`ghcr.io/ryanjameskennedy/taxseedo`, with these tags:

| Tag | Image |
| --- | ----- |
| `latest` | The latest release |
| `0.1.0`, `0.1` | A specific release, or the latest release in a minor series |
| `master` | The development version, rebuilt when `master` changes |

Mount the database at `/db` and your data at `/data` (the working directory):

```bash
docker run --rm \
    -v /path/to/TaxSeedoDB:/db \
    -v "$PWD":/data \
    ghcr.io/ryanjameskennedy/taxseedo \
    taxseedo classify -i genome.fasta -o results.csv
```

## From source

```bash
git clone https://github.com/ryanjameskennedy/TaxSeedo.git
cd TaxSeedo
pip install .
```

Check the installation with:

```bash
taxseedo --version
```
