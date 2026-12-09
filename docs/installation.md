# Installation

TaxSeedo needs Python 3.10 or newer.

## pip

```bash
pip install taxseedo
```

The confidence model used by `classify --predict` needs scikit-learn:

```bash
pip install "taxseedo[predict]"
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
pip install ".[predict]"
```

Check the installation with:

```bash
taxseedo --version
```
