# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [0.1.0] - 2026-12-16

### Added

- `taxseedo index` command to build a memory-mapped seed index
- `--db` option and `TAXSEEDO_DB` environment variable for the database location
- `--min_count` option (default 50)
- `--min_ani` option (default 88): species and strain hits whose estimated ANI is lower are
  not reported, and a sample left without a hit is logged as unresolved at that rank
- `Seed hits` and `Estimated ANI (%)` columns in classification results
- Check of the database `format` in `manifest.json`, so a database this version cannot read is
  refused with an explanation
- `--no_plot` option
- `-v/--verbose` option
- Automatic FASTA/FASTQ detection
- Gzipped input
- Comments and blank lines in batchfiles
- `Taxon ID` column in classification results
- Header row in `ani` output
- "Other" slice in donut charts for taxa beyond the top 20
- PDF and SVG output for `visualise`
- Python API: `seeds`, `database`, `samples`, `classify`, `plot`, `ani`, `merge`
  and `visualise` modules
- `test`, `dev` and `docs` install extras
- Test suite
- GitHub Actions CI (lint, tests, package, docs and Docker builds)
- Release workflow publishing to PyPI
- Docker workflow publishing amd64 and arm64 images to GHCR
- Dependabot
- Dockerfile
- Conda environment file
- ReadTheDocs documentation
- `CITATION.cff`
- `CONTRIBUTING.md`

### Changed

- Packaging moved from `setup.py` to `pyproject.toml`
- Seeds stored as integers and looked up with NumPy
- `Count` counts each distinct seed once instead of every occurrence, so read sets are
  scored like assemblies and `Proportion of unique seeds (%)` no longer exceeds 100
- Input streamed in batches of at most 1 Mbp and charts freed once saved, so memory grows
  neither with the size of a genome or read set nor with the number of inputs in a run
- Database loaded once per run instead of once per input
- Paired-end files classified together as one sample
- Hits from all kingdoms sorted together by count
- `-fa`/`-fq` only force a format
- `ani` uses `pyorthoani` instead of `orthoani`
- `ani` compares every query with every reference
- `visualise` drawn with matplotlib instead of R
- Bubble plot drawn with matplotlib instead of seaborn
- Errors reported as one-line messages with a non-zero exit code
- Python 3.10 or newer required
- Licence stated as GPL-3.0-or-later

### Removed

- `--predict` option and its confidence model: no database shipped the model, it relied on
  a scikit-learn API being removed, and the estimated ANI gives the same signal
- scikit-learn dependency
- `--archaea` option
- `dddh` command from the help text
- Online version check in `--version`
- R script
- `setup_taxseedo.sh`

### Fixed

- `--batchfile`, `--query_list` and `--reference_list` crashed
- `ani` with several files only compared the first pair
- `merge` only kept the last sub-directory's results
- Output paths mixed up with several paired-end samples
- Lower-case sequences were missed
- Hidden files such as `.DS_Store` treated as genomes
- Pylint errors

## [0.0.4] - 2022-04-13

### Added

- `--predict` option to estimate the probability that the top hit is correct

## [0.0.3] - 2022-03-08

### Added

- `classify` command (genus, species and strain rank)
- `ani` command (OrthoANI)
- `merge` command combining dDDH and ANI results
- `visualise` command plotting genome distances
- Donut chart and bubble plot of hits
