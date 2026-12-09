# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [0.1.0] - Unreleased

First public release.

### Added

- `taxseedo index` converts the JSON seed files of a TaxSeedoDB download into a
  compact, memory-mapped index (about 12 bytes per seed instead of about 130).
  `classify` uses it automatically and falls back to the JSON files with a warning.
- `--db` option and `TAXSEEDO_DB` environment variable for the database location
  (`TAXSEEDODB_DATA_PATH` is still read). The path may point at the TaxSeedoDB root,
  its `data` directory or its `db` directory.
- Input format detection (FASTA/FASTQ) and gzip support; `-fa`/`-fq` now only force a format.
- `--min_count` (default 50) to set the minimum number of unique seed hits a taxon needs
  to be reported, `--no_plot` to skip figures and `-v/--verbose` for debug logging.
- `Taxon ID` column in classification results.
- Test suite, GitHub Actions CI (lint, tests on Python 3.10–3.14, packaging, docs and Docker
  builds), a release workflow publishing to PyPI, a workflow publishing `amd64` and `arm64`
  Docker images to GHCR, ReadTheDocs documentation, a Dockerfile, a conda environment file
  and citation metadata.

### Changed

- Seeds are packed into 48-bit integers and looked up with NumPy instead of Python
  dictionaries, and each database file is loaded once per run instead of once per input
  (and per contig).
- Paired-end read files are classified together as one sample instead of separately.
- Hits from all searched kingdoms are sorted together by count.
- `visualise` is implemented in Python with matplotlib; R is no longer needed.
- `ani` uses `pyorthoani` (the maintained name of `orthoani`), compares every query with
  every reference, skips BLAST for identical files and writes a header row.
- `merge` reads all results below `--input_dir` into one table (previously only the last
  sub-directory was kept) and reports missing genomes or ANI results clearly.
- The donut chart groups taxa beyond the top 20 into an "Other" slice; the bubble plot
  is drawn with matplotlib only (seaborn is no longer a dependency).
- `--predict` is optional: install with `pip install "taxseedo[predict]"`.
- Python 3.10 or newer is required.
- Errors are reported as one-line messages with a non-zero exit code.

### Removed

- The `--archaea` option (there is no archaeal database) and the never-implemented
  `dddh` command from the help text.
- The network version check in `--version`, the bundled R script and `setup_taxseedo.sh`.

### Fixed

- `--batchfile`, `--query_list` and `--reference_list` crashed when reading the file.
- `ani` with several `-q`/`-r` files only compared the first query with the first reference.
- Output paths were mismatched when several paired-end samples were classified.
- Soft-masked (lower-case) sequences were not classified.
- The `--predict` colour bar failed with current matplotlib.
- Files such as `.DS_Store` in `--input_dir` or `--genome_dir` were treated as genomes.

## [0.0.4] - 2022-04-13

- Machine-learning confidence estimate for the top hit (`--predict`).

## [0.0.3] - 2022-04-12

- Initial internal version.
