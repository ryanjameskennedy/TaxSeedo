# Contributing

Bug reports and pull requests are welcome on
[GitHub](https://github.com/ryanjameskennedy/TaxSeedo/issues).

## Development setup

```bash
git clone https://github.com/ryanjameskennedy/TaxSeedo.git
cd TaxSeedo
python -m venv .venv
source .venv/bin/activate
pip install -e ".[dev,docs]"
```

The ANI test runs only when BLAST+ (`blastn`, `makeblastdb`) is on `PATH`.

## Checks

CI runs the same commands:

```bash
black --check taxseedo tests
isort --check-only taxseedo tests
pylint taxseedo
pytest --cov
sphinx-build -W -b html docs docs/_build/html
```

The tests build a small synthetic database, so the real TaxSeedoDB is not needed.

## Releasing

1. Update `__version__` in `taxseedo/__init__.py` and the `CHANGELOG.md` entry (with the date).
2. Merge to `master`, then create a GitHub release tagged `v<version>`.
3. Publishing the release runs two workflows: `release.yml` builds the package and
   publishes it to PyPI with trusted publishing, and `docker.yml` pushes `amd64` and `arm64`
   images tagged with the version and `latest` to `ghcr.io/ryanjameskennedy/taxseedo`. Both
   check that the tag matches `__version__`. `docker.yml` also pushes a `master` image
   whenever the package or Dockerfile changes on `master`.
4. After the first image is pushed, make the package public under the package's settings on
   GitHub; new container packages start private.
