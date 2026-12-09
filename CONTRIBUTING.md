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
3. The release workflow builds the package, publishes it to PyPI with trusted publishing
   and pushes a Docker image to `ghcr.io/ryanjameskennedy/taxseedo`.
