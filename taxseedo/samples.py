"""Collect classification inputs and decide where their results are written."""

from __future__ import annotations

import logging
import os
import re
from dataclasses import dataclass
from pathlib import Path

from taxseedo.seeds import is_sequence_file, sample_name

LOG = logging.getLogger(__name__)


class InputError(ValueError):
    """Raised when the given inputs cannot be used."""


@dataclass(frozen=True)
class Sample:
    """One genome, assembly or (paired) read set to classify."""

    name: str
    paths: tuple[Path, ...]


def _paired_name(paths: list[Path]) -> str:
    names = [sample_name(path) for path in paths]
    if len(names) == 1:
        return names[0]
    prefix = re.sub(r"[._-]?R?$", "", os.path.commonprefix(names))
    return prefix or names[0]


def _sample(paths: list[Path]) -> Sample:
    if not 1 <= len(paths) <= 2:
        raise InputError(
            f"A sample is one file or a pair of read files, got {len(paths)}: "
            + " ".join(map(str, paths))
        )
    missing = [str(path) for path in paths if not path.is_file()]
    if missing:
        raise InputError("Input file(s) not found: " + ", ".join(missing))
    return Sample(_paired_name(paths), tuple(paths))


def _resolve(path: str, base: Path) -> Path:
    candidate = Path(path).expanduser()
    if candidate.is_absolute() or candidate.exists():
        return candidate
    return base / candidate


def read_batchfile(batchfile: str | Path) -> list[Sample]:
    """Read a batch file of one path (or two tab-separated read paths) per line.

    Blank lines and lines starting with ``#`` are ignored. Relative paths are
    resolved against the working directory, then the batch file's directory.
    """
    batchfile = Path(batchfile)
    samples, errors = [], []
    with open(batchfile, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            paths = [_resolve(field, batchfile.parent) for field in line.split("\t") if field]
            try:
                samples.append(_sample(paths))
            except InputError as error:
                errors.append(f"line {line_number}: {error}")
    if errors:
        raise InputError(f"Invalid entries in {batchfile}:\n  " + "\n  ".join(errors))
    return samples


def read_input_dir(input_dir: str | Path) -> list[Sample]:
    """Treat every FASTA/FASTQ file in a directory as its own sample."""
    input_dir = Path(input_dir).expanduser()
    if not input_dir.is_dir():
        raise InputError(f"Input directory not found: {input_dir}")
    paths = sorted(path for path in input_dir.iterdir() if path.is_file())
    skipped = [path.name for path in paths if not is_sequence_file(path)]
    if skipped:
        LOG.info("Skipping files without a FASTA/FASTQ extension: %s", ", ".join(skipped))
    return [_sample([path]) for path in paths if is_sequence_file(path)]


def collect_samples(
    input_files: list[str] | None = None,
    input_dir: str | None = None,
    batchfile: str | None = None,
) -> list[Sample]:
    """Build the list of samples from exactly one kind of input."""
    if input_files:
        samples = [_sample([Path(path).expanduser() for path in input_files])]
    elif input_dir:
        samples = read_input_dir(input_dir)
    elif batchfile:
        samples = read_batchfile(batchfile)
    else:
        raise InputError("No input given.")
    if not samples:
        raise InputError("No sequence files found in the input.")
    names = [sample.name for sample in samples]
    duplicates = sorted({name for name in names if names.count(name) > 1})
    if duplicates:
        raise InputError("Several inputs share the sample name: " + ", ".join(duplicates))
    return samples


def output_stems(
    samples: list[Sample],
    output_dir: str | None = None,
    output_file: str | None = None,
    prefix: str = "",
) -> list[Path]:
    """Return the path (without extension) each sample's results are written to."""
    if output_file:
        if len(samples) > 1:
            raise InputError(
                f"{len(samples)} samples were given but only one output file; "
                "use --output_dir instead."
            )
        path = Path(output_file).expanduser()
        return [path.with_suffix("") if path.suffix.lower() == ".csv" else path]
    if output_dir:
        directory = Path(output_dir).expanduser()
        return [directory / f"{prefix}{sample.name}" for sample in samples]
    raise InputError("No output given.")
