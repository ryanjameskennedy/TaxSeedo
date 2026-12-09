"""Pairwise average nucleotide identity (OrthoANI) between genomes."""

from __future__ import annotations

import csv
import itertools
import logging
import shutil
from multiprocessing import Pool
from pathlib import Path

from Bio import SeqIO

from taxseedo.seeds import open_text

LOG = logging.getLogger(__name__)

HEADER = ["query", "reference", "ani"]


class AniError(RuntimeError):
    """Raised when ANI cannot be calculated."""


def check_blast() -> None:
    """Fail early if the BLAST+ executables OrthoANI needs are missing."""
    missing = [tool for tool in ("blastn", "makeblastdb") if shutil.which(tool) is None]
    if missing:
        raise AniError(
            f"{' and '.join(missing)} not found on PATH. Install BLAST+ "
            "(e.g. `conda install -c bioconda blast`) to calculate ANI."
        )


def read_path_list(path: str | Path) -> list[Path]:
    """Read one genome path per line, ignoring blank and ``#`` lines."""
    path = Path(path)
    genomes = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line and not line.startswith("#"):
                genome = Path(line).expanduser()
                if not genome.is_absolute() and not genome.exists():
                    genome = path.parent / genome
                genomes.append(genome)
    return genomes


def orthoani(query: Path, reference: Path, threads: int = 1) -> float:
    """OrthoANI between two genome FASTA files, as a percentage."""
    import pyorthoani  # pylint: disable=import-outside-toplevel

    if query.resolve() == reference.resolve():
        return 100.0
    with open_text(query) as query_handle, open_text(reference) as reference_handle:
        query_records = list(SeqIO.parse(query_handle, "fasta"))
        reference_records = list(SeqIO.parse(reference_handle, "fasta"))
    return round(100 * pyorthoani.orthoani(query_records, reference_records, threads=threads), 4)


def _pair_ani(task: tuple[Path, Path, int]) -> tuple[Path, Path, float | None]:
    query, reference, threads = task
    try:
        return query, reference, orthoani(query, reference, threads)
    except Exception as error:  # pylint: disable=broad-exception-caught
        LOG.error("ANI failed for %s vs %s: %s", query, reference, error)
        return query, reference, None


def write_results(results: list[tuple[Path, Path, float | None]], output: str | Path) -> None:
    """Write successful ANI results as a TSV with a header row."""
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(HEADER)
        for query, reference, ani in results:
            if ani is not None:
                writer.writerow([query, reference, ani])


def run_ani(
    queries: list[Path], references: list[Path], output: str | Path, cpus: int = 1
) -> list[tuple[Path, Path, float | None]]:
    """Calculate ANI for every query/reference pair and write a TSV."""
    missing = [str(path) for path in {*queries, *references} if not path.is_file()]
    if missing:
        raise AniError("Genome file(s) not found: " + ", ".join(sorted(missing)))
    check_blast()
    pairs = list(itertools.product(queries, references))
    workers = max(1, min(cpus, len(pairs)))
    threads = max(1, cpus // workers)
    LOG.info("Calculating ANI for %d pairs using %d worker(s)", len(pairs), workers)
    tasks = [(query, reference, threads) for query, reference in pairs]
    if workers == 1:
        results = [_pair_ani(task) for task in tasks]
    else:
        with Pool(workers) as pool:
            results = pool.map(_pair_ani, tasks)
    write_results(results, output)
    failed = sum(ani is None for _, _, ani in results)
    if failed:
        raise AniError(f"ANI failed for {failed} of {len(results)} pairs; see the log above.")
    return results
