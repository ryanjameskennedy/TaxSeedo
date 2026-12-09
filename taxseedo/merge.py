"""Merge pairwise ANI results with GGDC digital DNA-DNA hybridisation results."""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

from taxseedo.seeds import open_text, sample_name

LOG = logging.getLogger(__name__)

ASSEMBLY_PREFIXES = ("GCA", "GCF")
ANI_SPECIES_THRESHOLD = 96.0
DDDH_SPECIES_THRESHOLD = 70.0
DDDH_COLUMN = "DDH.1"
GC_COLUMN_INDEX = 14


class MergeError(RuntimeError):
    """Raised when ANI and dDDH results cannot be merged."""


def is_assembly(name: str) -> bool:
    """Whether a genome name contains an NCBI assembly accession prefix."""
    return any(prefix in name for prefix in ASSEMBLY_PREFIXES)


def genome_species(genome_dir: str | Path) -> dict[str, str]:
    """Map genome names to species names.

    NCBI assemblies take the species from their first FASTA header; any other
    genome is treated as an isolate and named after its file.
    """
    species = {}
    for path in sorted(Path(genome_dir).iterdir()):
        if not path.is_file() or path.name.startswith("."):
            continue
        name = sample_name(path)
        if is_assembly(path.name):
            with open_text(path) as handle:
                header = handle.readline()
            species[name] = " ".join(header.split(" ")[1:3])
        else:
            species[name] = name
    return species


def read_ggdc(path: str | Path) -> pd.DataFrame:
    """Read a GGDC results CSV (the header is on its second line)."""
    table = pd.read_csv(path, header=1)
    if len(table.columns) > GC_COLUMN_INDEX:
        table = table.rename(columns={table.columns[GC_COLUMN_INDEX]: "G+C difference"})
    return table


def read_ani(path: str | Path) -> dict[tuple[str, str], float]:
    """Read a ``taxseedo ani`` TSV into ``{(query, reference): ani}``."""
    scores = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 3 or fields[0] == "query":
                continue
            scores[(sample_name(fields[0]), sample_name(fields[1]))] = float(fields[2])
    return scores


def relationship(query: str, reference: str, query_species: str, reference_species: str) -> str:
    """Classify a genome pair as intraspecific, interspecific, intergenus or isolate."""
    if query == reference:
        return "Intraspecific"
    if not (is_assembly(query) and is_assembly(reference)):
        return "Isolate"
    if query_species == reference_species:
        return "Intraspecific"
    if query_species.split(" ")[0] == reference_species.split(" ")[0]:
        return "Interspecific"
    return "Intergenus"


def contradicts_taxonomy(
    ani: float,
    dddh: float,
    query: str,
    reference: str,
    query_species: str,
    reference_species: str,
) -> bool:
    """Whether two NCBI assemblies' labels disagree with their ANI/dDDH.

    Pairs above either species threshold should share a species name and pairs
    below both should not.
    """
    if not (is_assembly(query) and is_assembly(reference)):
        return False
    same_species = ani > ANI_SPECIES_THRESHOLD or dddh > DDDH_SPECIES_THRESHOLD
    return same_species != (query_species == reference_species)


def _read_inputs(input_dir: Path) -> tuple[pd.DataFrame, dict[tuple[str, str], float]]:
    ggdc_files = sorted(input_dir.rglob("ggdc_results_*"))
    ani_files = sorted(input_dir.rglob("ani_results_*"))
    if not ggdc_files:
        raise MergeError(f"No ggdc_results_* files found in {input_dir}")
    if not ani_files:
        raise MergeError(f"No ani_results_* files found in {input_dir}")
    ani_scores = {}
    for path in ani_files:
        ani_scores.update(read_ani(path))
    table = pd.concat([read_ggdc(path) for path in ggdc_files], ignore_index=True)
    return table.drop_duplicates().reset_index(drop=True), ani_scores


def _check_complete(pairs, species, ani_scores, genome_dir) -> None:
    unknown = sorted({name for pair in pairs for name in pair if name not in species})
    if unknown:
        raise MergeError(f"Genomes missing from {genome_dir}: " + ", ".join(unknown))
    missing_ani = sorted({pair for pair in pairs if pair not in ani_scores})
    if missing_ani:
        raise MergeError("No ANI result for: " + ", ".join(f"{q} vs {r}" for q, r in missing_ani))


def _consistent(pair: tuple[str, str], species: dict[str, str], ani: float, dddh: float) -> bool:
    query, reference = pair
    if not contradicts_taxonomy(ani, dddh, query, reference, species[query], species[reference]):
        return True
    LOG.warning(
        "Removed %s (%s) vs %s (%s): ANI %.2f and dDDH %.1f contradict the species labels",
        query,
        species[query],
        reference,
        species[reference],
        ani,
        dddh,
    )
    return False


def merge(genome_dir: str | Path, input_dir: str | Path, output: str | Path) -> pd.DataFrame:
    """Merge every ``ggdc_results_*`` and ``ani_results_*`` file below ``input_dir``.

    Genome names are replaced by species names, an ``ANI`` and a
    ``Relationship`` column are added and NCBI assembly pairs whose labels
    contradict their ANI/dDDH are dropped.
    """
    table, ani_scores = _read_inputs(Path(input_dir))
    species = genome_species(genome_dir)
    pairs = [
        (sample_name(query), sample_name(reference))
        for query, reference in zip(table["Query genome"], table["Reference genome"])
    ]
    _check_complete(pairs, species, ani_scores, genome_dir)
    ani = [ani_scores[pair] for pair in pairs]
    keep = [
        _consistent(pair, species, score, dddh)
        for pair, score, dddh in zip(pairs, ani, table[DDDH_COLUMN].astype(float))
    ]
    table["ANI"] = ani
    table["Relationship"] = [relationship(q, r, species[q], species[r]) for q, r in pairs]
    table["Query genome"] = [species[query] for query, _ in pairs]
    table["Reference genome"] = [species[reference] for _, reference in pairs]
    table = table[keep].reset_index(drop=True)
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(output, index=False)
    return table
