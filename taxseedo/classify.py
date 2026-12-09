"""Classify sequences by counting the taxon-unique seeds they contain."""

from __future__ import annotations

import csv
import logging
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from taxseedo.database import SeedDatabase
from taxseedo.samples import Sample
from taxseedo.seeds import extract_seeds, extract_seeds_batched, read_sequences

LOG = logging.getLogger(__name__)

DEFAULT_MIN_COUNT = 50


@dataclass(frozen=True)
class Hit:
    """A taxon with at least ``min_count`` unique seeds in a query."""

    kingdom: str
    taxon_id: str
    name: str
    count: int
    normalised_count: float
    unique_seed_percent: float
    unique_seeds: int


@dataclass
class Result:
    """Hits for a whole sample or, in contig mode, for a single sequence."""

    sample: str
    sequence: str | None
    query_seeds: int
    hits: list[Hit]

    @property
    def top_hit(self) -> Hit | None:
        """The hit with the most unique seeds, if any."""
        return self.hits[0] if self.hits else None


class Classifier:
    """Look up query seeds in the unique seed sets of one rank."""

    def __init__(
        self,
        database: SeedDatabase,
        kingdoms: Iterable[str],
        rank: str,
        min_count: int = DEFAULT_MIN_COUNT,
    ):
        self.database = database
        self.kingdoms = tuple(kingdoms)
        self.rank = rank
        self.min_count = min_count

    def classify_seeds(self, seeds: np.ndarray, sample: str, sequence: str | None = None) -> Result:
        """Count, filter, normalise and rank the hits for a set of query seeds."""
        hits = []
        for kingdom in self.kingdoms:
            counts = self.database.index(kingdom, self.rank).count_hits(seeds)
            for taxon_id, count in counts.items():
                if count < self.min_count:
                    continue
                taxon = self.database.taxon(kingdom, self.rank, taxon_id)
                hits.append(
                    Hit(
                        kingdom=kingdom,
                        taxon_id=taxon_id,
                        name=taxon.name,
                        count=count,
                        normalised_count=round(count / taxon.unique_proportion, 1),
                        unique_seed_percent=round(100 * count / taxon.unique_seeds, 4),
                        unique_seeds=taxon.unique_seeds,
                    )
                )
        hits.sort(key=lambda hit: (-hit.count, hit.name))
        return Result(sample, sequence, int(seeds.size), hits)

    def classify_sample(
        self, sample: Sample, file_format: str | None = None, per_sequence: bool = False
    ) -> list[Result]:
        """Classify a sample as a whole, or each of its sequences separately."""
        if per_sequence:
            return [
                self.classify_seeds(extract_seeds(sequence), sample.name, description)
                for path in sample.paths
                for description, sequence in read_sequences(path, file_format)
            ]
        seeds = np.concatenate(
            [
                extract_seeds_batched(seq for _, seq in read_sequences(path, file_format))
                for path in sample.paths
            ]
        )
        LOG.info("%s: %d seeds extracted", sample.name, seeds.size)
        return [self.classify_seeds(seeds, sample.name)]


def write_csv(results: list[Result], path: str | Path, rank: str, per_sequence: bool) -> None:
    """Write hits as CSV, one row per taxon (and sequence in contig mode)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "Kingdom",
        rank.title(),
        "Taxon ID",
        "Count",
        "Normalised count",
        "Proportion of unique seeds (%)",
        "Total unique seed count",
    ]
    if per_sequence:
        fieldnames.insert(0, "Sequence description")
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for result in results:
            for hit in result.hits:
                row = {
                    "Kingdom": hit.kingdom.title(),
                    rank.title(): hit.name,
                    "Taxon ID": hit.taxon_id,
                    "Count": hit.count,
                    "Normalised count": hit.normalised_count,
                    "Proportion of unique seeds (%)": hit.unique_seed_percent,
                    "Total unique seed count": hit.unique_seeds,
                }
                if per_sequence:
                    row["Sequence description"] = result.sequence
                writer.writerow(row)
