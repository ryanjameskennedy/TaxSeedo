"""Classify sequences by counting the taxon-unique seeds they contain."""

from __future__ import annotations

import csv
import logging
import math
from collections.abc import Iterable
from dataclasses import dataclass, field
from itertools import chain
from pathlib import Path

import numpy as np

from taxseedo.database import HitCounter, SeedDatabase
from taxseedo.samples import Sample
from taxseedo.seeds import (
    WINDOW_LENGTH,
    detect_format,
    iter_seed_batches,
    read_sequence_pieces,
    read_sequence_records,
)

LOG = logging.getLogger(__name__)

DEFAULT_MIN_COUNT = 50
DEFAULT_MIN_ANI = 88.0
ANI_RANKS = ("species", "strain")


@dataclass(frozen=True)
class Hit:
    """A taxon with at least ``min_count`` of its unique seeds in a query."""

    kingdom: str
    taxon_id: str
    name: str
    count: int
    normalised_count: float
    unique_seed_percent: float
    unique_seeds: int
    seed_hits: int = 0
    estimated_ani: float | None = None


@dataclass
class Result:
    """Hits for a whole sample or, in contig mode, for a single sequence.

    ``below_min_ani`` holds taxa that reached ``min_count`` but whose estimated
    ANI fell below ``min_ani``; they are not reported but say what was closest.
    """

    sample: str
    sequence: str | None
    query_seeds: int
    hits: list[Hit]
    below_min_ani: list[Hit] = field(default_factory=list)

    @property
    def top_hit(self) -> Hit | None:
        """The hit with the most unique seeds, if any."""
        return self.hits[0] if self.hits else None


def detected_fraction(multiplicity: float) -> float | None:
    """Fraction of a genome's seeds expected in a read set, from how often found seeds recur.

    Read depth is taken as Poisson: at mean depth ``d`` a seed is sequenced with
    probability ``1 - exp(-d)``, and seeds that are sequenced occur
    ``d / (1 - exp(-d))`` times on average. Returns ``None`` when found seeds
    occur once on average, which gives no estimate of depth.
    """
    if multiplicity <= 1:
        return None
    low, high = 0.0, float(multiplicity)
    for _ in range(60):
        depth = (low + high) / 2
        if depth / -math.expm1(-depth) < multiplicity:
            low = depth
        else:
            high = depth
    return -math.expm1(-(low + high) / 2)


def estimate_ani(count: int, unique_seeds: int, seed_hits: int, reads: bool) -> float:
    """Estimate the ANI (%) between a query and a taxon from the share of its seeds found.

    A seed is found only if all of its bases, start codon included, are
    identical, so the share found is about ``ANI ** WINDOW_LENGTH``. For reads
    the share is first corrected for seeds that were never sequenced.
    """
    if count == 0 or unique_seeds == 0:
        return 0.0
    containment = count / unique_seeds
    if reads:
        fraction = detected_fraction(seed_hits / count)
        if fraction:
            containment /= fraction
    return round(100 * min(containment, 1.0) ** (1 / WINDOW_LENGTH), 2)


def _rank_key(hit: Hit) -> tuple[int, str]:
    return -hit.count, hit.name


class Classifier:
    """Look up query seeds in the unique seed sets of one rank."""

    def __init__(
        self,
        database: SeedDatabase,
        kingdoms: Iterable[str],
        rank: str,
        min_count: int = DEFAULT_MIN_COUNT,
        min_ani: float = DEFAULT_MIN_ANI,
    ):
        self.database = database
        self.kingdoms = tuple(kingdoms)
        self.rank = rank
        self.min_count = min_count
        self.min_ani = min_ani

    def _counters(self) -> dict[str, HitCounter]:
        return {
            kingdom: HitCounter(self.database.index(kingdom, self.rank))
            for kingdom in self.kingdoms
        }

    def _hit(
        self, kingdom: str, taxon_id: str, count: int, seed_hits: int, reads: bool | None
    ) -> Hit:
        taxon = self.database.taxon(kingdom, self.rank, taxon_id)
        ani = None
        if reads is not None:
            ani = estimate_ani(count, taxon.unique_seeds, seed_hits, reads)
        return Hit(
            kingdom=kingdom,
            taxon_id=taxon_id,
            name=taxon.name,
            count=count,
            normalised_count=round(count / taxon.unique_proportion, 1),
            unique_seed_percent=round(100 * count / taxon.unique_seeds, 4),
            unique_seeds=taxon.unique_seeds,
            seed_hits=seed_hits,
            estimated_ani=ani,
        )

    def _result(
        self,
        counters: dict[str, HitCounter],
        sample: str,
        sequence: str | None,
        query_seeds: int,
        reads: bool | None,
    ) -> Result:
        hits, below = [], []
        if sequence is not None or self.rank not in ANI_RANKS:
            reads = None
        for kingdom, counter in counters.items():
            distinct = counter.distinct()
            for i in np.flatnonzero(distinct >= self.min_count):
                taxon_id = counter.index.taxon_ids[i]
                hit = self._hit(kingdom, taxon_id, int(distinct[i]), int(counter.hits[i]), reads)
                if hit.estimated_ani is not None and hit.estimated_ani < self.min_ani:
                    below.append(hit)
                else:
                    hits.append(hit)
        return Result(
            sample, sequence, query_seeds, sorted(hits, key=_rank_key), sorted(below, key=_rank_key)
        )

    def classify_seeds(
        self, seeds: np.ndarray, sample: str, sequence: str | None = None, reads: bool = False
    ) -> Result:
        """Count, filter, normalise and rank the hits for a set of query seeds.

        Each distinct seed counts once; repeats only add to ``seed_hits``. Set
        ``reads`` when the seeds come from sequencing reads, so the estimated ANI
        allows for seeds that were not sequenced. With ``sequence`` given the seeds
        are taken to be part of a genome, so no ANI is estimated.
        """
        counters = self._counters()
        for counter in counters.values():
            counter.add(seeds)
        return self._result(counters, sample, sequence, int(seeds.size), reads)

    def _classify_sequences(
        self, sequences: Iterable[str], sample: str, sequence: str | None, reads: bool
    ) -> Result:
        counters = self._counters()
        query_seeds = 0
        for batch in iter_seed_batches(sequences):
            query_seeds += int(batch.size)
            for counter in counters.values():
                counter.add(batch)
        return self._result(counters, sample, sequence, query_seeds, reads)

    def classify_sample(
        self, sample: Sample, file_format: str | None = None, per_sequence: bool = False
    ) -> list[Result]:
        """Classify a sample as a whole, or each of its sequences separately.

        Either way the sequences are streamed in batches, so memory grows with neither
        the size of a sample nor that of a sequence.
        FASTQ input is treated as reads when estimating ANI.
        """
        if per_sequence:
            return [
                self._classify_sequences(pieces, sample.name, description, reads=False)
                for path in sample.paths
                for description, pieces in read_sequence_records(path, file_format)
            ]
        formats = [file_format or detect_format(path) for path in sample.paths]
        pieces = chain.from_iterable(map(read_sequence_pieces, sample.paths, formats))
        result = self._classify_sequences(pieces, sample.name, None, reads="fastq" in formats)
        LOG.info("%s: %d seeds extracted", sample.name, result.query_seeds)
        return [result]


def write_csv(results: list[Result], path: str | Path, rank: str, per_sequence: bool) -> None:
    """Write hits as CSV, one row per taxon (and sequence in contig mode)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "Kingdom",
        rank.title(),
        "Taxon ID",
        "Count",
        "Seed hits",
        "Normalised count",
        "Proportion of unique seeds (%)",
        "Estimated ANI (%)",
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
                    "Seed hits": hit.seed_hits,
                    "Normalised count": hit.normalised_count,
                    "Proportion of unique seeds (%)": hit.unique_seed_percent,
                    "Estimated ANI (%)": "" if hit.estimated_ani is None else hit.estimated_ani,
                    "Total unique seed count": hit.unique_seeds,
                }
                if per_sequence:
                    row["Sequence description"] = result.sequence
                writer.writerow(row)
