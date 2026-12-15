"""Locate, validate and load the TaxSeedo seed database (TaxSeedoDB)."""

from __future__ import annotations

import json
import logging
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from taxseedo.seeds import encode_seeds

LOG = logging.getLogger(__name__)

KINGDOMS = ("bacteria", "fungi")
RANKS = ("genus", "species", "strain")
ENV_VARS = ("TAXSEEDO_DB", "TAXSEEDODB_DATA_PATH")
DATABASE_FORMAT = 1

_KINGDOM_PREFIX = {"bacteria": "bact", "fungi": "fung"}
_RANK_PREFIX = {"genus": "gen", "species": "spe", "strain": "str"}
_ENTRY = re.compile(rb'"([^"]+)"\s*:\s*"?([^",}\s]+)"?')
_CHUNK_SIZE = 64 * 1024 * 1024


class DatabaseError(RuntimeError):
    """Raised when the seed database is missing, incomplete or in an unsupported format."""


def resolve_db_path(path: str | os.PathLike | None = None) -> Path:
    """Find the ``db`` directory of a TaxSeedoDB download.

    ``path`` (or the ``TAXSEEDO_DB``/``TAXSEEDODB_DATA_PATH`` environment
    variable) may point at the TaxSeedoDB root, its ``data`` directory or the
    ``db`` directory itself. A database whose layout is not recognised is still
    found by its ``manifest.json``, so that :meth:`SeedDatabase.open` can say why
    it cannot be read.
    """
    if path is None:
        for var in ENV_VARS:
            if os.environ.get(var):
                path = os.environ[var]
                break
        else:
            raise DatabaseError(
                "No database given. Pass --db PATH or set the TAXSEEDO_DB environment "
                "variable to the TaxSeedoDB directory."
            )
    root = Path(path).expanduser()
    for marker in ("taxids/taxid_name.json", "manifest.json"):
        for candidate in (root, root / "db", root / "data" / "db"):
            if (candidate / marker).is_file():
                return candidate
    raise DatabaseError(
        f"No TaxSeedo database found in {root} " "(expected db/taxids/taxid_name.json beneath it)."
    )


def _iter_seed_json(path: Path, chunk_size: int = _CHUNK_SIZE):
    """Stream ``{"SEED": taxon, ...}`` pairs out of a (large) JSON file in chunks."""
    remainder = b""
    with open(path, "rb") as handle:
        while chunk := handle.read(chunk_size):
            data = remainder + chunk
            cut = data.rfind(b",")
            if cut == -1:
                remainder = data
                continue
            data, remainder = data[:cut], data[cut + 1 :]
            yield _ENTRY.findall(data)
    yield _ENTRY.findall(remainder)


@dataclass
class SeedIndex:
    """Sorted packed seeds and the taxon each one is unique to."""

    seeds: np.ndarray
    taxa: np.ndarray
    taxon_ids: list[str]

    @classmethod
    def from_json(cls, path: Path, chunk_size: int = _CHUNK_SIZE) -> SeedIndex:
        """Build an index from a TaxSeedoDB ``*_uniq_*_seeds.json`` file."""
        taxon_index: dict[bytes, int] = {}
        seed_chunks, taxa_chunks = [], []
        skipped = 0
        for entries in _iter_seed_json(path, chunk_size):
            if not entries:
                continue
            values, valid = encode_seeds([seed.decode("ascii") for seed, _ in entries])
            taxa = np.fromiter(
                (taxon_index.setdefault(taxon, len(taxon_index)) for _, taxon in entries),
                dtype=np.uint32,
                count=len(entries),
            )
            seed_chunks.append(values)
            taxa_chunks.append(taxa[valid])
            skipped += len(entries) - int(valid.sum())
        if skipped:
            LOG.debug("Skipped %d seeds with ambiguous bases in %s", skipped, path.name)
        seeds = np.concatenate(seed_chunks) if seed_chunks else np.empty(0, dtype=np.uint64)
        taxa = np.concatenate(taxa_chunks) if taxa_chunks else np.empty(0, dtype=np.uint32)
        order = np.argsort(seeds, kind="stable")
        taxon_ids = [taxon.decode("ascii") for taxon in taxon_index]
        return cls(seeds[order], taxa[order], taxon_ids)

    @classmethod
    def load(cls, directory: Path) -> SeedIndex:
        """Load an index written by :meth:`save`, memory-mapping the arrays."""
        with open(directory / "taxon_ids.json", encoding="utf-8") as handle:
            taxon_ids = json.load(handle)
        return cls(
            np.load(directory / "seeds.npy", mmap_mode="r"),
            np.load(directory / "taxa.npy", mmap_mode="r"),
            taxon_ids,
        )

    def save(self, directory: Path) -> None:
        """Write the index as ``.npy`` arrays and a JSON list of taxon ids."""
        directory.mkdir(parents=True, exist_ok=True)
        np.save(directory / "seeds.npy", self.seeds)
        np.save(directory / "taxa.npy", self.taxa)
        with open(directory / "taxon_ids.json", "w", encoding="utf-8") as handle:
            json.dump(self.taxon_ids, handle)

    def __len__(self) -> int:
        return int(self.seeds.size)

    def lookup(self, query: np.ndarray) -> np.ndarray:
        """Index positions of the query seeds found in the index, one per occurrence."""
        if query.size == 0 or self.seeds.size == 0:
            return np.empty(0, dtype=np.intp)
        positions = np.searchsorted(self.seeds, query)
        positions[positions == self.seeds.size] = 0
        return positions[self.seeds[positions] == query]

    def count_hits(self, query: np.ndarray) -> dict[str, int]:
        """Count how many query seeds are unique to each taxon (repeats included)."""
        found = self.lookup(query)
        if found.size == 0:
            return {}
        counts = np.bincount(self.taxa[found], minlength=len(self.taxon_ids))
        return {self.taxon_ids[i]: int(counts[i]) for i in np.flatnonzero(counts)}


class HitCounter:
    """Accumulate query seed matches against an index, one batch of seeds at a time.

    Memory grows with the number of distinct index seeds found, not with the
    size of the query, so arbitrarily large read sets can be streamed through.
    """

    _MERGE_EVERY = 4_000_000

    def __init__(self, index: SeedIndex):
        self.index = index
        self.hits = np.zeros(len(index.taxon_ids), dtype=np.int64)
        self._found: list[np.ndarray] = []
        self._unmerged = 0

    def add(self, query: np.ndarray) -> None:
        """Look up one batch of query seeds."""
        found = self.index.lookup(query)
        if found.size == 0:
            return
        self.hits += np.bincount(self.index.taxa[found], minlength=self.hits.size)
        distinct = np.unique(found)
        self._found.append(distinct)
        self._unmerged += distinct.size
        if self._unmerged >= self._MERGE_EVERY:
            self._merge()

    def _merge(self) -> np.ndarray:
        if not self._found:
            return np.empty(0, dtype=np.intp)
        merged = np.unique(np.concatenate(self._found)) if len(self._found) > 1 else self._found[0]
        self._found, self._unmerged = [merged], 0
        return merged

    def distinct(self) -> np.ndarray:
        """Number of distinct index seeds found per taxon, indexed like ``taxon_ids``."""
        return np.bincount(self.index.taxa[self._merge()], minlength=self.hits.size)


@dataclass
class TaxonStats:
    """Per-taxon metadata needed to report and normalise hits."""

    name: str
    unique_seeds: int
    unique_proportion: float


@dataclass
class SeedDatabase:
    """Lazy access to the files of a TaxSeedoDB ``db`` directory."""

    path: Path
    _metadata: dict = field(default_factory=dict, repr=False)
    _indexes: dict = field(default_factory=dict, repr=False)

    @classmethod
    def open(cls, path: str | os.PathLike | None = None) -> SeedDatabase:
        """Locate a database, check its format and that its metadata files exist."""
        database = cls(resolve_db_path(path))
        database_format = database.manifest().get("format", DATABASE_FORMAT)
        if database_format != DATABASE_FORMAT:
            raise DatabaseError(
                f"The database at {database.path} has format {database_format}, but this "
                f"version of TaxSeedo reads format {DATABASE_FORMAT}. Upgrade TaxSeedo or use "
                f"a database in format {DATABASE_FORMAT}."
            )
        missing = [str(p) for p in database.metadata_files().values() if not p.is_file()]
        if missing:
            raise DatabaseError("Database is incomplete, missing: " + ", ".join(missing))
        return database

    def manifest(self) -> dict:
        """Contents of ``manifest.json``, empty for databases built before it existed."""
        path = self.path / "manifest.json"
        if not path.is_file():
            return {}
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except ValueError as error:
            raise DatabaseError(f"Cannot read {path}: {error}") from error

    def metadata_files(self) -> dict[str, Path]:
        """Paths of the small JSON files shared by every kingdom and rank."""
        return {
            "names": self.path / "taxids" / "taxid_name.json",
            "proportions": self.path / "props" / "seed_props.json",
            "counts": self.path / "counts" / "uniq_seed_counts.json",
        }

    def seed_file(self, kingdom: str, rank: str) -> Path:
        """Path of the JSON file mapping unique seeds to taxa."""
        name = f"{_KINGDOM_PREFIX[kingdom]}_uniq_{_RANK_PREFIX[rank]}_seeds.json"
        return self.path / "uniq" / name

    def index_dir(self, kingdom: str, rank: str) -> Path:
        """Directory holding the compact index for one kingdom and rank."""
        return self.path / "index" / f"{kingdom}_{rank}"

    def available(self) -> list[tuple[str, str]]:
        """Kingdom/rank combinations with a seed file or index present."""
        return [
            (kingdom, rank)
            for kingdom in KINGDOMS
            for rank in RANKS
            if self.seed_file(kingdom, rank).is_file()
            or (self.index_dir(kingdom, rank) / "seeds.npy").is_file()
        ]

    def _load_metadata(self, key: str) -> dict:
        if key not in self._metadata:
            with open(self.metadata_files()[key], encoding="utf-8") as handle:
                self._metadata[key] = json.load(handle)
        return self._metadata[key]

    def taxon(self, kingdom: str, rank: str, taxon_id: str) -> TaxonStats:
        """Name, unique seed count and unique seed proportion of a taxon."""
        return TaxonStats(
            name=self._load_metadata("names")[kingdom][rank][taxon_id],
            unique_seeds=int(self._load_metadata("counts")[kingdom][rank][taxon_id]),
            unique_proportion=float(self._load_metadata("proportions")[kingdom][rank][taxon_id]),
        )

    def build_index(self, kingdom: str, rank: str) -> SeedIndex:
        """Convert a seed JSON file into a compact index and save it."""
        source = self.seed_file(kingdom, rank)
        if not source.is_file():
            raise DatabaseError(f"No {kingdom} {rank} seed file found at {source}")
        LOG.info("Indexing %s", source)
        index = SeedIndex.from_json(source)
        index.save(self.index_dir(kingdom, rank))
        return index

    def index(self, kingdom: str, rank: str) -> SeedIndex:
        """Return the seed index for a kingdom and rank, loading it once."""
        key = (kingdom, rank)
        if key not in self._indexes:
            directory = self.index_dir(kingdom, rank)
            if (directory / "seeds.npy").is_file():
                self._indexes[key] = SeedIndex.load(directory)
            elif self.seed_file(kingdom, rank).is_file():
                LOG.warning(
                    "No index for %s %s; reading %s (slow). Run `taxseedo index` once to "
                    "speed up classification.",
                    kingdom,
                    rank,
                    self.seed_file(kingdom, rank).name,
                )
                self._indexes[key] = SeedIndex.from_json(self.seed_file(kingdom, rank))
            else:
                raise DatabaseError(f"The database at {self.path} has no {kingdom} {rank} seeds.")
        return self._indexes[key]
