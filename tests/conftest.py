"""Shared fixtures: a small synthetic TaxSeedoDB and matching query sequences."""

from __future__ import annotations

import gzip
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pytest

BASES = np.array(list("ACGT"))
COMPLEMENT = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def random_dna(rng: np.random.Generator, length: int) -> str:
    return "".join(rng.choice(BASES, length))


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def make_cds(rng: np.random.Generator, count: int) -> list[str]:
    return ["ATG" + random_dna(rng, 297) for _ in range(count)]


@dataclass
class Strain:
    kingdom: str
    genus: tuple[str, str]
    species: tuple[str, str]
    strain: tuple[str, str]
    cds: list[str] = field(default_factory=list)


@dataclass
class SyntheticDB:
    root: Path
    db: Path
    strains: dict[str, Strain]
    rng: np.random.Generator

    def genome(self, key: str, reverse_every: int = 3) -> str:
        """A genome containing the strain's CDS (some reverse complemented)."""
        parts = []
        for i, cds in enumerate(self.strains[key].cds):
            parts.append(random_dna(self.rng, 60))
            parts.append(reverse_complement(cds) if i % reverse_every == 0 else cds)
        return "".join(parts)


def _build_db(directory: Path, strains: dict[str, Strain]) -> Path:
    db = directory / "data" / "db"
    ranks = ("genus", "species", "strain")
    prefix = {
        "bacteria": "bact",
        "fungi": "fung",
        "genus": "gen",
        "species": "spe",
        "strain": "str",
    }
    names, props, counts = {}, {}, {}
    for kingdom in ("bacteria", "fungi"):
        members = [s for s in strains.values() if s.kingdom == kingdom]
        names[kingdom], props[kingdom], counts[kingdom] = {}, {}, {}
        for rank in ranks:
            seeds_by_taxon: dict[str, set[str]] = {}
            for strain in members:
                taxon_id, name = getattr(strain, rank)
                names[kingdom].setdefault(rank, {})[taxon_id] = name
                seeds_by_taxon.setdefault(taxon_id, set()).update(c[3:27] for c in strain.cds)
            owners: dict[str, set[str]] = {}
            for taxon_id, seeds in seeds_by_taxon.items():
                for seed in seeds:
                    owners.setdefault(seed, set()).add(taxon_id)
            unique = {seed: next(iter(o)) for seed, o in owners.items() if len(o) == 1}
            uniq_counts = {}
            for taxon_id in unique.values():
                uniq_counts[taxon_id] = uniq_counts.get(taxon_id, 0) + 1
            counts[kingdom][rank] = uniq_counts
            props[kingdom][rank] = {
                t: f"{count / len(seeds_by_taxon[t]):.1e}" for t, count in uniq_counts.items()
            }
            path = db / "uniq" / f"{prefix[kingdom]}_uniq_{prefix[rank]}_seeds.json"
            path.parent.mkdir(parents=True, exist_ok=True)
            values = {s: (int(t) if t.isdigit() else t) for s, t in unique.items()}
            path.write_text(json.dumps(values))
    for sub, data in (
        ("taxids/taxid_name.json", names),
        ("props/seed_props.json", props),
        ("counts/uniq_seed_counts.json", counts),
    ):
        (db / sub).parent.mkdir(parents=True, exist_ok=True)
        (db / sub).write_text(json.dumps(data))
    return db


@pytest.fixture(scope="session")
def synthetic_db(tmp_path_factory) -> SyntheticDB:
    rng = np.random.default_rng(42)
    genus_one = ("1000", "Alphacoccus")
    genus_two = ("2000", "Betabacter")
    strains = {
        "A": Strain(
            "bacteria",
            genus_one,
            ("1001", "Alphacoccus primus"),
            ("GCA_000000001.1", "Alphacoccus primus T1"),
        ),
        "B": Strain(
            "bacteria",
            genus_one,
            ("1002", "Alphacoccus secundus"),
            ("GCA_000000002.1", "Alphacoccus secundus T2"),
        ),
        "C": Strain(
            "bacteria",
            genus_two,
            ("2001", "Betabacter tertius"),
            ("GCA_000000003.1", "Betabacter tertius T3"),
        ),
        "D": Strain(
            "fungi",
            ("3000", "Gammamyces"),
            ("3001", "Gammamyces quartus"),
            ("GCA_000000004.1", "Gammamyces quartus T4"),
        ),
    }
    for key, count in (("A", 120), ("B", 120), ("C", 90), ("D", 80)):
        strains[key].cds = make_cds(rng, count)
    shared_ab = make_cds(rng, 30)
    shared_ac = make_cds(rng, 10)
    strains["A"].cds += shared_ab + shared_ac
    strains["B"].cds += shared_ab
    strains["C"].cds += shared_ac
    root = tmp_path_factory.mktemp("TaxSeedoDB")
    db = _build_db(root, strains)
    return SyntheticDB(root=root, db=db, strains=strains, rng=rng)


@pytest.fixture
def fresh_db(synthetic_db, tmp_path) -> SyntheticDB:
    """A private copy of the synthetic database that tests may modify."""
    import shutil

    root = tmp_path / "TaxSeedoDB"
    shutil.copytree(synthetic_db.root, root)
    return SyntheticDB(root, root / "data" / "db", synthetic_db.strains, synthetic_db.rng)


def write_fasta(path: Path, records: list[tuple[str, str]], compress: bool = False) -> Path:
    text = "".join(f">{name}\n{seq}\n" for name, seq in records)
    if compress:
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        path.write_text(text)
    return path


def simulate_reads(genome: str, length: int = 150, step: int = 25) -> list[str]:
    reads = []
    for start in range(0, len(genome) - length + 1, step):
        read = genome[start : start + length]
        reads.append(reverse_complement(read) if (start // step) % 2 else read)
    return reads


def write_fastq(path: Path, reads: list[str], compress: bool = False) -> Path:
    text = "".join(f"@read{i}\n{read}\n+\n{'I' * len(read)}\n" for i, read in enumerate(reads))
    if compress:
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        path.write_text(text)
    return path


@pytest.fixture
def genome_a(synthetic_db, tmp_path) -> Path:
    return write_fasta(
        tmp_path / "sample_A.fasta", [("contig1 strain A", synthetic_db.genome("A"))]
    )
