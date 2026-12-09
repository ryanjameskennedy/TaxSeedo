import csv

import numpy as np
import pytest

from taxseedo.classify import Classifier, write_csv
from taxseedo.database import SeedDatabase
from taxseedo.samples import Sample

from .conftest import random_dna, reverse_complement, simulate_reads, write_fasta, write_fastq


@pytest.fixture(scope="module")
def database(synthetic_db):
    return SeedDatabase.open(synthetic_db.root)


def classify(database, paths, rank="species", kingdoms=("bacteria",), **kwargs):
    min_count = kwargs.pop("min_count", 50)
    classifier = Classifier(database, kingdoms, rank, min_count)
    return classifier.classify_sample(Sample("s", tuple(paths)), **kwargs)


def summary(result):
    return [(hit.kingdom, hit.name, hit.count) for hit in result.hits]


def test_species_classification(database, genome_a):
    [result] = classify(database, [genome_a])
    assert summary(result) == [("bacteria", "Alphacoccus primus", 120)]
    hit = result.top_hit
    assert hit.taxon_id == "1001"
    assert hit.unique_seed_percent == 100.0
    assert hit.normalised_count == pytest.approx(120 / 0.75)
    assert result.query_seeds > 160


def test_genus_and_strain_classification(database, genome_a):
    [genus] = classify(database, [genome_a], rank="genus")
    assert summary(genus) == [("bacteria", "Alphacoccus", 150)]
    [strain] = classify(database, [genome_a], rank="strain")
    assert [(h.taxon_id, h.name) for h in strain.hits] == [
        ("GCA_000000001.1", "Alphacoccus primus T1")
    ]


def test_reverse_complemented_genome(synthetic_db, database, tmp_path):
    path = write_fasta(tmp_path / "rc.fa", [("rc", reverse_complement(synthetic_db.genome("A")))])
    assert summary(classify(database, [path])[0]) == [("bacteria", "Alphacoccus primus", 120)]


def test_reads_and_pairs(synthetic_db, database, tmp_path):
    reads = simulate_reads(synthetic_db.genome("C"))
    r1 = write_fastq(tmp_path / "c_R1.fastq.gz", reads[::2], compress=True)
    r2 = write_fastq(tmp_path / "c_R2.fastq.gz", reads[1::2], compress=True)
    [single] = classify(database, [r1])
    [paired] = classify(database, [r1, r2])
    assert single.top_hit.name == "Betabacter tertius"
    assert paired.top_hit.count > single.top_hit.count >= 90


def test_min_count_filters_hits(database, synthetic_db, tmp_path):
    genome = synthetic_db.genome("A")[: 61 * 360 // 4]
    path = write_fasta(tmp_path / "partial.fa", [("partial", genome)])
    [result] = classify(database, [path])
    assert result.hits == []
    [relaxed] = classify(database, [path], min_count=5)
    assert relaxed.top_hit.name == "Alphacoccus primus"


def test_all_kingdoms_sorted_by_count(synthetic_db, database, tmp_path):
    genome = synthetic_db.genome("D") + random_dna(synthetic_db.rng, 100) + synthetic_db.genome("A")
    path = write_fasta(tmp_path / "mix.fa", [("mix", genome)])
    [result] = classify(database, [path], kingdoms=("bacteria", "fungi"))
    assert summary(result) == [
        ("bacteria", "Alphacoccus primus", 120),
        ("fungi", "Gammamyces quartus", 80),
    ]


def test_contig_mode(synthetic_db, database, tmp_path):
    records = [
        ("ctg1 first", synthetic_db.genome("A")),
        ("ctg2", synthetic_db.genome("C")),
        ("ctg3 noise", random_dna(synthetic_db.rng, 5000)),
    ]
    path = write_fasta(tmp_path / "contigs.fa", records)
    results = classify(database, [path], per_sequence=True)
    assert [(r.sequence, [h.name for h in r.hits]) for r in results] == [
        ("ctg1 first", ["Alphacoccus primus"]),
        ("ctg2", ["Betabacter tertius"]),
        ("ctg3 noise", []),
    ]


def test_forced_format(database, genome_a):
    [result] = classify(database, [genome_a], file_format="fasta")
    assert result.top_hit.count == 120


@pytest.mark.parametrize("per_sequence", [False, True])
def test_write_csv(database, genome_a, tmp_path, per_sequence):
    results = classify(database, [genome_a], per_sequence=per_sequence)
    out = tmp_path / "nested" / "out.csv"
    write_csv(results, out, "species", per_sequence=per_sequence)
    with open(out, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    expected = [
        "Kingdom",
        "Species",
        "Taxon ID",
        "Count",
        "Normalised count",
        "Proportion of unique seeds (%)",
        "Total unique seed count",
    ]
    if per_sequence:
        expected.insert(0, "Sequence description")
    assert list(rows[0]) == expected
    assert rows[0]["Species"] == "Alphacoccus primus"
    assert rows[0]["Count"] == "120"


def test_empty_query(database):
    classifier = Classifier(database, ["bacteria"], "species")
    result = classifier.classify_seeds(np.empty(0, dtype=np.uint64), "empty")
    assert not result.hits and result.top_hit is None
