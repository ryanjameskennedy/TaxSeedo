import csv

import numpy as np
import pytest

from taxseedo import seeds
from taxseedo.classify import Classifier, detected_fraction, estimate_ani, write_csv
from taxseedo.database import HitCounter, SeedDatabase
from taxseedo.samples import Sample

from .conftest import random_dna, reverse_complement, simulate_reads, write_fasta, write_fastq


@pytest.fixture(scope="module")
def database(synthetic_db):
    return SeedDatabase.open(synthetic_db.root)


def classify(database, paths, rank="species", kingdoms=("bacteria",), **kwargs):
    min_count = kwargs.pop("min_count", 50)
    min_ani = kwargs.pop("min_ani", 88.0)
    classifier = Classifier(database, kingdoms, rank, min_count, min_ani)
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
    assert hit.seed_hits == 120
    assert hit.estimated_ani == 100.0
    assert result.query_seeds > 160
    assert result.below_min_ani == []


def test_genus_and_strain_classification(database, genome_a):
    [genus] = classify(database, [genome_a], rank="genus")
    assert summary(genus) == [("bacteria", "Alphacoccus", 150)]
    assert genus.top_hit.estimated_ani is None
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
    assert paired.top_hit.count == single.top_hit.count == 90
    assert paired.top_hit.seed_hits > single.top_hit.seed_hits > 90
    assert paired.top_hit.unique_seed_percent == 100.0
    assert paired.top_hit.estimated_ani == 100.0


def test_streamed_batches_match_one_batch(synthetic_db, database, tmp_path, monkeypatch):
    reads = simulate_reads(synthetic_db.genome("A") + synthetic_db.genome("C"))
    path = write_fastq(tmp_path / "ac.fastq", reads)
    [whole] = classify(database, [path])
    monkeypatch.setattr(seeds, "BATCH_SIZE", 1000)
    monkeypatch.setattr(HitCounter, "_MERGE_EVERY", 20)
    [streamed] = classify(database, [path])
    assert streamed.hits == whole.hits
    assert streamed.query_seeds == whole.query_seeds
    assert [hit.name for hit in whole.hits] == ["Alphacoccus primus", "Betabacter tertius"]


def test_min_ani_moves_distant_taxa_aside(synthetic_db, database, tmp_path):
    cds = synthetic_db.strains["A"].cds[:3]
    path = write_fasta(tmp_path / "three_genes.fa", [("part", "".join(cds))])
    [result] = classify(database, [path], min_count=1)
    assert result.hits == []
    [closest] = result.below_min_ani
    assert (closest.name, closest.count) == ("Alphacoccus primus", 3)
    assert closest.estimated_ani == pytest.approx(100 * (3 / 120) ** (1 / 27), abs=0.01)
    [relaxed] = classify(database, [path], min_count=1, min_ani=0)
    assert relaxed.top_hit == closest
    [genus] = classify(database, [path], rank="genus", min_count=1)
    assert summary(genus) == [("bacteria", "Alphacoccus", 3)]


def test_detected_fraction():
    assert detected_fraction(1.0) is None
    assert detected_fraction(0.5) is None
    depth = 1.0
    multiplicity = depth / (1 - np.exp(-depth))
    assert detected_fraction(multiplicity) == pytest.approx(1 - np.exp(-depth))
    assert detected_fraction(25.0) == pytest.approx(1.0)


def test_estimate_ani():
    assert estimate_ani(120, 120, 120, reads=False) == 100.0
    assert estimate_ani(0, 120, 0, reads=False) == 0.0
    assembly = estimate_ani(50, 100, 50, reads=False)
    assert assembly == pytest.approx(100 * 0.5 ** (1 / 27), abs=0.01)
    assert estimate_ani(50, 100, 50, reads=True) == assembly
    low_depth = estimate_ani(50, 100, int(50 * 1.582), reads=True)
    assert assembly < low_depth < 100
    assert estimate_ani(90, 100, 90 * 30, reads=True) == pytest.approx(
        100 * 0.9 ** (1 / 27), abs=0.01
    )
    assert estimate_ani(90, 100, int(90 * 1.582), reads=True) == 100.0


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
    assert all(hit.estimated_ani is None for result in results for hit in result.hits)


def test_contig_mode_ignores_min_ani(synthetic_db, database, tmp_path):
    path = write_fasta(tmp_path / "gene.fa", [("ctg", "".join(synthetic_db.strains["A"].cds[:3]))])
    [result] = classify(database, [path], per_sequence=True, min_count=1)
    assert summary(result) == [("bacteria", "Alphacoccus primus", 3)]
    assert result.below_min_ani == []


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
        "Seed hits",
        "Normalised count",
        "Proportion of unique seeds (%)",
        "Estimated ANI (%)",
        "Total unique seed count",
    ]
    if per_sequence:
        expected.insert(0, "Sequence description")
    assert list(rows[0]) == expected
    assert rows[0]["Species"] == "Alphacoccus primus"
    assert rows[0]["Count"] == "120"
    assert rows[0]["Estimated ANI (%)"] == ("" if per_sequence else "100.0")


def test_write_csv_genus_has_no_ani(database, genome_a, tmp_path):
    out = tmp_path / "genus.csv"
    write_csv(classify(database, [genome_a], rank="genus"), out, "genus", per_sequence=False)
    with open(out, newline="", encoding="utf-8") as handle:
        [row] = list(csv.DictReader(handle))
    assert (row["Genus"], row["Estimated ANI (%)"]) == ("Alphacoccus", "")


def test_empty_query(database):
    classifier = Classifier(database, ["bacteria"], "species")
    result = classifier.classify_seeds(np.empty(0, dtype=np.uint64), "empty")
    assert not result.hits and result.top_hit is None
