import pandas as pd
import pytest

from taxseedo import merge as merge_module
from taxseedo.cli import main
from taxseedo.merge import MergeError, contradicts_taxonomy, merge, relationship
from taxseedo.visualise import plot_distances

GENOMES = {
    "GCF_000001.1_genomic": "Alphacoccus primus",
    "GCF_000002.1_genomic": "Alphacoccus primus",
    "GCF_000003.1_genomic": "Alphacoccus secundus",
    "GCF_000004.1_genomic": "Betabacter tertius",
}
ISOLATE = "isolate42"

SCORES = {
    ("GCF_000001.1_genomic", "GCF_000002.1_genomic"): (99.0, 95.0),
    ("GCF_000001.1_genomic", "GCF_000003.1_genomic"): (90.0, 40.0),
    ("GCF_000001.1_genomic", "GCF_000004.1_genomic"): (75.0, 20.0),
    ("GCF_000002.1_genomic", "GCF_000003.1_genomic"): (98.0, 80.0),
    (ISOLATE, "GCF_000001.1_genomic"): (98.5, 85.0),
    (ISOLATE, ISOLATE): (100.0, 100.0),
}


@pytest.fixture
def merge_inputs(tmp_path):
    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    for name, species in GENOMES.items():
        (genome_dir / f"{name}.fna").write_text(f">NZ_1.1 {species} strain X\nACGT\n")
    (genome_dir / f"{ISOLATE}.fasta").write_text(">c1\nACGT\n")
    (genome_dir / ".DS_Store").write_text("")
    results = tmp_path / "results"
    (results / "batch2").mkdir(parents=True)
    columns = ["Query genome", "Reference genome"]
    for _ in range(3):
        columns += ["DDH", "Model C.I.", "Distance", "Prob. DDH >= 70%"]
    columns.append("G+C diff")
    rows = []
    for (query, reference), (_, dddh) in SCORES.items():
        rows.append([query, reference] + [dddh, "x", 0.1, 50.0] * 3 + [0.1])
    table = pd.DataFrame(rows, columns=columns)
    for i, (path, part) in enumerate(
        [
            (results / "ggdc_results_1.csv", table[:3]),
            (results / "batch2" / "ggdc_results_2.csv", table[2:]),
        ]
    ):
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(f"GGDC results batch {i}\n")
            part.to_csv(handle, index=False)
    lines = ["query\treference\tani"] + [
        f"/data/{q}.fna\t/data/{r}.fna\t{ani}" for (q, r), (ani, _) in SCORES.items()
    ]
    (results / "ani_results_output.tsv").write_text("\n".join(lines) + "\n")
    return genome_dir, results


def test_relationship():
    a, b = "GCF_1", "GCF_2"
    assert relationship(a, a, "X y", "X y") == "Intraspecific"
    assert relationship(a, "iso", "X y", "iso") == "Isolate"
    assert relationship(a, b, "X y", "X y") == "Intraspecific"
    assert relationship(a, b, "X y", "X z") == "Interspecific"
    assert relationship(a, b, "X y", "W z") == "Intergenus"


def test_contradicts_taxonomy():
    assert not contradicts_taxonomy(99, 90, "GCF_1", "GCF_2", "X y", "X y")
    assert contradicts_taxonomy(99, 90, "GCF_1", "GCF_2", "X y", "X z")
    assert contradicts_taxonomy(80, 30, "GCF_1", "GCF_2", "X y", "X y")
    assert not contradicts_taxonomy(80, 30, "iso", "GCF_2", "iso", "X y")


def test_merge(merge_inputs, tmp_path, caplog):
    genome_dir, results = merge_inputs
    table = merge(genome_dir, results, tmp_path / "merged.csv")
    assert len(table) == len(SCORES) - 1
    assert "GCF_000002.1_genomic (Alphacoccus primus) vs GCF_000003.1_genomic" in caplog.text
    assert "G+C difference" in table.columns
    by_pair = {
        (q, r): (a, rel)
        for q, r, a, rel in zip(
            table["Query genome"], table["Reference genome"], table["ANI"], table["Relationship"]
        )
    }
    assert by_pair[("Alphacoccus primus", "Alphacoccus secundus")] == (90.0, "Interspecific")
    assert by_pair[("Alphacoccus primus", "Betabacter tertius")] == (75.0, "Intergenus")
    assert by_pair[(ISOLATE, "Alphacoccus primus")] == (98.5, "Isolate")
    assert by_pair[(ISOLATE, ISOLATE)] == (100.0, "Intraspecific")
    assert pd.read_csv(tmp_path / "merged.csv").shape == table.shape


def test_merge_errors(merge_inputs, tmp_path):
    genome_dir, results = merge_inputs
    with pytest.raises(MergeError, match="No ggdc_results"):
        merge(genome_dir, tmp_path / "genomes", tmp_path / "x.csv")
    (genome_dir / f"{ISOLATE}.fasta").unlink()
    with pytest.raises(MergeError, match="missing from"):
        merge(genome_dir, results, tmp_path / "x.csv")


def test_merge_missing_ani(merge_inputs, tmp_path):
    genome_dir, results = merge_inputs
    ani_file = results / "ani_results_output.tsv"
    ani_file.write_text("\n".join(ani_file.read_text().splitlines()[:-1]) + "\n")
    with pytest.raises(MergeError, match=f"No ANI result for: {ISOLATE} vs {ISOLATE}"):
        merge(genome_dir, results, tmp_path / "x.csv")
    ani_file.unlink()
    with pytest.raises(MergeError, match="No ani_results"):
        merge(genome_dir, results, tmp_path / "x.csv")


def test_cli_merge_and_visualise(merge_inputs, tmp_path):
    genome_dir, results = merge_inputs
    merged = tmp_path / "merged"
    assert (
        main(
            [
                "merge",
                "--genome_dir",
                str(genome_dir),
                "--input_dir",
                str(results),
                "-o",
                str(merged),
            ]
        )
        == 0
    )
    assert (tmp_path / "merged.csv").is_file()
    assert main(["visualise", "-i", str(tmp_path / "merged.csv"), "-o", str(tmp_path / "fig")]) == 0
    assert (tmp_path / "fig.png").is_file()
    assert (
        main(["visualise", "-i", str(tmp_path / "merged.csv"), "-o", str(tmp_path / "f.svg")]) == 0
    )
    assert (tmp_path / "f.svg").read_text().startswith("<?xml")


def test_plot_distances_requires_columns(tmp_path):
    with pytest.raises(ValueError, match="DDH.1"):
        plot_distances(
            pd.DataFrame({"ANI": [1.0], "Relationship": ["Isolate"]}), tmp_path / "x.png"
        )


def test_genome_species_reads_gzipped_assemblies(tmp_path):
    import gzip

    with gzip.open(tmp_path / "GCA_9.1_genomic.fna.gz", "wt") as handle:
        handle.write(">NZ_1 Gammamyces quartus T4\nACGT\n")
    assert merge_module.genome_species(tmp_path) == {"GCA_9.1_genomic": "Gammamyces quartus"}
