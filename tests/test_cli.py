import csv
import pickle

import pytest

from taxseedo import __version__
from taxseedo.cli import main

from .conftest import write_fasta


def rows(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_version(capsys):
    with pytest.raises(SystemExit) as error:
        main(["--version"])
    assert error.value.code == 0
    assert __version__ in capsys.readouterr().out


def test_command_required():
    with pytest.raises(SystemExit) as error:
        main([])
    assert error.value.code == 2


def test_classify_output_file(synthetic_db, genome_a, tmp_path):
    out = tmp_path / "results" / "a.csv"
    code = main(["classify", "-i", str(genome_a), "-o", str(out), "--db", str(synthetic_db.root)])
    assert code == 0
    assert rows(out)[0]["Species"] == "Alphacoccus primus"
    assert (tmp_path / "results" / "a.png").is_file()


def test_classify_batch_to_output_dir(synthetic_db, tmp_path, monkeypatch):
    monkeypatch.setenv("TAXSEEDO_DB", str(synthetic_db.root))
    a = write_fasta(tmp_path / "a.fa", [("a", synthetic_db.genome("A"))])
    c = write_fasta(tmp_path / "c.fa.gz", [("c", synthetic_db.genome("C"))], compress=True)
    batch = tmp_path / "batch.tsv"
    batch.write_text(f"{a}\n{c}\n")
    out = tmp_path / "out"
    code = main(
        ["classify", "--batchfile", str(batch), "--output_dir", str(out), "--genus", "--no_plot"]
    )
    assert code == 0
    assert rows(out / "taxseedo_results_a.csv")[0]["Genus"] == "Alphacoccus"
    assert rows(out / "taxseedo_results_c.csv")[0]["Genus"] == "Betabacter"
    assert not list(out.glob("*.png"))


def test_classify_contig_and_metagenomic_plots(synthetic_db, tmp_path):
    records = [("ctg/1 x", synthetic_db.genome("A")), ("ctg2", synthetic_db.genome("D"))]
    path = write_fasta(tmp_path / "contigs.fa", records)
    code = main(
        [
            "classify",
            "-i",
            str(path),
            "--output_dir",
            str(tmp_path),
            "--prefix",
            "",
            "--contig",
            "--metagenomic",
            "--all_kingdoms",
            "--db",
            str(synthetic_db.root),
        ]
    )
    assert code == 0
    assert [r["Sequence description"] for r in rows(tmp_path / "contigs.csv")] == [
        "ctg/1 x",
        "ctg2",
    ]
    assert (tmp_path / "contigs_ctg_1.png").is_file()
    assert (tmp_path / "contigs_ctg2.png").is_file()
    assert (tmp_path / "contigs_bubble_plot.png").is_file()


def test_classify_without_hits_writes_header_only(synthetic_db, tmp_path):
    path = write_fasta(tmp_path / "noise.fa", [("n", "ACGT" * 100)])
    out = tmp_path / "noise.csv"
    assert main(["classify", "-i", str(path), "-o", str(out), "--db", str(synthetic_db.root)]) == 0
    assert not rows(out)
    assert not (tmp_path / "noise.png").exists()


def test_classify_warns_when_species_is_unresolved(synthetic_db, tmp_path, caplog):
    path = write_fasta(tmp_path / "part.fa", [("p", "".join(synthetic_db.strains["A"].cds[:3]))])
    out = tmp_path / "part.csv"
    args = ["classify", "-i", str(path), "-o", str(out), "--db", str(synthetic_db.root)]
    assert main(args + ["--min_count", "1", "--no_plot"]) == 0
    assert not rows(out)
    assert "unresolved at species level; closest is Alphacoccus primus" in caplog.text
    assert "try --genus" in caplog.text
    assert main(args + ["--min_count", "1", "--min_ani", "0", "--no_plot"]) == 0
    assert [row["Species"] for row in rows(out)] == ["Alphacoccus primus"]


@pytest.mark.parametrize(
    "extra, message",
    [
        (["--db", "/nonexistent"], "No TaxSeedo database found"),
        (["--min_count", "0"], "--min_count"),
        (["--min_ani", "101"], "--min_ani"),
        (["--min_ani", "-1"], "--min_ani"),
    ],
)
def test_classify_errors(synthetic_db, genome_a, tmp_path, caplog, extra, message):
    args = ["classify", "-i", str(genome_a), "-o", str(tmp_path / "x.csv")]
    if "--db" not in extra:
        args += ["--db", str(synthetic_db.root)]
    assert main(args + extra) == 1
    assert message in caplog.text


def test_classify_missing_input(synthetic_db, tmp_path, caplog):
    args = ["classify", "-i", str(tmp_path / "nope.fa"), "-o", str(tmp_path / "x.csv")]
    assert main(args + ["--db", str(synthetic_db.root), "--verbose"]) == 1
    assert "not found" in caplog.text


def test_index_command(fresh_db, caplog):
    assert main(["index", "--db", str(fresh_db.root), "--kingdom", "fungi"]) == 0
    built = sorted(p.name for p in (fresh_db.db / "index").iterdir())
    assert built == ["fungi_genus", "fungi_species", "fungi_strain"]
    assert main(["index", "--db", str(fresh_db.root)]) == 0
    assert len(list((fresh_db.db / "index").iterdir())) == 6
    assert "Indexed bacteria species" in caplog.text


def test_index_command_without_seed_files(fresh_db, caplog):
    for path in (fresh_db.db / "uniq").glob("fung_*"):
        path.unlink()
    assert main(["index", "--db", str(fresh_db.root), "--kingdom", "fungi"]) == 1
    assert "No matching seed files" in caplog.text


class ToyClassifier:
    classes_ = [0, 1]

    def predict_proba(self, features):
        return [[0.2, 0.8] for _ in features]


class ToyScaler:
    def transform(self, frame):
        return frame.to_numpy()


def test_classify_predict(fresh_db, genome_a, tmp_path, caplog):
    model_dir = fresh_db.db / "model"
    model_dir.mkdir()
    (model_dir / "model.pkl").write_bytes(pickle.dumps(ToyClassifier()))
    (model_dir / "scaler.pkl").write_bytes(pickle.dumps(ToyScaler()))
    out = tmp_path / "a.csv"
    args = ["classify", "-i", str(genome_a), "-o", str(out), "--db", str(fresh_db.root)]
    assert main(args + ["--predict"]) == 0
    assert "P(top hit correct) = 0.800" in caplog.text
    assert (tmp_path / "a.png").is_file()


def test_classify_predict_without_model(synthetic_db, genome_a, tmp_path, caplog):
    args = ["classify", "-i", str(genome_a), "-o", str(tmp_path / "a.csv")]
    assert main(args + ["--db", str(synthetic_db.root), "--predict"]) == 1
    assert "Confidence model not found" in caplog.text
