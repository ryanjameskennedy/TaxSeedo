import shutil

import pytest

from taxseedo import ani
from taxseedo.cli import main

from .conftest import random_dna, write_fasta


@pytest.fixture
def genomes(synthetic_db, tmp_path):
    base = random_dna(synthetic_db.rng, 30_000)
    mutated = list(base)
    for position in range(0, len(mutated), 50):
        mutated[position] = "A" if mutated[position] != "A" else "C"
    first = write_fasta(tmp_path / "g1.fa", [("g1", base)])
    second = write_fasta(tmp_path / "g2.fa.gz", [("g2", "".join(mutated))], compress=True)
    return first, second


def test_read_path_list(tmp_path, monkeypatch):
    (tmp_path / "a.fa").write_text(">a\nA\n")
    listing = tmp_path / "list.txt"
    listing.write_text("# genomes\na.fa\n\n/abs/b.fa\n")
    monkeypatch.chdir("/")
    assert ani.read_path_list(listing) == [tmp_path / "a.fa", ani.Path("/abs/b.fa")]


def test_check_blast(monkeypatch):
    monkeypatch.setattr(ani.shutil, "which", lambda tool: None)
    with pytest.raises(ani.AniError, match="blastn and makeblastdb not found"):
        ani.check_blast()


def test_run_ani_with_fake_orthoani(genomes, tmp_path, monkeypatch):
    calls = []

    def fake(_query, _reference, threads):
        calls.append(threads)
        return 0.987654321

    monkeypatch.setattr("pyorthoani.orthoani", fake)
    monkeypatch.setattr(ani, "check_blast", lambda: None)
    output = tmp_path / "out" / "ani_results_x.tsv"
    results = ani.run_ani(list(genomes), list(genomes), output, cpus=1)
    assert [r[2] for r in results] == [100.0, 98.7654, 98.7654, 100.0]
    assert calls == [1, 1]
    lines = output.read_text().splitlines()
    assert lines[0] == "query\treference\tani"
    assert len(lines) == 5


def test_run_ani_reports_failures(genomes, tmp_path, monkeypatch):
    def broken(*_args, **_kwargs):
        raise RuntimeError("boom")

    monkeypatch.setattr("pyorthoani.orthoani", broken)
    monkeypatch.setattr(ani, "check_blast", lambda: None)
    with pytest.raises(ani.AniError, match="failed for 1 of 1"):
        ani.run_ani([genomes[0]], [genomes[1]], tmp_path / "out.tsv")


def test_run_ani_missing_genome(tmp_path):
    with pytest.raises(ani.AniError, match="not found"):
        ani.run_ani([tmp_path / "x.fa"], [tmp_path / "x.fa"], tmp_path / "out.tsv")


@pytest.mark.skipif(shutil.which("blastn") is None, reason="BLAST+ not installed")
def test_cli_ani_with_blast(genomes, tmp_path):
    listing = tmp_path / "genomes.txt"
    listing.write_text("\n".join(str(g) for g in genomes) + "\n")
    out = tmp_path / "ani"
    code = main(
        ["ani", "-ql", str(listing), "-r", str(genomes[1]), "--output_dir", str(out), "-c", "2"]
    )
    assert code == 0
    lines = (out / "ani_results_output.tsv").read_text().splitlines()[1:]
    scores = {line.split("\t")[0]: float(line.split("\t")[2]) for line in lines}
    assert scores[str(genomes[1])] == 100.0
    assert 97.0 < scores[str(genomes[0])] < 99.5
