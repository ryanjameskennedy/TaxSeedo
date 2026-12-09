from pathlib import Path

import pytest

from taxseedo.samples import (
    InputError,
    Sample,
    collect_samples,
    output_stems,
    read_batchfile,
    read_input_dir,
)


def touch(path: Path) -> Path:
    path.write_text(">x\nACGT\n")
    return path


def test_single_file(tmp_path):
    path = touch(tmp_path / "genome.fna")
    assert collect_samples([str(path)]) == [Sample("genome", (path,))]


def test_read_pair_is_one_sample(tmp_path):
    r1, r2 = touch(tmp_path / "S1_R1.fastq.gz"), touch(tmp_path / "S1_R2.fastq.gz")
    assert collect_samples([str(r1), str(r2)]) == [Sample("S1", (r1, r2))]


def test_too_many_input_files(tmp_path):
    paths = [str(touch(tmp_path / f"{i}.fa")) for i in range(3)]
    with pytest.raises(InputError, match="got 3"):
        collect_samples(paths)


def test_missing_input_file(tmp_path):
    with pytest.raises(InputError, match="not found"):
        collect_samples([str(tmp_path / "missing.fa")])


def test_input_dir_skips_non_sequence_files(tmp_path):
    touch(tmp_path / "b.fasta")
    touch(tmp_path / "a.fq.gz")
    (tmp_path / ".DS_Store").write_text("")
    (tmp_path / "notes.txt").write_text("")
    (tmp_path / "subdir").mkdir()
    assert [s.name for s in read_input_dir(tmp_path)] == ["a", "b"]


def test_input_dir_errors(tmp_path):
    with pytest.raises(InputError, match="not found"):
        read_input_dir(tmp_path / "missing")
    with pytest.raises(InputError, match="No sequence files"):
        collect_samples(input_dir=str(tmp_path))


def test_batchfile(tmp_path, monkeypatch):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    touch(genomes / "g1.fa")
    touch(genomes / "r_1.fq")
    touch(genomes / "r_2.fq")
    batch = genomes / "batch.tsv"
    batch.write_text("# comment\n\ng1.fa\n" f"{genomes / 'r_1.fq'}\t{genomes / 'r_2.fq'}\n")
    monkeypatch.chdir(tmp_path)
    samples = read_batchfile(batch)
    assert [s.name for s in samples] == ["g1", "r"]
    assert samples[0].paths == (genomes / "g1.fa",)
    assert len(samples[1].paths) == 2


def test_batchfile_reports_bad_lines(tmp_path):
    batch = tmp_path / "batch.tsv"
    batch.write_text("missing.fa\na\tb\tc\n")
    with pytest.raises(InputError) as error:
        read_batchfile(batch)
    assert "line 1" in str(error.value) and "line 2" in str(error.value)


def test_duplicate_sample_names(tmp_path):
    (tmp_path / "x").mkdir()
    batch = tmp_path / "batch.tsv"
    batch.write_text(f"{touch(tmp_path / 'g.fa')}\n{touch(tmp_path / 'x' / 'g.fa')}\n")
    with pytest.raises(InputError, match="share the sample name: g"):
        collect_samples(batchfile=str(batch))


def test_no_input():
    with pytest.raises(InputError):
        collect_samples()


def test_output_stems(tmp_path):
    samples = [Sample("a", ()), Sample("b", ())]
    assert output_stems(samples, output_dir=str(tmp_path), prefix="p_") == [
        tmp_path / "p_a",
        tmp_path / "p_b",
    ]
    assert output_stems(samples[:1], output_file="out/res.v1.csv") == [Path("out/res.v1")]
    assert output_stems(samples[:1], output_file="out/res") == [Path("out/res")]
    with pytest.raises(InputError, match="--output_dir"):
        output_stems(samples, output_file="out.csv")
    with pytest.raises(InputError):
        output_stems(samples)
