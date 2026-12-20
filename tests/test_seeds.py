import gzip

import numpy as np
import pytest

from taxseedo import seeds
from taxseedo.seeds import (
    SequenceFormatError,
    decode_seed,
    detect_format,
    encode_seed,
    encode_seeds,
    extract_seeds,
    extract_seeds_batched,
    is_sequence_file,
    read_sequence_pieces,
    read_sequence_records,
    read_sequences,
    sample_name,
)

from .conftest import reverse_complement

SEED = "ACGTACGTACGTACGTACGTACGT"
OTHER = "TTTTGGGGCCCCAAAATTTTGGGG"


def decoded(values):
    return sorted(decode_seed(int(v)) for v in values)


def test_encode_decode_round_trip():
    assert decode_seed(encode_seed(SEED)) == SEED
    assert encode_seed("A" * 24) == 0
    assert encode_seed("T" * 24) == 4**24 - 1


@pytest.mark.parametrize("seed", ["ACGT", "ACGTACGTACGTACGTACGTACGN"])
def test_encode_seed_rejects_invalid(seed):
    with pytest.raises(ValueError):
        encode_seed(seed)


def test_encode_seeds_masks_invalid_entries():
    values, valid = encode_seeds([SEED, "ACGTN" + SEED[5:], "ACG", OTHER.lower()])
    assert valid.tolist() == [True, False, False, True]
    assert decoded(values) == sorted([SEED, OTHER])


def test_encode_seeds_with_no_valid_entries():
    values, valid = encode_seeds(["ACG"])
    assert values.size == 0
    assert not valid.any()


def test_extract_forward_and_reverse_seeds():
    sequence = "CC" + "ATG" + SEED + "GG" + reverse_complement("ATG" + OTHER) + "C"
    assert decoded(extract_seeds(sequence)) == sorted([SEED, OTHER])


def test_extract_handles_lowercase():
    assert decoded(extract_seeds(("ATG" + SEED).lower())) == [SEED]


def test_extract_requires_complete_window():
    assert extract_seeds("ATG" + SEED[:-1]).size == 0
    assert decoded(extract_seeds("ATG" + SEED)) == [SEED]
    assert extract_seeds("").size == 0


def test_extract_skips_ambiguous_windows():
    assert extract_seeds("ATG" + SEED[:10] + "N" + SEED[11:]).size == 0


@pytest.mark.parametrize("few_windows", [0, 10**9])
def test_extract_seeds_matches_a_plain_search(monkeypatch, few_windows):
    monkeypatch.setattr(seeds, "_FEW_WINDOWS", few_windows)
    sequence = start_rich_dna(np.random.default_rng(2), 3000)
    expected = [
        strand[i + 3 : i + seeds.WINDOW_LENGTH]
        for strand in (sequence, reverse_complement(sequence))
        for i in range(len(strand) - seeds.WINDOW_LENGTH + 1)
        if strand.startswith("ATG", i)
    ]
    assert decoded(extract_seeds(sequence)) == sorted(expected)


def test_batched_extraction_does_not_join_sequences():
    first = "ATG" + SEED[:10]
    second = SEED[10:]
    assert extract_seeds(first + second).size == 1
    assert extract_seeds_batched([first, second]).size == 0
    assert extract_seeds_batched([]).size == 0


def test_batched_extraction_matches_per_sequence(monkeypatch):
    monkeypatch.setattr("taxseedo.seeds.BATCH_SIZE", 40)
    sequences = ["ATG" + SEED, "GG", "ATG" + OTHER, reverse_complement("ATG" + SEED)]
    expected = np.concatenate([extract_seeds(s) for s in sequences])
    assert decoded(extract_seeds_batched(sequences)) == decoded(expected)


def start_rich_dna(rng, length):
    return "".join(rng.choice(["ATG", "CAT", "A", "C", "G", "T"], length))[:length]


def test_long_sequences_are_split_into_bounded_batches(monkeypatch):
    monkeypatch.setattr(seeds, "BATCH_SIZE", 100)
    lengths = []
    extract = seeds.extract_seeds
    monkeypatch.setattr(seeds, "extract_seeds", lambda s: lengths.append(len(s)) or extract(s))
    rng = np.random.default_rng(0)
    sequences = [start_rich_dna(rng, length) for length in (3000, 5, 99, 100, 101, 1000)]
    expected = np.concatenate([extract(s) for s in sequences])
    assert decoded(extract_seeds_batched(sequences)) == decoded(expected)
    assert max(lengths) <= 100


def write_mixed_fasta(path):
    rng = np.random.default_rng(1)
    records = [start_rich_dna(rng, length) for length in (500, 0, 26, 27, 1000)]
    wrapped = "".join(
        f">r{i // 2} {'x' * 20}>ATG \n"
        + "".join(seq[j : j + 60] + "\n" for j in range(0, len(seq), 60))
        for i, seq in enumerate(records)
    )
    path.write_text("preamble ATGAAA\n" + wrapped + ">unwrapped\n" + records[-1])
    return path


@pytest.mark.parametrize("read_size", [1, 7, 65536])
def test_read_sequence_pieces_matches_read_sequences(tmp_path, monkeypatch, read_size):
    monkeypatch.setattr(seeds, "_READ_SIZE", read_size)
    monkeypatch.setattr(seeds, "BATCH_SIZE", 100)
    path = write_mixed_fasta(tmp_path / "a.fa")
    pieces = list(read_sequence_pieces(path, "fasta"))
    expected = np.concatenate([extract_seeds(s) for _, s in read_sequences(path, "fasta")])
    assert decoded(extract_seeds_batched(pieces)) == decoded(expected)
    assert max(map(len, pieces)) <= 100


@pytest.mark.parametrize("read_size", [1, 7, 65536])
def test_read_sequence_records_matches_read_sequences(tmp_path, monkeypatch, read_size):
    monkeypatch.setattr(seeds, "_READ_SIZE", read_size)
    monkeypatch.setattr(seeds, "BATCH_SIZE", 100)
    path = write_mixed_fasta(tmp_path / "a.fa")
    records = [(title, list(pieces)) for title, pieces in read_sequence_records(path, "fasta")]
    expected = list(read_sequences(path, "fasta"))
    assert [title for title, _ in records] == [title for title, _ in expected]
    for (_, pieces), (_, sequence) in zip(records, expected):
        assert decoded(extract_seeds_batched(pieces)) == decoded(extract_seeds(sequence))
        assert max(map(len, pieces)) <= 100


def test_read_sequence_records_keeps_reads_whole(tmp_path):
    fastq = tmp_path / "a.fastq"
    fastq.write_text("@r1\nACGT\n+\nIIII\n@r2\nTT\n+\nII\n")
    records = [(title, list(pieces)) for title, pieces in read_sequence_records(fastq)]
    assert records == [("r1", ["ACGT"]), ("r2", ["TT"])]


def test_read_sequence_records_keeps_a_title_at_the_end(tmp_path):
    fasta = tmp_path / "a.fa"
    fasta.write_text(">one\nACGT\n>two ")
    records = [(title, list(pieces)) for title, pieces in read_sequence_records(fasta)]
    assert records == [("one", ["ACGT"]), ("two", [""])]
    assert list(read_sequences(fasta)) == [("one", "ACGT"), ("two", "")]


def test_detect_format(tmp_path):
    fasta = tmp_path / "a.fa"
    fasta.write_text("\n>x\nACGT\n")
    fastq = tmp_path / "a.fq.gz"
    with gzip.open(fastq, "wt") as handle:
        handle.write("@r\nACGT\n+\nIIII\n")
    other = tmp_path / "a.txt"
    other.write_text("hello\n")
    assert detect_format(fasta) == "fasta"
    assert detect_format(fastq) == "fastq"
    with pytest.raises(SequenceFormatError):
        detect_format(other)


def test_read_sequences(tmp_path):
    fasta = tmp_path / "a.fa"
    fasta.write_text(">one desc\nAC\nGT\n>two\nTT\n")
    fastq = tmp_path / "b.fastq"
    fastq.write_text("@r1\nACGT\n+\nIIII\n")
    assert list(read_sequences(fasta)) == [("one desc", "ACGT"), ("two", "TT")]
    assert list(read_sequences(fastq)) == [("r1", "ACGT")]
    with pytest.raises(SequenceFormatError):
        list(read_sequences(fasta, "genbank"))


@pytest.mark.parametrize(
    "name, expected",
    [
        ("sample.fasta", "sample"),
        ("sample.FASTA", "sample"),
        ("S1_R1.fastq.gz", "S1_R1"),
        ("GCF_000013425.1_ASM1342v1_genomic.fna", "GCF_000013425.1_ASM1342v1_genomic"),
        ("GCF_000013425.1_ASM1342v1_genomic", "GCF_000013425.1_ASM1342v1_genomic"),
    ],
)
def test_sample_name(name, expected):
    assert sample_name(f"/some/dir/{name}") == expected


def test_is_sequence_file():
    assert is_sequence_file("x.fna.gz")
    assert is_sequence_file("x.FQ")
    assert not is_sequence_file(".DS_Store")
    assert not is_sequence_file("notes.txt")
