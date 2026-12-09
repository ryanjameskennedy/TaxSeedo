import gzip

import numpy as np
import pytest

from taxseedo.seeds import (
    SequenceFormatError,
    decode_seed,
    detect_format,
    encode_seed,
    encode_seeds,
    extract_seeds,
    extract_seeds_batched,
    is_sequence_file,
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
