"""Read sequence files and extract TaxSeedo seeds.

A seed is the 24 nt that directly follow an ``ATG`` start codon (27 nt including
the codon). Seeds are packed into 48-bit integers using two bits per base
(A=0, C=1, G=2, T=3, most significant base first) so that they can be compared
and looked up as plain ``numpy.uint64`` values.
"""

from __future__ import annotations

import gzip
import io
from collections.abc import Iterable, Iterator
from itertools import chain, groupby
from operator import itemgetter
from pathlib import Path

import numpy as np
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from numpy.lib.stride_tricks import sliding_window_view

START_CODON = "ATG"
SEED_LENGTH = 24
WINDOW_LENGTH = len(START_CODON) + SEED_LENGTH

_INVALID = np.uint8(255)
_CODES = np.full(256, _INVALID, dtype=np.uint8)
for _code, _bases in enumerate(("Aa", "Cc", "Gg", "Tt")):
    for _base in _bases:
        _CODES[ord(_base)] = _code
_WEIGHTS = np.uint64(4) ** np.arange(SEED_LENGTH - 1, -1, -1, dtype=np.uint64)
_ALPHABET = np.frombuffer(b"ACGT", dtype=np.uint8)
_EMPTY = np.empty(0, dtype=np.uint64)
BATCH_SIZE = 1_000_000
_READ_SIZE = 64 * 1024
_FEW_WINDOWS = 2048
SEQUENCE_SUFFIXES = (".fasta", ".fna", ".fa", ".ffn", ".fas", ".fastq", ".fq")


class SequenceFormatError(ValueError):
    """Raised when a file is not recognisable as FASTA or FASTQ."""


def encode_seed(seed: str) -> int:
    """Pack a 24 nt seed into an integer."""
    if len(seed) != SEED_LENGTH:
        raise ValueError(f"Seeds must be {SEED_LENGTH} nt long, got {len(seed)}")
    codes = _CODES[np.frombuffer(seed.encode("ascii"), dtype=np.uint8)]
    if (codes == _INVALID).any():
        raise ValueError(f"Seed contains non-ACGT characters: {seed}")
    return int((codes.astype(np.uint64) * _WEIGHTS).sum(dtype=np.uint64))


def encode_seeds(seeds: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Pack many 24 nt seeds at once.

    Returns the packed values and a boolean mask of which input seeds were
    valid (24 nt of A, C, G or T).
    """
    valid = np.fromiter(
        (len(seed) == SEED_LENGTH and seed.isascii() for seed in seeds),
        dtype=bool,
        count=len(seeds),
    )
    usable = [seed for seed, ok in zip(seeds, valid) if ok]
    if not usable:
        return _EMPTY.copy(), np.zeros(len(seeds), dtype=bool)
    raw = np.frombuffer("".join(usable).encode("ascii"), dtype=np.uint8)
    codes = _CODES[raw].reshape(-1, SEED_LENGTH)
    clean = (codes != _INVALID).all(axis=1)
    valid[np.flatnonzero(valid)[~clean]] = False
    values = (codes[clean].astype(np.uint64) * _WEIGHTS).sum(axis=1, dtype=np.uint64)
    return values, valid


def decode_seed(value: int) -> str:
    """Unpack an integer back into its 24 nt seed."""
    shifts = np.arange(2 * (SEED_LENGTH - 1), -1, -2, dtype=np.uint64)
    codes = (np.uint64(value) >> shifts) & np.uint64(3)
    return _ALPHABET[codes.astype(np.uint8)].tobytes().decode("ascii")


def _strand_seeds(codes: np.ndarray) -> np.ndarray:
    length = codes.size
    if length < WINDOW_LENGTH:
        return _EMPTY
    last = length - WINDOW_LENGTH + 1
    starts = np.flatnonzero(
        (codes[:last] == 0) & (codes[1 : last + 1] == 3) & (codes[2 : last + 2] == 2)
    )
    if starts.size == 0:
        return _EMPTY
    windows = sliding_window_view(codes[len(START_CODON) :], SEED_LENGTH)[starts]
    return _pack_windows(windows[(windows != _INVALID).all(axis=1)])


def _pack_windows(windows: np.ndarray) -> np.ndarray:
    """Pack rows of 24 base codes into integers.

    A few rows are weighted and summed, which is quickest. Many are packed four bases
    to a byte and each row's bytes read as one integer: this needs no 64-bit copy of
    every base, which for a large batch would be the biggest array TaxSeedo makes.
    """
    if len(windows) <= _FEW_WINDOWS:
        return (windows.astype(np.uint64) * _WEIGHTS).sum(axis=1, dtype=np.uint64)
    packed = np.zeros((len(windows), 8), dtype=np.uint8)
    for offset, shift in enumerate((6, 4, 2, 0)):
        packed[:, 2:] |= windows[:, offset::4] << shift
    return packed.view(">u8").ravel().astype(np.uint64)


def extract_seeds(sequence: str) -> np.ndarray:
    """Return the packed seeds following every ATG on both strands of a sequence.

    Seeds overlapping an ambiguous base (anything other than A, C, G or T) are
    skipped.
    """
    codes = _CODES[np.frombuffer(sequence.encode("ascii", "replace"), dtype=np.uint8)]
    complement = np.where(codes == _INVALID, _INVALID, np.uint8(3) - codes)[::-1]
    return np.concatenate((_strand_seeds(codes), _strand_seeds(complement)))


def _pieces(sequence: str, size: int) -> Iterator[str]:
    step = size - WINDOW_LENGTH + 1
    for start in range(0, max(len(sequence) - WINDOW_LENGTH + 1, 1), step):
        yield sequence[start : start + size]


def iter_seed_batches(sequences: Iterable[str]) -> Iterator[np.ndarray]:
    """Yield the seeds of many sequences in batches of at most ``BATCH_SIZE`` bases.

    Short sequences are joined, separated by an ``N`` so no seed can span two of
    them, which keeps the per-call overhead low for reads. Longer ones are split
    into pieces that overlap by ``WINDOW_LENGTH - 1`` bases, so each seed is still
    found once. Small batches keep every array made from them small, which lets
    the memory allocator reuse what it frees from one batch, and one sample, to
    the next instead of holding on to it.
    """
    size = BATCH_SIZE
    batch: list[str] = []
    batch_length = 0
    for sequence in sequences:
        length = len(sequence)
        if length > size:
            yield from map(extract_seeds, _pieces(sequence, size))
            continue
        if batch_length + length > size:
            yield extract_seeds("N".join(batch))
            batch, batch_length = [], 0
        batch.append(sequence)
        batch_length += length + 1
    if batch:
        yield extract_seeds("N".join(batch))


def extract_seeds_batched(sequences: Iterable[str]) -> np.ndarray:
    """Extract the seeds of many sequences into one array (see :func:`iter_seed_batches`)."""
    chunks = list(iter_seed_batches(sequences))
    return np.concatenate(chunks) if chunks else _EMPTY.copy()


def open_text(path: str | Path) -> io.TextIOBase:
    """Open a plain or gzip-compressed text file for reading."""
    with open(path, "rb") as handle:
        magic = handle.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="ascii", errors="replace")
    return open(path, "rt", encoding="ascii", errors="replace")


def detect_format(path: str | Path) -> str:
    """Return ``"fasta"`` or ``"fastq"`` based on the first record marker."""
    with open_text(Path(path)) as handle:
        for line in handle:
            if line.strip():
                if line.startswith(">"):
                    return "fasta"
                if line.startswith("@"):
                    return "fastq"
                break
    raise SequenceFormatError(f"{path} does not look like a FASTA or FASTQ file")


def read_sequences(path: str | Path, file_format: str | None = None) -> Iterator[tuple[str, str]]:
    """Yield ``(description, sequence)`` pairs from a (gzipped) FASTA/FASTQ file."""
    path = Path(path)
    file_format = file_format or detect_format(path)
    with open_text(path) as handle:
        if file_format == "fasta":
            yield from SimpleFastaParser(handle)
        elif file_format == "fastq":
            for title, sequence, _ in FastqGeneralIterator(handle):
                yield title, sequence
        else:
            raise SequenceFormatError(f"Unsupported format: {file_format}")


def _fasta_blocks(handle: io.TextIOBase) -> Iterator[tuple[bool, str]]:
    """Split FASTA text into titles and the text between them.

    Each title comes whole, as ``(True, title)``, and the text between titles a block at
    a time, as ``(False, text)``.
    """
    line_start = True
    title: list[str] | None = None
    while block := handle.read(_READ_SIZE):
        position = 0
        while position < len(block):
            if title is not None:
                newline = block.find("\n", position)
                title.append(block[position : len(block) if newline == -1 else newline])
                if newline == -1:
                    break
                yield True, "".join(title).rstrip()
                title, position = None, newline + 1
                continue
            if position == 0 and line_start and block.startswith(">"):
                header = 0
            else:
                header = block.find("\n>", max(position - 1, 0))
                header = len(block) if header == -1 else header + 1
            if header > position:
                yield False, block[position:header]
            if header < len(block):
                title = []
            position = header + 1
        line_start = block.endswith("\n")
    if title is not None:
        yield True, "".join(title).rstrip()


def _fasta_pieces(handle: io.TextIOBase, size: int) -> Iterator[tuple[int, str, str]]:
    """Yield the sequence of every FASTA record in pieces of at most ``size`` bases that
    overlap by ``WINDOW_LENGTH - 1``, each with its record's number and title.

    A record too short to be split comes as one piece, even an empty one, so every
    record is seen.
    """
    record, title = -1, ""
    parts: list[str] = []
    length = 0
    split = False
    for is_title, text in chain(_fasta_blocks(handle), [(True, "")]):
        if is_title:
            if record >= 0 and (length >= WINDOW_LENGTH or not split):
                yield record, title, "".join(parts)
            record, title, parts, length, split = record + 1, text, [], 0, False
            continue
        if record < 0:
            continue
        bases = "".join(text.split())
        parts.append(bases)
        length += len(bases)
        while length >= size:
            joined = "".join(parts)
            yield record, title, joined[:size]
            parts = [joined[size - WINDOW_LENGTH + 1 :]]
            length, split = len(parts[0]), True


def _fasta_file_pieces(path: Path) -> Iterator[str]:
    with open_text(path) as handle:
        for _, _, piece in _fasta_pieces(handle, BATCH_SIZE):
            yield piece


def _fasta_records(path: Path) -> Iterator[tuple[str, Iterator[str]]]:
    with open_text(path) as handle:
        for (_, title), pieces in groupby(_fasta_pieces(handle, BATCH_SIZE), itemgetter(0, 1)):
            yield title, (piece for _, _, piece in pieces)


def read_sequence_pieces(path: str | Path, file_format: str | None = None) -> Iterator[str]:
    """Yield the sequences of a (gzipped) FASTA/FASTQ file for seed extraction.

    FASTA sequences come in pieces of at most ``BATCH_SIZE`` bases that overlap by
    ``WINDOW_LENGTH - 1``, read a bounded chunk at a time, so no chromosome (or
    unwrapped sequence line) is held in memory whole and each seed is in exactly
    one piece. FASTQ reads come as they are.
    """
    path = Path(path)
    file_format = file_format or detect_format(path)
    if file_format == "fasta":
        return _fasta_file_pieces(path)
    return (sequence for _, sequence in read_sequences(path, file_format))


def read_sequence_records(
    path: str | Path, file_format: str | None = None
) -> Iterator[tuple[str, Iterator[str]]]:
    """Yield ``(description, pieces)`` for each sequence of a (gzipped) FASTA/FASTQ file.

    The pieces are those of :func:`read_sequence_pieces`, so a long sequence is never
    held whole. Like :func:`itertools.groupby`, a sequence's pieces must be used
    before moving on to the next sequence.
    """
    path = Path(path)
    file_format = file_format or detect_format(path)
    if file_format == "fasta":
        return _fasta_records(path)
    return ((title, iter((sequence,))) for title, sequence in read_sequences(path, file_format))


def is_sequence_file(path: str | Path) -> bool:
    """Whether a file name has a FASTA/FASTQ extension (optionally gzipped)."""
    name = Path(path).name.lower().removesuffix(".gz")
    return name.endswith(SEQUENCE_SUFFIXES)


def sample_name(path: str | Path) -> str:
    """Return the file name without its sequence and compression extensions."""
    name = Path(path).name.removesuffix(".gz")
    for suffix in SEQUENCE_SUFFIXES:
        if name.lower().endswith(suffix):
            return name[: -len(suffix)]
    return name
