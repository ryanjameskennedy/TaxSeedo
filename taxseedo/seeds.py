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
    """Pack rows of 24 base codes four to a byte, then read each row's bytes as one integer.

    This needs no 64-bit copy of every base, which for a large batch would be the
    biggest array TaxSeedo makes.
    """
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


def _fasta_blocks(handle: io.TextIOBase) -> Iterator[str | None]:
    """Yield the text outside FASTA headers a block at a time, and ``None`` where a header is."""
    line_start, in_header = True, False
    while block := handle.read(_READ_SIZE):
        position = 0
        while position < len(block):
            if in_header:
                newline = block.find("\n", position)
                in_header = newline == -1
                position = len(block) if in_header else newline + 1
                continue
            if position == 0 and line_start and block.startswith(">"):
                header = 0
            else:
                header = block.find("\n>", max(position - 1, 0))
                header = len(block) if header == -1 else header + 1
            if header > position:
                yield block[position:header]
            if header < len(block):
                yield None
                in_header = True
            position = header + 1
        line_start = block.endswith("\n")


def _fasta_pieces(path: Path, size: int) -> Iterator[str]:
    parts: list[str] = []
    length = 0
    in_record = False
    with open_text(path) as handle:
        for text in _fasta_blocks(handle):
            if text is None:
                if length >= WINDOW_LENGTH:
                    yield "".join(parts)
                parts, length, in_record = [], 0, True
                continue
            if not in_record:
                continue
            bases = "".join(text.split())
            parts.append(bases)
            length += len(bases)
            while length >= size:
                joined = "".join(parts)
                yield joined[:size]
                parts = [joined[size - WINDOW_LENGTH + 1 :]]
                length = len(parts[0])
    if length >= WINDOW_LENGTH:
        yield "".join(parts)


def read_sequence_pieces(path: str | Path, file_format: str | None = None) -> Iterator[str]:
    """Yield the sequences of a (gzipped) FASTA/FASTQ file for seed extraction.

    FASTA sequences come in pieces of at most ``BATCH_SIZE`` bases that overlap by
    ``WINDOW_LENGTH - 1``, read a bounded chunk at a time, so no chromosome (or
    unwrapped sequence line) is held in memory whole and each seed is in exactly
    one piece; those too short to hold a seed are left out. FASTQ reads come as they are.
    """
    path = Path(path)
    file_format = file_format or detect_format(path)
    if file_format == "fasta":
        return _fasta_pieces(path, BATCH_SIZE)
    return (sequence for _, sequence in read_sequences(path, file_format))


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
