"""Independent, local indexed FASTA access for bounded genomic windows.

``ReferenceFasta(path)`` requires the complete, matching five-column ``path.fai``
index (or an explicitly supplied ``index_path``). It streams the reference once
at construction to validate indexed sequence layout and compute its SHA-256;
it never loads a chromosome into memory. Each fetch opens its own file handle.

FASTA records must have nonempty IUPAC DNA sequences with uniform line widths,
LF or CRLF line endings, and no blank lines. Case is preserved. Coordinates
are zero-based, half-open, and contig names must match the index exactly.
Missing input files raise ``FileNotFoundError``; malformed or mismatched indexes,
invalid bases, and reference changes raise ``FastaIndexError``,
``InvalidReferenceBaseError``, and ``ReferenceChangedError`` respectively.
"""

from __future__ import annotations

import hashlib
import os
import stat
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType
from typing import BinaryIO, Mapping, Sequence


MAX_WINDOW_BASES = 1_000_000
MAX_RAW_BYTES = 4 * 1024 * 1024
_BLOCK_SIZE = 1024 * 1024
_MAX_INDEX_LINE = 64 * 1024
_MAX_HEADER = 1024 * 1024
_BASES = b"ACGTRYSWKMBDHVNacgtryswkmbdhvn"
_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)


class ReferenceFastaError(ValueError):
    """The reference or its index cannot be used safely."""


class FastaIndexError(ReferenceFastaError):
    """The FASTA index is malformed or does not match the reference."""


class InvalidReferenceBaseError(ReferenceFastaError):
    """An indexed sequence contains a character outside IUPAC DNA."""


class ReferenceChangedError(ReferenceFastaError):
    """The reference changed since its provenance was computed."""


@dataclass(frozen=True, slots=True)
class _Entry:
    name: str
    length: int
    offset: int
    line_bases: int
    line_width: int

    @property
    def end_offset(self) -> int:
        last = self.length - 1
        return self.offset + (last // self.line_bases) * self.line_width + last % self.line_bases + 1


def _fingerprint(info: os.stat_result) -> tuple[int, int, int, int, int]:
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def _open_regular(path: Path, label: str) -> BinaryIO:
    try:
        info = path.stat()
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"{label} not found: {path}") from exc
    if not stat.S_ISREG(info.st_mode):
        raise ReferenceFastaError(f"{label} is not a regular file: {path}")
    try:
        stream = path.open("rb")
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"{label} not found: {path}") from exc
    if not stat.S_ISREG(os.fstat(stream.fileno()).st_mode):
        stream.close()
        raise ReferenceFastaError(f"{label} is not a regular file: {path}")
    return stream


def _read_index(path: Path) -> dict[str, _Entry]:
    entries: dict[str, _Entry] = {}
    with _open_regular(path, "FASTA index") as stream:
        initial = _fingerprint(os.fstat(stream.fileno()))
        line_number = 0
        while raw := stream.readline(_MAX_INDEX_LINE + 1):
            line_number += 1
            if len(raw) > _MAX_INDEX_LINE:
                raise FastaIndexError(f"FASTA index line {line_number} is too long: {path}")
            fields = raw.removesuffix(b"\n").removesuffix(b"\r").split(b"\t")
            if len(fields) != 5:
                raise FastaIndexError(f"FASTA index line {line_number} must have five tab-separated fields")
            name_bytes = fields[0]
            try:
                name = name_bytes.decode("utf-8")
            except UnicodeDecodeError as exc:
                raise FastaIndexError(f"Invalid contig name on FASTA index line {line_number}") from exc
            if not name or any(ch.isspace() or ord(ch) < 32 or ord(ch) == 127 for ch in name):
                raise FastaIndexError(f"Invalid contig name on FASTA index line {line_number}")
            if name in entries:
                raise FastaIndexError(f"Duplicate contig in FASTA index: {name!r}")
            if not all(field.isdigit() for field in fields[1:]):
                raise FastaIndexError(f"Invalid numeric field on FASTA index line {line_number}")
            try:
                length, offset, line_bases, line_width = map(int, fields[1:])
            except ValueError as exc:
                raise FastaIndexError(f"Invalid numeric field on FASTA index line {line_number}") from exc
            newline_width = line_width - line_bases
            if (length <= 0 or offset <= 0 or line_bases <= 0 or line_bases > length
                    or newline_width not in (0, 1, 2)
                    or (length > line_bases and newline_width == 0)):
                raise FastaIndexError(f"Invalid sequence geometry on FASTA index line {line_number}")
            entries[name] = _Entry(name, length, offset, line_bases, line_width)
        try:
            unchanged = (initial == _fingerprint(os.fstat(stream.fileno()))
                         == _fingerprint(path.stat()))
        except FileNotFoundError as exc:
            raise FastaIndexError(f"FASTA index changed while reading: {path}") from exc
        if not unchanged:
            raise FastaIndexError(f"FASTA index changed while reading: {path}")
    if not entries:
        raise FastaIndexError(f"FASTA index is empty: {path}")
    return entries


def _header_start(stream: BinaryIO, entry: _Entry) -> int:
    stream.seek(entry.offset - 1)
    if stream.read(1) != b"\n":
        raise FastaIndexError(f"Incorrect sequence offset for contig {entry.name!r}")
    pos = entry.offset - 1
    header_start = 0
    while pos:
        block_start = max(0, pos - 8192)
        stream.seek(block_start)
        previous = stream.read(pos - block_start)
        newline = previous.rfind(b"\n")
        if newline >= 0:
            header_start = block_start + newline + 1
            break
        pos = block_start
        if entry.offset - 1 - pos > _MAX_HEADER:
            raise FastaIndexError(f"FASTA header too long for contig {entry.name!r}")
    header_length = entry.offset - 1 - header_start
    if header_length > _MAX_HEADER:
        raise FastaIndexError(f"FASTA header too long for contig {entry.name!r}")
    stream.seek(header_start)
    header = stream.read(header_length).removesuffix(b"\r")
    fields = header[1:].split(None, 1) if header.startswith(b">") else []
    if not fields or fields[0] != entry.name.encode("utf-8"):
        raise FastaIndexError(f"FASTA header does not match indexed contig {entry.name!r}")
    return header_start


def _next_header(stream: BinaryIO, entry: _Entry) -> int | None:
    stream.seek(entry.end_offset)
    first = stream.read(1)
    if not first:
        return None
    if first == b"\r":
        if stream.read(1) != b"\n":
            raise FastaIndexError(f"Invalid line ending after contig {entry.name!r}")
        ending = b"\r\n"
    elif first == b"\n":
        ending = b"\n"
    else:
        raise FastaIndexError(f"Indexed length does not match contig {entry.name!r}")
    if len(ending) != entry.line_width - entry.line_bases:
        raise FastaIndexError(f"Inconsistent line ending for contig {entry.name!r}")
    position = stream.tell()
    next_byte = stream.read(1)
    if next_byte not in (b"", b">"):
        raise FastaIndexError(f"Indexed length does not end at a FASTA record boundary: {entry.name!r}")
    return position if next_byte else None


def _validate_fragment(entry: _Entry, fragment: bytes, start: int) -> None:
    newline_width = entry.line_width - entry.line_bases
    relative = (start - entry.offset) % entry.line_width
    for char, column in ((b"\r", entry.line_bases),
                         (b"\n", entry.line_bases + (newline_width == 2))):
        expected = (newline_width == 2 if char == b"\r" else newline_width != 0)
        positions = fragment[(column - relative) % entry.line_width::entry.line_width] if expected else b""
        if positions != char * len(positions) or fragment.count(char) != len(positions):
            raise FastaIndexError(f"Invalid indexed line layout for contig {entry.name!r}")
    invalid = fragment.translate(None, _BASES + b"\r\n")
    if invalid:
        byte = invalid[:1]
        position = start + fragment.find(byte)
        raise InvalidReferenceBaseError(
            f"Invalid DNA base {byte!r} in contig {entry.name!r} at FASTA byte {position}"
        )


class ReferenceFasta:
    """A validated, immutable view of one local uncompressed FASTA and its FAI.

    ``max_window_bases`` may lower, but not exceed, ``MAX_WINDOW_BASES``.
    ``path``, ``index_path`` (absolute supplied paths without resolving
    symlinks), ``sha256``, ``contigs`` (name to length), and
    ``max_window_bases`` are read-only. Changes to the reference are rejected.
    Index and reference validation, including SHA-256, is performed once at
    construction; fetches are bounded and use independent file handles.
    """

    def __init__(
        self,
        path: str | os.PathLike[str],
        *,
        index_path: str | os.PathLike[str] | None = None,
        max_window_bases: int = MAX_WINDOW_BASES,
    ) -> None:
        if type(max_window_bases) is not int:
            raise TypeError("max_window_bases must be an integer")
        if not 1 <= max_window_bases <= MAX_WINDOW_BASES:
            raise ValueError(f"max_window_bases must be between 1 and {MAX_WINDOW_BASES}")
        self._path = Path(path).expanduser().absolute()
        self._index_path = (Path(index_path).expanduser().absolute() if index_path is not None
                            else Path(f"{self._path}.fai"))
        self._max_window_bases = max_window_bases
        with _open_regular(self._path, "Reference FASTA") as stream:
            self._identity = _fingerprint(os.fstat(stream.fileno()))
            if stream.read(2) == b"\x1f\x8b":
                raise ReferenceFastaError("Reference FASTA must be uncompressed")
            entries = _read_index(self._index_path)
            ordered = sorted(entries.values(), key=lambda entry: entry.offset)
            next_header: int | None = 0
            for entry in ordered:
                if entry.end_offset > self._identity[2]:
                    raise FastaIndexError(f"Indexed sequence exceeds reference: {entry.name!r}")
                if next_header is None or _header_start(stream, entry) != next_header:
                    raise FastaIndexError(f"FASTA index does not match record order or boundaries: {entry.name!r}")
                next_header = _next_header(stream, entry)
            if next_header is not None:
                raise FastaIndexError("FASTA index does not include every reference record")
            self._entries = MappingProxyType(entries)
            self._contigs = MappingProxyType({name: entry.length for name, entry in entries.items()})

            stream.seek(0)
            digest = hashlib.sha256()
            chunk_start = 0
            entry_index = 0
            while chunk := stream.read(_BLOCK_SIZE):
                digest.update(chunk)
                chunk_end = chunk_start + len(chunk)
                while entry_index < len(ordered) and ordered[entry_index].end_offset <= chunk_start:
                    entry_index += 1
                current = entry_index
                while current < len(ordered) and ordered[current].offset < chunk_end:
                    entry = ordered[current]
                    start = max(chunk_start, entry.offset)
                    end = min(chunk_end, entry.end_offset)
                    if start < end:
                        _validate_fragment(entry, chunk[start - chunk_start:end - chunk_start], start)
                    if entry.end_offset > chunk_end:
                        break
                    current += 1
                chunk_start = chunk_end
            self._ensure_unchanged(stream)
            self._sha256 = digest.hexdigest()

    def _ensure_unchanged(self, stream: BinaryIO) -> None:
        try:
            unchanged = (self._identity == _fingerprint(os.fstat(stream.fileno()))
                         == _fingerprint(self._path.stat()))
        except FileNotFoundError as exc:
            raise ReferenceChangedError(f"Reference FASTA disappeared: {self._path}") from exc
        if not unchanged:
            raise ReferenceChangedError(f"Reference FASTA changed: {self._path}")

    @property
    def path(self) -> Path:
        return self._path

    @property
    def index_path(self) -> Path:
        return self._index_path

    @property
    def sha256(self) -> str:
        return self._sha256

    @property
    def contigs(self) -> Mapping[str, int]:
        return self._contigs

    @property
    def max_window_bases(self) -> int:
        return self._max_window_bases

    @property
    def size_bytes(self) -> int:
        """Byte length of the validated reference file."""
        return self._identity[2]

    def indexed_fasta_bytes(self, start: int, end: int) -> bytes:
        """Read a bounded byte range of the validated FASTA for indexed clients."""
        if type(start) is not int or type(end) is not int:
            raise TypeError("byte offsets must be integers")
        if not 0 <= start <= end <= self.size_bytes or end - start > MAX_RAW_BYTES:
            raise ValueError("Invalid or oversized FASTA byte range")
        try:
            stream = _open_regular(self._path, "Reference FASTA")
        except FileNotFoundError as exc:
            raise ReferenceChangedError(f"Reference FASTA disappeared: {self._path}") from exc
        with stream:
            self._ensure_unchanged(stream)
            stream.seek(start)
            data = stream.read(end - start)
            self._ensure_unchanged(stream)
            if len(data) != end - start:
                raise ReferenceChangedError(f"Reference FASTA was truncated: {self._path}")
            return data

    def indexed_fasta_index(self, contigs: Sequence[str] | None = None) -> str:
        """Return validated index entries, optionally restricted to exact contigs."""
        self.indexed_fasta_bytes(0, 0)
        selected = None if contigs is None else set(contigs)
        if selected is not None:
            missing = selected.difference(self._entries)
            if missing:
                raise KeyError(f"Exact contig not found in FASTA index: {sorted(missing)[0]!r}")
        return "".join(f"{entry.name}\t{entry.length}\t{entry.offset}\t"
                       f"{entry.line_bases}\t{entry.line_width}\n"
                       for entry in self._entries.values() if selected is None or entry.name in selected)

    def fetch(self, contig: str, start: int, end: int, *, strand: str = "+") -> str:
        """Return [start, end) on an exact contig.

        The default '+' strand returns reference orientation; '-' returns its
        reverse complement. Empty intervals, including at the contig end, are
        valid. Missing contigs raise KeyError; invalid coordinates, strand, or
        window size raise ValueError, and non-integer coordinates raise TypeError.
        """
        if not isinstance(contig, str):
            raise TypeError("contig must be a string")
        try:
            entry = self._entries[contig]
        except KeyError:
            raise KeyError(f"Exact contig not found in FASTA index: {contig!r}") from None
        if type(start) is not int or type(end) is not int:
            raise TypeError("start and end must be integers")
        if start < 0 or end < start or end > entry.length:
            raise ValueError(f"Out-of-bounds interval [{start}, {end}) for {contig!r} (length {entry.length})")
        if end - start > self._max_window_bases:
            raise ValueError(f"Window exceeds maximum of {self._max_window_bases} bases")
        if strand not in ("+", "-"):
            raise ValueError("strand must be '+' or '-'")
        try:
            stream = _open_regular(self._path, "Reference FASTA")
        except FileNotFoundError as exc:
            raise ReferenceChangedError(f"Reference FASTA disappeared: {self._path}") from exc
        with stream:
            self._ensure_unchanged(stream)
            if start == end:
                return ""
            byte_start = entry.offset + (start // entry.line_bases) * entry.line_width + start % entry.line_bases
            last = end - 1
            byte_end = entry.offset + (last // entry.line_bases) * entry.line_width + last % entry.line_bases + 1
            stream.seek(byte_start)
            fragment = stream.read(byte_end - byte_start)
            if len(fragment) != byte_end - byte_start:
                raise ReferenceChangedError(f"Reference FASTA was truncated: {self._path}")
            _validate_fragment(entry, fragment, byte_start)
            self._ensure_unchanged(stream)
        sequence = fragment.replace(b"\r", b"").replace(b"\n", b"").decode("ascii")
        if len(sequence) != end - start:
            raise FastaIndexError(f"Indexed length does not match contig {contig!r}")
        return sequence if strand == "+" else sequence.translate(_COMPLEMENT)[::-1]
