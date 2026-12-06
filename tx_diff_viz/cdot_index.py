"""Local, streaming cDOT 0.2.39 annotation index.

Build explicitly, before starting an application, with local files only::

    build_index("data/cdot.sqlite", [
        CdotSource("data/ensembl.json.gz", "Ensembl"),
        CdotSource("data/refseq.json.gz", "RefSeq"),
    ])
    with CdotIndex("data/cdot.sqlite") as index:
        candidates = index.lookup("NM_004333.6", "GRCh38", source="RefSeq")

Lookups use exact identifiers and build names, never substitute versions/builds,
and return *all* alignments and source snapshots.  A record key identifies one
alignment within a source file by its full compressed-file SHA-256; it is stable
across rebuilds and paths. ``get`` retrieves that specific candidate. ``iter_gene``
performs an exact, case-sensitive cDOT gene-name search without accumulating all
the results in memory.

Raw transcript and gene dictionaries are preserved without interpreting
coordinates, gaps, mismatch warnings or partial flags. ``transcript_json`` is
the lossless re-encoded JSON value (not the original whitespace); it preserves
decimal number precision even when Python's usual JSON float decoding cannot.
An alternate alignment's contig is its key in cDOT's ``alt_alignments``; its
index is zero-based *within that contig*. Build-level warnings/mismatch fields
belong to the raw build object, not necessarily to each alternate alignment.

Building holds at most one transcript, gene, or JSON token and a small SQLite
cache in memory, not the source document. The database and its SQLite journal
are staged next to the destination and are published only after a successful
commit. Existing destinations are left untouched unless ``overwrite=True``.
Neither build nor lookup downloads data or fetches sequences.
"""
from __future__ import annotations

import base64
import gzip
import hashlib
import json
import os
import re
import sqlite3
import uuid
import zlib
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path
from typing import Any, Iterator, Literal, Sequence


# Persisted record keys use this marker; retain it across the package rename.
_FORMAT = "tx-diff-vis-cdot-index-v1"
_APPLICATION_ID = 0x54444349
_SCHEMA_VERSION = 1
_CHUNK_SIZE = 64 * 1024


class CdotIndexError(ValueError):
    """An input or index is invalid; an incomplete index is never published."""


@dataclass(frozen=True)
class CdotSource:
    """A local cDOT JSON(.gz) and its explicitly supplied source family.

    ``cdot_version`` is the expected top-level version, not a claimed original
    Ensembl/RefSeq annotation release.
    """

    path: str | Path
    source: str
    cdot_version: str = "0.2.39"


@dataclass(frozen=True)
class CdotProvenance:
    path: str
    sha256: str
    cdot_version: str
    declared_genome_builds: list[str]
    metadata: Any


@dataclass(frozen=True)
class CdotCandidate:
    record_key: str
    accession: str
    source: str
    release: str
    assembly: str
    transcript: dict[str, Any]
    transcript_json: str
    annotation_sha256: str
    contig: str
    alignment_kind: Literal["primary", "alternate"]
    alignment_index: int
    alignment: dict[str, Any]
    gene_id: str | None
    gene_name: str | None
    hgnc: str | None
    gene: dict[str, Any] | None
    provenance: CdotProvenance


def _family(source: str) -> str:
    if not isinstance(source, str):
        raise CdotIndexError("Source family must be Ensembl or RefSeq.")
    families = {"ensembl": "Ensembl", "refseq": "RefSeq"}
    try:
        return families[source.casefold()]
    except KeyError:
        raise CdotIndexError("Source family must be Ensembl or RefSeq.") from None


class _UniqueDict(dict):
    def __setitem__(self, key: str, value: Any) -> None:
        if key in self:
            raise CdotIndexError(f"Duplicate JSON object key {key!r}.")
        super().__setitem__(key, value)


class _HashingReader:
    def __init__(self, stream: Any):
        self.stream = stream
        self.digest = hashlib.sha256()
        self.size = 0

    def read(self, size: int = -1) -> bytes:
        data = self.stream.read(size)
        self.digest.update(data)
        self.size += len(data)
        return data


class _ErrorDeferringReader:
    """Deliver EOF to ijson before propagating a decompression/read error."""

    def __init__(self, stream: Any):
        self.stream = stream
        self.error: OSError | EOFError | zlib.error | None = None

    def read(self, size: int = -1) -> bytes:
        if self.error is not None:
            return b""
        try:
            return self.stream.read(size)
        except (OSError, EOFError, zlib.error) as exc:
            self.error = exc
            return b""


class _BoundaryReader:
    """Keep ijson's pure-Python lexer from retaining earlier completed tokens."""

    _outside = re.compile(rb'["{}\[\],: \t\r\n]')

    def __init__(self, stream: _ErrorDeferringReader):
        self.stream = stream
        self.buffer = bytearray()
        self.scanned = 0
        self.in_string = False
        self.safe_end = 0
        self.eof = False

    def read(self, size: int = -1) -> bytes:
        if size == 0:
            return b""
        size = min(size if size > 0 else _CHUNK_SIZE, _CHUNK_SIZE)
        while not self.safe_end and not self.eof:
            chunk = self.stream.read(size)
            if not chunk:
                self.eof = True
                break
            self.buffer.extend(chunk)
            while self.scanned < len(self.buffer):
                if self.in_string:
                    quote = self.buffer.find(b'"', self.scanned)
                    if quote < 0:
                        self.scanned = len(self.buffer)
                        break
                    back = quote - 1
                    while back >= 0 and self.buffer[back] == 92:
                        back -= 1
                    self.scanned = quote + 1
                    if (quote - back - 1) % 2 == 0:
                        self.in_string = False
                else:
                    match = self._outside.search(self.buffer, self.scanned)
                    if match is None:
                        self.scanned = len(self.buffer)
                        break
                    self.scanned = match.end()
                    if match.group() == b'"':
                        self.in_string = True
                    else:
                        self.safe_end = self.scanned
        end = self.safe_end or len(self.buffer)
        data = bytes(self.buffer[:end])
        del self.buffer[:end]
        self.scanned -= end
        self.safe_end = 0
        return data


def _json_tokens(value: Any) -> Iterator[str]:
    if value is None:
        yield "null"
    elif value is True:
        yield "true"
    elif value is False:
        yield "false"
    elif isinstance(value, str):
        yield json.dumps(value, ensure_ascii=True)
    elif isinstance(value, (int, Decimal)):
        yield str(value)
    elif isinstance(value, list):
        yield "["
        for index, item in enumerate(value):
            if index:
                yield ","
            yield from _json_tokens(item)
        yield "]"
    elif isinstance(value, dict):
        yield "{"
        for index, (key, item) in enumerate(value.items()):
            if index:
                yield ","
            yield json.dumps(key, ensure_ascii=True)
            yield ":"
            yield from _json_tokens(item)
        yield "}"
    else:
        raise CdotIndexError(f"Unexpected JSON value type: {type(value).__name__}.")


def _json_text(value: Any) -> str:
    return "".join(_json_tokens(value))


def _next(events: Iterator[tuple[str, Any]]) -> tuple[str, Any]:
    try:
        return next(events)
    except StopIteration:
        raise CdotIndexError("Unexpected end of cDOT JSON.") from None


def _value(first: tuple[str, Any], events: Iterator[tuple[str, Any]], ijson: Any) -> Any:
    builder = ijson.common.ObjectBuilder(map_type=_UniqueDict)
    event, value = first
    builder.event(event, value)
    if event not in ("start_map", "start_array"):
        return builder.value
    depth = 1
    while depth:
        event, value = _next(events)
        builder.event(event, value)
        if event in ("start_map", "start_array"):
            depth += 1
        elif event in ("end_map", "end_array"):
            depth -= 1
    return builder.value


def _skip(first: tuple[str, Any], events: Iterator[tuple[str, Any]]) -> None:
    if first[0] not in ("start_map", "start_array"):
        return
    depth = 1
    while depth:
        event, _ = _next(events)
        if event in ("start_map", "start_array"):
            depth += 1
        elif event in ("end_map", "end_array"):
            depth -= 1


def _save_metadata(
    conn: sqlite3.Connection, source_id: int,
    first: tuple[str, Any], events: Iterator[tuple[str, Any]],
) -> None:
    """Write a JSON value in chunks, without materializing a large metadata object."""
    buffer = ""
    sequence = 0

    def emit(text: str) -> None:
        nonlocal buffer, sequence
        position = 0
        while position < len(text):
            needed = _CHUNK_SIZE - len(buffer)
            buffer += text[position:position + needed]
            position += needed
            if len(buffer) == _CHUNK_SIZE:
                conn.execute("INSERT INTO metadata_chunks VALUES (?, ?, ?)",
                             (source_id, sequence, buffer))
                sequence += 1
                buffer = ""

    # Each frame is [container kind, first item]. Map values follow their key.
    stack: list[list[Any]] = []
    current = first
    while True:
        event, value = current
        if event == "map_key":
            frame = stack[-1]
            if not frame[1]:
                emit(",")
            frame[1] = False
            emit(json.dumps(value, ensure_ascii=True))
            emit(":")
        elif event in ("end_map", "end_array"):
            emit("}" if event == "end_map" else "]")
            stack.pop()
            if not stack:
                break
        else:
            if stack and stack[-1][0] == "array":
                if not stack[-1][1]:
                    emit(",")
                stack[-1][1] = False
            if event == "start_map":
                emit("{")
                stack.append(["map", True])
            elif event == "start_array":
                emit("[")
                stack.append(["array", True])
            elif event in ("string", "number", "boolean", "null"):
                emit(_json_text(value))
                if not stack:
                    break
            else:
                raise CdotIndexError(f"Unexpected metadata JSON event {event!r}.")
        current = _next(events)
    if buffer:
        conn.execute("INSERT INTO metadata_chunks VALUES (?, ?, ?)",
                     (source_id, sequence, buffer))


def _optional_string(data: dict[str, Any], field: str, accession: str) -> str | None:
    value = data.get(field)
    if value is not None and not isinstance(value, str):
        raise CdotIndexError(f"{accession}: {field} must be a string or null.")
    return value


def _valid_alignment(data: Any, label: str, *, primary: bool) -> None:
    if not isinstance(data, dict):
        raise CdotIndexError(f"{label}: alignment must be an object.")
    if primary and (not isinstance(data.get("contig"), str) or not data["contig"]):
        raise CdotIndexError(f"{label}: primary alignment requires a contig.")
    if data.get("strand") not in ("+", "-") or not isinstance(data.get("exons"), list):
        raise CdotIndexError(f"{label}: alignment requires a strand and exons array.")


def _insert_transcript(conn: sqlite3.Connection, source_id: int,
                       accession: str, transcript: Any) -> None:
    if not isinstance(transcript, dict) or transcript.get("id") != accession or not accession:
        raise CdotIndexError(f"Transcript key {accession!r} and record ID must match.")
    builds = transcript.get("genome_builds")
    if not isinstance(builds, dict):
        raise CdotIndexError(f"{accession}: genome_builds must be an object.")
    try:
        conn.execute(
            "INSERT INTO transcripts VALUES (?, ?, ?, ?, ?, ?)",
            (source_id, accession, _optional_string(transcript, "gene_version", accession),
             _optional_string(transcript, "gene_name", accession),
             _optional_string(transcript, "hgnc", accession), _json_text(transcript)),
        )
    except sqlite3.IntegrityError as exc:
        raise CdotIndexError(f"Duplicate transcript accession {accession!r}.") from exc
    for build, data in builds.items():
        if not isinstance(build, str) or not build:
            raise CdotIndexError(f"{accession}: genome build name must be nonempty.")
        label = f"{accession} / {build}"
        _valid_alignment(data, label, primary=True)
        conn.execute("INSERT INTO alignments VALUES (?, ?, ?, ?, 'primary', 0)",
                     (source_id, accession, build, data["contig"]))
        alternatives = data.get("alt_alignments")
        if alternatives is None:
            continue
        if not isinstance(alternatives, dict):
            raise CdotIndexError(f"{label}: alt_alignments must be an object or null.")
        for contig, alignments in alternatives.items():
            if not contig or not isinstance(alignments, list):
                raise CdotIndexError(f"{label}: invalid alternate alignment group.")
            for index, alignment in enumerate(alignments):
                _valid_alignment(alignment, f"{label} / {contig}[{index}]", primary=False)
                conn.execute("INSERT INTO alignments VALUES (?, ?, ?, ?, 'alternate', ?)",
                             (source_id, accession, build, contig, index))


def _consume_mapping(conn: sqlite3.Connection, source_id: int, section: str,
                     first: tuple[str, Any], events: Iterator[tuple[str, Any]],
                     ijson: Any) -> None:
    if first[0] != "start_map":
        raise CdotIndexError(f"cDOT {section} must be an object.")
    while True:
        event, key = _next(events)
        if event == "end_map":
            break
        if event != "map_key":
            raise CdotIndexError(f"Invalid cDOT {section} object.")
        value = _value(_next(events), events, ijson)
        if section == "transcripts":
            _insert_transcript(conn, source_id, key, value)
        else:
            if not isinstance(value, dict) or not key:
                raise CdotIndexError(f"Invalid cDOT gene record {key!r}.")
            try:
                conn.execute("INSERT INTO genes VALUES (?, ?, ?)",
                             (source_id, key, _json_text(value)))
            except sqlite3.IntegrityError as exc:
                raise CdotIndexError(f"Duplicate gene ID {key!r}.") from exc


def _ingest(conn: sqlite3.Connection, source: CdotSource, ijson: Any) -> None:
    family = _family(source.source)
    path = Path(source.path).expanduser().resolve(strict=True)
    cursor = conn.execute("INSERT INTO sources (family, path) VALUES (?, ?)",
                          (family, str(path)))
    source_id = cursor.lastrowid
    assert source_id is not None
    seen: set[str] = set()
    declared_version: Any = None
    declared_builds: Any = None
    with path.open("rb") as raw:
        before = os.fstat(raw.fileno())
        hashed = _HashingReader(raw)
        stream = gzip.GzipFile(fileobj=hashed, mode="rb") if path.suffix == ".gz" else hashed
        reader = _ErrorDeferringReader(stream)
        parser_input = _BoundaryReader(reader) if ijson.backend == "python" else reader
        events = None
        try:
            events = iter(ijson.basic_parse(parser_input))
            if _next(events)[0] != "start_map":
                raise CdotIndexError(f"{path}: cDOT JSON root must be an object.")
            while True:
                event, key = _next(events)
                if event == "end_map":
                    break
                if event != "map_key":
                    raise CdotIndexError(f"{path}: invalid cDOT JSON root.")
                first = _next(events)
                if key in ("transcripts", "genes", "cdot_version", "genome_builds", "metadata"):
                    if key in seen:
                        raise CdotIndexError(f"{path}: duplicate top-level {key!r}.")
                    seen.add(key)
                    if key in ("transcripts", "genes"):
                        _consume_mapping(conn, source_id, key, first, events, ijson)
                    elif key == "metadata":
                        _save_metadata(conn, source_id, first, events)
                    elif key == "cdot_version":
                        declared_version = _value(first, events, ijson)
                    else:
                        declared_builds = _value(first, events, ijson)
                else:
                    _skip(first, events)
            if next(events, None) is not None:
                raise CdotIndexError(f"{path}: trailing JSON content.")
            if reader.error is not None:
                raise CdotIndexError(f"Unable to read cDOT JSON: {reader.error}") from reader.error
        finally:
            if events is not None and hasattr(events, "close"):
                try:
                    events.close()
                except ijson.JSONError:
                    pass
            if stream is not hashed:
                stream.close()
        after = os.fstat(raw.fileno())
    if (before.st_size, before.st_mtime_ns, before.st_ctime_ns) != (
            after.st_size, after.st_mtime_ns, after.st_ctime_ns) or hashed.size != after.st_size:
        raise CdotIndexError(f"{path}: source file changed or was not completely read.")
    if "transcripts" not in seen:
        raise CdotIndexError(f"{path}: missing top-level transcripts object.")
    if declared_version != source.cdot_version:
        raise CdotIndexError(
            f"{path}: expected cDOT version {source.cdot_version!r}, found {declared_version!r}.")
    if not isinstance(declared_builds, list) or not all(
            isinstance(build, str) and build for build in declared_builds):
        raise CdotIndexError(f"{path}: top-level genome_builds must be an array of names.")
    try:
        conn.execute(
            "UPDATE sources SET sha256=?, cdot_version=?, builds_json=? WHERE id=?",
            (hashed.digest.hexdigest(), declared_version, _json_text(declared_builds), source_id),
        )
    except sqlite3.IntegrityError as exc:
        raise CdotIndexError(f"Duplicate {family} source file: {path}.") from exc


_SCHEMA = """
PRAGMA application_id = 1413759817;
PRAGMA user_version = 1;
CREATE TABLE sources (
    id INTEGER PRIMARY KEY, family TEXT NOT NULL, path TEXT NOT NULL,
    sha256 TEXT, cdot_version TEXT, builds_json TEXT,
    UNIQUE(family, sha256)
);
CREATE TABLE transcripts (
    source_id INTEGER NOT NULL, accession TEXT NOT NULL, gene_id TEXT,
    gene_name TEXT, hgnc TEXT, raw_json TEXT NOT NULL,
    PRIMARY KEY (source_id, accession)
) WITHOUT ROWID;
CREATE TABLE genes (
    source_id INTEGER NOT NULL, gene_id TEXT NOT NULL, raw_json TEXT NOT NULL,
    PRIMARY KEY (source_id, gene_id)
) WITHOUT ROWID;
CREATE TABLE alignments (
    source_id INTEGER NOT NULL, accession TEXT NOT NULL, assembly TEXT NOT NULL,
    contig TEXT NOT NULL, kind TEXT NOT NULL, alignment_index INTEGER NOT NULL,
    PRIMARY KEY (source_id, accession, assembly, kind, contig, alignment_index)
) WITHOUT ROWID;
CREATE TABLE metadata_chunks (
    source_id INTEGER NOT NULL, ordinal INTEGER NOT NULL, chunk TEXT NOT NULL,
    PRIMARY KEY (source_id, ordinal)
) WITHOUT ROWID;
CREATE INDEX alignments_lookup ON alignments(accession, assembly);
CREATE INDEX transcripts_gene ON transcripts(gene_name, source_id, accession);
"""


def build_index(path: str | Path, sources: Sequence[CdotSource], *, overwrite: bool = False) -> None:
    """Stream local source files and atomically publish a complete SQLite index.

    Requires ``ijson``; there is deliberately no full-document fallback. The
    parent directory must exist. Duplicate transcript keys, malformed data,
    mismatched cDOT versions, and repeated source files fail the whole build.
    Existing indexes are replaced only when ``overwrite=True``.
    """
    try:
        import ijson
    except ImportError as exc:
        raise CdotIndexError("Building a cDOT index requires the ijson package.") from exc
    if not sources:
        raise CdotIndexError("At least one cDOT source is required.")
    destination = Path(path).expanduser().absolute()
    for source in sources:
        _family(source.source)
        source_path = Path(source.path).expanduser().resolve(strict=True)
        if source_path == destination.resolve() or (
                destination.exists() and os.path.samefile(source_path, destination)):
            raise CdotIndexError("Index destination must not be a source file.")
    if destination.exists() and not overwrite:
        raise FileExistsError(destination)
    staging = destination.with_name(f".{destination.name}.{uuid.uuid4().hex}.building")
    fd = os.open(staging, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    os.close(fd)
    conn: sqlite3.Connection | None = None
    try:
        conn = sqlite3.connect(staging)
        conn.execute("PRAGMA journal_mode=DELETE")
        conn.execute("PRAGMA temp_store=FILE")
        conn.execute("PRAGMA cache_size=-8192")
        conn.executescript(_SCHEMA)
        conn.execute("BEGIN")
        try:
            for source in sources:
                _ingest(conn, source, ijson)
        except (ijson.JSONError, OSError, EOFError, UnicodeError, zlib.error) as exc:
            raise CdotIndexError(f"Unable to read cDOT JSON: {exc}") from exc
        conn.commit()
        conn.close()
        conn = None
        if overwrite:
            os.replace(staging, destination)
        else:
            os.link(staging, destination)
            staging.unlink()
    finally:
        if conn is not None:
            conn.close()
        staging.unlink(missing_ok=True)
        staging.with_name(staging.name + "-journal").unlink(missing_ok=True)


def _record_key(sha256: str, family: str, accession: str, assembly: str,
                kind: str, contig: str, index: int) -> str:
    parts = [_FORMAT, sha256, family, accession, assembly, kind, contig, index]
    payload = json.dumps(parts, ensure_ascii=True, separators=(",", ":")).encode("ascii")
    return "cdot:" + base64.urlsafe_b64encode(payload).decode("ascii").rstrip("=")


class CdotIndex:
    """Read-only handle. Open a separate instance per thread; close when finished."""

    def __init__(self, path: str | Path):
        uri = Path(path).expanduser().resolve().as_uri() + "?mode=ro"
        self._conn = sqlite3.connect(uri, uri=True)
        self._conn.row_factory = sqlite3.Row
        try:
            self._conn.execute("PRAGMA temp_store=FILE")
            self._conn.execute("PRAGMA cache_size=-8192")
            app_id = self._conn.execute("PRAGMA application_id").fetchone()[0]
            version = self._conn.execute("PRAGMA user_version").fetchone()[0]
            if (app_id, version) != (_APPLICATION_ID, _SCHEMA_VERSION):
                raise CdotIndexError("Not a supported cDOT index.")
        except BaseException:
            self._conn.close()
            raise

    def close(self) -> None:
        self._conn.close()

    def __enter__(self) -> CdotIndex:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    def _candidates(self, where: str, args: tuple[Any, ...]) -> Iterator[CdotCandidate]:
        sql = """
            SELECT s.id, s.family, s.path, s.sha256, s.cdot_version, s.builds_json,
                   t.accession, t.gene_id, t.gene_name, t.hgnc, t.raw_json,
                   g.raw_json AS gene_json, a.assembly, a.kind, a.contig, a.alignment_index
            FROM alignments a
            JOIN transcripts t ON t.source_id=a.source_id AND t.accession=a.accession
            JOIN sources s ON s.id=t.source_id
            LEFT JOIN genes g ON g.source_id=t.source_id AND g.gene_id=t.gene_id
            WHERE """ + where + """
            ORDER BY s.family, s.sha256, t.accession,
                     CASE a.kind WHEN 'primary' THEN 0 ELSE 1 END, a.contig, a.alignment_index
        """
        source_id = None
        provenance = None
        for row in self._conn.execute(sql, args):
            transcript = json.loads(row["raw_json"])
            build = transcript["genome_builds"][row["assembly"]]
            alignment = (build if row["kind"] == "primary" else
                         build["alt_alignments"][row["contig"]][row["alignment_index"]])
            if source_id != row["id"]:
                chunks = self._conn.execute(
                    "SELECT chunk FROM metadata_chunks WHERE source_id=? ORDER BY ordinal",
                    (row["id"],))
                metadata_json = "".join(chunk[0] for chunk in chunks)
                provenance = CdotProvenance(
                    path=row["path"], sha256=row["sha256"], cdot_version=row["cdot_version"],
                    declared_genome_builds=json.loads(row["builds_json"]),
                    metadata=json.loads(metadata_json) if metadata_json else None,
                )
                source_id = row["id"]
            assert provenance is not None
            yield CdotCandidate(
                record_key=_record_key(row["sha256"], row["family"], row["accession"],
                                       row["assembly"], row["kind"], row["contig"],
                                       row["alignment_index"]),
                accession=row["accession"], source=row["family"],
                release=f"cDOT-{row['cdot_version']}", assembly=row["assembly"],
                transcript=transcript, transcript_json=row["raw_json"],
                annotation_sha256=row["sha256"], contig=row["contig"],
                alignment_kind=row["kind"], alignment_index=row["alignment_index"],
                alignment=alignment, gene_id=row["gene_id"], gene_name=row["gene_name"],
                hgnc=row["hgnc"], gene=json.loads(row["gene_json"]) if row["gene_json"] else None,
                provenance=provenance,
            )

    def iter_lookup(self, accession: str, build: str, *,
                    source: str | None = None) -> Iterator[CdotCandidate]:
        """Yield exact accession/build matches without selecting among alignments."""
        where = "t.accession=? AND a.assembly=?"
        args: tuple[Any, ...] = (accession, build)
        if source is not None:
            where += " AND s.family=?"
            args += (_family(source),)
        return self._candidates(where, args)

    def lookup(self, accession: str, build: str, *,
               source: str | None = None) -> list[CdotCandidate]:
        """Return all exact accession/build candidates; no match returns ``[]``."""
        return list(self.iter_lookup(accession, build, source=source))

    def iter_gene(self, gene_name: str, build: str, *,
                  source: str | None = None) -> Iterator[CdotCandidate]:
        """Yield candidates for an exact, case-sensitive cDOT transcript gene name."""
        where = "t.gene_name=? AND a.assembly=?"
        args: tuple[Any, ...] = (gene_name, build)
        if source is not None:
            where += " AND s.family=?"
            args += (_family(source),)
        return self._candidates(where, args)

    def get(self, record_key: str) -> CdotCandidate | None:
        """Resolve a key returned by this index, or ``None`` if it is absent."""
        try:
            if not isinstance(record_key, str) or not record_key.startswith("cdot:"):
                raise ValueError
            encoded = record_key[5:]
            decoded = base64.b64decode(encoded + "=" * (-len(encoded) % 4),
                                       altchars=b"-_", validate=True)
            parts = json.loads(decoded)
            if not isinstance(parts, list) or len(parts) != 8 or parts[0] != _FORMAT:
                raise ValueError
            _, sha, family, accession, build, kind, contig, index = parts
            if not all(isinstance(item, str) for item in
                       (sha, family, accession, build, kind, contig)) or type(index) is not int:
                raise ValueError
            if _record_key(sha, family, accession, build, kind, contig, index) != record_key:
                raise ValueError
        except (ValueError, TypeError, UnicodeDecodeError, json.JSONDecodeError):
            raise CdotIndexError("Invalid cDOT record key.") from None
        return next(self._candidates(
            "s.sha256=? AND s.family=? AND t.accession=? AND a.assembly=? "
            "AND a.kind=? AND a.contig=? AND a.alignment_index=?",
            (sha, family, accession, build, kind, contig, index)), None)
