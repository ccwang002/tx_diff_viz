"""Explicit, non-destructive region-index migration for a v1 cDOT index.

``build_region_index(database, sidecar)`` streams the existing database once.
It never changes the database and never replaces an existing sidecar. Region
queries require that sidecar; opening a provider does not build one.

The sidecar is bound to the database's device, inode, size, modification time,
and change time. Copying or replacing the database, moving it to another
machine, or changing its metadata can invalidate the sidecar even when the
contents are identical. A copied sidecar alone can still refer to the original
database. After moving a database, explicitly build a new sidecar at a new
path; neither the original database nor an existing sidecar is overwritten.

The equivalent explicit CLI command is::

    python -m tx_diff_vis index-regions --index data/cdot.sqlite --out data/cdot-regions.sqlite

This is a potentially long-running local operation, not an application-startup
step. It does not rebuild the cDOT annotation database or fetch data.
"""
from __future__ import annotations

import json
import os
import sqlite3
import uuid
from pathlib import Path
from typing import Iterator

from .cdot_index import CdotIndex, CdotIndexError


_APPLICATION_ID = 0x54445249
_VERSION = 1
_MAX_COORD = 2**31 - 1


def _identity(path: Path) -> list[int]:
    for suffix in ("-wal", "-journal"):
        if Path(f"{path}{suffix}").exists():
            raise CdotIndexError(
                f"The cDOT database has a SQLite {suffix} file; close writers and checkpoint it first."
            )
    stat = path.stat()
    return [stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns]


def _span(alignment: dict) -> tuple[int, int]:
    start, stop = alignment.get("start"), alignment.get("stop")
    if start is None or stop is None:
        exons = alignment.get("exons")
        if not exons:
            raise CdotIndexError("Cannot index an alignment without exons or explicit bounds.")
        start, stop = exons[0][0], exons[-1][1]
    if type(start) is not int or type(stop) is not int or not 0 <= start < stop <= _MAX_COORD:
        raise CdotIndexError("Alignment bounds must be increasing nonnegative 32-bit integers.")
    return start, stop


def build_region_index(database: str | Path, sidecar: str | Path) -> None:
    """Create a versioned rtree_i32 sidecar for an existing index, offline.

    The operation may require substantial disk space and time. A failure leaves
    both the source database and any existing destination unchanged. The
    sidecar is tied to this database file's local filesystem identity and
    must be rebuilt if that identity changes, including when it is copied.
    """
    source = Path(database).expanduser().resolve(strict=True)
    target = Path(sidecar).expanduser().absolute()
    if target.exists():
        raise FileExistsError(target)
    before = _identity(source)
    staging = target.with_name(f".{target.name}.{uuid.uuid4().hex}.building")
    fd = os.open(staging, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    os.close(fd)
    dest: sqlite3.Connection | None = None
    try:
        with CdotIndex(source) as index:
            dest = sqlite3.connect(staging)
            dest.execute("PRAGMA journal_mode=DELETE")
            dest.execute("PRAGMA temp_store=FILE")
            dest.execute("PRAGMA cache_size=-8192")
            dest.executescript(f"""
                PRAGMA application_id={_APPLICATION_ID};
                PRAGMA user_version={_VERSION};
                CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT NOT NULL);
                CREATE TABLE contigs (id INTEGER PRIMARY KEY, assembly TEXT NOT NULL,
                    contig TEXT NOT NULL, UNIQUE(assembly, contig));
                CREATE TABLE placements (id INTEGER PRIMARY KEY, source_id INTEGER NOT NULL,
                    accession TEXT NOT NULL, kind TEXT NOT NULL, alignment_index INTEGER NOT NULL);
                CREATE VIRTUAL TABLE spans USING rtree_i32(id, start, stop, contig_min, contig_max);
            """)
            dest.execute("BEGIN")
            dest.execute("INSERT INTO metadata VALUES ('source_identity', ?)", (json.dumps(before),))
            contigs: dict[tuple[str, str], int] = {}
            previous = None
            transcript = None
            rows = index._conn.execute("""
                SELECT a.source_id, a.accession, a.assembly, a.contig, a.kind,
                       a.alignment_index, t.raw_json
                FROM alignments a JOIN transcripts t
                  ON t.source_id=a.source_id AND t.accession=a.accession
                WHERE a.assembly IN ('GRCh37', 'GRCh38')
                ORDER BY a.source_id, a.accession
            """)
            for row in rows:
                key = (row["source_id"], row["accession"])
                if key != previous:
                    transcript = json.loads(row["raw_json"])
                    previous = key
                assert transcript is not None
                build = transcript["genome_builds"][row["assembly"]]
                alignment = (build if row["kind"] == "primary" else
                             build["alt_alignments"][row["contig"]][row["alignment_index"]])
                start, stop = _span(alignment)
                contig_key = (row["assembly"], row["contig"])
                contig_id = contigs.get(contig_key)
                if contig_id is None:
                    contig_id = dest.execute("INSERT INTO contigs(assembly,contig) VALUES (?,?)",
                                             contig_key).lastrowid
                    assert contig_id is not None and contig_id <= _MAX_COORD
                    contigs[contig_key] = contig_id
                placement_id = dest.execute(
                    "INSERT INTO placements(source_id,accession,kind,alignment_index) VALUES (?,?,?,?)",
                    (row["source_id"], row["accession"], row["kind"], row["alignment_index"]),
                ).lastrowid
                dest.execute("INSERT INTO spans VALUES (?,?,?,?,?)",
                             (placement_id, start, stop, contig_id, contig_id))
            if _identity(source) != before:
                raise CdotIndexError("The cDOT database changed while its region index was built.")
            dest.commit()
            dest.close()
            dest = None
        if _identity(source) != before:
            raise CdotIndexError("The cDOT database changed while its region index was built.")
        os.link(staging, target)
        staging.unlink()
    finally:
        if dest is not None:
            dest.close()
        staging.unlink(missing_ok=True)
        staging.with_name(staging.name + "-journal").unlink(missing_ok=True)


class CdotRegionIndex:
    """Read-only region lookup; create a separate handle per thread."""

    def __init__(self, database: str | Path, sidecar: str | Path):
        source = Path(database).expanduser().resolve(strict=True)
        self._source = source
        uri = Path(sidecar).expanduser().resolve(strict=True).as_uri() + "?mode=ro"
        self._conn = sqlite3.connect(uri, uri=True)
        self._conn.row_factory = sqlite3.Row
        try:
            app = self._conn.execute("PRAGMA application_id").fetchone()[0]
            version = self._conn.execute("PRAGMA user_version").fetchone()[0]
            if (app, version) != (_APPLICATION_ID, _VERSION):
                raise CdotIndexError("Unsupported cDOT region-index format.")
            row = self._conn.execute(
                "SELECT value FROM metadata WHERE key='source_identity'").fetchone()
            self._source_identity = json.loads(row[0]) if row is not None else None
            if self._source_identity != _identity(source):
                raise CdotIndexError("The region index does not match the current cDOT database.")
        except BaseException:
            self._conn.close()
            raise

    def close(self) -> None:
        self._conn.close()

    def __enter__(self) -> CdotRegionIndex:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    def _verify_source(self) -> None:
        if _identity(self._source) != self._source_identity:
            raise CdotIndexError("The region index does not match the current cDOT database.")

    def overlapping(self, assembly: str, contig: str, start: int, end: int) -> Iterator[sqlite3.Row]:
        """Yield placements with start <= end and stop > start (cDOT region semantics).

        Callers must discard already yielded rows if a later staleness check
        raises: streaming cannot retract results after a database change.
        """
        if type(start) is not int or type(end) is not int or not 0 <= start <= end <= _MAX_COORD:
            raise ValueError("Region must have nonnegative ordered 32-bit integer coordinates.")
        self._verify_source()
        row = self._conn.execute("SELECT id FROM contigs WHERE assembly=? AND contig=?",
                                 (assembly, contig)).fetchone()
        if row is None:
            self._verify_source()
            return
        contig_id = row[0]
        yield from self._conn.execute("""
            SELECT p.source_id,p.accession,p.kind,p.alignment_index, s.start,s.stop
            FROM spans s JOIN placements p ON p.id=s.id
            WHERE s.contig_min<=? AND s.contig_max>=? AND s.start<=? AND s.stop>?
            ORDER BY p.accession,p.source_id,p.kind,p.alignment_index
        """, (contig_id, contig_id, end, start))
        self._verify_source()
