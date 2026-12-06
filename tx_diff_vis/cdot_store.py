"""Dependency-free SQLite selection for the optional cDOT HGVS adapter.

Each operation opens its own read-only connections. Transcript access is exact;
source snapshots and same-contig placements are never selected implicitly when
ambiguous. Region iteration needs an explicitly built sidecar and streams hits.
"""
from __future__ import annotations

import json
import re
import sqlite3
from dataclasses import dataclass
from itertools import chain
from pathlib import Path
from typing import Any, Iterator, TypeGuard

from .cdot_index import CdotCandidate, CdotIndex, CdotIndexError, _family
from .cdot_regions import CdotRegionIndex, _span


_EXACT = re.compile(r"^[A-Za-z0-9_]+\.[1-9][0-9]*$")
_SELECTION_SQL = """
    SELECT s.id,s.family,s.sha256,t.raw_json
    FROM (
        SELECT DISTINCT source_id FROM alignments INDEXED BY alignments_lookup
        WHERE accession=? AND assembly=?
    ) a
    JOIN transcripts t ON t.source_id=a.source_id AND t.accession=?
    JOIN sources s ON s.id=a.source_id
    WHERE 1=1
"""


def is_exact_accession(accession: object) -> TypeGuard[str]:
    return isinstance(accession, str) and _EXACT.fullmatch(accession) is not None


class CdotStoreAmbiguityError(CdotIndexError):
    """Multiple matching source snapshots or placements cannot be selected."""


class CdotStoreContigError(CdotIndexError):
    """A contig was not specified as an exact versioned accession."""


@dataclass(frozen=True)
class RegionPlacement:
    accession: str
    source_id: int
    contig: str
    alignment_kind: str
    alignment_index: int
    start: int
    stop: int
    strand: str


class CdotStore:
    """Select one assembly and optionally one source family or snapshot.

    Region hits are yielded without building in-memory interval trees. The
    caller owns any list materialization needed by its external interface.
    """

    def __init__(self, path: str | Path, *, assembly: str = "GRCh38",
                 source: str | None = None, annotation_sha256: str | None = None,
                 region_index: str | Path | None = None):
        if assembly not in ("GRCh37", "GRCh38"):
            raise ValueError("Supported assemblies are GRCh37 and GRCh38.")
        if annotation_sha256 is not None and not re.fullmatch(r"[0-9a-f]{64}", annotation_sha256):
            raise ValueError("annotation_sha256 must be a full lowercase SHA-256.")
        self.path = Path(path).expanduser().resolve(strict=True)
        self.assembly = assembly
        self.source = _family(source) if source is not None else None
        self.annotation_sha256 = annotation_sha256
        self.region_index = Path(region_index).expanduser().resolve(strict=True) if region_index else None
        with CdotIndex(self.path):
            pass
        if self.region_index is not None:
            with CdotRegionIndex(self.path, self.region_index):
                pass

    def data_versions(self) -> list[str]:
        with CdotIndex(self.path) as index:
            return [row[0] for row in index._conn.execute("SELECT DISTINCT cdot_version FROM sources")]

    def _filter(self) -> tuple[str, tuple[Any, ...]]:
        terms = []
        args = []
        if self.source is not None:
            terms.append("s.family=?")
            args.append(self.source)
        if self.annotation_sha256 is not None:
            terms.append("s.sha256=?")
            args.append(self.annotation_sha256)
        return (" AND " + " AND ".join(terms) if terms else "", tuple(args))

    def _selected_record(self, index: CdotIndex, tx_ac: object) -> sqlite3.Row | None:
        if not is_exact_accession(tx_ac):
            return None
        condition, args = self._filter()
        rows = index._conn.execute(_SELECTION_SQL + condition + " LIMIT 2",
                                   (tx_ac, self.assembly, tx_ac, *args)).fetchall()
        if len(rows) > 1:
            raise CdotStoreAmbiguityError(
                f"Multiple source snapshots contain {tx_ac} on {self.assembly}; select source and SHA-256.")
        return rows[0] if rows else None

    def transcript(self, tx_ac: object) -> dict[str, Any] | None:
        with CdotIndex(self.path) as index:
            row = self._selected_record(index, tx_ac)
        if row is None:
            return None
        transcript = json.loads(row["raw_json"])
        transcript["genome_builds"] = {self.assembly: transcript["genome_builds"][self.assembly]}
        return transcript

    def provenance(self, tx_ac: object) -> CdotCandidate | None:
        with CdotIndex(self.path) as index:
            selected = self._selected_record(index, tx_ac)
            if selected is None:
                return None
            return next(index._candidates(
                "s.id=? AND t.accession=? AND a.assembly=? AND a.kind='primary'",
                (selected["id"], tx_ac, self.assembly)), None)

    def gene(self, gene: str) -> dict[str, Any] | None:
        condition, args = self._filter()
        with CdotIndex(self.path) as index:
            rows = index._conn.execute("""
                SELECT s.family, g.gene_id, g.raw_json
                FROM (
                    SELECT DISTINCT t.source_id, t.gene_id FROM transcripts t
                    WHERE t.gene_name=? AND EXISTS (
                        SELECT 1 FROM alignments a WHERE a.source_id=t.source_id
                        AND a.accession=t.accession AND a.assembly=?)
                ) relevant
                JOIN genes g ON g.source_id=relevant.source_id AND g.gene_id=relevant.gene_id
                JOIN sources s ON s.id=g.source_id
                WHERE json_extract(g.raw_json, '$.gene_symbol')=?
            """ + condition, (gene, self.assembly, gene, *args))
            first = rows.fetchone()
            if first is None:
                candidates = index._conn.execute("""
                    SELECT s.family, g.gene_id, g.raw_json
                    FROM genes g JOIN sources s ON s.id=g.source_id
                    WHERE json_extract(g.raw_json, '$.gene_symbol')=?
                """ + condition, (gene, *args))
            else:
                candidates = chain((first,), rows)
            result = None
            identity = None
            info = None
            count = 0
            fields = ("gene_symbol", "aliases", "map_location", "description", "summary")
            for row in candidates:
                record = json.loads(row["raw_json"])
                hgnc = record.get("hgnc")
                if hgnc is not None:
                    hgnc_id = str(hgnc).removeprefix("HGNC:")
                    if not hgnc_id.isdigit() or int(hgnc_id) == 0:
                        raise CdotIndexError(f"Invalid HGNC identifier for gene {gene!r}.")
                    current_identity = ("hgnc", hgnc_id)
                else:
                    current_identity = (row["family"], row["gene_id"].split(".")[0])
                current_info = {field: record.get(field) for field in fields}
                if count and (identity != current_identity or info != current_info):
                    raise CdotStoreAmbiguityError(f"Conflicting gene records match {gene!r}.")
                result, identity, info = record, current_identity, current_info
                count += 1
        if count > 1 and result is not None and info is not None:
            return {**info, "hgnc": result.get("hgnc")}
        return result

    def transcript_ids_for_gene(self, gene: str) -> Iterator[str]:
        condition, args = self._filter()
        with CdotIndex(self.path) as index:
            for row in index._conn.execute("""
                SELECT DISTINCT t.accession FROM transcripts t
                JOIN sources s ON s.id=t.source_id
                WHERE t.gene_name=? AND EXISTS (
                    SELECT 1 FROM alignments a WHERE a.source_id=t.source_id
                    AND a.accession=t.accession AND a.assembly=?)
            """ + condition + " ORDER BY t.accession", (gene, self.assembly, *args)):
                yield row[0]

    def versions(self, accession: str, genome_build: str | None = None) -> list[int]:
        if genome_build is not None and genome_build != self.assembly:
            raise ValueError(f"Provider is restricted to {self.assembly}.")
        if not isinstance(accession, str) or not re.fullmatch(r"[A-Za-z0-9_]+", accession):
            raise ValueError("A versionless accession is required for version enumeration.")
        condition, args = self._filter()
        with CdotIndex(self.path) as index:
            rows = index._conn.execute("""
                SELECT DISTINCT a.accession FROM alignments a
                JOIN sources s ON s.id=a.source_id
                WHERE a.accession>=? AND a.accession<? AND a.assembly=?
            """ + condition, (accession + ".", accession + "/", self.assembly, *args))
            return sorted({int(version) for row in rows
                           if (version := row[0].removeprefix(accession + ".")).isdigit()
                           and int(version) > 0})

    @staticmethod
    def first_alignments(build: dict[str, Any]) -> dict[str, dict[str, Any]]:
        alignments = {build["contig"]: build}
        for contig, entries in (build.get("alt_alignments") or {}).items():
            for entry in entries:
                if contig in alignments:
                    raise CdotStoreAmbiguityError(
                        f"Multiple alignments on {contig}; this provider cannot choose between them.")
                alignments[contig] = entry
        return alignments

    def coordinates(self, transcript: dict[str, Any], contig: object) -> dict[str, Any] | None:
        if not is_exact_accession(contig):
            raise CdotStoreContigError(f"An exact versioned contig is required: {contig!r}")
        build = transcript["genome_builds"].get(self.assembly)
        if build is None:
            return None
        matches = ([build] if build["contig"] == contig else [])
        matches.extend((build.get("alt_alignments") or {}).get(contig, []))
        if len(matches) > 1:
            raise CdotStoreAmbiguityError(f"Multiple alignments of {transcript['id']} on {contig}.")
        return matches[0] if matches else None

    def region(self, contig: object, start: int, end: int) -> Iterator[RegionPlacement]:
        if not is_exact_accession(contig):
            raise CdotStoreContigError(f"An exact versioned contig is required: {contig!r}")
        if self.region_index is None:
            raise CdotIndexError("Region index unavailable; build a sidecar explicitly first.")
        source_cache: dict[int, sqlite3.Row] = {}
        with CdotIndex(self.path) as index, CdotRegionIndex(self.path, self.region_index) as regions:
            for row in regions.overlapping(self.assembly, contig, start, end):
                source_id = row["source_id"]
                if source_id not in source_cache:
                    source = index._conn.execute(
                        "SELECT family,sha256 FROM sources WHERE id=?", (source_id,)).fetchone()
                    if source is None:
                        raise CdotIndexError("Region index refers to a missing source.")
                    source_cache[source_id] = source
                source = source_cache[source_id]
                if ((self.source is not None and source["family"] != self.source) or
                    (self.annotation_sha256 is not None and source["sha256"] != self.annotation_sha256)):
                    continue
                selected = self._selected_record(index, row["accession"])
                if selected is None or selected["id"] != source_id:
                    raise CdotIndexError("Region index refers to a missing transcript.")
                transcript = json.loads(selected["raw_json"])
                build = transcript["genome_builds"][self.assembly]
                try:
                    if row["kind"] == "primary":
                        if build["contig"] != contig or row["alignment_index"] != 0:
                            raise KeyError("primary placement")
                        alignment = build
                    elif row["kind"] == "alternate" and row["alignment_index"] >= 0:
                        alignment = build["alt_alignments"][contig][row["alignment_index"]]
                    else:
                        raise KeyError("placement kind")
                except (KeyError, IndexError, TypeError) as exc:
                    raise CdotIndexError("Region index refers to a missing alignment.") from exc
                actual_start, actual_stop = _span(alignment)
                if (actual_start, actual_stop) != (row["start"], row["stop"]):
                    raise CdotIndexError("Region index contains an incorrect alignment span.")
                if actual_start <= end and actual_stop > start:
                    yield RegionPlacement(row["accession"], source_id, contig, row["kind"],
                                          row["alignment_index"], actual_start, actual_stop,
                                          alignment["strand"])
