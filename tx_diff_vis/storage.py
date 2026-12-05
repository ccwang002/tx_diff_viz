"""Adapt the disk-backed cDOT index to the comparison service."""

from __future__ import annotations

from pathlib import Path

from .cdot_index import CdotIndex
from .domain import Annotation


class CdotAnnotations:
    """Open an independent read-only SQLite connection for each lookup."""

    def __init__(self, path: str | Path):
        self.path = Path(path).expanduser().resolve(strict=True)
        with CdotIndex(self.path):
            pass

    def lookup(self, accession: str, assembly: str) -> list[Annotation]:
        with CdotIndex(self.path) as index:
            candidates = index.lookup(accession, assembly)
        results: list[Annotation] = []
        for item in candidates:
            transcript = dict(item.transcript)
            if not transcript.get("hgnc") and item.gene and item.gene.get("hgnc"):
                transcript["hgnc"] = item.gene["hgnc"]
            if item.alignment_kind != "primary":
                builds = dict(transcript["genome_builds"])
                build = dict(item.alignment)
                build["contig"] = item.contig
                build["warnings"] = {"alternate_alignment": "Mismatch metadata may not apply to this placement."}
                builds[assembly] = build
                transcript["genome_builds"] = builds
            results.append(Annotation(
                item.accession, item.source, item.release, item.assembly, transcript,
                item.annotation_sha256, item.record_key, item.alignment_kind,
            ))
        return results
