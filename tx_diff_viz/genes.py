"""Resolve source gene IDs through a pinned HGNC download."""

from __future__ import annotations

import csv
import hashlib
import os
from pathlib import Path

from .domain import ComparisonError


class GeneCrosswalk:
    def __init__(self, path: str | Path):
        self._by_source: dict[tuple[str, str], set[tuple[str, str]]] = {}
        path = Path(path).expanduser().absolute()
        digest = hashlib.sha256()
        try:
            with path.open(encoding="utf-8", newline="") as file:
                before = os.fstat(file.fileno())

                def hashed_lines():
                    # newline="" preserves the original UTF-8 bytes, including
                    # line endings, so the digest describes the parsed file.
                    for line in file:
                        digest.update(line.encode("utf-8"))
                        yield line

                reader = csv.DictReader(hashed_lines(), delimiter="\t")
                required = {"hgnc_id", "symbol", "status", "ensembl_gene_id", "entrez_id"}
                if reader.fieldnames is None or not required.issubset(reader.fieldnames):
                    raise ComparisonError("invalid_gene_crosswalk", "HGNC crosswalk is missing required columns.")
                for row in reader:
                    if any(row.get(field) is None for field in required):
                        raise ComparisonError("invalid_gene_crosswalk", "HGNC crosswalk has a truncated row.")
                    if row["status"] != "Approved":
                        continue
                    hgnc, symbol = row["hgnc_id"], row["symbol"]
                    if not hgnc.startswith("HGNC:") or not hgnc[5:].isdigit() or not symbol:
                        raise ComparisonError("invalid_gene_crosswalk", "HGNC crosswalk has an invalid approved entry.")
                    for source, field in (("ensembl", "ensembl_gene_id"), ("refseq", "entrez_id")):
                        gene_id = row[field].split(".")[0]
                        if gene_id:
                            self._by_source.setdefault((source, gene_id), set()).add((hgnc, symbol))
                after = os.fstat(file.fileno())
                current = path.stat()
                fingerprint = lambda stat: (stat.st_dev, stat.st_ino, stat.st_size,
                                             stat.st_mtime_ns, stat.st_ctime_ns)
                if fingerprint(before) != fingerprint(after) or fingerprint(before) != fingerprint(current):
                    raise ComparisonError("invalid_gene_crosswalk", f"HGNC crosswalk changed while reading: {path}")
        except (OSError, UnicodeError, csv.Error) as exc:
            raise ComparisonError("invalid_gene_crosswalk", f"Cannot read HGNC crosswalk {path}: {exc}") from exc
        self._provenance = {"source": "HGNC", "path": str(path), "sha256": digest.hexdigest()}

    @property
    def provenance(self) -> dict[str, str]:
        """Identify the exact file whose approved records were loaded."""
        return dict(self._provenance)

    def lookup(self, source: str, gene_id: str) -> tuple[str, str] | None:
        choices = self._by_source.get((source.lower(), gene_id.split(".")[0]), set())
        if len(choices) > 1:
            raise ComparisonError("gene_unresolved", f"{source} gene {gene_id} has conflicting HGNC mappings.")
        return next(iter(choices)) if choices else None
