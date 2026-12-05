"""Resolve source gene IDs through a pinned HGNC download."""

from __future__ import annotations

import csv
from pathlib import Path

from .domain import ComparisonError


class GeneCrosswalk:
    def __init__(self, path: str | Path):
        self._by_source: dict[tuple[str, str], set[tuple[str, str]]] = {}
        try:
            with Path(path).open(encoding="utf-8", newline="") as file:
                reader = csv.DictReader(file, delimiter="\t")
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
        except OSError as exc:
            raise ComparisonError("invalid_gene_crosswalk", f"Cannot read HGNC crosswalk {path}: {exc}") from exc

    def lookup(self, source: str, gene_id: str) -> tuple[str, str] | None:
        choices = self._by_source.get((source.lower(), gene_id.split(".")[0]), set())
        if len(choices) > 1:
            raise ComparisonError("gene_unresolved", f"{source} gene {gene_id} has conflicting HGNC mappings.")
        return next(iter(choices)) if choices else None
