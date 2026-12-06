"""Load small, explicitly prepared exact-transcript sequence catalogs."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .domain import ComparisonError, ExactSequence


class SequenceCatalog:
    def __init__(self, records: list[ExactSequence]):
        self._records: dict[str, ExactSequence] = {}
        for record in records:
            if record.accession in self._records:
                raise ComparisonError("invalid_sequence", f"Duplicate sequence: {record.accession}.")
            self._records[record.accession] = record

    @classmethod
    def from_file(cls, path: str | Path) -> SequenceCatalog:
        try:
            with Path(path).open(encoding="utf-8") as file:
                data: Any = json.load(file)
        except (OSError, json.JSONDecodeError) as exc:
            raise ComparisonError("invalid_sequence", f"Cannot read sequence catalog {path}: {exc}") from exc
        if not isinstance(data, dict) or not isinstance(data.get("records"), list):
            raise ComparisonError("invalid_sequence", "Sequence catalog must contain a records array.")
        records: list[ExactSequence] = []
        for raw in data["records"]:
            if not isinstance(raw, dict):
                raise ComparisonError("invalid_sequence", "Sequence catalog entries must be objects.")
            try:
                values = {key: raw[key] for key in
                          ("accession", "sequence", "cds_start", "cds_end", "source", "provenance", "sha256")}
                if not all(isinstance(values[key], str) for key in
                           ("accession", "sequence", "source", "provenance", "sha256")):
                    raise ComparisonError("invalid_sequence", "Sequence catalog text fields must be strings.")
                records.append(ExactSequence(**values))
            except KeyError as exc:
                raise ComparisonError("invalid_sequence", f"Sequence catalog is missing field {exc.args[0]}.") from exc
        return cls(records)

    @classmethod
    def from_files(cls, paths: list[str | Path]) -> SequenceCatalog:
        records = [record for path in paths for record in cls.from_file(path)._records.values()]
        return cls(records)

    def lookup(self, accession: str) -> ExactSequence | None:
        return self._records.get(accession)
