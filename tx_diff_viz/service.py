"""Construct the same comparison service for scripts and the web application."""

from __future__ import annotations

from pathlib import Path
from typing import Mapping, Sequence

from .domain import ComparisonService
from .genes import GeneCrosswalk
from .reference_fasta import ReferenceFasta
from .sequences import SequenceCatalog
from .storage import CdotAnnotations


def open_service(
    index: str | Path, *,
    sequences: str | Path | Sequence[str | Path] | None = None,
    hgnc: str | Path | None = None,
    references: Mapping[str, str | Path] | None = None,
) -> ComparisonService:
    """Open configured local resources. No data are downloaded."""
    genomes = {}
    for assembly, path in (references or {}).items():
        if assembly not in ("GRCh37", "GRCh38"):
            raise ValueError(f"Unsupported reference assembly: {assembly}")
        genomes[assembly] = ReferenceFasta(path)
    sequence_paths = ([sequences] if isinstance(sequences, (str, Path)) else list(sequences or []))
    return ComparisonService(
        CdotAnnotations(index),
        SequenceCatalog.from_files(sequence_paths) if sequence_paths else None,
        GeneCrosswalk(hgnc) if hgnc is not None else None,
        genomes,
    )
