"""Explicitly labeled, bounded sequence estimates from an indexed reference.

These are reference-spliced *aligned portions*, not exact curated transcript
sequences. Gaps and missing bases are never filled or guessed. The caller
decides whether an exact-sequence comparison already makes an estimate moot.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any, Mapping

from .domain import Annotation
from .reference_fasta import ReferenceFasta, ReferenceFastaError


MAX_RECONSTRUCTED_BASES = 100_000
MAX_EXONS = 10_000
_CONTIG = re.compile(r"^[A-Za-z0-9_]+\.[1-9][0-9]*$")
_WARNING = ("Reference-spliced sequence is an estimate; it may differ from curated "
            "sequence and does not establish exact sequence identity.")


class _Unavailable(ValueError):
    """A requested projected region cannot be safely reconstructed."""


@dataclass(frozen=True)
class _Exon:
    start: int
    end: int
    order: int
    tx_start: int
    tx_end: int
    gap: str | None


def _int(value: object) -> bool:
    return type(value) is int


def _exons(record: Annotation) -> tuple[Mapping[str, Any], list[_Exon]]:
    tx = record.transcript
    builds = tx.get("genome_builds")
    build = builds.get(record.assembly) if isinstance(builds, Mapping) else None
    if not isinstance(build, Mapping):
        raise _Unavailable("No alignment for the selected assembly.")
    contig, strand, raw = build.get("contig"), build.get("strand"), build.get("exons")
    if not isinstance(contig, str) or not _CONTIG.fullmatch(contig):
        raise _Unavailable("The alignment lacks an exact versioned contig accession.")
    if strand not in ("+", "-"):
        raise _Unavailable("The alignment lacks a valid strand.")
    if not isinstance(raw, list) or not raw or len(raw) > MAX_EXONS:
        raise _Unavailable("Exon coordinates are missing or exceed the reconstruction limit.")
    exons: list[_Exon] = []
    for item in raw:
        if not isinstance(item, list) or len(item) < 5 or not all(_int(value) for value in item[:5]):
            raise _Unavailable("An exon alignment has invalid coordinates.")
        start, end, order, first, last = item[:5]
        gap = item[5] if len(item) > 5 else None
        if (start < 0 or end <= start or order < 0 or first < 1 or last < first
                or (gap is not None and not isinstance(gap, str))):
            raise _Unavailable("An exon alignment has invalid coordinates or gap metadata.")
        exons.append(_Exon(start, end, order, first - 1, last, gap))
    exons.sort(key=lambda item: item.order)
    for previous, current in zip(exons, exons[1:]):
        if (previous.order == current.order or previous.tx_end > current.tx_start
                or (strand == "+" and previous.end > current.start)
                or (strand == "-" and current.end > previous.start)):
            raise _Unavailable("Exon alignments overlap or have inconsistent transcript order.")
    return build, exons


def _warnings(record: Annotation, build: Mapping[str, Any], scope: str, start: int) -> list[str]:
    warnings = []
    if scope == "transcript":
        warnings.append("Only annotated aligned exon bases are compared; unaligned and unannotated bases are excluded, "
                        "so these are not percentages of full transcripts. Transcript ends are unverified.")
        if start:
            warnings.append(f"The first {start} transcript bases are unaligned and excluded.")
    else:
        warnings.append("CDS coverage refers to the selected cDOT annotation, not a verified curated CDS.")
    if record.transcript.get("partial"):
        warnings.append("cDOT marks this transcript annotation as partial.")
    if record.transcript.get("suppressed"):
        warnings.append("cDOT reports that this transcript is suppressed.")
    mismatch = build.get("genome_mismatch")
    if mismatch:
        warnings.append("cDOT reports transcript/reference mismatch or incomplete alignment; reference bases may differ from the transcript.")
    return warnings


def _reconstruct(record: Annotation, references: Mapping[str, ReferenceFasta], scope: str
                 ) -> tuple[str, dict[str, Any], list[str]]:
    build, exons = _exons(record)
    reference = references.get(record.assembly)
    if reference is None:
        raise _Unavailable(f"No reference FASTA is configured for {record.assembly}.")
    contig, strand = build["contig"], build["strand"]
    if contig not in reference.contigs:
        raise _Unavailable(f"Exact contig {contig} is absent from the configured reference.")

    if scope == "cds":
        start, end = record.transcript.get("start_codon"), record.transcript.get("stop_codon")
        if not _int(start) or not _int(end) or not 0 <= start < end:
            raise _Unavailable("The selected cDOT annotation has no valid CDS bounds.")
    else:
        start, end = exons[0].tx_start, exons[-1].tx_end
    if end - start > MAX_RECONSTRUCTED_BASES:
        raise _Unavailable(f"The projected {scope} exceeds the {MAX_RECONSTRUCTED_BASES:,}-base reconstruction limit.")

    cursor = start
    genomic_intervals: list[dict[str, int]] = []
    chunks: list[str] = []
    for exon in exons:
        low, high = max(start, exon.tx_start), min(end, exon.tx_end)
        if low >= high:
            continue
        if low != cursor:
            raise _Unavailable(f"An unaligned transcript gap interrupts the projected {scope}.")
        if exon.gap is not None or exon.end - exon.start != exon.tx_end - exon.tx_start:
            raise _Unavailable(f"A gapped or unequal exon interrupts the projected {scope}.")
        if strand == "+":
            first = exon.start + low - exon.tx_start
            last = exon.start + high - exon.tx_start
        else:
            first = exon.end - (high - exon.tx_start)
            last = exon.end - (low - exon.tx_start)
        try:
            chunk = reference.fetch(contig, first, last, strand=strand).upper()
        except (ReferenceFastaError, KeyError, OSError, TypeError, ValueError) as exc:
            raise _Unavailable(f"Reference bases cannot be read: {exc}") from exc
        if len(chunk) != high - low or set(chunk) - set("ACGT"):
            raise _Unavailable(f"The projected {scope} contains ambiguous or unavailable reference bases.")
        chunks.append(chunk)
        genomic_intervals.append({"start": first, "end": last})
        cursor = high
    if cursor != end or not chunks:
        raise _Unavailable(f"The projected {scope} is not fully covered by aligned exons.")
    sequence = "".join(chunks)
    provenance = {
        "accession": record.accession, "assembly": record.assembly, "contig": contig,
        "strand": strand, "reference_sha256": reference.sha256,
        "annotation_source": record.source, "annotation_release": record.source_release,
        "annotation_sha256": record.annotation_sha256,
        "coverage": {"scope": "annotated aligned transcript" if scope == "transcript" else "annotated CDS",
                     "transcript_start": start, "transcript_end": end,
                     "projected_bases": len(sequence), "transcript_length": None,
                     "genomic_intervals": genomic_intervals},
        # Transcript completeness cannot be verified from an exon alignment;
        # CDS completeness means only that the selected annotated CDS is mapped.
        "complete": scope == "cds",
    }
    return sequence, provenance, _warnings(record, build, scope, start)


def _metric(left: Annotation, right: Annotation, references: Mapping[str, ReferenceFasta],
            scope: str, requested: bool) -> dict[str, Any]:
    scope_label = "annotated aligned transcript portions" if scope == "transcript" else "annotated aligned CDS"
    result: dict[str, Any] = {
        "left_percent": None, "right_percent": None, "identical_bases": None,
        "left_bases": None, "right_bases": None, "left": None, "right": None,
        "method": (f"Reference-spliced {scope_label}; identical reference bases in the first optimal "
                   "global alignment divided by each reconstructed portion's length (match 2, mismatch -1, "
                   "gap open -3, gap extend -1)."),
        "reason": "", "warnings": [],
    }
    if not requested:
        result["reason"] = "Reference estimate not requested."
        return result
    result["warnings"].append(_WARNING)
    reconstructed: list[str | None] = []
    failures = []
    for name, record in (("left", left), ("right", right)):
        try:
            sequence, provenance, warnings = _reconstruct(record, references, scope)
        except _Unavailable as exc:
            reconstructed.append(None)
            failures.append(f"{record.accession}: {exc}")
            continue
        reconstructed.append(sequence)
        result[name] = provenance
        result[name + "_bases"] = len(sequence)
        result["warnings"].extend(f"{record.accession}: {warning}" for warning in warnings)
    if failures:
        result["reason"] = " ".join(failures)
        return result
    first, second = reconstructed
    assert first is not None and second is not None
    # Imported lazily: the domain service can import this module on demand.
    from .domain import _count_aligned_identities
    identical, reason = _count_aligned_identities(first, second)
    if identical is None:
        result["reason"] = f"Reference-spliced {scope} {reason}"
        return result
    result["identical_bases"] = identical
    result["left_percent"] = 100 * identical / len(first)
    result["right_percent"] = 100 * identical / len(second)
    return result


def compare_reference_sequences(left: Annotation, right: Annotation,
                                references: Mapping[str, ReferenceFasta], *,
                                need_transcript: bool = True, need_cds: bool = True) -> dict[str, Any]:
    """Compare only mapped reference-spliced portions, with explicit provenance.

    Percentages use reconstructed aligned bases as denominators, not complete
    transcript lengths. The CDS comparison requires the full selected cDOT CDS
    to be mapped; neither comparison asserts curated sequence identity.
    """
    return {"transcript": _metric(left, right, references, "transcript", need_transcript),
            "cds": _metric(left, right, references, "cds", need_cds)}
