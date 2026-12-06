"""Transcript comparison independent of HTTP and storage."""

from __future__ import annotations

from dataclasses import dataclass
from difflib import SequenceMatcher
import hashlib
import re
from threading import Lock
from typing import Any, Mapping, Protocol, Sequence

from .reference_fasta import ReferenceFasta, ReferenceFastaError


_ACCESSION = re.compile(r"^(?:ENST[0-9]+|(?:NM|NR|XM|XR)_[0-9]+)\.[1-9][0-9]*$")
_VERSIONED_CONTIG = re.compile(r"^[A-Za-z0-9_]+\.[1-9][0-9]*$")
_MAX_ALIGNMENT_CELLS = 75_000_000
_ALIGNMENT_LOCK = Lock()


class ComparisonError(ValueError):
    def __init__(self, code: str, message: str, **details: Any) -> None:
        super().__init__(message)
        self.code = code
        self.message = message
        self.details = details


@dataclass(frozen=True)
class Annotation:
    accession: str
    source: str
    source_release: str
    assembly: str
    transcript: Mapping[str, Any]
    annotation_sha256: str
    record_key: str = ""
    alignment_kind: str = "primary"


@dataclass(frozen=True)
class ExactSequence:
    accession: str
    sequence: str
    cds_start: int
    cds_end: int
    source: str
    provenance: str
    sha256: str

    def __post_init__(self) -> None:
        sequence = self.sequence.upper()
        if not _ACCESSION.fullmatch(self.accession):
            raise ComparisonError("invalid_sequence", "An exact transcript accession is required.")
        if (not sequence or set(sequence) - set("ACGTRYSWKMBDHVN")
                or not self.source or not self.provenance):
            raise ComparisonError("invalid_sequence", f"{self.accession} has invalid sequence or provenance.")
        if (not isinstance(self.cds_start, int) or isinstance(self.cds_start, bool)
                or not isinstance(self.cds_end, int) or isinstance(self.cds_end, bool)
                or self.cds_start < 0 or self.cds_end <= self.cds_start or self.cds_end > len(sequence)):
            raise ComparisonError("invalid_sequence", f"{self.accession} has invalid CDS bounds.")
        digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
        if self.sha256 != digest:
            raise ComparisonError("invalid_sequence", f"{self.accession} has an incorrect sequence checksum.")
        object.__setattr__(self, "sequence", sequence)


class AnnotationSource(Protocol):
    def lookup(self, accession: str, assembly: str) -> Sequence[Annotation]: ...


class SequenceSource(Protocol):
    def lookup(self, accession: str) -> ExactSequence | None: ...


class GeneResolver(Protocol):
    def lookup(self, source: str, gene_id: str) -> tuple[str, str] | None: ...


def _integer(value: Any, label: str) -> int:
    if not isinstance(value, int) or isinstance(value, bool):
        raise ComparisonError("invalid_annotation", f"{label} must be an integer.")
    return value


def _gene(record: Annotation, resolver: GeneResolver | None = None
          ) -> tuple[str | None, str | None, dict[str, Any] | None]:
    hgnc = record.transcript.get("hgnc")
    gene_id = record.transcript.get("gene_version")

    def crosswalk_use(usage: str) -> dict[str, Any] | None:
        # Custom resolvers need only provide lookup(); provenance is available
        # when the configured resolver exposes it.
        provenance = getattr(resolver, "provenance", None)
        if not isinstance(provenance, Mapping):
            return None
        return {**provenance, "source_gene_namespace": record.source,
                "source_gene_id": str(gene_id), "usage": usage}

    if hgnc is not None:
        value = str(hgnc).removeprefix("HGNC:")
        if not value.isdigit() or int(value) == 0:
            raise ComparisonError("invalid_annotation", f"{record.accession} has an invalid HGNC ID.")
        if resolver is not None and gene_id:
            mapped = resolver.lookup(record.source, str(gene_id))
            if mapped and mapped[0] != "HGNC:" + value:
                raise ComparisonError("gene_unresolved", f"{record.accession} has conflicting gene identifiers.")
            if mapped:
                return "HGNC:" + value, record.transcript.get("gene_name"), crosswalk_use("validated")
            return "HGNC:" + value, record.transcript.get("gene_name"), crosswalk_use("no_match")
        return "HGNC:" + value, record.transcript.get("gene_name"), None
    if gene_id:
        if resolver is not None:
            mapped = resolver.lookup(record.source, str(gene_id))
            if mapped:
                return mapped[0], mapped[1], crosswalk_use("resolved")
            return (f"{record.source.lower()}:{str(gene_id).split('.')[0]}",
                    record.transcript.get("gene_name"), crosswalk_use("no_match"))
        return f"{record.source.lower()}:{str(gene_id).split('.')[0]}", record.transcript.get("gene_name"), None
    return None, record.transcript.get("gene_name"), None


def _same_gene(left: Annotation, right: Annotation, resolver: GeneResolver | None) -> dict[str, Any]:
    left_id, left_symbol, left_crosswalk = _gene(left, resolver)
    right_id, right_symbol, right_crosswalk = _gene(right, resolver)
    if left_id and right_id and left_id == right_id:
        gene = {"id": left_id, "symbol": left_symbol or right_symbol}
        uses = {side: data for side, data in (("left", left_crosswalk), ("right", right_crosswalk))
                if data is not None}
        if uses:
            gene["crosswalk"] = uses
        return gene
    if left_id and right_id and left_id.split(":")[0] == right_id.split(":")[0]:
        raise ComparisonError("different_genes", "The transcripts belong to different genes.",
                              left_gene=left_id, right_gene=right_id)
    raise ComparisonError(
        "gene_unresolved",
        "A shared gene identity cannot be established from the available identifiers.",
        left_gene=left_id, right_gene=right_id,
    )


def _intervals(intervals: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged


def _intersect(left: Sequence[tuple[int, int]], right: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    result: list[tuple[int, int]] = []
    i = j = 0
    while i < len(left) and j < len(right):
        start, end = max(left[i][0], right[j][0]), min(left[i][1], right[j][1])
        if start < end:
            result.append((start, end))
        if left[i][1] < right[j][1]:
            i += 1
        else:
            j += 1
    return result


def _subtract(left: Sequence[tuple[int, int]], right: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    result: list[tuple[int, int]] = []
    j = 0
    for start, end in left:
        cursor = start
        while j < len(right) and right[j][1] <= cursor:
            j += 1
        k = j
        while k < len(right) and right[k][0] < end:
            if cursor < right[k][0]:
                result.append((cursor, min(end, right[k][0])))
            cursor = max(cursor, right[k][1])
            if cursor >= end:
                break
            k += 1
        if cursor < end:
            result.append((cursor, end))
    return result


def _objects(intervals: Sequence[tuple[int, int]]) -> list[dict[str, int]]:
    return [{"start": start, "end": end} for start, end in intervals]


def _view(record: Annotation) -> tuple[dict[str, Any], list[tuple[int, int]], bool]:
    tx = record.transcript
    build = tx.get("genome_builds", {}).get(record.assembly)
    if not isinstance(build, Mapping):
        raise ComparisonError("invalid_annotation", f"{record.accession} has no selected build.")
    strand = build.get("strand")
    if strand not in ("+", "-"):
        raise ComparisonError("invalid_annotation", f"{record.accession} has no valid strand.")
    start, end = tx.get("start_codon"), tx.get("stop_codon")
    if start is None and end is None:
        bounds = None
    elif start is None or end is None:
        raise ComparisonError("invalid_annotation", f"{record.accession} has incomplete CDS bounds.")
    else:
        start, end = _integer(start, "CDS start"), _integer(end, "CDS end")
        if start < 0 or end <= start:
            raise ComparisonError("invalid_annotation", f"{record.accession} has invalid CDS bounds.")
        bounds = (start, end)

    raw_exons = build.get("exons")
    if not isinstance(raw_exons, list) or not raw_exons:
        raise ComparisonError("invalid_annotation", f"{record.accession} has no exon coordinates.")
    parsed: list[tuple[int, int, int, int, int, str | None]] = []
    for exon in raw_exons:
        if not isinstance(exon, list) or len(exon) < 5:
            raise ComparisonError("invalid_annotation", f"{record.accession} has an invalid exon.")
        a, b, order, c, d = (_integer(exon[i], "Exon coordinate") for i in range(5))
        gap = exon[5] if len(exon) > 5 else None
        if a < 0 or b <= a or order < 0 or c < 1 or d < c or (gap is not None and not isinstance(gap, str)):
            raise ComparisonError("invalid_annotation", f"{record.accession} has invalid exon coordinates.")
        parsed.append((a, b, order, c - 1, d, gap))
    parsed.sort(key=lambda exon: exon[2])
    for previous, current in zip(parsed, parsed[1:]):
        if (previous[2] == current[2] or previous[4] > current[3]
                or (strand == "+" and previous[1] > current[0])
                or (strand == "-" and current[1] > previous[0])):
            raise ComparisonError("invalid_annotation", f"{record.accession} has inconsistent exon order.")

    coding: list[tuple[int, int]] = []
    exons: list[dict[str, Any]] = []
    covered = 0
    complete = bounds is not None and not bool(tx.get("partial"))
    for a, b, order, c, d, gap in parsed:
        exon: dict[str, Any] = {"start": a, "end": b, "coding": [], "coding_unknown": False,
                                "utr5": [], "utr3": [], "utr_unknown": bounds is None}
        if bounds:
            def project(low: int, high: int) -> tuple[int, int]:
                return (a + low - c, a + high - c) if strand == "+" else (b - (high - c), b - (low - c))

            low, high = max(c, bounds[0]), min(d, bounds[1])
            if low < high:
                if gap is not None or b - a != d - c:
                    complete = False
                    exon["coding_unknown"] = True
                else:
                    covered += high - low
                    span = project(low, high)
                    coding.append(span)
                    exon["coding"] = _objects([span])
            for key, low, high in (("utr5", c, min(d, bounds[0])),
                                   ("utr3", max(c, bounds[1]), d)):
                if low < high:
                    if gap is not None or b - a != d - c:
                        exon["utr_unknown"] = True
                    else:
                        exon[key] = _objects([project(low, high)])
        exons.append(exon)
    if bounds and covered != bounds[1] - bounds[0]:
        complete = False
    warnings = list((build.get("warnings") or {}).keys())
    if build.get("genome_mismatch"):
        warnings.append("The source reports a transcript/reference mismatch.")
    if tx.get("suppressed"):
        warnings.append(f"RefSeq suppression: {tx['suppressed']}")
    if not complete:
        warnings.append("CDS projection is incomplete or unavailable.")
    view = {
        "accession": record.accession, "source": record.source,
        "source_release": record.source_release, "annotation_sha256": record.annotation_sha256,
        "record_key": record.record_key, "alignment_kind": record.alignment_kind,
        "contig": build.get("contig"), "strand": strand, "exons": exons,
        "cds_complete": complete, "warnings": warnings,
    }
    return view, coding, complete


def _summary_parts(record: Annotation, source: SequenceSource | None
                   ) -> tuple[dict[str, list[tuple[int, int]]] | None, str, str]:
    """Project CDS and UTRs per exon, preserving boundaries and transcript order."""
    tx = record.transcript
    build = tx["genome_builds"][record.assembly]
    cds_start, cds_end = tx.get("start_codon"), tx.get("stop_codon")
    if cds_start is None or cds_end is None:
        return None, "A coding region is unavailable or the transcript is noncoding.", ""
    if tx.get("partial"):
        return None, "A transcript is annotated as partial.", ""
    partial_coverage = False
    mismatch = build.get("genome_mismatch")
    if isinstance(mismatch, Mapping):
        for field in ("transcript", "alignment"):
            statistics = mismatch.get(field)
            coverage = statistics.get("pct_coverage") if isinstance(statistics, Mapping) else None
            if isinstance(coverage, (int, float)) and not isinstance(coverage, bool) and coverage < 100:
                partial_coverage = True
    exons = sorted(build["exons"], key=lambda exon: exon[2])
    cursor = 0
    for exon in exons:
        start, end, _, tx_start, tx_end = exon[:5]
        gap = exon[5] if len(exon) > 5 else None
        if gap is not None or end - start != tx_end - tx_start + 1:
            return None, "An exon alignment has a gap or unequal transcript and genomic lengths.", ""
        if tx_start - 1 != cursor:
            return None, "An alignment contains unaligned transcript bases.", ""
        cursor = tx_end
    if cds_end > cursor:
        return None, "The CDS extends beyond the aligned transcript.", ""
    entry = source.lookup(record.accession) if source is not None else None
    if entry is None or entry.accession != record.accession or entry.source.casefold() != record.source.casefold():
        tail = "unverified"
    elif len(entry.sequence) < cursor:
        return None, f"Exact sequence for {record.accession} is shorter than its exon alignment.", ""
    elif len(entry.sequence) > cursor:
        tail = "unaligned"
    else:
        tail = "verified"
    if partial_coverage and tail != "unaligned":
        # Exon transcript offsets above start at one and are contiguous, and
        # span the CDS. A coverage shortfall therefore leaves the 3′ end
        # uncertain without invalidating the projected CDS and 5′ UTR.
        tail = "partial_coverage"
    ranges = {"utr5": (0, cds_start), "cds": (cds_start, cds_end), "utr3": (cds_end, cursor)}
    parts: dict[str, list[tuple[int, int]]] = {key: [] for key in ranges}
    for start, end, _, tx_start, tx_end, *_ in exons:
        transcript_start = tx_start - 1
        for key, (lower, upper) in ranges.items():
            low, high = max(transcript_start, lower), min(tx_end, upper)
            if low >= high:
                continue
            if build["strand"] == "+":
                genomic = (start + low - transcript_start, start + high - transcript_start)
            else:
                genomic = (end - (high - transcript_start), end - (low - transcript_start))
            parts[key].append(genomic)
    return parts, "", tail


def _summarize_transcripts(left: Annotation, right: Annotation,
                           left_view: Mapping[str, Any], right_view: Mapping[str, Any],
                           sequences: SequenceSource | None) -> dict[str, Any]:
    reason = ""
    contig = left_view["contig"]
    if (left.assembly != right.assembly or not isinstance(contig, str)
            or _VERSIONED_CONTIG.fullmatch(contig) is None or contig != right_view["contig"]
            or left_view["strand"] != right_view["strand"]):
        reason = "A shared assembly, versioned contig, and strand are required."
        left_parts = right_parts = None
    else:
        left_parts, left_reason, left_tail = _summary_parts(left, sequences)
        right_parts, right_reason, right_tail = _summary_parts(right, sequences)
        reason = "; ".join(dict.fromkeys(filter(None, (left_reason, right_reason))))

    if reason:
        unknown = {"match": None, "reason": reason}
        return {"cds": dict(unknown), "utr5": dict(unknown),
                "utr3": {**unknown, "end_verified": False}}
    assert left_parts is not None and right_parts is not None
    summary: dict[str, Any] = {}
    for key in ("cds", "utr5", "utr3"):
        if key == "utr3":
            if "unaligned" in (left_tail, right_tail):
                summary[key] = {"match": None, "end_verified": False,
                                "reason": "A transcript has unaligned 3′ sequence."}
            elif "partial_coverage" in (left_tail, right_tail):
                summary[key] = {"match": None, "end_verified": False,
                                "reason": "The source reports partial transcript-to-genome coverage."}
            else:
                match = left_parts[key] == right_parts[key]
                verified = left_tail == right_tail == "verified"
                status = "match" if match else "differ"
                reason = f"Projected cDOT 3′ UTR exon intervals and boundaries {status}."
                if not verified:
                    reason += " Transcript ends are unverified against exact sequences."
                summary[key] = {"match": match, "reason": reason, "end_verified": verified}
            continue
        match = left_parts[key] == right_parts[key]
        summary[key] = {"match": match,
                        "reason": ("Projected exon intervals and boundaries match." if match else
                                   "Projected exon intervals or boundaries differ.")}
    return summary


def _annotation_sequence_warnings(record: Annotation, entry: ExactSequence, *, cds: bool) -> list[str]:
    """Explain when cDOT does not fully describe an independently sourced sequence."""
    tx = record.transcript
    build = tx.get("genome_builds", {}).get(record.assembly, {})
    warnings: list[str] = []
    if tx.get("partial"):
        warnings.append(f"{record.accession}: cDOT marks the transcript annotation as partial.")
    if tx.get("start_codon") is None or tx.get("stop_codon") is None:
        warnings.append(f"{record.accession}: cDOT does not define CDS and UTR boundaries.")
    mismatch = build.get("genome_mismatch")
    if isinstance(mismatch, Mapping):
        for key in ("transcript", "alignment"):
            stats = mismatch.get(key)
            coverage = stats.get("pct_coverage") if isinstance(stats, Mapping) else None
            if isinstance(coverage, (int, float)) and not isinstance(coverage, bool) and coverage < 100:
                warnings.append(f"{record.accession}: cDOT reports partial transcript-to-genome coverage.")
                break
    exons = sorted(build.get("exons", []), key=lambda exon: exon[2])
    cursor = 0
    gaps = False
    for exon in exons:
        start, end, _, tx_start, tx_end = exon[:5]
        gap = exon[5] if len(exon) > 5 else None
        if gap is not None or end - start != tx_end - tx_start + 1 or tx_start - 1 != cursor:
            gaps = True
        cursor = tx_end
    if gaps:
        warnings.append(f"{record.accession}: the cDOT alignment contains gaps or unaligned bases.")
    if exons and cursor != len(entry.sequence):
        warnings.append(
            f"{record.accession}: the cDOT alignment ends at transcript position {cursor}, "
            f"while the exact source sequence has {len(entry.sequence)} bases."
        )
    if cds and (entry.cds_start, entry.cds_end) != (tx.get("start_codon"), tx.get("stop_codon")):
        warnings.append(f"{record.accession}: source-record CDS bounds differ from the cDOT annotation.")
    return warnings


def _count_aligned_identities(first: str, second: str) -> tuple[int | None, str]:
    """Identical bases in the first bounded global alignment, or an explanation."""
    if not isinstance(first, str) or not isinstance(second, str):
        return None, "sequences are unavailable."
    first, second = first.upper(), second.upper()
    if not first or not second or (set(first) | set(second)) - set("ACGT"):
        return None, "sequences contain ambiguous or unavailable bases."
    if first == second:
        return len(first), ""
    if len(first) * len(second) > _MAX_ALIGNMENT_CELLS:
        return None, f"alignment exceeds the {_MAX_ALIGNMENT_CELLS:,}-cell limit."
    from Bio.Align import PairwiseAligner
    # Traceback is memory intensive; concurrent comparisons share a bound.
    with _ALIGNMENT_LOCK:
        aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                                 open_gap_score=-3, extend_gap_score=-1)
        return aligner.align(first, second)[0].counts().identities, ""


def _sequence_overlap(left: Annotation, right: Annotation, source: SequenceSource | None,
                      *, cds: bool = False) -> dict[str, Any]:
    """Percent identity of exact full transcripts or independently annotated CDSs."""
    target = "Source-record CDS" if cds else "Exact transcript"
    denominator = "source-record CDS" if cds else "full transcript"
    method = (f"{target} sequences; first optimal Biopython global alignment "
              "(match 2, mismatch -1, gap open -3, gap extend -1). "
              f"Identical A/C/G/T bases divided by each {denominator} length.")
    result: dict[str, Any] = {"left_percent": None, "right_percent": None,
                              "identical_bases": None, "left_bases": None, "right_bases": None,
                              "method": method, "reason": "", "warnings": [],
                              "left": None, "right": None}
    if source is None:
        result["reason"] = "Exact transcript sequences are not configured."
        return result
    records = [source.lookup(left.accession), source.lookup(right.accession)]
    inputs = []
    for name, annotation, entry in zip(("left", "right"), (left, right), records):
        if entry is None:
            result["reason"] = f"Exact transcript sequence is unavailable for {annotation.accession}."
            return result
        if entry.accession != annotation.accession or entry.source.casefold() != annotation.source.casefold():
            result["reason"] = f"Sequence accession or source does not match {annotation.accession}."
            return result
        sequence = entry.sequence[entry.cds_start:entry.cds_end] if cds else entry.sequence
        result[name] = {"accession": entry.accession, "source": entry.source,
                        "provenance": entry.provenance, "sha256": entry.sha256,
                        **({"cds_start": entry.cds_start, "cds_end": entry.cds_end} if cds else {})}
        result["warnings"].extend(_annotation_sequence_warnings(annotation, entry, cds=cds))
        if not sequence or set(sequence) - set("ACGT"):
            result["reason"] = f"{target} sequence for {annotation.accession} contains ambiguous or unavailable bases."
            return result
        inputs.append(sequence)
        result[name + "_bases"] = len(sequence)
    first, second = inputs
    identical, reason = _count_aligned_identities(first, second)
    if identical is None:
        result["reason"] = f"{target} {reason}"
        return result
    result["identical_bases"] = identical
    result["left_percent"] = 100 * identical / len(first)
    result["right_percent"] = 100 * identical / len(second)
    return result


def _add_sequence_overlaps(summary: dict[str, Any], left: Annotation, right: Annotation,
                           sequences: SequenceSource | None,
                           references: Mapping[str, ReferenceFasta] | None) -> None:
    summary["sequence_overlap"] = _sequence_overlap(left, right, sequences)
    summary["cds_overlap"] = _sequence_overlap(left, right, sequences, cds=True)
    need_transcript = summary["sequence_overlap"]["left_percent"] is None
    need_cds = summary["cds_overlap"]["left_percent"] is None
    if need_transcript or need_cds:
        from .reference_comparison import compare_reference_sequences
        estimates = compare_reference_sequences(left, right, references or {},
                                                need_transcript=need_transcript, need_cds=need_cds)
        if need_transcript:
            summary["reference_sequence_overlap"] = estimates["transcript"]
        if need_cds:
            summary["reference_cds_overlap"] = estimates["cds"]


def summarize_transcripts(left: Annotation, right: Annotation, *,
                          genes: GeneResolver | None = None,
                          sequences: SequenceSource | None = None,
                          references: Mapping[str, ReferenceFasta] | None = None) -> dict[str, Any]:
    """Summarize structure and exact or labeled reference-spliced sequence matches.

    Requires an established same-gene identity and valid annotations. Comparisons
    use selected annotated exon boundaries; unsupported or incomplete alignments
    produce unknown results. No assumption is made about unannotated sequence.
    """
    _same_gene(left, right, genes)
    left_view, _, _ = _view(left)
    right_view, _, _ = _view(right)
    summary = _summarize_transcripts(left, right, left_view, right_view, sequences)
    _add_sequence_overlaps(summary, left, right, sequences, references)
    return summary


def _sequence(record: Annotation, source: SequenceSource | None) -> tuple[str | None, str, dict[str, Any] | None]:
    if source is None or (entry := source.lookup(record.accession)) is None:
        return None, "Exact transcript sequence and compatible CDS annotation are not configured.", None
    if entry.accession != record.accession or entry.source.casefold() != record.source.casefold():
        raise ComparisonError("invalid_sequence", "The transcript sequence source or accession does not match the annotation.")
    tx = record.transcript
    provenance = {"source": entry.source, "provenance": entry.provenance, "sha256": entry.sha256}
    if (entry.cds_start, entry.cds_end) != (tx.get("start_codon"), tx.get("stop_codon")):
        return None, "Exact sequence CDS bounds do not match the selected cDOT annotation.", provenance
    if tx.get("partial"):
        return None, "The selected transcript is annotated as partial.", provenance
    cds = entry.sequence[entry.cds_start:entry.cds_end].upper()
    if not cds or set(cds) - set("ACGT"):
        return None, "CDS contains ambiguous or unavailable bases.", provenance
    return cds, "", provenance


class ComparisonService:
    """Compare exact versions through an annotation index and optional sequence source."""

    def __init__(self, annotations: AnnotationSource, sequences: SequenceSource | None = None,
                 genes: GeneResolver | None = None,
                 references: Mapping[str, ReferenceFasta] | None = None):
        self.annotations = annotations
        self.sequences = sequences
        self.genes = genes
        self.references = dict(references or {})

    def reference_window(self, assembly: str, contig: str, start: int, end: int) -> dict[str, Any]:
        if assembly not in ("GRCh37", "GRCh38"):
            raise ComparisonError("invalid_assembly", "Select GRCh37 or GRCh38.")
        reference = self.references.get(assembly)
        if reference is None:
            raise ComparisonError("reference_unavailable", f"No reference FASTA is configured for {assembly}.")
        if not _VERSIONED_CONTIG.fullmatch(contig):
            raise ComparisonError("invalid_reference_window", "Use an exact versioned contig accession.")
        try:
            bases = reference.fetch(contig, start, end)
        except KeyError as exc:
            raise ComparisonError("reference_unavailable", f"Contig {contig} is not in the configured reference.") from exc
        except ReferenceFastaError as exc:
            raise ComparisonError("reference_error", f"Reference FASTA cannot be used: {exc}") from exc
        except (TypeError, ValueError) as exc:
            raise ComparisonError("invalid_reference_window", str(exc)) from exc
        except OSError as exc:
            raise ComparisonError("reference_error", f"Cannot read reference FASTA: {exc}") from exc
        return {"assembly": assembly, "contig": contig, "start": start, "end": end,
                "sequence": bases, "reference_sha256": reference.sha256}

    def _resolve(self, accession: str, assembly: str, record_key: str | None = None) -> Annotation:
        if not _ACCESSION.fullmatch(accession):
            raise ComparisonError("invalid_accession", "Enter an exact versioned human ENST or RefSeq transcript ID.")
        candidates = self.annotations.lookup(accession, assembly)
        if not candidates:
            raise ComparisonError("not_found", f"{accession} is not available on {assembly}.",
                                  accession=accession, assembly=assembly)
        if record_key is not None:
            selected = [item for item in candidates if item.record_key == record_key]
            if len(selected) != 1:
                raise ComparisonError("invalid_record_key", "The selected record does not match the accession and build.")
            return selected[0]
        primary = [item for item in candidates if item.alignment_kind == "primary"]
        if len(primary) != 1:
            raise ComparisonError("ambiguous", f"{accession} has multiple records on {assembly}.",
                                  candidates=[{"source": item.source, "source_release": item.source_release,
                                               "annotation_sha256": item.annotation_sha256,
                                               "record_key": item.record_key,
                                               "alignment_kind": item.alignment_kind} for item in candidates])
        return primary[0]

    def lookup(self, accession: str, assembly: str = "GRCh38",
               record_key: str | None = None) -> dict[str, Any]:
        if assembly not in ("GRCh37", "GRCh38"):
            raise ComparisonError("invalid_assembly", "Select GRCh37 or GRCh38.")
        record = self._resolve(accession, assembly, record_key)
        view, _, _ = _view(record)
        gene_id, symbol, crosswalk = _gene(record, self.genes)
        candidates = self.annotations.lookup(accession, assembly)
        choices = [{"record_key": item.record_key, "source": item.source,
                    "source_release": item.source_release, "alignment_kind": item.alignment_kind}
                   for item in candidates]
        gene = {"id": gene_id, "symbol": symbol}
        if crosswalk is not None:
            gene["crosswalk"] = crosswalk
        return {"assembly": assembly, "gene": gene,
                "record": view, "candidates": choices}

    def compare(self, left: str, right: str, assembly: str = "GRCh38", *,
                left_record_key: str | None = None, right_record_key: str | None = None) -> dict[str, Any]:
        if assembly not in ("GRCh37", "GRCh38"):
            raise ComparisonError("invalid_assembly", "Select GRCh37 or GRCh38.")
        a = self._resolve(left, assembly, left_record_key)
        b = self._resolve(right, assembly, right_record_key)
        gene = _same_gene(a, b, self.genes)
        av, ac, a_complete = _view(a)
        bv, bc, b_complete = _view(b)
        contig = av["contig"]
        comparable = (isinstance(contig, str) and _VERSIONED_CONTIG.fullmatch(contig) is not None
                      and contig == bv["contig"] and av["strand"] == bv["strand"])
        complete = a_complete and b_complete
        ai, bi = _intervals(ac), _intervals(bc)
        structure: dict[str, Any] = {
            "comparable": comparable, "complete": complete,
            "reason": (("Both records use the same versioned contig and strand." if complete else
                        "A shared axis is available, but one or both CDS projections are incomplete.")
                       if comparable else "A shared versioned contig and strand are unavailable."),
            "common": _objects(_intersect(ai, bi)) if comparable else [],
            "left_only": _objects(_subtract(ai, bi)) if comparable and complete else [],
            "right_only": _objects(_subtract(bi, ai)) if comparable and complete else [],
            "coding_structure_equal": (ac == bc if comparable and complete else None),
        }
        aseq, areason, aprovenance = _sequence(a, self.sequences)
        bseq, breason, bprovenance = _sequence(b, self.sequences)
        if aseq is None or bseq is None:
            sequence: dict[str, Any] = {"status": "unknown", "reason": "; ".join(filter(None, (areason, breason)))}
        elif aseq == bseq:
            sequence = {"status": "equal", "reason": "Exact transcript CDS sequences match."}
        else:
            sequence = {"status": "different", "reason": "Exact transcript CDS sequences differ.",
                        "differences": [
                            {"kind": tag, "left": {"start": i1, "end": i2, "bases": aseq[i1:i2]},
                             "right": {"start": j1, "end": j2, "bases": bseq[j1:j2]}}
                            for tag, i1, i2, j1, j2 in SequenceMatcher(None, aseq, bseq).get_opcodes()
                            if tag != "equal"
                        ],
                        "alignment_note": "Display alignment is not a normalized variant; repeated sequences can align differently."}
        sequence["left"] = aprovenance
        sequence["right"] = bprovenance
        summary = _summarize_transcripts(a, b, av, bv, self.sequences)
        _add_sequence_overlaps(summary, a, b, self.sequences, self.references)
        return {"status": "ok", "assembly": assembly, "gene": gene,
                "records": {"left": av, "right": bv}, "structure": structure,
                "summary": summary, "sequence": sequence}
