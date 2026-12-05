"""Prepare explicitly selected, exact-version human transcript sequence catalogs.

The RefSeq importer reads annotated GenBank records, not unannotated FASTA.
The Ensembl importer also requires independently verified, 0-based half-open
CDS bounds from the same pinned release. The bounds JSON has this shape:
{"records": [{"accession": "ENST00000000001.2", "cds_start": 3,
              "cds_end": 12, "complete": true, "non_exceptional": true}]}.
The flags are assertions made from independent annotation, not inferred from
FASTA. Network access occurs only through the explicit ensembl-rest command.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
from datetime import datetime, timezone
import gzip
import hashlib
from http.client import HTTPException
import json
import os
from pathlib import Path
import re
import sys
import time
from typing import Any, Iterable, Mapping, TextIO
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import uuid
import warnings

from Bio import BiopythonWarning, SeqIO
from Bio.Data.CodonTable import TranslationError
from Bio.Seq import Seq
from Bio.SeqFeature import ExactPosition, SimpleLocation

from .domain import ComparisonError, ExactSequence
from .sequences import SequenceCatalog


_REFSEQ = re.compile(r"(?:NM|NR|XM|XR)_[0-9]+\.[1-9][0-9]*\Z")
_ENSEMBL = re.compile(r"ENST[0-9]+\.[1-9][0-9]*\Z")
_EXCEPTIONAL = {
    "exception", "transl_except", "ribosomal_slippage", "trans_splicing",
    "pseudo", "pseudogene", "partial", "artificial_location",
}
_SUSPICIOUS_NOTE = re.compile(
    r"\b(?:partial|incomplete|frameshift|ribosomal slippage|rna editing)\b", re.I
)
_ENSEMBL_REST = "https://rest.ensembl.org"


class SequenceImportError(ValueError):
    """An input cannot establish the exact, complete coding sequence."""


def _provenance(value: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise SequenceImportError("Explicit source provenance is required.")
    return value.strip()


def _accessions(values: Iterable[str], pattern: re.Pattern[str]) -> list[str]:
    result = list(values)
    if not result:
        raise SequenceImportError("At least one exact versioned accession is required.")
    if any(not isinstance(value, str) or not pattern.fullmatch(value) for value in result):
        raise SequenceImportError("Every accession must be an exact versioned ID for the selected source.")
    if len(set(result)) != len(result):
        raise SequenceImportError("Duplicate requested accessions are not allowed.")
    return result


def _sequence_text(record: Any) -> str:
    try:
        sequence = str(record.seq).upper()
    except Exception as exc:
        raise SequenceImportError(f"{record.id}: sequence is missing or undefined.") from exc
    if not sequence or set(sequence) - set("ACGTRYSWKMBDHVN"):
        raise SequenceImportError(f"{record.id}: invalid or missing nucleotide sequence.")
    return sequence


def _validate_cds(accession: str, sequence: str) -> str:
    if not sequence or set(sequence) - set("ACGT"):
        raise SequenceImportError(f"{accession}: CDS has ambiguous or missing bases.")
    try:
        return str(Seq(sequence).translate(table=1, cds=True))
    except (TranslationError, ValueError) as exc:
        raise SequenceImportError(f"{accession}: CDS is not a complete, ordinary coding sequence: {exc}") from exc


def _exact_record(
    accession: str, sequence: str, start: int, end: int, source: str, provenance: str
) -> dict[str, Any]:
    try:
        entry = ExactSequence(
            accession=accession, sequence=sequence, cds_start=start, cds_end=end,
            source=source, provenance=provenance,
            sha256=hashlib.sha256(sequence.upper().encode("ascii")).hexdigest(),
        )
    except (ComparisonError, UnicodeEncodeError) as exc:
        raise SequenceImportError(f"{accession}: invalid sequence record: {exc}") from exc
    return asdict(entry)


def _refseq_record(record: Any, provenance: str) -> dict[str, Any]:
    accession = record.id
    base, version = accession.rsplit(".", 1)
    accessions = record.annotations.get("accessions")
    if (not isinstance(accessions, list) or not accessions or accessions[0] != base
            or record.annotations.get("sequence_version") != int(version)):
        raise SequenceImportError(f"{accession}: GenBank accession and version disagree.")
    if record.annotations.get("organism") != "Homo sapiens":
        raise SequenceImportError(f"{accession}: GenBank organism is not Homo sapiens.")
    if record.annotations.get("molecule_type") not in {"mRNA", "ncRNA", "misc_RNA", "transcribed RNA", "RNA"}:
        raise SequenceImportError(f"{accession}: GenBank molecule is not a transcript RNA.")
    sources = [feature for feature in record.features if feature.type == "source"]
    if (len(sources) != 1
            or sources[0].qualifiers.get("organism") != ["Homo sapiens"]):
        raise SequenceImportError(f"{accession}: missing or conflicting human source feature.")
    if _SUSPICIOUS_NOTE.search(record.description):
        raise SequenceImportError(f"{accession}: transcript is described as partial or exceptional.")
    if any(
        _EXCEPTIONAL.intersection(feature.qualifiers)
        for feature in record.features if feature.type == "gene"
    ):
        raise SequenceImportError(f"{accession}: gene is annotated as partial or exceptional.")
    coding = [feature for feature in record.features if feature.type == "CDS"]
    if len(coding) != 1:
        raise SequenceImportError(f"{accession}: exactly one CDS feature is required.")
    feature = coding[0]
    qualifiers = feature.qualifiers
    if _EXCEPTIONAL.intersection(qualifiers) or any(
        _SUSPICIOUS_NOTE.search(note) for note in qualifiers.get("note", [])
    ):
        raise SequenceImportError(f"{accession}: partial or exceptional CDS annotation.")
    if qualifiers.get("codon_start", ["1"]) != ["1"] or qualifiers.get("transl_table", ["1"]) != ["1"]:
        raise SequenceImportError(f"{accession}: unsupported CDS frame or translation table.")
    location = feature.location
    if (not isinstance(location, SimpleLocation)
            or type(location.start) is not ExactPosition
            or type(location.end) is not ExactPosition
            or location.strand != 1 or location.ref is not None
            or location.ref_db is not None):
        raise SequenceImportError(f"{accession}: CDS location must be precise, local, contiguous and forward.")
    sequence = _sequence_text(record)
    start, end = int(location.start), int(location.end)
    if start < 0 or end <= start or end > len(sequence):
        raise SequenceImportError(f"{accession}: CDS location is outside the transcript.")
    protein = _validate_cds(accession, sequence[start:end])
    translations = qualifiers.get("translation")
    if translations is not None and (
        len(translations) != 1 or "".join(translations[0].split()).upper() != protein
    ):
        raise SequenceImportError(f"{accession}: CDS disagrees with its annotated translation.")
    return _exact_record(accession, sequence, start, end, "RefSeq", provenance)


def import_refseq_genbank(
    handle: TextIO, accessions: Iterable[str], *, provenance: str
) -> list[dict[str, Any]]:
    """Parse exactly the requested RefSeq accession.versions from local GenBank."""
    wanted = _accessions(accessions, _REFSEQ)
    provenance = _provenance(provenance)
    records: dict[str, dict[str, Any]] = {}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", BiopythonWarning)
            for record in SeqIO.parse(handle, "genbank"):
                if record.id not in wanted:
                    raise SequenceImportError(f"Unexpected GenBank accession {record.id!r}.")
                if record.id in records:
                    raise SequenceImportError(f"Duplicate GenBank accession {record.id}.")
                records[record.id] = _refseq_record(record, provenance)
    except (ValueError, BiopythonWarning, OSError) as exc:
        if isinstance(exc, SequenceImportError):
            raise
        raise SequenceImportError(f"Cannot parse GenBank: {exc}") from exc
    missing = set(wanted) - records.keys()
    if missing:
        raise SequenceImportError(f"Missing GenBank accessions: {', '.join(sorted(missing))}.")
    return [records[accession] for accession in wanted]


def _bounds(records: Any) -> dict[str, tuple[int, int]]:
    if not isinstance(records, dict) or not isinstance(records.get("records"), list):
        raise SequenceImportError("Bounds must be an object containing a records array.")
    parsed: dict[str, tuple[int, int]] = {}
    for row in records["records"]:
        if not isinstance(row, dict):
            raise SequenceImportError("Each bounds record must be an object.")
        accession = row.get("accession")
        if not isinstance(accession, str) or not _ENSEMBL.fullmatch(accession):
            raise SequenceImportError("Bounds require exact versioned human ENST accessions.")
        if accession in parsed:
            raise SequenceImportError(f"Duplicate bounds for {accession}.")
        start, end = row.get("cds_start"), row.get("cds_end")
        if (type(start) is not int or type(end) is not int
                or start < 0 or end <= start):
            raise SequenceImportError(f"{accession}: invalid 0-based, half-open CDS bounds.")
        if row.get("complete") is not True or row.get("non_exceptional") is not True:
            raise SequenceImportError(f"{accession}: bounds must attest complete, non-exceptional CDS.")
        parsed[accession] = (start, end)
    _accessions(parsed, _ENSEMBL)
    return parsed


def _ensembl_selected(
    handle: TextIO, wanted: set[str], kind: str, assembly: str
) -> dict[str, tuple[str, tuple[str, ...]]]:
    result: dict[str, tuple[str, tuple[str, ...]]] = {}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", BiopythonWarning)
            for record in SeqIO.parse(handle, "fasta"):
                if record.id not in wanted:
                    continue
                if record.id in result:
                    raise SequenceImportError(f"Duplicate {kind} FASTA accession {record.id}.")
                fields = record.description.split()
                location = re.fullmatch(
                    rf"(?:chromosome|scaffold|supercontig):{re.escape(assembly)}:"
                    r"[^:\s]+:([0-9]+):([0-9]+):(?:1|-1)",
                    fields[2],
                ) if len(fields) >= 3 else None
                if (len(fields) < 6 or fields[1] != kind or location is None
                        or not (0 < int(location[1]) <= int(location[2]))
                        or not re.fullmatch(r"gene:ENSG[0-9]+\.[1-9][0-9]*", fields[3])
                        or not re.fullmatch(r"gene_biotype:\S+", fields[4])
                        or not re.fullmatch(r"transcript_biotype:\S+", fields[5])):
                    raise SequenceImportError(f"{record.id}: invalid Ensembl {kind} header or assembly.")
                result[record.id] = (_sequence_text(record), tuple(fields[2:6]))
    except (ValueError, BiopythonWarning, OSError) as exc:
        if isinstance(exc, SequenceImportError):
            raise
        raise SequenceImportError(f"Cannot parse {kind} FASTA: {exc}") from exc
    missing = wanted - result.keys()
    if missing:
        raise SequenceImportError(f"Missing exact {kind} FASTA accessions: {', '.join(sorted(missing))}.")
    return result


def import_ensembl_fasta(
    cdna: TextIO, cds: TextIO, bounds: Any, *, release: int, assembly: str, provenance: str
) -> list[dict[str, Any]]:
    """Match pinned-release Ensembl cDNA/CDS FASTA against independently verified bounds."""
    if type(release) is not int or release <= 0 or assembly not in ("GRCh37", "GRCh38"):
        raise SequenceImportError("A numeric Ensembl release and human GRCh37/GRCh38 assembly are required.")
    provenance = _provenance(provenance)
    parsed_bounds = _bounds(bounds)
    wanted = set(parsed_bounds)
    transcripts = _ensembl_selected(cdna, wanted, "cdna", assembly)
    coding = _ensembl_selected(cds, wanted, "cds", assembly)
    result = []
    for accession, (start, end) in parsed_bounds.items():
        sequence, tx_metadata = transcripts[accession]
        cds_sequence, cds_metadata = coding[accession]
        if tx_metadata != cds_metadata:
            raise SequenceImportError(f"{accession}: cDNA and CDS FASTA headers disagree.")
        result.append(_ensembl_record(
            accession, sequence, cds_sequence, start, end,
            f"Ensembl release {release}, {assembly}; {provenance}",
        ))
    return result


def _ensembl_record(
    accession: str, sequence: str, cds: str, start: int, end: int, provenance: str
) -> dict[str, Any]:
    if not sequence or set(sequence) - set("ACGTRYSWKMBDHVN"):
        raise SequenceImportError(f"{accession}: invalid or missing nucleotide sequence.")
    if end > len(sequence) or sequence[start:end] != cds:
        raise SequenceImportError(f"{accession}: CDS does not match the independently supplied bounds.")
    first = sequence.find(cds)
    if first != start or sequence.find(cds, first + 1) != -1:
        raise SequenceImportError(f"{accession}: CDS must occur exactly once in the transcript.")
    _validate_cds(accession, cds)
    return _exact_record(accession, sequence, start, end, "Ensembl", provenance)


def _unique_json_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise SequenceImportError(f"Duplicate JSON field {key!r}.")
        result[key] = value
    return result


def _rest_json(url: str) -> Mapping[str, Any]:
    request = Request(url, headers={
        "Accept": "application/json",
        "Content-Type": "application/json",
        "User-Agent": "tx-diff-vis-sequence-import/1.0",
    })
    try:
        with urlopen(request, timeout=30) as response:
            data = response.read(10_000_001)
        if len(data) > 10_000_000:
            raise SequenceImportError(f"Ensembl REST response is too large: {url}")
        payload = json.loads(data.decode("utf-8"), object_pairs_hook=_unique_json_object)
    except HTTPError as exc:
        try:
            if exc.code == 429:
                retry_after = (
                    exc.headers.get("Retry-After", "the server-specified time")
                    if exc.headers else "the server-specified time"
                )
                raise SequenceImportError(
                    f"Ensembl REST rate limit reached; wait {retry_after} seconds before retrying."
                ) from exc
            raise SequenceImportError(f"Ensembl REST request failed for {url}: {exc}") from exc
        finally:
            exc.close()
    except (URLError, OSError, HTTPException, UnicodeError, json.JSONDecodeError) as exc:
        raise SequenceImportError(f"Ensembl REST request failed for {url}: {exc}") from exc
    if not isinstance(payload, dict) or "error" in payload:
        raise SequenceImportError(f"Ensembl REST returned an error or invalid response for {url}.")
    return payload


def _check_rest_identity(payload: Mapping[str, Any], accession: str) -> None:
    base, version = accession.rsplit(".", 1)
    if (payload.get("id") not in (base, accession)
            or type(payload.get("version")) is not int
            or payload["version"] != int(version)):
        raise SequenceImportError(f"Ensembl REST returned a different or unversioned ID for {accession}.")


def import_ensembl_rest(
    accession: str, bounds: Any, *, assembly: str, provenance: str
) -> list[dict[str, Any]]:
    """Explicitly request a single exact version from public Ensembl REST."""
    _accessions([accession], _ENSEMBL)
    if assembly not in ("GRCh37", "GRCh38"):
        raise SequenceImportError("A human GRCh37/GRCh38 assembly is required.")
    provenance = _provenance(provenance)
    parsed_bounds = _bounds(bounds)
    if set(parsed_bounds) != {accession}:
        raise SequenceImportError("REST bounds must contain exactly the requested accession.")
    base_url = _ENSEMBL_REST if assembly == "GRCh38" else "https://grch37.rest.ensembl.org"
    stable_id = accession.rsplit(".", 1)[0]
    urls = [
        f"{base_url}/lookup/id/{stable_id}",
        f"{base_url}/sequence/id/{stable_id}?{urlencode({'type': 'cdna'})}",
        f"{base_url}/sequence/id/{stable_id}?{urlencode({'type': 'cds'})}",
    ]
    responses: list[Mapping[str, Any]] = []
    for index, url in enumerate(urls):
        if index:
            time.sleep(0.2)
        payload = _rest_json(url)
        _check_rest_identity(payload, accession)
        if index == 0 and (
            payload.get("species") != "homo_sapiens"
            or payload.get("object_type") != "Transcript"
            or payload.get("assembly_name") != assembly
        ):
            raise SequenceImportError(f"{accession}: REST lookup is not a human transcript on {assembly}.")
        responses.append(payload)
    _, cdna, cds = responses
    sequence, coding = cdna.get("seq"), cds.get("seq")
    if not isinstance(sequence, str) or not isinstance(coding, str):
        raise SequenceImportError(f"{accession}: REST sequence responses are invalid.")
    start, end = parsed_bounds[accession]
    retrieved = datetime.now(timezone.utc).isoformat()
    return [_ensembl_record(
        accession, sequence.upper(), coding.upper(), start, end,
        f"Ensembl REST {assembly}, retrieved {retrieved}; "
        + "; ".join(urls) + f"; {provenance}",
    )]


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def write_catalog(path: str | Path, records: list[dict[str, Any]]) -> None:
    """Atomically publish a new catalog, never replacing an existing path."""
    try:
        if not isinstance(records, list) or not all(
            isinstance(record, dict)
            and all(isinstance(record.get(key), str) for key in
                    ("accession", "sequence", "source", "provenance", "sha256"))
            for record in records
        ):
            raise SequenceImportError("Catalog entries must contain the required text fields.")
        SequenceCatalog([ExactSequence(**record) for record in records])
    except (ComparisonError, TypeError) as exc:
        raise SequenceImportError(f"Invalid catalog: {exc}") from exc
    if not records:
        raise SequenceImportError("Refusing to write an empty sequence catalog.")
    destination = Path(path)
    stage = destination.with_name(f".{destination.name}.{uuid.uuid4().hex}.stage")
    created = False
    try:
        with stage.open("x", encoding="utf-8", newline="\n") as handle:
            created = True
            json.dump({"records": records}, handle, indent=2, ensure_ascii=True)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.link(stage, destination)
    except OSError as exc:
        raise SequenceImportError(f"Cannot create catalog {destination}: {exc}") from exc
    finally:
        if created:
            stage.unlink(missing_ok=True)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    refseq = commands.add_parser("refseq", help="Import exact human RefSeq GenBank records")
    refseq.add_argument("--genbank", type=Path, required=True, help="Local GenBank file, optionally .gz")
    refseq.add_argument("--accession", action="append", required=True, help="Exact accession.version; repeat as needed")
    refseq.add_argument("--provenance", required=True, help="Source citation or download provenance")
    refseq.add_argument("--output", type=Path, required=True, help="New catalog file; never overwritten")
    ensembl = commands.add_parser("ensembl", help="Import pinned human Ensembl cDNA and CDS FASTA")
    ensembl.add_argument("--cdna", type=Path, required=True, help="Local cDNA FASTA, optionally .gz")
    ensembl.add_argument("--cds", type=Path, required=True, help="Local CDS FASTA, optionally .gz")
    ensembl.add_argument("--bounds", type=Path, required=True, help=(
        "JSON records with accession, 0-based cds_start, exclusive cds_end, "
        "complete=true and non_exceptional=true, verified from the same release"
    ))
    ensembl.add_argument("--release", type=int, required=True, help="Pinned numeric Ensembl release")
    ensembl.add_argument("--assembly", choices=("GRCh37", "GRCh38"), required=True)
    ensembl.add_argument("--provenance", required=True, help="Source citation for FASTA and verified bounds")
    ensembl.add_argument("--output", type=Path, required=True, help="New catalog file; never overwritten")
    rest = commands.add_parser("ensembl-rest", help="Opt in to public Ensembl REST for one exact ID")
    rest.add_argument("--accession", required=True, help="Exact ENST accession.version")
    rest.add_argument("--bounds", type=Path, required=True, help=(
        "JSON with one independently verified complete, non-exceptional CDS bounds record"
    ))
    rest.add_argument("--assembly", choices=("GRCh37", "GRCh38"), required=True)
    rest.add_argument("--provenance", required=True, help="Citation for independently verified bounds")
    rest.add_argument("--output", type=Path, required=True, help="New catalog file; never overwritten")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    try:
        if os.path.lexists(args.output):
            raise SequenceImportError(f"Cannot create catalog {args.output}: output already exists.")
        if args.command == "refseq":
            digest = _file_sha256(args.genbank)
            with _open_text(args.genbank) as handle:
                records = import_refseq_genbank(
                    handle, args.accession,
                    provenance=f"{_provenance(args.provenance)}; GenBank {args.genbank} sha256={digest}",
                )
        elif args.command == "ensembl":
            inputs = (args.cdna, args.cds, args.bounds)
            provenance = _provenance(args.provenance) + "; " + "; ".join(
                f"{path} sha256={_file_sha256(path)}" for path in inputs
            )
            with _open_text(args.bounds) as handle:
                bounds = json.load(handle, object_pairs_hook=_unique_json_object)
            with _open_text(args.cdna) as cdna, _open_text(args.cds) as cds:
                records = import_ensembl_fasta(
                    cdna, cds, bounds, release=args.release, assembly=args.assembly, provenance=provenance,
                )
        else:
            digest = _file_sha256(args.bounds)
            with _open_text(args.bounds) as handle:
                bounds = json.load(handle, object_pairs_hook=_unique_json_object)
            records = import_ensembl_rest(
                args.accession, bounds, assembly=args.assembly,
                provenance=f"{_provenance(args.provenance)}; bounds {args.bounds} sha256={digest}",
            )
        write_catalog(args.output, records)
    except (SequenceImportError, OSError, UnicodeError, json.JSONDecodeError, EOFError) as exc:
        print(f"sequence import: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
