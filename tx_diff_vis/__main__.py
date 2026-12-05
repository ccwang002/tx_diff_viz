"""Explicit local setup and server commands."""

from __future__ import annotations

import argparse
import sqlite3
import sys

from .cdot_index import CdotIndexError, CdotSource, build_index
from .cdot_regions import build_region_index
from .domain import ComparisonError
from .service import open_service


def _reference(value: str) -> tuple[str, str]:
    assembly, separator, path = value.partition("=")
    if not separator or assembly not in ("GRCh37", "GRCh38") or not path:
        raise argparse.ArgumentTypeError("Use GRCh37=PATH or GRCh38=PATH.")
    return assembly, path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="tx-diff-vis")
    commands = parser.add_subparsers(dest="command", required=True)
    indexing = commands.add_parser("index", help="Build a local cDOT index from downloaded files.")
    indexing.add_argument("--ensembl", required=True)
    indexing.add_argument("--refseq", required=True)
    indexing.add_argument("--out", required=True)
    indexing.add_argument("--overwrite", action="store_true")
    regions = commands.add_parser("index-regions", help="Build a local region index without changing the cDOT index.")
    regions.add_argument("--index", required=True)
    regions.add_argument("--out", required=True)
    server = commands.add_parser("serve", help="Serve the local API and UI.")
    server.add_argument("--index", required=True)
    server.add_argument("--sequences", action="append", help="Exact-transcript sequence catalog; repeat as needed.")
    server.add_argument("--hgnc", help="Pinned HGNC complete TSV crosswalk.")
    server.add_argument("--reference", type=_reference, action="append", default=[],
                        help="Indexed FASTA as GRCh38=PATH or GRCh37=PATH; repeat for each build.")
    server.add_argument("--host", default="127.0.0.1")
    server.add_argument("--port", type=int, default=8000)
    args = parser.parse_args(argv)
    try:
        if args.command == "index":
            build_index(args.out, [CdotSource(args.ensembl, "Ensembl"), CdotSource(args.refseq, "RefSeq")],
                        overwrite=args.overwrite)
            print(f"Built cDOT index: {args.out}")
            return 0
        if args.command == "index-regions":
            build_region_index(args.index, args.out)
            print(f"Built cDOT region index: {args.out}")
            return 0
        references = dict(args.reference)
        if len(references) != len(args.reference):
            parser.error("Provide at most one reference FASTA per assembly.")
        service = open_service(args.index, sequences=args.sequences, hgnc=args.hgnc, references=references)
        import uvicorn
        from .api import create_app
        uvicorn.run(create_app(service), host=args.host, port=args.port)
        return 0
    except (CdotIndexError, ComparisonError, OSError, sqlite3.Error, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
