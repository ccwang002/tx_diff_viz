"""FastAPI adapter over the reusable comparison service."""

from __future__ import annotations

from pathlib import Path
import re
from typing import Annotated

from fastapi import FastAPI, Query, Request
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles

from .domain import ComparisonError, ComparisonService
from .reference_fasta import MAX_RAW_BYTES, ReferenceFastaError


_STATIC = Path(__file__).parent / "static"
_ERROR_STATUS = {
    "invalid_accession": 422,
    "invalid_assembly": 422,
    "not_found": 404,
    "ambiguous": 409,
    "different_genes": 422,
    "gene_unresolved": 422,
    "invalid_annotation": 500,
    "invalid_sequence": 500,
    "invalid_reference_window": 422,
    "invalid_record_key": 422,
    "reference_unavailable": 503,
    "reference_error": 500,
}


def create_app(service: ComparisonService) -> FastAPI:
    app = FastAPI(title="Transcript CDS comparison", version="0.1.0")
    app.mount("/static", StaticFiles(directory=_STATIC, check_dir=False), name="static")

    @app.exception_handler(ComparisonError)
    async def comparison_error(_request: Request, exc: ComparisonError) -> JSONResponse:
        detail = {"code": exc.code, "message": exc.message, **exc.details}
        return JSONResponse(status_code=_ERROR_STATUS.get(exc.code, 500), content={"detail": detail})

    @app.get("/", include_in_schema=False)
    def index() -> Response:
        page = _STATIC / "simple.html"
        if not page.is_file():
            return JSONResponse(status_code=503, content={"detail": {
                "code": "ui_unavailable", "message": "The browser UI is not installed.",
            }})
        return FileResponse(page)

    @app.get("/api/v1/transcripts/{accession}")
    def transcript(accession: str, assembly: str = "GRCh38", record_key: str | None = None) -> dict:
        return service.lookup(accession, assembly, record_key)

    @app.get("/api/v1/compare")
    def compare(
        left: Annotated[str, Query(min_length=1, max_length=80)],
        right: Annotated[str, Query(min_length=1, max_length=80)],
        assembly: str = "GRCh38",
        left_record_key: str | None = None,
        right_record_key: str | None = None,
    ) -> dict:
        return service.compare(left, right, assembly, left_record_key=left_record_key,
                               right_record_key=right_record_key)

    @app.get("/api/v1/reference")
    def reference(assembly: str, contig: str, start: int, end: int) -> dict:
        return service.reference_window(assembly, contig, start, end)

    def igv_reference(assembly: str):
        if assembly not in ("GRCh37", "GRCh38"):
            raise ComparisonError("invalid_assembly", "Select GRCh37 or GRCh38.")
        reference = service.references.get(assembly)
        if reference is None:
            raise ComparisonError("reference_unavailable", f"No reference FASTA is configured for {assembly}.")
        return reference

    @app.get("/api/v1/igv/reference/{assembly}")
    def igv_reference_info(assembly: str) -> dict[str, str]:
        reference = igv_reference(assembly)
        try:
            reference.indexed_fasta_bytes(0, 0)
        except (ReferenceFastaError, OSError) as exc:
            raise ComparisonError("reference_error", f"Reference FASTA cannot be used: {exc}") from exc
        base = f"/api/v1/igv/reference/{assembly}"
        return {"fasta_url": f"{base}/fasta", "index_url": f"{base}/fai"}

    @app.get("/api/v1/igv/reference/{assembly}/fai")
    def igv_fasta_index(assembly: str, contig: Annotated[list[str] | None, Query()] = None) -> Response:
        try:
            index = igv_reference(assembly).indexed_fasta_index(contig)
        except KeyError as exc:
            raise ComparisonError("reference_unavailable", str(exc)) from exc
        except (ReferenceFastaError, OSError) as exc:
            raise ComparisonError("reference_error", f"Reference FASTA cannot be used: {exc}") from exc
        return Response(index, media_type="text/plain", headers={"Cache-Control": "no-store"})

    @app.get("/api/v1/igv/reference/{assembly}/fasta")
    def igv_fasta(assembly: str, request: Request) -> Response:
        reference = igv_reference(assembly)
        size = reference.size_bytes
        match = re.fullmatch(r"bytes=(\d{1,20})-(\d{0,20})", request.headers.get("range", ""))
        if match is None:
            return Response(status_code=416, headers={"Content-Range": f"bytes */{size}"})
        start = int(match.group(1))
        end = min(int(match.group(2)), size - 1) if match.group(2) else size - 1
        if start > end or end - start + 1 > MAX_RAW_BYTES:
            return Response(status_code=416, headers={"Content-Range": f"bytes */{size}"})
        try:
            data = reference.indexed_fasta_bytes(start, end + 1)
        except (ReferenceFastaError, OSError) as exc:
            raise ComparisonError("reference_error", f"Reference FASTA cannot be used: {exc}") from exc
        return Response(data, status_code=206, media_type="application/octet-stream", headers={
            "Content-Range": f"bytes {start}-{end}/{size}", "Accept-Ranges": "bytes",
            "Cache-Control": "no-store",
        })

    return app
