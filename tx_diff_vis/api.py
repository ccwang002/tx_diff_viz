"""FastAPI adapter over the reusable comparison service."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

from fastapi import FastAPI, Query, Request
from fastapi.responses import FileResponse, JSONResponse, Response
from fastapi.staticfiles import StaticFiles

from .domain import ComparisonError, ComparisonService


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

    return app
