import unittest
import tempfile
import hashlib
from pathlib import Path
from unittest.mock import patch

from fastapi.testclient import TestClient

from tests.test_domain import LEFT, RIGHT, FixtureIndex, annotation
from tx_diff_viz import ComparisonService
from tx_diff_viz.api import create_app
from tx_diff_viz.genes import GeneCrosswalk
from tx_diff_viz.reference_fasta import ReferenceFasta


class ApiTests(unittest.TestCase):
    def setUp(self):
        left = annotation(LEFT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]])
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [300, 304, 1, 5, 8, None]])
        self.service = ComparisonService(FixtureIndex(left, right))
        self.client = TestClient(create_app(self.service))

    def test_api_uses_the_python_service_result(self):
        response = self.client.get("/api/v1/compare", params={
            "left": LEFT, "right": RIGHT, "assembly": "GRCh38",
        })
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json(), self.service.compare(LEFT, RIGHT))

    def test_transcript_lookup_and_unavailable_version(self):
        response = self.client.get(f"/api/v1/transcripts/{LEFT}")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json(), self.service.lookup(LEFT))
        response = self.client.get("/api/v1/compare", params={"left": "ENST00000000001.9", "right": RIGHT})
        self.assertEqual(response.status_code, 404)
        self.assertEqual(response.json()["detail"]["code"], "not_found")

    def test_different_genes_return_explicit_error(self):
        other = annotation(RIGHT, [[100, 104, 0, 1, 4, None]], gene="777")
        service = ComparisonService(FixtureIndex(self.service.annotations.records[0], other))
        response = TestClient(create_app(service)).get("/api/v1/compare", params={"left": LEFT, "right": RIGHT})
        self.assertEqual(response.status_code, 422)
        self.assertEqual(response.json()["detail"]["code"], "different_genes")

    def test_crosswalk_provenance_matches_python_result(self):
        left = annotation(LEFT, [[100, 104, 0, 1, 4, None]], gene=None)
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None]], gene=None)
        left.transcript["gene_version"] = "ENSG00000157764.14"
        right.transcript["gene_version"] = "673"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hgnc.tsv"
            contents = (b"hgnc_id\tsymbol\tstatus\tensembl_gene_id\tentrez_id\n"
                        b"HGNC:1097\tBRAF\tApproved\tENSG00000157764\t673\n")
            path.write_bytes(contents)
            service = ComparisonService(FixtureIndex(left, right), genes=GeneCrosswalk(path))
            client = TestClient(create_app(service))
            response = client.get("/api/v1/compare", params={"left": LEFT, "right": RIGHT})
            self.assertEqual(response.status_code, 200)
            self.assertEqual(response.json(), service.compare(LEFT, RIGHT))
            self.assertEqual(response.json()["gene"]["crosswalk"]["left"]["sha256"],
                             hashlib.sha256(contents).hexdigest())
            lookup = client.get(f"/api/v1/transcripts/{LEFT}")
            self.assertEqual(lookup.json(), service.lookup(LEFT))

    def test_reference_windows_match_python_and_require_exact_contig(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "genome.fa"
            header = ">NC_000007.14\n"
            path.write_text(header + "ACGTACGT\n", encoding="ascii")
            Path(str(path) + ".fai").write_text(
                f"NC_000007.14\t8\t{len(header)}\t8\t9\n", encoding="ascii"
            )
            service = ComparisonService(self.service.annotations, references={"GRCh38": ReferenceFasta(path)})
            client = TestClient(create_app(service))
            args = {"assembly": "GRCh38", "contig": "NC_000007.14", "start": 2, "end": 6}
            response = client.get("/api/v1/reference", params=args)
            self.assertEqual(response.json(), service.reference_window(**args))
            self.assertEqual(response.json()["sequence"], "GTAC")
            args["contig"] = "chr7"
            self.assertEqual(client.get("/api/v1/reference", params=args).status_code, 422)

    def test_missing_ui_is_reported_explicitly(self):
        with tempfile.TemporaryDirectory() as directory:
            with patch("tx_diff_viz.api._STATIC", Path(directory)):
                response = TestClient(create_app(self.service)).get("/")
        self.assertEqual(response.status_code, 503)
        self.assertEqual(response.json()["detail"]["code"], "ui_unavailable")

    def test_local_igv_browser_assets_are_served(self):
        page = self.client.get("/")
        self.assertEqual(page.status_code, 200)
        self.assertIn("/static/vendor/igv-3.8.10.min.js", page.text)
        self.assertIn("/static/igv_view.js", page.text)
        for path in ("/static/igv_view.js", "/static/vendor/igv-3.8.10.min.js"):
            with self.subTest(path=path):
                self.assertEqual(self.client.get(path).status_code, 200)

    def test_igv_uses_only_configured_indexed_reference_with_bounded_ranges(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "genome.fa"
            data = b">NC_000007.14\nACGTACGT\n"
            path.write_bytes(data)
            index = Path(str(path) + ".fai")
            index.write_text(f"NC_000007.14\t8\t{data.index(b'ACGT')}\t8\t9\n")
            reference = ReferenceFasta(path)
            client = TestClient(create_app(ComparisonService(
                self.service.annotations, references={"GRCh38": reference})))
            info = client.get("/api/v1/igv/reference/GRCh38")
            self.assertEqual(info.status_code, 200)
            fasta_url, index_url = info.json()["fasta_url"], info.json()["index_url"]
            self.assertEqual(client.get(index_url).text, index.read_text())
            response = client.get(fasta_url, headers={"Range": "bytes=4-12"})
            self.assertEqual(response.status_code, 206)
            self.assertEqual(response.content, data[4:13])
            self.assertEqual(response.headers["content-range"], f"bytes 4-12/{len(data)}")
            for bad_range in (None, "bytes=999-", "bytes=0-1,3-4", "bytes=-2"):
                headers = {} if bad_range is None else {"Range": bad_range}
                self.assertEqual(client.get(fasta_url, headers=headers).status_code, 416)
            self.assertEqual(client.get("/api/v1/igv/reference/GRCh37").status_code, 503)
            self.assertEqual(client.get("/api/v1/igv/reference/unknown").status_code, 422)
            path.write_bytes(data.replace(b"ACGT", b"TGCA"))
            for url in (fasta_url, index_url, "/api/v1/igv/reference/GRCh38"):
                headers = {"Range": "bytes=0-1"} if url == fasta_url else {}
                self.assertEqual(client.get(url, headers=headers).status_code, 500)

    def test_igv_index_is_restricted_to_requested_contigs(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "genome.fa"
            data = b">NC_000007.14\nACGTACGT\n>NC_000008.11\nTTGGCCAA\n"
            path.write_bytes(data)
            row7 = f"NC_000007.14\t8\t{data.index(b'ACGTACGT')}\t8\t9\n"
            row8 = f"NC_000008.11\t8\t{data.index(b'TTGGCCAA')}\t8\t9\n"
            Path(str(path) + ".fai").write_text(row7 + row8)
            client = TestClient(create_app(ComparisonService(
                self.service.annotations, references={"GRCh38": ReferenceFasta(path)})))
            url = "/api/v1/igv/reference/GRCh38/fai"
            self.assertEqual(client.get(url, params={"contig": "NC_000008.11"}).text, row8)
            self.assertEqual(client.get(url, params=[("contig", "NC_000008.11"),
                                                      ("contig", "NC_000007.14")]).text, row7 + row8)
            self.assertEqual(client.get(url, params={"contig": "chr7"}).status_code, 503)
            self.assertEqual(client.get(url).text, row7 + row8)


if __name__ == "__main__":
    unittest.main()
