import gzip
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import tempfile
import unittest

from fastapi.testclient import TestClient

from tx_diff_viz import open_service
from tx_diff_viz.api import create_app
from tx_diff_viz.cdot_index import CdotSource, build_index


LEFT = "ENST00000000001.1"
RIGHT = "NM_000001.2"


def record(accession, second):
    return {
        "id": accession, "gene_name": "BRAF", "gene_version": "673", "hgnc": "1097",
        "start_codon": 1, "stop_codon": 7,
        "genome_builds": {"GRCh38": {
            "contig": "NC_000007.14", "strand": "+",
            "exons": [[100, 104, 0, 1, 4, None], [second, second + 4, 1, 5, 8, None]],
            "alt_alignments": {"NT_000001.1": [
                {"strand": "+", "exons": [[400, 408, 0, 1, 8, None]]}
            ]},
        }},
    }


class IntegrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        directory = Path(self.tmp.name)
        sources = []
        for accession, source, second in ((LEFT, "Ensembl", 200), (RIGHT, "RefSeq", 300)):
            path = directory / f"{source}.json.gz"
            doc = {"cdot_version": "0.2.39", "genome_builds": ["GRCh38"],
                   "genes": {}, "transcripts": {accession: record(accession, second)}}
            with gzip.open(path, "wt", encoding="utf-8") as file:
                json.dump(doc, file)
            sources.append(CdotSource(path, source))
        index = directory / "cdot.sqlite"
        build_index(index, sources)
        sequence = "AACCGGTT"
        catalog = directory / "sequences.json"
        catalog.write_text(json.dumps({"records": [{
            "accession": accession, "source": source, "provenance": "synthetic fixture",
            "sequence": sequence, "cds_start": 1, "cds_end": 7,
            "sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        } for accession, source in ((LEFT, "Ensembl"), (RIGHT, "RefSeq"))]}), encoding="utf-8")
        self.service = open_service(index, sequences=catalog)

    def test_index_to_python_and_api(self):
        result = self.service.compare(LEFT, RIGHT)
        self.assertEqual(result["gene"]["id"], "HGNC:1097")
        self.assertEqual(result["sequence"]["status"], "equal")
        self.assertNotIn("exon_overlap", result["summary"])
        self.assertEqual(result["structure"]["left_only"], [{"start": 200, "end": 203}])
        client = TestClient(create_app(self.service))
        response = client.get("/api/v1/compare", params={"left": LEFT, "right": RIGHT})
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json(), result)

    def test_alternate_placement_is_explicitly_selectable(self):
        lookup = self.service.lookup(LEFT)
        alternative = next(item for item in lookup["candidates"] if item["alignment_kind"] == "alternate")
        self.assertEqual(lookup["record"]["alignment_kind"], "primary")
        selected = self.service.lookup(LEFT, record_key=alternative["record_key"])
        self.assertEqual(selected["record"]["contig"], "NT_000001.1")
        result = self.service.compare(LEFT, RIGHT, left_record_key=alternative["record_key"])
        self.assertFalse(result["structure"]["comparable"])

    def test_parallel_service_calls_use_separate_sqlite_connections(self):
        with ThreadPoolExecutor(max_workers=4) as pool:
            results = list(pool.map(lambda _: self.service.compare(LEFT, RIGHT), range(12)))
        self.assertTrue(all(result == results[0] for result in results))

    def test_multiple_sequence_catalogs_support_both_sources(self):
        directory = Path(self.tmp.name)
        paths = []
        for accession, source in ((LEFT, "Ensembl"), (RIGHT, "RefSeq")):
            path = directory / f"{source}-sequences.json"
            sequence = "AACCGGTT"
            path.write_text(json.dumps({"records": [{
                "accession": accession, "source": source, "provenance": "synthetic",
                "sequence": sequence, "cds_start": 1, "cds_end": 7,
                "sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            }]}), encoding="utf-8")
            paths.append(path)
        service = open_service(directory / "cdot.sqlite", sequences=paths)
        self.assertEqual(service.compare(LEFT, RIGHT)["sequence"]["status"], "equal")


if __name__ == "__main__":
    unittest.main()
