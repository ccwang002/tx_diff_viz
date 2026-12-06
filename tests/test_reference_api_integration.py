"""Reference-spliced estimates across the service, helper, and HTTP API."""

import gzip
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from fastapi.testclient import TestClient

from tx_diff_vis import Annotation, ComparisonService, ExactSequence, open_service, summarize_transcripts
from tx_diff_vis.api import create_app
from tx_diff_vis.cdot_index import CdotSource, build_index
from tx_diff_vis.reference_fasta import ReferenceFasta
from tx_diff_vis.sequences import SequenceCatalog


LEFT = "ENST00000000001.1"
RIGHT = "NM_000001.2"


def annotation(accession, exons, cds, *, partial=False):
    source = "Ensembl" if accession.startswith("ENST") else "RefSeq"
    tx = {"id": accession, "hgnc": "1097", "gene_name": "BRAF",
          "start_codon": cds[0], "stop_codon": cds[1],
          "genome_builds": {"GRCh38": {"contig": "NC_000001.11", "strand": "+", "exons": exons}}}
    if partial:
        tx["partial"] = True
    return Annotation(accession, source, "cDOT-test", "GRCh38", tx, "annotation-checksum")


def exact(accession, sequence, cds):
    source = "Ensembl" if accession.startswith("ENST") else "RefSeq"
    return ExactSequence(accession, sequence, *cds, source, "synthetic fixture",
                         hashlib.sha256(sequence.encode("ascii")).hexdigest())


class FixtureIndex:
    def __init__(self, *records):
        self.records = records

    def lookup(self, accession, assembly):
        return [record for record in self.records
                if record.accession == accession and record.assembly == assembly]


class ReferenceApiIntegrationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        path = Path(self.temp.name) / "reference.fa"
        self.reference_path = path
        data = b">NC_000001.11\nAACCGGTTAACCGGTTAACCGGTT\n"
        path.write_bytes(data)
        Path(f"{path}.fai").write_text(f"NC_000001.11\t24\t{data.index(b'AACCGGTT')}\t24\t25\n")
        self.reference = ReferenceFasta(path)
        self.references = {"GRCh38": self.reference}

    def compare_all(self, left, right, *, sequences=None, references=None):
        service = ComparisonService(FixtureIndex(left, right), sequences=sequences, references=references)
        service_result = service.compare(LEFT, RIGHT)
        with TestClient(create_app(service)) as client:
            response = client.get("/api/v1/compare", params={"left": LEFT, "right": RIGHT})
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json(), service_result)
        self.assertEqual(service_result["summary"], summarize_transcripts(
            left, right, sequences=sequences, references=references))
        return service_result["summary"]

    def test_partial_transcript_estimates_and_provenance_reach_api_and_helper(self):
        left = annotation(LEFT, [[0, 4, 0, 3, 6, None], [8, 12, 1, 7, 10, None]],
                          (2, 10), partial=True)
        right = annotation(RIGHT, [[0, 4, 0, 1, 4, None], [8, 11, 1, 5, 7, None]], (0, 7))
        summary = self.compare_all(left, right, references=self.references)
        for key in ("reference_sequence_overlap", "reference_cds_overlap"):
            metric = summary[key]
            self.assertEqual((metric["identical_bases"], metric["left_bases"], metric["right_bases"]), (7, 8, 7))
            self.assertEqual((metric["left_percent"], metric["right_percent"]), (87.5, 100))
            self.assertEqual(metric["left"]["reference_sha256"], self.reference.sha256)
            self.assertEqual(metric["left"]["annotation_sha256"], "annotation-checksum")
            self.assertEqual(metric["left"]["annotation_source"], "Ensembl")
            self.assertEqual(metric["right"]["annotation_source"], "RefSeq")
            self.assertTrue(any("partial" in warning for warning in metric["warnings"]))
            self.assertTrue(any("estimate" in warning for warning in metric["warnings"]))
        tx = summary["reference_sequence_overlap"]
        self.assertEqual(tx["left"]["coverage"]["transcript_start"], 2)
        self.assertTrue(any("not percentages of full transcripts" in warning for warning in tx["warnings"]))

    def test_exact_results_take_precedence_over_reference_estimates(self):
        exons = [[0, 4, 0, 1, 4, None], [8, 12, 1, 5, 8, None]]
        left, right = annotation(LEFT, exons, (1, 7)), annotation(RIGHT, exons, (1, 7))
        sequences = SequenceCatalog([exact(LEFT, "ACGTACGT", (1, 7)), exact(RIGHT, "ACGTACGT", (1, 7))])
        summary = self.compare_all(left, right, sequences=sequences, references=self.references)
        self.assertEqual(summary["sequence_overlap"]["left_percent"], 100)
        self.assertEqual(summary["cds_overlap"]["left_percent"], 100)
        self.assertNotIn("reference_sequence_overlap", summary)
        self.assertNotIn("reference_cds_overlap", summary)

    def test_transcript_fallback_is_independent_of_exact_cds(self):
        exons = [[0, 4, 0, 1, 4, None], [8, 12, 1, 5, 8, None]]
        left, right = annotation(LEFT, exons, (1, 7)), annotation(RIGHT, exons, (1, 7))
        sequences = SequenceCatalog([exact(LEFT, "NACCGGTA", (1, 7)), exact(RIGHT, "NACCGGTA", (1, 7))])
        summary = self.compare_all(left, right, sequences=sequences, references=self.references)
        self.assertIsNone(summary["sequence_overlap"]["left_percent"])
        self.assertEqual(summary["reference_sequence_overlap"]["left_percent"], 100)
        self.assertEqual(summary["cds_overlap"]["left_percent"], 100)
        self.assertNotIn("reference_cds_overlap", summary)

    def test_missing_reference_is_reported(self):
        exons = [[0, 4, 0, 1, 4, None], [8, 12, 1, 5, 8, None]]
        summary = self.compare_all(annotation(LEFT, exons, (1, 7)), annotation(RIGHT, exons, (1, 7)))
        for key in ("reference_sequence_overlap", "reference_cds_overlap"):
            self.assertIsNone(summary[key]["left_percent"])
            self.assertIn("No reference FASTA", summary[key]["reason"])

    def test_open_service_uses_reference_path_from_configuration(self):
        exons = [[0, 4, 0, 1, 4, None], [8, 12, 1, 5, 8, None]]
        records = (annotation(LEFT, exons, (1, 7)), annotation(RIGHT, exons, (1, 7)))
        sources = []
        for record in records:
            source_path = Path(self.temp.name) / f"{record.source}.json.gz"
            doc = {"cdot_version": "0.2.39", "genome_builds": ["GRCh38"],
                   "genes": {}, "transcripts": {record.accession: record.transcript}}
            with gzip.open(source_path, "wt", encoding="utf-8") as stream:
                json.dump(doc, stream)
            sources.append(CdotSource(source_path, record.source))
        index = Path(self.temp.name) / "cdot.sqlite"
        build_index(index, sources)
        service = open_service(index, references={"GRCh38": self.reference_path})
        result = service.compare(LEFT, RIGHT)
        self.assertEqual(result["summary"]["reference_sequence_overlap"]["left_percent"], 100)
        self.assertEqual(result["summary"]["reference_cds_overlap"]["left_percent"], 100)
        with TestClient(create_app(service)) as client:
            response = client.get("/api/v1/compare", params={"left": LEFT, "right": RIGHT})
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json(), result)


if __name__ == "__main__":
    unittest.main()
