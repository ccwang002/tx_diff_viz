"""Opt-in checks against locally prepared public reference data."""

import os
from pathlib import Path
import unittest

from fastapi.testclient import TestClient

from tx_diff_vis import ComparisonError, open_service
from tx_diff_vis.api import create_app


INDEX = os.environ.get("TX_DIFF_VIS_TEST_REAL_INDEX")
CATALOGS = os.environ.get("TX_DIFF_VIS_TEST_SEQUENCE_CATALOGS")


@unittest.skipUnless(INDEX and CATALOGS, "Set TX_DIFF_VIS_TEST_REAL_INDEX and TX_DIFF_VIS_TEST_SEQUENCE_CATALOGS.")
class RealBrafTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        assert INDEX is not None and CATALOGS is not None
        cls.service = open_service(Path(INDEX), sequences=[Path(path) for path in CATALOGS.split(os.pathsep)])

    def test_requested_pair_cds_and_genomic_differences(self):
        result = self.service.compare("ENST00000646891.2", "NM_001354609.2", "GRCh38")
        self.assertEqual(result["gene"]["id"], "HGNC:1097")
        self.assertEqual(result["sequence"]["status"], "different")
        self.assertEqual(result["structure"]["left_only"], [{"start": 140734596, "end": 140734616}])
        self.assertEqual(result["structure"]["right_only"], [{"start": 140726493, "end": 140726516}])
        self.assertTrue(result["structure"]["complete"])
        summary = result["summary"]
        self.assertFalse(summary["cds"]["match"])
        self.assertTrue(summary["utr5"]["match"])
        self.assertFalse(summary["utr3"]["match"])
        self.assertNotIn("exon_overlap", summary)
        self.assertEqual(summary["sequence_overlap"]["identical_bases"], 5554)
        response = TestClient(create_app(self.service)).get("/api/v1/compare", params={
            "left": "ENST00000646891.2", "right": "NM_001354609.2", "assembly": "GRCh38",
        })
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.json(), result)

    def test_mane_pair_and_absent_grch37_version(self):
        result = self.service.compare("ENST00000646891.2", "NM_004333.6", "GRCh38")
        self.assertEqual(result["sequence"]["status"], "equal")
        self.assertTrue(result["structure"]["coding_structure_equal"])
        self.assertTrue(all(result["summary"][field]["match"] for field in ("cds", "utr5", "utr3")))
        self.assertEqual(result["summary"]["sequence_overlap"]["right_percent"], 100)
        with self.assertRaises(ComparisonError) as caught:
            self.service.compare("ENST00000646891.2", "NM_001354609.2", "GRCh37")
        self.assertEqual(caught.exception.code, "not_found")

    def test_historical_version_requires_exact_sequence(self):
        result = self.service.compare("ENST00000646891.1", "ENST00000646891.2", "GRCh38")
        self.assertTrue(result["structure"]["coding_structure_equal"])
        self.assertEqual(result["sequence"]["status"], "unknown")


@unittest.skipUnless(INDEX, "Set TX_DIFF_VIS_TEST_REAL_INDEX.")
class RealIdh1VersionTests(unittest.TestCase):
    def test_idh1_version_history_uses_projected_utr_annotations(self):
        service = open_service(Path(INDEX))
        left, right = "ENST00000345146.7", "ENST00000345146.6"
        result = service.compare(left, right, "GRCh38")
        self.assertEqual(result["gene"], {"id": "HGNC:5382", "symbol": "IDH1"})
        self.assertTrue(result["summary"]["cds"]["match"])
        self.assertFalse(result["summary"]["utr5"]["match"])
        self.assertFalse(result["summary"]["utr3"]["match"])
        self.assertFalse(result["summary"]["utr3"]["end_verified"])
        self.assertIn("unverified", result["summary"]["utr3"]["reason"].lower())
        self.assertEqual(result["sequence"]["status"], "unknown")
        self.assertIsNone(result["summary"]["sequence_overlap"]["left_percent"])
        left_utr3 = [region for exon in result["records"]["left"]["exons"] for region in exon["utr3"]]
        right_utr3 = [region for exon in result["records"]["right"]["exons"] for region in exon["utr3"]]
        self.assertEqual(left_utr3, [{"start": 208236228, "end": 208237078}])
        self.assertEqual(right_utr3, [{"start": 208236226, "end": 208237078}])
        with self.assertRaises(ComparisonError) as caught:
            service.compare(left, right, "GRCh37")
        self.assertEqual(caught.exception.code, "not_found")


if __name__ == "__main__":
    unittest.main()
