"""Opt-in BRAF checks against locally prepared public reference data."""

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
        self.assertEqual((summary["exon_overlap"]["shared_bases"],
                          summary["exon_overlap"]["left_bases"],
                          summary["exon_overlap"]["right_bases"]), (2507, 6459, 9687))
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
        self.assertEqual(result["summary"]["exon_overlap"]["left_percent"], 100)
        self.assertEqual(result["summary"]["sequence_overlap"]["right_percent"], 100)
        with self.assertRaises(ComparisonError) as caught:
            self.service.compare("ENST00000646891.2", "NM_001354609.2", "GRCh37")
        self.assertEqual(caught.exception.code, "not_found")

    def test_historical_version_requires_exact_sequence(self):
        result = self.service.compare("ENST00000646891.1", "ENST00000646891.2", "GRCh38")
        self.assertTrue(result["structure"]["coding_structure_equal"])
        self.assertEqual(result["sequence"]["status"], "unknown")


if __name__ == "__main__":
    unittest.main()
