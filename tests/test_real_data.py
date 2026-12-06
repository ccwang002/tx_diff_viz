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


@unittest.skipUnless(INDEX, "Set TX_DIFF_VIS_TEST_REAL_INDEX.")
class RealExamplePairsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.service = open_service(Path(INDEX))

    def test_vegfa_exon_skipping_on_positive_strand(self):
        result = self.service.compare("NM_001025366.3", "NM_001025368.3", "GRCh38")
        self.assertEqual(result["gene"], {"id": "HGNC:12680", "symbol": "VEGFA"})
        self.assertEqual(result["records"]["left"]["strand"], "+")
        self.assertEqual([len(result["records"][side]["exons"]) for side in ("left", "right")], [8, 7])
        self.assertTrue(result["structure"]["complete"])
        self.assertFalse(result["summary"]["cds"]["match"])
        self.assertEqual(result["structure"]["left_only"], [{"start": 43780731, "end": 43780854}])
        self.assertEqual(result["sequence"]["status"], "unknown")

    def test_apoe_utr_change_with_matching_cds(self):
        result = self.service.compare("NM_000041.4", "NM_001302689.2", "GRCh38")
        self.assertEqual(result["gene"], {"id": "HGNC:613", "symbol": "APOE"})
        self.assertEqual(result["records"]["left"]["strand"], "+")
        self.assertTrue(result["summary"]["cds"]["match"])
        self.assertFalse(result["summary"]["utr5"]["match"])
        self.assertTrue(result["summary"]["utr3"]["match"])
        self.assertEqual(result["sequence"]["status"], "unknown")

    def test_apoe_version_history_changes_3prime_utr(self):
        result = self.service.compare("NM_001302689.1", "NM_001302689.2", "GRCh38")
        self.assertEqual(result["gene"], {"id": "HGNC:613", "symbol": "APOE"})
        self.assertEqual(result["records"]["left"]["strand"], "+")
        self.assertTrue(result["structure"]["complete"])
        self.assertTrue(result["summary"]["cds"]["match"])
        self.assertTrue(result["summary"]["utr5"]["match"])
        self.assertFalse(result["summary"]["utr3"]["match"])
        self.assertFalse(result["summary"]["utr3"]["end_verified"])
        utrs = [[span for exon in result["records"][side]["exons"] for span in exon["utr3"]]
                for side in ("left", "right")]
        self.assertEqual(utrs, [[{"start": 44909250, "end": 44909395}],
                                [{"start": 44909250, "end": 44909393}]])
        self.assertEqual(result["sequence"]["status"], "unknown")

    def test_bcl2_comparison_on_grch37(self):
        result = self.service.compare("NM_000633.3", "NM_000657.3", "GRCh37")
        self.assertEqual(result["gene"], {"id": "HGNC:990", "symbol": "BCL2"})
        self.assertEqual(result["records"]["left"]["contig"], "NC_000018.9")
        self.assertEqual(result["records"]["left"]["strand"], "-")
        self.assertTrue(result["structure"]["complete"])
        self.assertFalse(result["summary"]["cds"]["match"])
        self.assertTrue(result["structure"]["left_only"])
        self.assertTrue(result["structure"]["right_only"])

    def test_tp53_gapped_alignment_reports_unknown_structure(self):
        result = self.service.compare("NM_000546.2", "ENST00000269305.8", "GRCh38")
        self.assertEqual(result["gene"], {"id": "HGNC:11998", "symbol": "TP53"})
        self.assertEqual(result["records"]["left"]["strand"], "-")
        self.assertTrue(result["structure"]["comparable"])
        self.assertFalse(result["structure"]["complete"])
        self.assertIsNone(result["summary"]["cds"]["match"])
        self.assertIn("gap", result["summary"]["cds"]["reason"])
        self.assertTrue(any("incomplete" in warning for warning in result["records"]["left"]["warnings"]))
        self.assertEqual(result["structure"]["left_only"], [])
        self.assertEqual(result["structure"]["right_only"], [])

    def test_tp53_coding_and_noncoding_transcripts(self):
        result = self.service.compare("NM_000546.6", "NR_176326.1", "GRCh38")
        self.assertEqual(result["gene"], {"id": "HGNC:11998", "symbol": "TP53"})
        self.assertEqual(result["records"]["left"]["strand"], "-")
        self.assertEqual([len(result["records"][side]["exons"]) for side in ("left", "right")], [11, 10])
        self.assertFalse(result["structure"]["complete"])
        self.assertIsNone(result["summary"]["cds"]["match"])
        self.assertIn("noncoding", result["summary"]["cds"]["reason"])
        self.assertTrue(all(exon["utr_unknown"] for exon in result["records"]["right"]["exons"]))

    def test_tp53_ensembl_isoforms_have_different_coding_exons(self):
        result = self.service.compare("ENST00000269305.9", "ENST00000359597.8", "GRCh38")
        self.assertEqual(result["gene"], {"id": "HGNC:11998", "symbol": "TP53"})
        self.assertEqual(result["records"]["left"]["strand"], "-")
        self.assertEqual([len(result["records"][side]["exons"]) for side in ("left", "right")], [11, 9])
        self.assertTrue(result["structure"]["complete"])
        self.assertFalse(result["summary"]["cds"]["match"])
        self.assertEqual(result["sequence"]["status"], "unknown")

    def test_mapt_single_exon_noncoding_transcripts(self):
        result = self.service.compare("ENST00000572440.1", "ENST00000576238.1", "GRCh38")
        self.assertEqual(result["gene"], {"id": "HGNC:6893", "symbol": "MAPT"})
        self.assertEqual(result["records"]["left"]["strand"], "+")
        self.assertEqual([len(result["records"][side]["exons"]) for side in ("left", "right")], [1, 1])
        self.assertFalse(result["structure"]["complete"])
        self.assertIsNone(result["summary"]["cds"]["match"])
        self.assertIn("noncoding", result["summary"]["cds"]["reason"])

    def test_cftr_cross_source_cds_match_and_5prime_utr_difference(self):
        result = self.service.compare("ENST00000003084.10", "NM_000492.4", "GRCh38")
        self.assertEqual(result["gene"], {"id": "HGNC:1884", "symbol": "CFTR"})
        self.assertEqual(result["records"]["left"]["source"], "Ensembl")
        self.assertEqual(result["records"]["right"]["source"], "RefSeq")
        self.assertTrue(result["structure"]["complete"])
        self.assertTrue(result["summary"]["cds"]["match"])
        self.assertFalse(result["summary"]["utr5"]["match"])
        self.assertTrue(result["summary"]["utr3"]["match"])
        self.assertEqual(result["sequence"]["status"], "unknown")


if __name__ == "__main__":
    unittest.main()
