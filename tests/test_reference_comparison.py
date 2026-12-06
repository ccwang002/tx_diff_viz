from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from tx_diff_vis import Annotation
from tx_diff_vis.reference_comparison import compare_reference_sequences
from tx_diff_vis.reference_fasta import ReferenceFasta


LEFT = "ENST00000000001.1"
RIGHT = "NM_000001.2"


def annotation(accession, exons, *, strand="+", cds=(1, 7), contig="NC_000001.11",
               assembly="GRCh38", partial=False, mismatch=None):
    build = {"contig": contig, "strand": strand, "exons": exons}
    if mismatch is not None:
        build["genome_mismatch"] = mismatch
    tx = {"id": accession, "gene_name": "TEST", "hgnc": "1234",
          "start_codon": cds[0], "stop_codon": cds[1], "genome_builds": {assembly: build}}
    if partial:
        tx["partial"] = 1
    return Annotation(accession, "Ensembl" if accession.startswith("ENST") else "RefSeq",
                      "cDOT-test", assembly, tx, "annotation-checksum")


class ReferenceComparisonTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        path = Path(self.tmp.name) / "reference.fa"
        data = b">NC_000001.11\nAACCGGTTAACCGGTTAACCGGTT\n>NC_000002.12\nAAAAAANN\n"
        path.write_bytes(data)
        Path(f"{path}.fai").write_text(
            f"NC_000001.11\t24\t{data.index(b'AACCGGTT')}\t24\t25\n"
            f"NC_000002.12\t8\t{data.index(b'AAAAAANN')}\t8\t9\n")
        self.reference = ReferenceFasta(path)
        self.references = {"GRCh38": self.reference}
        self.plus = [[0, 4, 0, 1, 4, None], [8, 12, 1, 5, 8, None]]
        self.minus = [[20, 24, 0, 1, 4, None], [12, 16, 1, 5, 8, None]]
        self.left = annotation(LEFT, self.plus)
        self.right = annotation(RIGHT, self.plus)

    def test_reference_splicing_plus_minus_and_provenance(self):
        right = annotation(RIGHT, self.minus, strand="-")
        result = compare_reference_sequences(self.left, right, self.references)
        for name in ("transcript", "cds"):
            metric = result[name]
            self.assertEqual((metric["left_percent"], metric["right_percent"]), (100, 100))
            self.assertEqual(metric["identical_bases"], 8 if name == "transcript" else 6)
            self.assertIn("Reference-spliced", metric["method"])
            self.assertTrue(any("curated" in warning for warning in metric["warnings"]))
            self.assertEqual(metric["left"]["reference_sha256"], self.reference.sha256)
            self.assertEqual(metric["left"]["annotation_sha256"], "annotation-checksum")
            self.assertEqual(metric["left"]["annotation_source"], "Ensembl")
            self.assertEqual(metric["right"]["annotation_source"], "RefSeq")
            self.assertEqual(metric["right"]["strand"], "-")
            self.assertEqual(metric["right"]["coverage"]["projected_bases"], metric["right_bases"])
        transcript = result["transcript"]
        self.assertFalse(transcript["left"]["complete"])
        self.assertIsNone(transcript["left"]["coverage"]["transcript_length"])
        self.assertTrue(any("not percentages of full transcripts" in warning for warning in transcript["warnings"]))
        self.assertTrue(result["cds"]["left"]["complete"])
        self.assertEqual(result["cds"]["right"]["coverage"]["genomic_intervals"],
                         [{"start": 20, "end": 23}, {"start": 13, "end": 16}])

    def test_partial_utr_uses_only_covered_transcript_offsets(self):
        partial = annotation(LEFT, [[0, 4, 0, 3, 6, None], [8, 12, 1, 7, 10, None]],
                             cds=(2, 10), partial=True,
                             mismatch={"transcript": {"pct_coverage": 90}})
        full = annotation(RIGHT, self.plus, cds=(0, 8))
        result = compare_reference_sequences(partial, full, self.references)
        for metric in (result["transcript"], result["cds"]):
            self.assertEqual(metric["left_percent"], 100)
            self.assertEqual(metric["right_percent"], 100)
            self.assertTrue(any("partial" in warning for warning in metric["warnings"]))
            self.assertTrue(any("mismatch" in warning for warning in metric["warnings"]))
        self.assertEqual(result["transcript"]["left"]["coverage"]["transcript_start"], 2)
        self.assertTrue(any("first 2 transcript bases" in w for w in result["transcript"]["warnings"]))
        self.assertEqual(result["cds"]["left"]["coverage"]["transcript_start"], 2)

    def test_different_lengths_use_each_sequence_as_its_own_denominator(self):
        shorter = annotation(RIGHT, [[0, 4, 0, 1, 4, None], [8, 11, 1, 5, 7, None]],
                             cds=(1, 6))
        result = compare_reference_sequences(self.left, shorter, self.references)
        transcript = result["transcript"]
        self.assertEqual((transcript["identical_bases"], transcript["left_bases"],
                          transcript["right_bases"]), (7, 8, 7))
        self.assertEqual((transcript["left_percent"], transcript["right_percent"]), (87.5, 100))
        cds = result["cds"]
        self.assertEqual((cds["identical_bases"], cds["left_bases"], cds["right_bases"]), (5, 6, 5))
        self.assertAlmostEqual(cds["left_percent"], 100 * 5 / 6)
        self.assertEqual(cds["right_percent"], 100)

    def test_gap_or_hole_outside_cds_does_not_block_cds_estimate(self):
        for exons, bounds in (
            ([[0, 4, 0, 1, 4, "M4"], [8, 12, 1, 5, 8, None]], (4, 8)),
            ([[0, 4, 0, 1, 4, None], [8, 12, 1, 7, 10, None]], (6, 10)),
        ):
            with self.subTest(exons=exons):
                left = annotation(LEFT, exons, cds=bounds)
                right = annotation(RIGHT, exons, cds=bounds)
                result = compare_reference_sequences(left, right, self.references)
                self.assertIsNone(result["transcript"]["left_percent"])
                self.assertRegex(result["transcript"]["reason"], "gap|gapped")
                self.assertEqual(result["cds"]["left_percent"], 100)
                self.assertEqual(result["cds"]["left_bases"], 4)

    def test_cds_gap_or_hole_cannot_be_filled_from_genome(self):
        cases = (
            [[0, 4, 0, 1, 4, None], [8, 12, 1, 5, 8, "M4"]],
            [[0, 4, 0, 1, 4, None], [8, 12, 1, 7, 10, None]],
        )
        for exons in cases:
            with self.subTest(exons=exons):
                left = annotation(LEFT, exons, cds=(2, 8))
                result = compare_reference_sequences(left, self.right, self.references)
                self.assertIsNone(result["cds"]["left_percent"])
                self.assertRegex(result["cds"]["reason"], "gap|gapped")

    def test_missing_reference_exact_contig_and_ambiguous_bases(self):
        result = compare_reference_sequences(self.left, self.right, {})
        self.assertIn("No reference FASTA", result["transcript"]["reason"])
        missing = annotation(RIGHT, self.plus, contig="NC_000001.10")
        result = compare_reference_sequences(self.left, missing, self.references)
        self.assertIn("NC_000001.10", result["transcript"]["reason"])
        self.assertIsNone(result["transcript"]["right_percent"])
        ambiguous = annotation(RIGHT, [[0, 8, 0, 1, 8, None]], contig="NC_000002.12", cds=(1, 6))
        result = compare_reference_sequences(self.left, ambiguous, self.references)
        self.assertIn("ambiguous", result["transcript"]["reason"])
        self.assertIsNone(result["transcript"]["left_percent"])
        # The ambiguous bases are outside the CDS, so the CDS estimate still works.
        self.assertIsNotNone(result["cds"]["right_percent"])

    def test_bounds_and_work_are_explicitly_limited(self):
        with patch("tx_diff_vis.reference_comparison.MAX_RECONSTRUCTED_BASES", 3):
            result = compare_reference_sequences(self.left, self.right, self.references)
            self.assertIn("reconstruction limit", result["transcript"]["reason"])
            self.assertIn("reconstruction limit", result["cds"]["reason"])
        different = annotation(RIGHT, [[0, 4, 0, 1, 4, None], [4, 8, 1, 5, 8, None]])
        with patch("tx_diff_vis.domain._MAX_ALIGNMENT_CELLS", 10):
            result = compare_reference_sequences(self.left, different, self.references)
            self.assertIn("cell limit", result["transcript"]["reason"])
        result = compare_reference_sequences(self.left, self.right, {}, need_transcript=False, need_cds=True)
        self.assertEqual(result["transcript"]["reason"], "Reference estimate not requested.")
        self.assertIn("No reference FASTA", result["cds"]["reason"])

    def test_rejects_overlapping_or_misordered_alignments(self):
        overlapping = annotation(LEFT, [[0, 4, 0, 1, 4, None], [3, 7, 1, 5, 8, None]])
        result = compare_reference_sequences(overlapping, self.right, self.references)
        self.assertIn("overlap", result["transcript"]["reason"])
        self.assertIn("overlap", result["cds"]["reason"])


if __name__ == "__main__":
    unittest.main()
