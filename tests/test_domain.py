import hashlib
from pathlib import Path
import tempfile
import unittest

from tx_diff_vis import Annotation, ComparisonError, ComparisonService, ExactSequence
from tx_diff_vis.domain import summarize_transcripts
from tx_diff_vis.genes import GeneCrosswalk
from tx_diff_vis.sequences import SequenceCatalog


LEFT = "ENST00000000001.1"
RIGHT = "NM_000001.2"


def annotation(accession, exons, *, gene="1097", strand="+", cds=(1, 7), **build_extra):
    source = "Ensembl" if accession.startswith("ENST") else "RefSeq"
    tx = {
        "id": accession,
        "hgnc": gene,
        "gene_name": "BRAF",
        "start_codon": cds[0],
        "stop_codon": cds[1],
        "genome_builds": {"GRCh38": {
            "contig": "NC_000007.14",
            "strand": strand,
            "exons": exons,
            **build_extra,
        }},
    }
    return Annotation(accession, source, "cDOT 0.2.39", "GRCh38", tx, "abc")


def exact(accession, bases, bounds=(1, 7)):
    source = "Ensembl" if accession.startswith("ENST") else "RefSeq"
    return ExactSequence(accession, bases, *bounds, source, "synthetic fixture",
                         hashlib.sha256(bases.encode("ascii")).hexdigest())


class FixtureIndex:
    def __init__(self, *records):
        self.records = records

    def lookup(self, accession, assembly):
        return [r for r in self.records if r.accession == accession and r.assembly == assembly]


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.left = annotation(LEFT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]])
        self.right = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [300, 304, 1, 5, 8, None]])

    def test_structure_and_sequence_are_independent(self):
        sequences = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTT")])
        result = ComparisonService(FixtureIndex(self.left, self.right), sequences).compare(LEFT, RIGHT)
        self.assertEqual(result["gene"]["id"], "HGNC:1097")
        self.assertEqual(result["sequence"]["status"], "equal")
        self.assertEqual(result["structure"]["common"], [{"start": 101, "end": 104}])
        self.assertEqual(result["structure"]["left_only"], [{"start": 200, "end": 203}])
        self.assertEqual(result["structure"]["right_only"], [{"start": 300, "end": 303}])

    def test_cds_base_differences_are_reported(self):
        sequences = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AATCGGTT")])
        result = ComparisonService(FixtureIndex(self.left, self.right), sequences).compare(LEFT, RIGHT)
        self.assertEqual(result["sequence"]["status"], "different")
        self.assertEqual(result["sequence"]["differences"][0]["kind"], "replace")

    def test_minus_strand_projects_cds_in_transcript_order(self):
        exons = [[200, 204, 0, 1, 4, None], [100, 104, 1, 5, 8, None]]
        left = annotation(LEFT, exons, strand="-")
        right = annotation(RIGHT, exons, strand="-")
        result = ComparisonService(FixtureIndex(left, right)).compare(LEFT, RIGHT)
        self.assertEqual(result["records"]["left"]["exons"][0]["coding"], [{"start": 200, "end": 203}])
        self.assertEqual(result["records"]["left"]["exons"][1]["coding"], [{"start": 101, "end": 104}])
        self.assertTrue(result["structure"]["coding_structure_equal"])
        self.assertEqual(result["sequence"]["status"], "unknown")

    def test_exon_utrs_are_projected_in_transcript_orientation(self):
        plus = ComparisonService(FixtureIndex(self.left, self.right)).lookup(LEFT)["record"]
        self.assertTrue(plus["cds_complete"])
        self.assertEqual(plus["exons"][0]["utr5"], [{"start": 100, "end": 101}])
        self.assertEqual(plus["exons"][1]["utr3"], [{"start": 203, "end": 204}])
        self.assertFalse(any(exon["utr_unknown"] for exon in plus["exons"]))

        minus = annotation(LEFT, [[200, 204, 0, 1, 4, None], [100, 104, 1, 5, 8, None]], strand="-")
        view = ComparisonService(FixtureIndex(minus)).lookup(LEFT)["record"]
        self.assertEqual(view["exons"][0]["utr5"], [{"start": 203, "end": 204}])
        self.assertEqual(view["exons"][1]["utr3"], [{"start": 100, "end": 101}])

        single = annotation(LEFT, [[100, 110, 0, 1, 10, None]], cds=(3, 7))
        exon = ComparisonService(FixtureIndex(single)).lookup(LEFT)["record"]["exons"][0]
        self.assertEqual(exon["utr5"], [{"start": 100, "end": 103}])
        self.assertEqual(exon["coding"], [{"start": 103, "end": 107}])
        self.assertEqual(exon["utr3"], [{"start": 107, "end": 110}])

    def test_unprojectable_utrs_are_reported_separately_from_cds(self):
        gapped = annotation(LEFT, [[100, 104, 0, 1, 4, "M4"], [200, 204, 1, 5, 8, None]], cds=(4, 7))
        view = ComparisonService(FixtureIndex(gapped)).lookup(LEFT)["record"]
        self.assertTrue(view["cds_complete"])
        self.assertTrue(view["exons"][0]["utr_unknown"])
        self.assertEqual(view["exons"][0]["utr5"], [])
        self.assertEqual(view["exons"][1]["utr3"], [{"start": 203, "end": 204}])

        empty_gap = annotation(LEFT, [[100, 104, 0, 1, 4, ""], [200, 204, 1, 5, 8, None]])
        view = ComparisonService(FixtureIndex(empty_gap)).lookup(LEFT)["record"]
        self.assertTrue(view["exons"][0]["coding_unknown"])
        self.assertTrue(view["exons"][0]["utr_unknown"])

        noncoding = annotation(LEFT, [[100, 104, 0, 1, 4, None]], cds=(None, None))
        view = ComparisonService(FixtureIndex(noncoding)).lookup(LEFT)["record"]
        self.assertFalse(view["cds_complete"])
        self.assertTrue(view["exons"][0]["utr_unknown"])

    def test_incomplete_mapping_does_not_claim_unique_coding_spans(self):
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, "M4"], [300, 304, 1, 5, 8, None]])
        result = ComparisonService(FixtureIndex(self.left, right)).compare(LEFT, RIGHT)
        self.assertFalse(result["structure"]["complete"])
        self.assertEqual(result["structure"]["left_only"], [])
        self.assertTrue(result["records"]["right"]["exons"][0]["coding_unknown"])

    def test_wrong_or_unresolved_gene_is_rejected(self):
        wrong = annotation(RIGHT, [[100, 104, 0, 1, 4, None]], gene="9999")
        unresolved = annotation(RIGHT, [[100, 104, 0, 1, 4, None]], gene=None)
        for right, error in ((wrong, "different_genes"), (unresolved, "gene_unresolved")):
            with self.subTest(error=error), self.assertRaises(ComparisonError) as caught:
                ComparisonService(FixtureIndex(self.left, right)).compare(LEFT, RIGHT)
            self.assertEqual(caught.exception.code, error)

    def test_missing_and_unversioned_accessions_are_rejected(self):
        service = ComparisonService(FixtureIndex(self.left, self.right))
        for left, code in ((LEFT.rsplit(".", 1)[0], "invalid_accession"),
                           ("ENST00000000001.2", "not_found")):
            with self.subTest(left=left), self.assertRaises(ComparisonError) as caught:
                service.compare(left, RIGHT)
            self.assertEqual(caught.exception.code, code)

    def test_nonmatching_sequence_cds_bounds_are_unknown(self):
        sequences = SequenceCatalog([exact(LEFT, "AACCGGTT", (0, 6)), exact(RIGHT, "AACCGGTT")])
        result = ComparisonService(FixtureIndex(self.left, self.right), sequences).compare(LEFT, RIGHT)
        self.assertEqual(result["sequence"]["status"], "unknown")
        self.assertIn("CDS bounds", result["sequence"]["reason"])

    def test_different_contigs_never_share_an_axis(self):
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None]], contig="NC_000007.13")
        result = ComparisonService(FixtureIndex(self.left, right)).compare(LEFT, RIGHT)
        self.assertFalse(result["structure"]["comparable"])
        self.assertEqual(result["structure"]["common"], [])

    def test_summary_reports_cds_utrs_and_sequence_matching(self):
        right = annotation(RIGHT, [[99, 104, 0, 1, 5, None], [200, 204, 1, 6, 9, None]], cds=(2, 8))
        catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTTA", (2, 8))])
        summary = ComparisonService(FixtureIndex(self.left, right), catalog).compare(LEFT, RIGHT)["summary"]
        self.assertTrue(summary["cds"]["match"])
        self.assertFalse(summary["utr5"]["match"])
        self.assertTrue(summary["utr3"]["match"])
        self.assertEqual(set(summary), {"cds", "utr5", "utr3", "sequence_overlap", "cds_overlap"})
        self.assertEqual(summary["sequence_overlap"]["left_percent"], 100)
        self.assertAlmostEqual(summary["sequence_overlap"]["right_percent"], 100 * 8 / 9)
        self.assertEqual(summary, summarize_transcripts(self.left, right, sequences=catalog))

    def test_summary_distinguishes_exon_boundaries_from_base_coverage(self):
        left = annotation(LEFT, [[100, 108, 0, 1, 8, None]])
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [104, 108, 1, 5, 8, None]])
        catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTT")])
        summary = summarize_transcripts(left, right, sequences=catalog)
        self.assertFalse(summary["cds"]["match"])
        self.assertTrue(summary["utr5"]["match"])
        self.assertTrue(summary["utr3"]["match"])
        self.assertEqual(summary["sequence_overlap"]["left_percent"], 100)
        self.assertEqual(summary["sequence_overlap"]["right_percent"], 100)

    def test_summary_respects_minus_strand_utr_orientation(self):
        left = annotation(LEFT, [[200, 204, 0, 1, 4, None], [100, 104, 1, 5, 8, None]], strand="-")
        right = annotation(RIGHT, [[200, 205, 0, 1, 5, None], [100, 104, 1, 6, 9, None]],
                           strand="-", cds=(2, 8))
        catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTTA", (2, 8))])
        summary = summarize_transcripts(left, right, sequences=catalog)
        self.assertTrue(summary["cds"]["match"])
        self.assertFalse(summary["utr5"]["match"])
        self.assertTrue(summary["utr3"]["match"])
        other = annotation(RIGHT, [[200, 204, 0, 1, 4, None], [99, 104, 1, 5, 9, None]], strand="-")
        catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTTA")])
        summary = summarize_transcripts(left, other, sequences=catalog)
        self.assertTrue(summary["cds"]["match"])
        self.assertTrue(summary["utr5"]["match"])
        self.assertFalse(summary["utr3"]["match"])

    def test_summary_is_unknown_when_alignments_are_incomplete(self):
        cases = (
            (annotation(RIGHT, [[100, 104, 0, 1, 4, "M4"], [200, 204, 1, 5, 8, None]]), "gap"),
            (annotation(RIGHT, [[100, 104, 0, 2, 5, None], [200, 204, 1, 6, 9, None]]), "unaligned"),
            (annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 6, 9, None]]), "unaligned"),
            (annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]],
                        cds=(None, None)), "noncoding"),
            (annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]],
                        contig="NC_000007.13"), "contig"),
            (annotation(RIGHT, [[200, 204, 0, 1, 4, None], [100, 104, 1, 5, 8, None]],
                        strand="-"), "strand"),
        )
        for right, reason in cases:
            with self.subTest(reason=reason):
                summary = summarize_transcripts(self.left, right)
                for key in ("cds", "utr5", "utr3"):
                    self.assertIsNone(summary[key]["match"])
                    self.assertIn(reason, summary[key]["reason"])
                self.assertEqual(set(summary), {"cds", "utr5", "utr3", "sequence_overlap", "cds_overlap",
                                                "reference_sequence_overlap", "reference_cds_overlap"})

    def test_summary_rejects_unresolved_gene_identity(self):
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None]], gene=None)
        with self.assertRaises(ComparisonError) as caught:
            summarize_transcripts(self.left, right)
        self.assertEqual(caught.exception.code, "gene_unresolved")

    def test_partial_transcript_prevents_structural_comparison(self):
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]])
        right.transcript["partial"] = True
        summary = summarize_transcripts(self.left, right)
        self.assertIsNone(summary["cds"]["match"])
        self.assertIn("partial", summary["cds"]["reason"])

    def test_partial_coverage_leaves_cds_and_5prime_available_but_3prime_unknown(self):
        for kind in ("alignment", "transcript"):
            with self.subTest(kind=kind):
                right = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]],
                                   genome_mismatch={kind: {"pct_coverage": 99.5}})
                summary = summarize_transcripts(self.left, right)
                self.assertTrue(summary["cds"]["match"])
                self.assertTrue(summary["utr5"]["match"])
                self.assertIsNone(summary["utr3"]["match"])
                self.assertIn("partial", summary["utr3"]["reason"])
                self.assertFalse(summary["utr3"]["end_verified"])
        complete = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]],
                              genome_mismatch={"alignment": {"pct_coverage": 100}})
        self.assertTrue(summarize_transcripts(self.left, complete)["utr3"]["match"])
        different_5prime = annotation(
            RIGHT, [[99, 104, 0, 1, 5, None], [200, 204, 1, 6, 9, None]],
            cds=(2, 8), genome_mismatch={"alignment": {"pct_coverage": 99.5}})
        summary = summarize_transcripts(self.left, different_5prime)
        self.assertTrue(summary["cds"]["match"])
        self.assertFalse(summary["utr5"]["match"])
        self.assertIsNone(summary["utr3"]["match"])

    def test_utr3_annotations_can_be_compared_without_exact_sequences(self):
        same = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]])
        different = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 205, 1, 5, 9, None]])
        for right, expected in ((same, True), (different, False)):
            with self.subTest(expected=expected):
                summary = summarize_transcripts(self.left, right)
                self.assertEqual(summary["utr3"]["match"], expected)
                self.assertFalse(summary["utr3"]["end_verified"])
                self.assertIn("cDOT", summary["utr3"]["reason"])
                self.assertIn("unverified", summary["utr3"]["reason"])
                self.assertIsNone(summary["sequence_overlap"]["left_percent"])

    def test_summary_handles_unknown_and_unaligned_transcript_ends(self):
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]])
        missing = summarize_transcripts(self.left, right)
        self.assertTrue(missing["cds"]["match"])
        self.assertTrue(missing["utr5"]["match"])
        self.assertTrue(missing["utr3"]["match"])
        self.assertFalse(missing["utr3"]["end_verified"])
        self.assertIn("unverified", missing["utr3"]["reason"])

        verified = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTT")])
        self.assertTrue(summarize_transcripts(self.left, right, sequences=verified)["utr3"]["end_verified"])

        catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTTA")])
        trailing = summarize_transcripts(self.left, right, sequences=catalog)
        self.assertTrue(trailing["cds"]["match"])
        self.assertTrue(trailing["utr5"]["match"])
        self.assertIsNone(trailing["utr3"]["match"])
        self.assertIn("unaligned", trailing["utr3"]["reason"])
        self.assertFalse(trailing["utr3"]["end_verified"])

        shorter = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGT")])
        inconsistent = summarize_transcripts(self.left, right, sequences=shorter)
        self.assertIsNone(inconsistent["cds"]["match"])
        self.assertIsNone(inconsistent["utr3"]["match"])
        self.assertIn("shorter", inconsistent["cds"]["reason"])

        wrong_source = ExactSequence(RIGHT, "AACCGGTT", 1, 7, "Ensembl", "fixture",
                                     hashlib.sha256(b"AACCGGTT").hexdigest())
        catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), wrong_source])
        untrusted = summarize_transcripts(self.left, right, sequences=catalog)
        self.assertTrue(untrusted["utr3"]["match"])
        self.assertFalse(untrusted["utr3"]["end_verified"])
        self.assertIn("unverified", untrusted["utr3"]["reason"])

    def test_summary_compares_exact_transcript_sequences_separately(self):
        cases = (("AACCGGTT", "AACCGGTT", 8, 100, 100),
                 ("AACCGGTT", "AATCGGTT", 7, 87.5, 87.5),
                 ("AACCGGTT", "AACCGGTTA", 8, 100, 100 * 8 / 9))
        for a, b, identities, left_percent, right_percent in cases:
            with self.subTest(left=a, right=b):
                catalog = SequenceCatalog([exact(LEFT, a), exact(RIGHT, b)])
                summary = ComparisonService(FixtureIndex(self.left, self.right), catalog).compare(LEFT, RIGHT)["summary"]
                overlap = summary["sequence_overlap"]
                self.assertEqual(overlap["identical_bases"], identities)
                self.assertAlmostEqual(overlap["left_percent"], left_percent)
                self.assertAlmostEqual(overlap["right_percent"], right_percent)
                self.assertIn("global alignment", overlap["method"])
                self.assertFalse(summary["cds"]["match"])

    def test_exact_percentages_survive_incomplete_cdot_utrs(self):
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]])
        right.transcript["partial"] = True
        catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTTAAA")])
        result = ComparisonService(FixtureIndex(self.left, right), catalog).compare(LEFT, RIGHT)
        transcript = result["summary"]["sequence_overlap"]
        cds = result["summary"]["cds_overlap"]
        self.assertEqual((transcript["identical_bases"], transcript["left_bases"], transcript["right_bases"]),
                         (8, 8, 11))
        self.assertEqual(transcript["left_percent"], 100)
        self.assertAlmostEqual(transcript["right_percent"], 100 * 8 / 11)
        self.assertTrue(any("partial" in warning for warning in transcript["warnings"]))
        self.assertTrue(any("alignment ends" in warning for warning in transcript["warnings"]))
        self.assertEqual((cds["left_percent"], cds["right_percent"]), (100, 100))
        self.assertTrue(any("partial" in warning for warning in cds["warnings"]))
        self.assertEqual(cds["right"]["provenance"], "synthetic fixture")
        self.assertEqual(cds["right"]["cds_start"], 1)
        # The existing exact cDOT-compatible CDS status remains conservative.
        self.assertEqual(result["sequence"]["status"], "unknown")

    def test_source_cds_comparison_warns_about_cdot_bounds_mismatch(self):
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]], cds=(0, 6))
        catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTT")])
        result = ComparisonService(FixtureIndex(self.left, right), catalog).compare(LEFT, RIGHT)
        self.assertEqual(result["sequence"]["status"], "unknown")
        self.assertEqual(result["summary"]["cds_overlap"]["identical_bases"], 6)
        self.assertEqual(result["summary"]["cds_overlap"]["right_percent"], 100)
        self.assertTrue(any("bounds differ" in warning for warning in result["summary"]["cds_overlap"]["warnings"]))
        self.assertIn("source-record CDS", result["summary"]["cds_overlap"]["method"])

    def test_exact_sequences_remain_comparable_without_cdot_cds_or_utrs(self):
        missing = annotation(LEFT, [[100, 104, 0, 1, 4, None], [200, 204, 1, 5, 8, None]],
                             cds=(None, None))
        catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTT")])
        result = ComparisonService(FixtureIndex(missing, self.right), catalog).compare(LEFT, RIGHT)
        self.assertEqual(result["summary"]["sequence_overlap"]["left_percent"], 100)
        self.assertEqual(result["summary"]["cds_overlap"]["left_percent"], 100)
        self.assertTrue(any("does not define CDS and UTR" in warning
                            for warning in result["summary"]["sequence_overlap"]["warnings"]))
        self.assertTrue(any("bounds differ" in warning for warning in result["summary"]["cds_overlap"]["warnings"]))
        self.assertEqual(result["sequence"]["status"], "unknown")

    def test_cds_percentages_use_cds_lengths_for_substitutions_and_insertions(self):
        cases = (("AATCGGTT", (1, 7), 5, 6, 6),
                 ("AACCCGGTT", (1, 8), 6, 6, 7))
        for bases, bounds, matches, left_length, right_length in cases:
            with self.subTest(bases=bases):
                catalog = SequenceCatalog([exact(LEFT, "AACCGGTT"), exact(RIGHT, bases, bounds)])
                result = summarize_transcripts(self.left, self.right, sequences=catalog)["cds_overlap"]
                self.assertEqual((result["identical_bases"], result["left_bases"], result["right_bases"]),
                                 (matches, left_length, right_length))
                self.assertAlmostEqual(result["left_percent"], 100 * matches / left_length)
                self.assertAlmostEqual(result["right_percent"], 100 * matches / right_length)

    def test_cds_percentages_do_not_require_unambiguous_utr_sequence(self):
        catalog = SequenceCatalog([exact(LEFT, "NACCGGTN"), exact(RIGHT, "AACCGGTT")])
        result = summarize_transcripts(self.left, self.right, sequences=catalog)
        self.assertIsNone(result["sequence_overlap"]["left_percent"])
        self.assertIn("ambiguous", result["sequence_overlap"]["reason"])
        self.assertEqual(result["cds_overlap"]["left_percent"], 100)
        self.assertEqual(result["cds_overlap"]["right_percent"], 100)

    def test_cds_percentage_reports_missing_wrong_source_and_alignment_limit(self):
        wrong = ExactSequence(RIGHT, "AACCGGTT", 1, 7, "Ensembl", "fixture",
                              hashlib.sha256(b"AACCGGTT").hexdigest())
        cases = (([exact(LEFT, "AACCGGTT")], "unavailable"),
                 ([exact(LEFT, "AACCGGTT"), wrong], "source"),
                 ([exact(LEFT, "A" * 9000, (0, 9000)),
                   exact(RIGHT, "A" * 8999 + "C", (0, 9000))], "limit"))
        for entries, reason in cases:
            with self.subTest(reason=reason):
                result = summarize_transcripts(self.left, self.right, sequences=SequenceCatalog(entries))["cds_overlap"]
                self.assertIsNone(result["left_percent"])
                self.assertIsNone(result["right_percent"])
                self.assertIn(reason, result["reason"])

    def test_sequence_percent_is_unknown_for_missing_ambiguous_or_over_limit_data(self):
        cases = (([exact(LEFT, "AACCGGTT")], "unavailable"),
                 ([exact(LEFT, "AACCGGTT"), exact(RIGHT, "AACCGGTN")], "ambiguous"),
                 ([exact(LEFT, "A" * 9000), exact(RIGHT, "A" * 8999 + "C")], "limit"))
        for entries, reason in cases:
            with self.subTest(reason=reason):
                summary = summarize_transcripts(self.left, self.right, sequences=SequenceCatalog(entries))
                self.assertIsNone(summary["sequence_overlap"]["left_percent"])
                self.assertIsNone(summary["sequence_overlap"]["right_percent"])
                self.assertIn(reason, summary["sequence_overlap"]["reason"])

    def test_sequence_percent_rejects_wrong_source(self):
        left = ExactSequence(LEFT, "AACCGGTT", 1, 7, "RefSeq", "fixture",
                             hashlib.sha256(b"AACCGGTT").hexdigest())
        right = exact(RIGHT, "AACCGGTT")
        result = summarize_transcripts(self.left, self.right, sequences=SequenceCatalog([left, right]))
        self.assertIsNone(result["sequence_overlap"]["left_percent"])
        self.assertIn("source", result["sequence_overlap"]["reason"])

    def test_crosswalk_resolves_source_gene_ids(self):
        left = annotation(LEFT, [[100, 104, 0, 1, 4, None]], gene=None)
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None]], gene=None)
        left.transcript["gene_version"] = "ENSG00000157764.14"
        right.transcript["gene_version"] = "673"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hgnc.tsv"
            contents = ("hgnc_id\tsymbol\tstatus\tensembl_gene_id\tentrez_id\tname\r\n"
                        "HGNC:1097\tBRAF\tApproved\tENSG00000157764\t673\tkinase α\r\n").encode("utf-8")
            path.write_bytes(contents)
            service = ComparisonService(FixtureIndex(left, right), genes=GeneCrosswalk(path))
            gene = service.compare(LEFT, RIGHT)["gene"]
            self.assertEqual(gene["id"], "HGNC:1097")
            common = {"source": "HGNC", "path": str(path), "sha256": hashlib.sha256(contents).hexdigest(),
                      "usage": "resolved"}
            self.assertEqual(gene["crosswalk"]["left"], {**common, "source_gene_namespace": "Ensembl",
                                                         "source_gene_id": "ENSG00000157764.14"})
            self.assertEqual(gene["crosswalk"]["right"], {**common, "source_gene_namespace": "RefSeq",
                                                          "source_gene_id": "673"})
            self.assertEqual(service.lookup(LEFT)["gene"]["crosswalk"], gene["crosswalk"]["left"])

    def test_crosswalk_validation_and_unmapped_gene_provenance(self):
        left = annotation(LEFT, [[100, 104, 0, 1, 4, None]])
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None]])
        left.transcript["gene_version"] = "ENSG00000157764.14"
        right.transcript["gene_version"] = "123"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hgnc.tsv"
            path.write_text("hgnc_id\tsymbol\tstatus\tensembl_gene_id\tentrez_id\n"
                            "HGNC:1097\tBRAF\tApproved\tENSG00000157764\t673\n", encoding="utf-8")
            service = ComparisonService(FixtureIndex(left, right), genes=GeneCrosswalk(path))
            gene = service.compare(LEFT, RIGHT)["gene"]
            self.assertEqual(gene["crosswalk"]["left"]["usage"], "validated")
            self.assertEqual(gene["crosswalk"]["right"]["usage"], "no_match")
            self.assertEqual(service.lookup(RIGHT)["gene"]["crosswalk"], gene["crosswalk"]["right"])

            left.transcript["hgnc"] = "9999"
            with self.assertRaises(ComparisonError) as caught:
                service.compare(LEFT, RIGHT)
            self.assertEqual(caught.exception.code, "gene_unresolved")

    def test_conflicting_crosswalk_never_picks_first(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hgnc.tsv"
            path.write_text(
                "hgnc_id\tsymbol\tstatus\tensembl_gene_id\tentrez_id\n"
                "HGNC:1097\tBRAF\tApproved\tENSG00000157764\t673\n"
                "HGNC:9999\tOTHER\tApproved\tENSG00000157764\t999\n",
                encoding="utf-8",
            )
            crosswalk = GeneCrosswalk(path)
            with self.assertRaises(ComparisonError) as caught:
                crosswalk.lookup("Ensembl", "ENSG00000157764.1")
            self.assertEqual(caught.exception.code, "gene_unresolved")


if __name__ == "__main__":
    unittest.main()
