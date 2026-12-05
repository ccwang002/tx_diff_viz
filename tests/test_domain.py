import hashlib
from pathlib import Path
import tempfile
import unittest

from tx_diff_vis import Annotation, ComparisonError, ComparisonService, ExactSequence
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

    def test_crosswalk_resolves_source_gene_ids(self):
        left = annotation(LEFT, [[100, 104, 0, 1, 4, None]], gene=None)
        right = annotation(RIGHT, [[100, 104, 0, 1, 4, None]], gene=None)
        left.transcript["gene_version"] = "ENSG00000157764.14"
        right.transcript["gene_version"] = "673"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hgnc.tsv"
            path.write_text(
                "hgnc_id\tsymbol\tstatus\tensembl_gene_id\tentrez_id\n"
                "HGNC:1097\tBRAF\tApproved\tENSG00000157764\t673\n",
                encoding="utf-8",
            )
            service = ComparisonService(FixtureIndex(left, right), genes=GeneCrosswalk(path))
            self.assertEqual(service.compare(LEFT, RIGHT)["gene"]["id"], "HGNC:1097")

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
