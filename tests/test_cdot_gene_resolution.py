import gzip
import json
import os
from pathlib import Path
import tempfile
import unittest

from tests.test_cdot_index import document, transcript
from tx_diff_vis.cdot_index import CdotSource, build_index
from tx_diff_vis.cdot_store import CdotStore, CdotStoreAmbiguityError


class CdotGeneResolutionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def create_store(self, *, second_hgnc="1097", second_aliases="BRAF1"):
        first = transcript("ENST00000000001.1")
        second = transcript("ENST00000000002.1")
        first["gene_version"] = "ENSG00000000001.1"
        second["gene_version"] = "ENSG00000000001.2"
        gene = {
            "gene_symbol": "BRAF", "hgnc": "1097", "aliases": "BRAF1",
            "map_location": "7q34", "description": "BRAF", "summary": "Example",
            "genome_builds": {"GRCh38": [{"start": 100, "stop": 207}]},
        }
        other = dict(gene, hgnc=second_hgnc, aliases=second_aliases,
                     genome_builds={"GRCh38": [{"start": 100, "stop": 300}]})
        unused = dict(gene, hgnc="9999")
        no_transcripts = dict(gene, gene_symbol="GENE_WITHOUT_TRANSCRIPT", hgnc="2000")
        data = document(first, second)
        data["genes"] = {
            "ENSG00000000001.1": gene, "ENSG00000000001.2": other,
            "ENSG00000000002.1": unused,
            "ENSG00000000003.1": no_transcripts,
        }
        source = self.root / "source.json.gz"
        with gzip.open(source, "wt", encoding="utf-8") as file:
            json.dump(data, file)
        database = self.root / "cdot.sqlite"
        build_index(database, [CdotSource(source, "Ensembl")])
        return CdotStore(database, source="Ensembl")

    def test_equivalent_gene_versions_are_not_ambiguous(self):
        store = self.create_store()
        self.assertEqual(store.gene("BRAF")["hgnc"], "1097")
        self.assertIsNone(store.gene("NOT_A_GENE"))
        self.assertEqual(store.gene("GENE_WITHOUT_TRANSCRIPT")["hgnc"], "2000")

    def test_conflicting_gene_identity_or_metadata_is_ambiguous(self):
        for kwargs in ({"second_hgnc": "9999"}, {"second_aliases": "DIFFERENT"}):
            with self.subTest(kwargs=kwargs):
                with tempfile.TemporaryDirectory() as directory:
                    self.root = Path(directory)
                    store = self.create_store(**kwargs)
                    with self.assertRaises(CdotStoreAmbiguityError):
                        store.gene("BRAF")

    @unittest.skipUnless(os.environ.get("TX_DIFF_VIS_TEST_REAL_INDEX"), "Real cDOT index not configured.")
    def test_real_braf_gene_resolution(self):
        store = CdotStore(os.environ["TX_DIFF_VIS_TEST_REAL_INDEX"], source="Ensembl")
        self.assertEqual(store.gene("BRAF")["hgnc"], "1097")
        combined = CdotStore(os.environ["TX_DIFF_VIS_TEST_REAL_INDEX"])
        self.assertEqual(combined.gene("BRAF")["hgnc"], "1097")


if __name__ == "__main__":
    unittest.main()
