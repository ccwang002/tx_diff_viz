from __future__ import annotations

import hashlib
import importlib.util
import json
import threading
import time
import unittest
import uuid
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from tests.test_cdot_index import document, transcript
from tx_diff_viz.cdot_index import CdotSource, build_index
from tx_diff_viz.cdot_regions import build_region_index
from tx_diff_viz.domain import ExactSequence
from tx_diff_viz.reference_fasta import ReferenceFasta
from tx_diff_viz.sequences import SequenceCatalog


HAS_CDOT = importlib.util.find_spec("cdot") is not None
if HAS_CDOT:
    from cdot.hgvs.dataproviders import JSONDataProvider, AlwaysFailSeqFetcher
    from hgvs.parser import Parser
    from hgvs.variantmapper import VariantMapper
    from hgvs.exceptions import HGVSDataNotAvailableError
    from tx_diff_viz.cdot_provider import AmbiguousCdotDataError, SQLiteDataProvider


@unittest.skipUnless(HAS_CDOT, "optional cDOT/hgvs dependency is not installed")
class SQLiteProviderTests(unittest.TestCase):
    def setUp(self):
        self.prefix = f".provider-test-{uuid.uuid4().hex}-"
        self.root = Path(__file__).resolve().parent
        self.addCleanup(self.cleanup_files)
        plus = transcript("NM_000001.2")
        minus = transcript("NM_000002.1")
        plus["genome_builds"] = {"GRCh38": {
            "contig": "NC_000007.14", "strand": "+",
            "exons": [[100, 105, 0, 1, 5, "M3 I1 M1"],
                      [200, 207, 1, 7, 13, None]],
            "alt_alignments": {"NC_000008.11": [
                {"strand": "+", "exons": [[300, 313, 0, 1, 13, None]]}]},
        }}
        minus["genome_builds"] = {"GRCh38": {
            "contig": "NC_000007.14", "strand": "-",
            "exons": [[400, 405, 1, 11, 15, None], [500, 507, 0, 3, 9, None]],
        }}
        data = document(plus, minus)
        data["genome_builds"] = ["GRCh38"]
        data["genes"]["673"].update({"aliases": "A, B", "map_location": "7q34",
                                      "description": "BRAF", "summary": "example"})
        self.source = self.file("source.json")
        self.source.write_text(json.dumps(data))
        self.db = self.file("index.sqlite")
        self.regions = self.file("regions.sqlite")
        build_index(self.db, [CdotSource(self.source, "RefSeq")])
        build_region_index(self.db, self.regions)
        self.json = JSONDataProvider([str(self.source)], seqfetcher=AlwaysFailSeqFetcher("offline"))
        self.provider = SQLiteDataProvider(self.db, region_index=self.regions)

    def cleanup_files(self):
        for path in self.root.glob(self.prefix + "*"):
            path.unlink()

    def file(self, suffix):
        return self.root / (self.prefix + suffix)

    def test_json_provider_parity(self):
        for tx, contig in (("NM_000001.2", "NC_000007.14"),
                           ("NM_000001.2", "NC_000008.11"),
                           ("NM_000002.1", "NC_000007.14")):
            for name in ("get_tx_exons", "get_tx_info"):
                with self.subTest(tx=tx, contig=contig, method=name):
                    self.assertEqual(getattr(self.provider, name)(tx, contig, "splign"),
                                     getattr(self.json, name)(tx, contig, "splign"))
            self.assertEqual(self.provider.get_tx_identity_info(tx), self.json.get_tx_identity_info(tx))
            self.assertEqual(self.provider.get_tx_mapping_options(tx), self.json.get_tx_mapping_options(tx))
        self.assertEqual(self.provider.get_gene_info("BRAF"), self.json.get_gene_info("BRAF"))
        # Equal genomic spans can appear in either order: cDOT's JSON
        # provider enumerates gene accessions from a set.
        by_accession = lambda row: (row["tx_ac"], row["alt_ac"])
        self.assertEqual(sorted(self.provider.get_tx_for_gene("BRAF"), key=by_accession),
                         sorted(self.json.get_tx_for_gene("BRAF"), key=by_accession))
        normalize = lambda rows: sorted((row["tx_ac"], row["start_i"], row["end_i"], row["alt_strand"])
                                        for row in rows)
        for contig, start, end in (("NC_000007.14", 207, 400),
                                    ("NC_000007.14", 100, 500),
                                    ("NC_000008.11", 300, 301)):
            self.assertEqual(normalize(self.provider.get_tx_for_region(contig, "splign", start, end)),
                             normalize(self.json.get_tx_for_region(contig, "splign", start, end)))

    def test_region_boundaries_and_introns_match_json_provider(self):
        # cDOT treats the query's end as inclusive and the placement's end as
        # exclusive, and indexes the whole alignment span (including introns).
        queries = (
            (99, 99, []), (99, 100, ["NM_000001.2"]),
            (100, 100, ["NM_000001.2"]), (105, 199, ["NM_000001.2"]),
            (206, 206, ["NM_000001.2"]), (207, 207, []),
            (399, 400, ["NM_000002.1"]), (405, 499, ["NM_000002.1"]),
            (506, 506, ["NM_000002.1"]), (507, 507, []),
        )
        normalize = lambda rows: sorted((r["tx_ac"], r["start_i"], r["end_i"], r["alt_strand"])
                                        for r in rows)
        for start, end, expected in queries:
            with self.subTest(start=start, end=end):
                actual = self.provider.get_tx_for_region("NC_000007.14", "splign", start, end)
                reference = self.json.get_tx_for_region("NC_000007.14", "splign", start, end)
                self.assertEqual(normalize(actual), normalize(reference))
                self.assertEqual([r["tx_ac"] for r in actual], expected)

    def test_exon_gaps_on_both_strands_match_json_provider(self):
        for tx, expected in (
            ("NM_000001.2", [(100, 0, 6, "3=1D1=1D"), (200, 6, 13, "7=")]),
            ("NM_000002.1", [(400, 10, 15, "5="), (500, 0, 10, "2D7=1D")]),
        ):
            with self.subTest(tx=tx):
                actual = self.provider.get_tx_exons(tx, "NC_000007.14", "splign")
                reference = self.json.get_tx_exons(tx, "NC_000007.14", "splign")
                self.assertEqual(actual, reference)
                self.assertEqual([(r["alt_start_i"], r["tx_start_i"], r["tx_end_i"], r["cigar"])
                                  for r in actual], expected)

    def test_unknown_records_and_alignment_methods_match_json_provider(self):
        for provider in (self.provider, self.json):
            for name in ("get_tx_info", "get_tx_exons"):
                for args in (("NM_000001.2", "NC_000007.14", "unknown"),
                             ("NM_999999.1", "NC_000007.14", "splign"),
                             ("NM_000001.2", "NC_999999.1", "splign")):
                    with self.subTest(provider=type(provider).__name__, method=name, args=args):
                        with self.assertRaises(HGVSDataNotAvailableError):
                            getattr(provider, name)(*args)
            self.assertEqual(provider.get_tx_for_region("NC_000007.14", "unknown", 100, 500), [])
            self.assertEqual(provider.get_tx_for_region("NC_999999.1", "splign", 100, 500), [])

    def test_biocommons_variant_mapping_on_gap_free_alignment(self):
        variant = Parser().parse_hgvs_variant("NM_000001.2:c.1A>G")
        mapped = []
        for provider in (self.provider, self.json):
            mapper = VariantMapper(provider, replace_reference=False, prevalidation_level=None)
            mapped.append(str(mapper.c_to_g(variant, "NC_000008.11", "splign")))
        self.assertEqual(mapped, ["NC_000008.11:g.303A>G"] * 2)

    def test_reference_fetch_is_restricted_to_selected_assembly(self):
        contents = b">NC_000007.14\nACGTAC\n>NC_000007.13\nTTGGCC\n"
        path = self.file("reference.fa")
        path.write_bytes(contents)
        self.file("reference.fa.fai").write_text(
            f"NC_000007.14\t6\t{contents.index(b'ACGTAC')}\t6\t7\n"
            f"NC_000007.13\t6\t{contents.index(b'TTGGCC')}\t6\t7\n")
        provider = SQLiteDataProvider(self.db, assembly="GRCh38", reference=ReferenceFasta(path))
        self.assertEqual(provider.get_seq("NC_000007.14", 1, 5), "CGTA")
        with self.assertRaises(HGVSDataNotAvailableError):
            provider.get_seq("NC_000007.13", 1, 5)

    def test_offline_exact_sequences_and_missing_data(self):
        with self.assertRaises(HGVSDataNotAvailableError):
            self.provider.get_seq("NM_000001.2")
        with self.assertRaises(HGVSDataNotAvailableError):
            self.provider.get_tx_exons("NM_000001", "NC_000007.14", "splign")
        self.assertEqual(self.provider.get_tx_versions("NM_000001"), [2])
        seq = "ACGTAACGTAACG"
        entry = ExactSequence("NM_000001.2", seq, 2, 12, "RefSeq", "fixture",
                              hashlib.sha256(seq.encode()).hexdigest())
        provider = SQLiteDataProvider(self.db, catalog=SequenceCatalog([entry]))
        self.assertEqual(provider.get_seq(entry.accession, 1, 5), seq[1:5])
        self.assertEqual(provider.provenance(entry.accession).source, "RefSeq")
        with self.assertRaises(HGVSDataNotAvailableError):
            provider.get_seq("NM_000001.3")
        with self.assertRaises(ValueError):
            provider.get_seq(entry.accession, -1, 2)
        with self.assertRaisesRegex(ValueError, "restricted"):
            provider.get_tx_ac_tags_for_gene("BRAF", "GRCh37")
        with self.assertRaisesRegex(ValueError, "Supported"):
            SQLiteDataProvider(self.db, assembly="T2T-CHM13v2.0")
        with self.assertRaisesRegex(ValueError, "Region index unavailable"):
            provider.get_tx_for_region("NC_000007.14", "splign", 100, 200)

    def test_ambiguity_and_per_thread_connections(self):
        data = json.loads(self.source.read_text())
        data["transcripts"]["NM_000001.2"]["genome_builds"]["GRCh38"]["alt_alignments"][
            "NC_000007.14"] = [{"strand": "-", "exons": [[600, 613, 0, 1, 13, None]]}]
        duplicate = self.file("duplicate.json")
        duplicate.write_text(json.dumps(data))
        db = self.file("duplicate.sqlite")
        regions = self.file("duplicate-regions.sqlite")
        build_index(db, [CdotSource(duplicate, "RefSeq")])
        build_region_index(db, regions)
        provider = SQLiteDataProvider(db, region_index=regions)
        with self.assertRaises(AmbiguousCdotDataError):
            provider.get_tx_exons("NM_000001.2", "NC_000007.14", "splign")
        with self.assertRaises(AmbiguousCdotDataError):
            provider.get_tx_mapping_options("NM_000001.2")
        with self.assertRaises(AmbiguousCdotDataError):
            provider.get_tx_for_gene("BRAF")
        self.assertEqual(provider.get_tx_exons("NM_000001.2", "NC_000008.11", "splign")[0]["alt_start_i"], 300)
        # Region results enumerate both placements even though point lookup
        # deliberately refuses to choose one implicitly.
        duplicate_json = JSONDataProvider([str(duplicate)], seqfetcher=AlwaysFailSeqFetcher("offline"))
        normalize = lambda rows: sorted((r["tx_ac"], r["start_i"], r["end_i"], r["alt_strand"])
                                        for r in rows)
        actual = provider.get_tx_for_region("NC_000007.14", "splign", 100, 700)
        reference = duplicate_json.get_tx_for_region("NC_000007.14", "splign", 100, 700)
        self.assertEqual(normalize(actual), normalize(reference))
        self.assertIn(("NM_000001.2", 100, 207, 1), normalize(actual))
        self.assertIn(("NM_000001.2", 600, 613, -1), normalize(actual))
        db2 = self.file("ambiguous.sqlite")
        build_index(db2, [CdotSource(self.source, "RefSeq"), CdotSource(duplicate, "RefSeq")])
        with self.assertRaises(AmbiguousCdotDataError):
            SQLiteDataProvider(db2).get_tx_info("NM_000001.2", "NC_000007.14", "splign")
        with ThreadPoolExecutor(max_workers=4) as executor:
            infos = list(executor.map(lambda _: self.provider.get_tx_info(
                "NM_000002.1", "NC_000007.14", "splign"), range(12)))
        self.assertTrue(all(info == infos[0] for info in infos))
        self.provider.get_tx_exons("NM_000002.1", "NC_000007.14", "splign")
        self.assertEqual(len(self.provider._tx_exons_cache), 0)
        self.assertEqual(self.provider.get_tx_info.cache_info().maxsize, 0)

    def test_concurrent_exon_cache_mutation_is_serialized(self):
        class TrackedCache(OrderedDict):
            def __init__(self):
                super().__init__()
                self.guard = threading.Lock()
                self.active = 0
                self.max_active = 0

            def __setitem__(self, key, value):
                with self.guard:
                    self.active += 1
                    self.max_active = max(self.max_active, self.active)
                try:
                    time.sleep(0.01)
                    super().__setitem__(key, value)
                finally:
                    with self.guard:
                        self.active -= 1

        tracked = TrackedCache()
        self.provider._tx_exons_cache = tracked
        threads = 8
        start = threading.Barrier(threads)
        expected = self.json.get_tx_exons("NM_000002.1", "NC_000007.14", "splign")

        def lookup(_):
            start.wait(timeout=10)
            return self.provider.get_tx_exons("NM_000002.1", "NC_000007.14", "splign")

        with ThreadPoolExecutor(max_workers=threads) as executor:
            results = list(executor.map(lookup, range(threads)))
        self.assertTrue(all(result == expected for result in results))
        self.assertEqual(tracked.max_active, 1)
        self.assertEqual(len(tracked), 0)


if __name__ == "__main__":
    unittest.main()
