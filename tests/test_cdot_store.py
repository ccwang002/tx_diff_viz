from __future__ import annotations

import hashlib
import json
import sqlite3
import unittest
import uuid
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path

from tests.test_cdot_index import document, transcript
from tx_diff_viz.cdot_index import CdotIndex, CdotIndexError, CdotSource, build_index
from tx_diff_viz.cdot_regions import build_region_index
from tx_diff_viz.cdot_store import (
    CdotStore, CdotStoreAmbiguityError, CdotStoreContigError, _SELECTION_SQL,
)


ROOT = Path(__file__).resolve().parent
REAL_INDEX = ROOT.parent / "data" / "cdot.sqlite"


class CdotStoreTests(unittest.TestCase):
    def setUp(self):
        self.prefix = f".store-test-{uuid.uuid4().hex}-"
        self.addCleanup(self.cleanup_files)
        plus = transcript("NM_000001.2")
        plus["genome_builds"]["GRCh38"]["alt_alignments"]["NW_000001.1"] = [{
            "strand": "-", "exons": [[800, 812, 0, 1, 12, "M5 D1 M6"]],
        }]
        older = transcript("NM_000001.1")
        older["gene_name"] = "OTHER"
        minus = transcript("NM_000002.1")
        minus["genome_builds"] = {"GRCh38": {
            "contig": "NC_000007.14", "strand": "-",
            "exons": [[1000, 1005, 1, 8, 12, None], [1100, 1107, 0, 1, 7, None]],
        }}
        self.data = document(plus, older, minus)
        self.source = self.write_source("ref.json", self.data)
        self.db = self.path("index.sqlite")
        self.regions = self.path("regions.sqlite")
        build_index(self.db, [CdotSource(self.source, "RefSeq")])
        build_region_index(self.db, self.regions)
        self.store = CdotStore(self.db, region_index=self.regions)

    def cleanup_files(self):
        for path in ROOT.glob(self.prefix + "*"):
            path.unlink()

    def path(self, name):
        return ROOT / (self.prefix + name)

    def write_source(self, name, data):
        path = self.path(name)
        path.write_text(json.dumps(data), encoding="utf-8")
        return path

    def test_exact_lookup_gene_provenance_and_versions(self):
        tx = self.store.transcript("NM_000001.2")
        self.assertEqual(list(tx["genome_builds"]), ["GRCh38"])
        self.assertEqual(tx["genome_builds"]["GRCh38"]["exons"][0][5], "M3 I1 M1")
        self.assertEqual(self.store.data_versions(), ["0.2.39"])
        self.assertIsNone(self.store.transcript("NM_000001"))
        self.assertIsNone(self.store.transcript("NM_000001.3"))
        self.assertIsNone(self.store.transcript("NM_000001.02"))
        self.assertEqual(self.store.versions("NM_000001"), [1, 2])
        self.assertEqual(self.store.versions("NM_000002"), [1])
        self.assertEqual(self.store.gene("BRAF")["hgnc"], "1097")
        self.assertIsNone(self.store.gene("missing"))
        self.assertEqual(list(self.store.transcript_ids_for_gene("BRAF")),
                         ["NM_000001.2", "NM_000002.1"])
        candidate = self.store.provenance("NM_000001.2")
        self.assertEqual(candidate.annotation_sha256, hashlib.sha256(self.source.read_bytes()).hexdigest())
        self.assertEqual(candidate.source, "RefSeq")
        self.assertEqual(candidate.alignment_kind, "primary")
        self.assertIsNone(self.store.provenance("NM_000001"))
        grch37 = CdotStore(self.db, assembly="GRCh37")
        self.assertIsNone(grch37.transcript("NM_000002.1"))
        self.assertEqual(grch37.versions("NM_000002"), [])
        self.assertEqual(grch37.transcript("NM_000001.2")["genome_builds"]["GRCh37"]["strand"], "-")
        with self.assertRaisesRegex(ValueError, "restricted"):
            self.store.versions("NM_000001", "GRCh37")
        with self.assertRaises(ValueError):
            self.store.versions("NM_000001.2")
        with self.assertRaises(ValueError):
            CdotStore(self.db, assembly="T2T-CHM13v2.0")

    def test_source_snapshot_and_placement_ambiguity(self):
        second_data = json.loads(json.dumps(self.data))
        second_data["metadata"]["method"] = "second-snapshot"
        second_data["transcripts"]["NM_000001.2"]["genome_builds"]["GRCh38"][
            "alt_alignments"]["NW_000001.1"][0]["exons"][0][:2] = [900, 912]
        second = self.write_source("second.json", second_data)
        db = self.path("multiple.sqlite")
        regions = self.path("multiple-regions.sqlite")
        build_index(db, [CdotSource(self.source, "RefSeq"), CdotSource(second, "RefSeq")])
        build_region_index(db, regions)
        store = CdotStore(db, source="refseq", region_index=regions)
        with self.assertRaises(CdotStoreAmbiguityError):
            store.transcript("NM_000001.2")
        with self.assertRaises(CdotStoreAmbiguityError):
            store.provenance("NM_000001.2")
        # Equivalent gene records can be combined even when transcript
        # annotations remain ambiguous between snapshots.
        self.assertEqual(store.gene("BRAF")["hgnc"], "1097")
        with self.assertRaises(CdotStoreAmbiguityError):
            list(store.region("NC_000007.14", 100, 100))
        # A non-overlapping second snapshot must not be silently ignored.
        with self.assertRaises(CdotStoreAmbiguityError):
            list(store.region("NW_000001.1", 800, 800))
        digest = hashlib.sha256(self.source.read_bytes()).hexdigest()
        selected = CdotStore(db, source="RefSeq", annotation_sha256=digest, region_index=regions)
        tx = selected.transcript("NM_000001.2")
        self.assertIsNotNone(tx)  # Multiple placements from one source are not multiple snapshots.
        self.assertEqual(selected.provenance("NM_000001.2").annotation_sha256, digest)
        self.assertEqual(selected.gene("BRAF")["hgnc"], "1097")
        self.assertEqual(len(list(selected.region("NC_000007.14", 100, 100))), 2)
        self.assertIsNone(CdotStore(db, source="Ensembl").transcript("NM_000001.2"))
        with self.assertRaises(CdotStoreAmbiguityError):
            selected.coordinates(tx, "NC_000007.14")
        with self.assertRaises(CdotStoreAmbiguityError):
            selected.coordinates(tx, "NT_123456.1")
        with self.assertRaises(CdotStoreAmbiguityError):
            selected.first_alignments(tx["genome_builds"]["GRCh38"])
        unique = selected.coordinates(tx, "NW_000001.1")
        self.assertEqual((unique["strand"], unique["exons"][0][5]), ("-", "M5 D1 M6"))
        self.assertIsNone(selected.coordinates(tx, "NC_000008.11"))
        with self.assertRaises(CdotStoreContigError):
            selected.coordinates(tx, "NC_000007")

    def test_regions_preserve_distinct_placements_strands_and_boundaries(self):
        def hits(contig, start, end):
            return [(r.accession, r.alignment_kind, r.alignment_index,
                     r.start, r.stop, r.strand)
                    for r in self.store.region(contig, start, end)]
        self.assertEqual(hits("NC_000007.14", 207, 499), [])
        self.assertEqual(hits("NC_000007.14", 207, 500), [
            ("NM_000001.1", "alternate", 0, 500, 512, "+"),
            ("NM_000001.2", "alternate", 0, 500, 512, "+")])
        self.assertEqual(hits("NT_123456.1", 300, 400), [
            ("NM_000001.1", "alternate", 0, 300, 312, "-"),
            ("NM_000001.1", "alternate", 1, 400, 412, "+"),
            ("NM_000001.2", "alternate", 0, 300, 312, "-"),
            ("NM_000001.2", "alternate", 1, 400, 412, "+")])
        self.assertEqual(hits("NC_000007.14", 1005, 1005), [
            ("NM_000002.1", "primary", 0, 1000, 1107, "-")])
        self.assertEqual(hits("NW_000001.1", 800, 800), [
            ("NM_000001.2", "alternate", 0, 800, 812, "-")])
        self.assertEqual(hits("NC_000007.14", 1107, 1107), [])
        with self.assertRaises(CdotStoreContigError):
            list(self.store.region("NC_000007", 100, 200))
        with self.assertRaises(ValueError):
            list(self.store.region("NC_000007.14", 200, 100))
        with self.assertRaisesRegex(CdotIndexError, "Region index unavailable"):
            list(CdotStore(self.db).region("NC_000007.14", 100, 200))

    def test_region_detects_corrupt_alignment_reference(self):
        with closing(sqlite3.connect(self.regions)) as conn:
            with conn:
                conn.execute("UPDATE placements SET alignment_index=999 "
                             "WHERE kind='alternate' AND accession='NM_000001.2'")
        hits = self.store.region("NT_123456.1", 300, 300)
        self.assertEqual(next(hits).accession, "NM_000001.1")
        with self.assertRaisesRegex(CdotIndexError, "missing alignment"):
            next(hits)

    def test_store_uses_independent_connections_across_threads(self):
        def lookup(_):
            tx = self.store.transcript("NM_000002.1")
            return tx["genome_builds"]["GRCh38"]["strand"], len(list(
                self.store.region("NC_000007.14", 1000, 1000)))
        with ThreadPoolExecutor(max_workers=4) as executor:
            self.assertEqual(list(executor.map(lookup, range(16))), [("-", 1)] * 16)


@unittest.skipUnless(REAL_INDEX.is_file(), "local real cDOT index not present")
class RealCdotStoreTests(unittest.TestCase):
    def test_real_braf_lookup_and_indexed_query_plan(self):
        before = REAL_INDEX.stat()
        store = CdotStore(REAL_INDEX, assembly="GRCh38", source="RefSeq")
        tx = store.transcript("NM_004333.6")
        build = tx["genome_builds"]["GRCh38"]
        self.assertEqual((build["contig"], build["strand"], len(build["exons"])),
                         ("NC_000007.14", "-", 18))
        older_build = CdotStore(REAL_INDEX, assembly="GRCh37", source="RefSeq").transcript(
            "NM_004333.6")["genome_builds"]["GRCh37"]
        self.assertEqual((older_build["contig"], older_build["strand"]),
                         ("NC_000007.13", "-"))
        self.assertIsNone(store.transcript("NM_004333"))
        self.assertEqual(store.provenance("NM_004333.6").source, "RefSeq")
        self.assertIn("NM_004333.6", store.transcript_ids_for_gene("BRAF"))
        condition, args = store._filter()
        with CdotIndex(REAL_INDEX) as index:
            plan = [row[3] for row in index._conn.execute(
                "EXPLAIN QUERY PLAN " + _SELECTION_SQL + condition + " LIMIT 2",
                ("NM_004333.6", "GRCh38", "NM_004333.6", *args))]
        self.assertTrue(any("SEARCH" in line and "alignments_lookup" in line for line in plan), plan)
        self.assertFalse(any("SCAN t" in line for line in plan), plan)
        after = REAL_INDEX.stat()
        self.assertEqual((before.st_size, before.st_mtime_ns, before.st_ctime_ns),
                         (after.st_size, after.st_mtime_ns, after.st_ctime_ns))


if __name__ == "__main__":
    unittest.main()
