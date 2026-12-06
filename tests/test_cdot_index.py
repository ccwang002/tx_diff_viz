from __future__ import annotations

import base64
import gzip
import hashlib
import json
import os
import shutil
import tracemalloc
import unittest
import uuid
from pathlib import Path
from unittest.mock import patch

from tx_diff_viz import cdot_index
from tx_diff_viz.cdot_index import CdotIndex, CdotIndexError, CdotSource, build_index
from tx_diff_viz.cdot_regions import CdotRegionIndex, build_region_index


ROOT = Path(__file__).resolve().parent


def transcript(accession: str) -> dict:
    return {
        "id": accession,
        "gene_name": "BRAF",
        "gene_version": "673",
        "hgnc": "1097",
        "partial": 1,
        "start_codon": 2,
        "stop_codon": 12,
        "translation": {"exceptions": ["ribosomal slippage"]},
        "genome_builds": {
            "GRCh38": {
                "contig": "NC_000007.14",
                "strand": "+",
                "exons": [[100, 105, 0, 1, 5, "M3 I1 M1"], [200, 207, 1, 6, 12, None]],
                "genome_mismatch": {"transcript": {"substitutions": 1, "pct_coverage": 97.5}},
                "warnings": {"codons_unplaced": ["stop_codon"]},
                "alt_alignments": {
                    "NT_123456.1": [
                        {"strand": "-", "exons": [[300, 312, 0, 1, 12, None]]},
                        {"strand": "+", "exons": [[400, 412, 0, 1, 12, None]]},
                    ],
                    "NC_000007.14": [
                        {"strand": "+", "exons": [[500, 512, 0, 1, 12, None]]},
                    ],
                },
            },
            "GRCh37": {
                "contig": "NC_000007.13", "strand": "-",
                "exons": [[700, 712, 0, 1, 12, None]],
            },
            "T2T-CHM13v2.0": {
                "contig": "NC_060931.1", "strand": "+",
                "exons": [[800, 812, 0, 1, 12, None]],
            },
        },
    }


def document(*records: dict) -> dict:
    return {
        "cdot_version": "0.2.39",
        "genome_builds": ["GRCh37", "GRCh38", "T2T-CHM13v2.0"],
        "metadata": {"method": "merge_historical", "input_files": ["source1", "source2"]},
        "genes": {"673": {"gene_symbol": "BRAF", "hgnc": "1097"}},
        "transcripts": {record["id"]: record for record in records},
    }


class CdotIndexTests(unittest.TestCase):
    def setUp(self) -> None:
        self.prefix = f".cdot-test-{uuid.uuid4().hex}-"
        self.addCleanup(self.cleanup_files)

    def cleanup_files(self) -> None:
        for path in ROOT.glob(self.prefix + "*"):
            path.unlink()

    def path(self, name: str) -> Path:
        return ROOT / (self.prefix + name)

    def write_json(self, name: str, data: str | dict) -> Path:
        path = self.path(name)
        text = data if isinstance(data, str) else json.dumps(data)
        with gzip.open(path, "wt", encoding="utf-8") as output:
            output.write(text)
        return path

    def test_exact_lookup_provenance_and_all_alignments(self) -> None:
        ref_record = transcript("NM_000001.2")
        other_version = transcript("NM_000001.1")
        ref = self.write_json("ref.json.gz", document(ref_record, other_version))
        ensembl = self.write_json("ens.json.gz", document(ref_record))
        index_path = self.path("index.sqlite")
        build_index(index_path, [CdotSource(ref, "refseq"), CdotSource(ensembl, "Ensembl")])

        with CdotIndex(index_path) as index:
            matches = index.lookup("NM_000001.2", "GRCh38")
            self.assertEqual(len(matches), 8)
            self.assertEqual([m.source for m in matches], ["Ensembl"] * 4 + ["RefSeq"] * 4)
            ref_matches = index.lookup("NM_000001.2", "GRCh38", source="REFSEQ")
            self.assertEqual([m.alignment_kind for m in ref_matches],
                             ["primary", "alternate", "alternate", "alternate"])
            self.assertEqual([(m.contig, m.alignment_index) for m in ref_matches], [
                ("NC_000007.14", 0), ("NC_000007.14", 0),
                ("NT_123456.1", 0), ("NT_123456.1", 1),
            ])
            candidate = ref_matches[-1]
            self.assertEqual(candidate.accession, "NM_000001.2")
            self.assertEqual(candidate.release, "cDOT-0.2.39")
            self.assertEqual(candidate.assembly, "GRCh38")
            self.assertEqual(candidate.alignment, ref_record["genome_builds"]["GRCh38"]
                             ["alt_alignments"]["NT_123456.1"][1])
            self.assertEqual(candidate.transcript, ref_record)
            self.assertEqual(json.loads(candidate.transcript_json), ref_record)
            self.assertEqual((candidate.gene_id, candidate.gene_name, candidate.hgnc),
                             ("673", "BRAF", "1097"))
            self.assertEqual(candidate.gene, {"gene_symbol": "BRAF", "hgnc": "1097"})
            digest = hashlib.sha256(ref.read_bytes()).hexdigest()
            self.assertEqual(candidate.annotation_sha256, digest)
            self.assertEqual(candidate.provenance.sha256, digest)
            self.assertEqual(candidate.provenance.path, str(ref.resolve()))
            self.assertEqual(candidate.provenance.metadata["method"], "merge_historical")
            self.assertEqual(candidate.provenance.declared_genome_builds,
                             ["GRCh37", "GRCh38", "T2T-CHM13v2.0"])
            self.assertEqual(index.get(candidate.record_key), candidate)
            legacy_parts = ["tx-diff-vis-cdot-index-v1", digest, "RefSeq", "NM_000001.2",
                            "GRCh38", "alternate", "NT_123456.1", 1]
            legacy_payload = json.dumps(legacy_parts, separators=(",", ":")).encode("ascii")
            legacy_key = "cdot:" + base64.urlsafe_b64encode(legacy_payload).decode("ascii").rstrip("=")
            self.assertEqual(index.get(legacy_key), candidate)
            self.assertEqual(len({m.record_key for m in matches}), 8)
            self.assertEqual(index.lookup("NM_000001.3", "GRCh38"), [])
            self.assertEqual(index.lookup("NM_000001", "GRCh38"), [])
            self.assertEqual(index.lookup("NM_000001.2", "GRCh38.p14"), [])
            self.assertEqual(len(index.lookup("NM_000001.1", "GRCh37", source="RefSeq")), 1)
            self.assertEqual(index.lookup("NM_000001.2", "GRCh37", source="RefSeq")[0].contig,
                             "NC_000007.13")
            self.assertEqual(len(index.lookup("NM_000001.2", "T2T-CHM13v2.0")), 2)
            self.assertEqual(len(list(index.iter_gene("BRAF", "GRCh37", source="RefSeq"))), 2)
            self.assertEqual(list(index.iter_gene("braf", "GRCh37")), [])
            with self.assertRaises(CdotIndexError):
                index.lookup("NM_000001.2", "GRCh38", source="GENCODE")

    def test_keys_are_stable_across_rebuild_and_source_order(self) -> None:
        ref = self.write_json("ref.json.gz", document(transcript("NM_000001.2")))
        ens = self.write_json("ens.json.gz", document(transcript("ENST00000000001.1")))
        first, second = self.path("first.sqlite"), self.path("second.sqlite")
        build_index(first, [CdotSource(ref, "RefSeq"), CdotSource(ens, "Ensembl")])
        build_index(second, [CdotSource(ens, "Ensembl"), CdotSource(ref, "RefSeq")])
        with CdotIndex(first) as a, CdotIndex(second) as b:
            keys_a = [x.record_key for x in a.lookup("NM_000001.2", "GRCh38")]
            keys_b = [x.record_key for x in b.lookup("NM_000001.2", "GRCh38")]
            self.assertEqual(keys_a, keys_b)
            self.assertIsNotNone(b.get(keys_a[-1]))
            with self.assertRaises(CdotIndexError):
                b.get("not-a-key")

    def test_missing_build_and_missing_gene_are_not_inferred(self) -> None:
        record = transcript("ENST00000000001.1")
        record.pop("hgnc")
        record["gene_version"] = "ENSG00000000001.9"
        del record["genome_builds"]["GRCh37"]
        source = self.write_json("source.json.gz", document(record))
        index_path = self.path("index.sqlite")
        build_index(index_path, [CdotSource(source, "Ensembl")])
        with CdotIndex(index_path) as index:
            self.assertEqual(index.lookup(record["id"], "GRCh37"), [])
            candidate = index.lookup(record["id"], "GRCh38")[0]
            self.assertEqual(candidate.gene_id, "ENSG00000000001.9")
            self.assertIsNone(candidate.gene)
            self.assertIsNone(candidate.hgnc)

    def test_decimal_values_and_large_metadata_are_preserved(self) -> None:
        raw = json.dumps(document(transcript("NM_000001.2")))
        raw = raw.replace("97.5", "97.123456789123456789")
        raw = raw.replace('"method": "merge_historical"',
                          '"method": "' + ("x" * 100000) + '"')
        source = self.write_json("source.json.gz", raw)
        index_path = self.path("index.sqlite")
        build_index(index_path, [CdotSource(source, "RefSeq")])
        with CdotIndex(index_path) as index:
            candidate = index.lookup("NM_000001.2", "GRCh38")[0]
            self.assertIn("97.123456789123456789", candidate.transcript_json)
            self.assertEqual(candidate.provenance.metadata["method"], "x" * 100000)

    def test_malformed_and_duplicate_inputs_leave_existing_index_untouched(self) -> None:
        tx = transcript("NM_000001.2")
        good = document(tx)
        tx_json = json.dumps(tx)
        duplicate = ('{"cdot_version":"0.2.39","genome_builds":["GRCh38"],'
                     '"transcripts":{"NM_000001.2":' + tx_json +
                     ',"NM_000001.2":' + tx_json + '}}')
        duplicate_nested = ('{"cdot_version":"0.2.39","genome_builds":["GRCh38"],'
                            '"transcripts":{"NM_000001.2":{"id":"NM_000001.2",'
                            '"id":"NM_000001.2","genome_builds":{}}}}')
        wrong_key = document(tx)
        wrong_key["transcripts"] = {"NM_000001.3": tx}
        wrong_version = document(tx)
        wrong_version["cdot_version"] = "0.2.38"
        bad_alternates = document(transcript("NM_000001.2"))
        bad_alternates["transcripts"]["NM_000001.2"]["genome_builds"]["GRCh38"][
            "alt_alignments"] = {"NT_123456.1": {"strand": "+", "exons": []}}
        cases = [
            ("duplicate", duplicate), ("nested", duplicate_nested), ("key", wrong_key),
            ("version", wrong_version), ("alternates", bad_alternates),
            ("no-transcripts", {"cdot_version": "0.2.39", "genome_builds": ["GRCh38"]}),
            ("bad-json", '{"cdot_version":"0.2.39"'),
        ]
        target = self.path("existing.sqlite")
        target.write_bytes(b"existing content")
        for name, value in cases:
            with self.subTest(name=name):
                source = self.write_json(name + ".json.gz", value)
                with self.assertRaises(CdotIndexError):
                    build_index(target, [CdotSource(source, "RefSeq")], overwrite=True)
                self.assertEqual(target.read_bytes(), b"existing content")
                source = self.path("invalid-utf8.json.gz")
                with gzip.open(source, "wb") as stream:
                    stream.write(b'{"cdot_version":"0.2.39","genome_builds":[],'
                                 b'"transcripts":{},"metadata":"\xff"}')
                with self.assertRaises(CdotIndexError):
                    build_index(target, [CdotSource(source, "RefSeq")], overwrite=True)
                self.assertEqual(target.read_bytes(), b"existing content")
                self.assertFalse(list(ROOT.glob("." + target.name + ".*.building*")))
        source = self.write_json("valid.json.gz", good)
        source.write_bytes(source.read_bytes()[:-6])
        with self.assertRaises(CdotIndexError):
            build_index(target, [CdotSource(source, "RefSeq")], overwrite=True)
        self.assertEqual(target.read_bytes(), b"existing content")

    def test_duplicate_source_and_safe_publication(self) -> None:
        source = self.write_json("source.json.gz", document(transcript("NM_000001.2")))
        target = self.path("index.sqlite")
        with self.assertRaisesRegex(CdotIndexError, "Duplicate"):
            build_index(target, [CdotSource(source, "RefSeq"), CdotSource(source, "refseq")])
        self.assertFalse(target.exists())
        build_index(target, [CdotSource(source, "RefSeq")])
        with self.assertRaises(FileExistsError):
            build_index(target, [CdotSource(source, "RefSeq")])
        with self.assertRaises(CdotIndexError):
            build_index(source, [CdotSource(source, "RefSeq")], overwrite=True)
        with CdotIndex(target) as old:
            before = old.lookup("NM_000001.2", "GRCh38")
        build_index(target, [CdotSource(source, "RefSeq")], overwrite=True)
        with CdotIndex(target) as updated:
            self.assertEqual(before, updated.lookup("NM_000001.2", "GRCh38"))

    def test_import_requires_streaming_parser(self) -> None:
        source = self.write_json("source.json.gz", document(transcript("NM_000001.2")))
        target = self.path("index.sqlite")
        with patch.dict("sys.modules", {"ijson": None}):
            with self.assertRaisesRegex(CdotIndexError, "requires the ijson"):
                build_index(target, [CdotSource(source, "RefSeq")])
        self.assertFalse(target.exists())

    def test_build_reads_in_chunks_and_does_not_accumulate_transcripts(self) -> None:
        import ijson
        from ijson.backends import python as python_backend

        source = self.path("large.json.gz")
        count = 2500
        with gzip.open(source, "wt", encoding="utf-8") as output:
            output.write('{"cdot_version":"0.2.39","genome_builds":["GRCh38"],'
                         '"transcripts":{')
            for number in range(count):
                accession = f"NM_{number:09d}.1"
                item = {
                    "id": accession, "description": "x" * 4096,
                    "genome_builds": {"GRCh38": {
                        "contig": "NC_000007.14", "strand": "+",
                        "exons": [[100, 103, 0, 1, 3, None]],
                    }},
                }
                if number:
                    output.write(",")
                output.write(json.dumps(accession) + ":" + json.dumps(item))
            output.write("}}")
        target = self.path("large.sqlite")
        calls = 0
        original_read = cdot_index._ErrorDeferringReader.read

        def guarded_read(reader, size=-1):
            nonlocal calls
            self.assertGreaterEqual(size, 0)
            self.assertLessEqual(size, 262144)
            calls += 1
            return original_read(reader, size)

        tracemalloc.start()
        try:
            with patch.object(cdot_index._ErrorDeferringReader, "read", guarded_read), \
                    patch("json.load", side_effect=AssertionError("full JSON load")), \
                    patch.object(ijson, "backend", "python"), \
                    patch.object(ijson, "basic_parse", python_backend.basic_parse):
                build_index(target, [CdotSource(source, "RefSeq")])
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        self.assertGreater(calls, 2)
        # More than 10 MB of transcript JSON was streamed, but not retained.
        self.assertLess(peak, 6_000_000)
        with CdotIndex(target) as index:
            self.assertEqual(len(index.lookup("NM_000002499.1", "GRCh38")), 1)

    def test_pure_python_parser_handles_escaped_strings_across_chunks(self) -> None:
        import ijson
        from ijson.backends import python as python_backend

        record = transcript("NM_000001.2")
        record["description"] = ('a\\\\"[x],: ü' * 10) + "\\"
        data = document(record)
        data["metadata"] = {"nested": [{"key": 'literal \\"},[', "n": 123.5}, None]}
        source = self.write_json("escaped.json.gz", data)
        target = self.path("escaped.sqlite")
        with patch.object(cdot_index, "_CHUNK_SIZE", 7), \
                patch.object(ijson, "backend", "python"), \
                patch.object(ijson, "basic_parse", python_backend.basic_parse):
            build_index(target, [CdotSource(source, "RefSeq")])
        with CdotIndex(target) as index:
            candidate = index.lookup(record["id"], "GRCh38")[0]
            self.assertEqual(candidate.transcript, record)
            self.assertEqual(candidate.provenance.metadata, data["metadata"])

    def test_explicit_region_index_migration_and_staleness(self) -> None:
        source = self.write_json("region.json.gz", document(transcript("NM_000001.2")))
        target, sidecar = self.path("region.sqlite"), self.path("regions.sqlite")
        build_index(target, [CdotSource(source, "RefSeq")])
        before = target.read_bytes()
        build_region_index(target, sidecar)
        self.assertEqual(before, target.read_bytes())
        with CdotRegionIndex(target, sidecar) as regions:
            def found(contig, start, end):
                return [(r["kind"], r["alignment_index"], r["start"], r["stop"])
                        for r in regions.overlapping("GRCh38", contig, start, end)]
            self.assertEqual(found("NC_000007.14", 207, 499), [])
            self.assertEqual(found("NC_000007.14", 207, 500), [("alternate", 0, 500, 512)])
            self.assertEqual(found("NC_000007.14", 99, 100), [("primary", 0, 100, 207)])
            self.assertEqual(found("NT_123456.1", 301, 301), [("alternate", 0, 300, 312)])
            self.assertEqual(list(regions.overlapping("GRCh37", "NT_123456.1", 300, 400)), [])
            with self.assertRaises(ValueError):
                list(regions.overlapping("GRCh38", "NC_000007.14", 2, 1))
        with self.assertRaises(FileExistsError):
            build_region_index(target, sidecar)
        target.touch()
        with self.assertRaisesRegex(CdotIndexError, "does not match"):
            CdotRegionIndex(target, sidecar)

    def test_failed_region_migration_leaves_no_files(self) -> None:
        tx = transcript("NM_000001.2")
        tx["genome_builds"]["GRCh38"]["exons"] = []
        source = self.write_json("empty.json.gz", document(tx))
        target, sidecar = self.path("index.sqlite"), self.path("regions.sqlite")
        build_index(target, [CdotSource(source, "RefSeq")])
        before = target.read_bytes()
        with self.assertRaisesRegex(CdotIndexError, "without exons"):
            build_region_index(target, sidecar)
        self.assertEqual(before, target.read_bytes())
        self.assertFalse(sidecar.exists())
        self.assertFalse(list(ROOT.glob("." + sidecar.name + ".*.building*")))

    def test_open_region_handle_detects_later_source_changes(self) -> None:
        for change_during_query in (False, True):
            with self.subTest(change_during_query=change_during_query):
                source = self.write_json(f"changing-{change_during_query}.json.gz",
                                         document(transcript("NM_000001.2")))
                database = self.path(f"changing-{change_during_query}.sqlite")
                sidecar = self.path(f"changing-{change_during_query}-regions.sqlite")
                build_index(database, [CdotSource(source, "RefSeq")])
                build_region_index(database, sidecar)
                with CdotRegionIndex(database, sidecar) as regions:
                    results = regions.overlapping("GRCh38", "NC_000007.14", 100, 500)
                    if change_during_query:
                        self.assertEqual(next(results)["accession"], "NM_000001.2")
                    stat = database.stat()
                    os.utime(database, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))
                    with self.assertRaisesRegex(CdotIndexError, "does not match"):
                        list(results)

    def test_region_sidecar_rejects_identical_copied_database(self) -> None:
        source = self.write_json("region-copy.json.gz", document(transcript("NM_000001.2")))
        original = self.path("original.sqlite")
        sidecar = self.path("regions.sqlite")
        copied_database = self.path("copied.sqlite")
        copied_sidecar = self.path("copied-regions.sqlite")
        build_index(original, [CdotSource(source, "RefSeq")])
        build_region_index(original, sidecar)
        shutil.copy2(original, copied_database)
        shutil.copy2(sidecar, copied_sidecar)
        self.assertEqual(original.read_bytes(), copied_database.read_bytes())
        self.assertEqual(original.stat().st_mtime_ns, copied_database.stat().st_mtime_ns)
        with CdotRegionIndex(original, copied_sidecar) as regions:
            self.assertTrue(list(regions.overlapping("GRCh38", "NC_000007.14", 100, 100)))
        with self.assertRaisesRegex(CdotIndexError, "does not match"):
            CdotRegionIndex(copied_database, copied_sidecar)
        rebuilt = self.path("rebuilt-regions.sqlite")
        build_region_index(copied_database, rebuilt)
        with CdotRegionIndex(copied_database, rebuilt) as regions:
            self.assertTrue(list(regions.overlapping("GRCh38", "NC_000007.14", 100, 100)))

    def test_region_index_rejects_database_with_sqlite_journal(self) -> None:
        source = self.write_json("region-journal.json.gz", document(transcript("NM_000001.2")))
        database, sidecar = self.path("journal.sqlite"), self.path("regions.sqlite")
        build_index(database, [CdotSource(source, "RefSeq")])
        build_region_index(database, sidecar)
        for suffix in ("-wal", "-journal"):
            journal = Path(f"{database}{suffix}")
            journal.touch()
            try:
                with self.subTest(suffix=suffix), self.assertRaisesRegex(CdotIndexError, "close writers"):
                    CdotRegionIndex(database, sidecar)
                with self.assertRaisesRegex(CdotIndexError, "close writers"):
                    build_region_index(database, self.path("other-regions.sqlite"))
            finally:
                journal.unlink()


if __name__ == "__main__":
    unittest.main()
