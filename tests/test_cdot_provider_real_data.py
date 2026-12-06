"""Opt-in parity checks using locally indexed cDOT BRAF records, never downloads."""
from __future__ import annotations

import importlib.util
import json
import os
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path

INDEX = os.environ.get("TX_DIFF_VIS_TEST_REAL_INDEX")
HAS_CDOT = importlib.util.find_spec("cdot") is not None
if HAS_CDOT:
    from cdot.hgvs.dataproviders import AlwaysFailSeqFetcher, JSONDataProvider
    from tx_diff_vis.cdot_index import CdotSource, build_index
    from tx_diff_vis.cdot_provider import SQLiteDataProvider
    from tx_diff_vis.cdot_regions import build_region_index


@unittest.skipUnless(INDEX and HAS_CDOT, "Requires a real cDOT index and optional cDOT/HGVS dependencies.")
class RealProviderParityTests(unittest.TestCase):
    def test_braf_records_and_region_boundaries(self):
        accessions = ("ENST00000646891.1", "ENST00000646891.2",
                      "NM_001354609.2", "NM_004333.6")
        uri = Path(INDEX).resolve(strict=True).as_uri() + "?mode=ro"
        sources = {}
        with closing(sqlite3.connect(uri, uri=True)) as connection:
            for accession in accessions:
                rows = connection.execute("""
                    SELECT s.id, s.family, s.cdot_version, s.sha256,
                           t.gene_id, t.raw_json, g.raw_json
                    FROM (SELECT DISTINCT source_id FROM alignments INDEXED BY alignments_lookup
                          WHERE accession=?) a
                    JOIN transcripts t ON t.source_id=a.source_id AND t.accession=?
                    JOIN sources s ON s.id=t.source_id
                    LEFT JOIN genes g ON g.source_id=t.source_id AND g.gene_id=t.gene_id
                """, (accession, accession)).fetchall()
                self.assertEqual(len(rows), 1, f"Expected one source for {accession}")
                source_id, family, version, sha, gene_id, transcript, gene = rows[0]
                source = sources.setdefault(source_id, {
                    "family": family, "version": version, "sha": sha,
                    "genes": {}, "transcripts": {},
                })
                source["transcripts"][accession] = json.loads(transcript)
                if gene is not None:
                    source["genes"][gene_id] = json.loads(gene)

        with tempfile.TemporaryDirectory(prefix="cdot-real-parity-") as tmp:
            root = Path(tmp)
            for build, contig in (("GRCh38", "NC_000007.14"), ("GRCh37", "NC_000007.13")):
                files, inputs, coordinates = [], [], []
                for source in sources.values():
                    subset = {}
                    for accession, transcript in source["transcripts"].items():
                        if build in transcript["genome_builds"]:
                            data = transcript["genome_builds"][build]
                            subset[accession] = {**transcript, "genome_builds": {build: data}}
                            coordinates.extend((exon[0], exon[1]) for exon in data["exons"])
                    if not subset:
                        continue
                    path = root / f"{source['family']}-{build}.json"
                    path.write_text(json.dumps({
                        "cdot_version": source["version"], "genome_builds": [build],
                        "genes": source["genes"], "transcripts": subset,
                    }))
                    files.append(str(path))
                    inputs.append(CdotSource(path, source["family"]))

                database, regions = root / f"{build}.sqlite", root / f"{build}-regions.sqlite"
                build_index(database, inputs)
                build_region_index(database, regions)
                json_provider = JSONDataProvider(files, seqfetcher=AlwaysFailSeqFetcher("offline"))
                region_provider = SQLiteDataProvider(database, assembly=build, region_index=regions)
                full_provider = SQLiteDataProvider(INDEX, assembly=build)
                for source in sources.values():
                    for accession, transcript in source["transcripts"].items():
                        with self.subTest(build=build, accession=accession):
                            if build not in transcript["genome_builds"]:
                                self.assertIsNone(full_provider.get_transcript(accession))
                                continue
                            for method, args in (
                                ("get_tx_exons", (accession, contig, "splign")),
                                ("get_tx_info", (accession, contig, "splign")),
                                ("get_tx_identity_info", (accession,)),
                                ("get_tx_mapping_options", (accession,)),
                            ):
                                self.assertEqual(getattr(full_provider, method)(*args),
                                                 getattr(json_provider, method)(*args), method)
                            provenance = full_provider.provenance(accession)
                            self.assertEqual((provenance.source, provenance.annotation_sha256),
                                             (source["family"], source["sha"]))

                first, last = min(start for start, _ in coordinates), max(end for _, end in coordinates)
                queries = ((first, last), (first, first), (last, last),
                           (first - 1, first), (last - 1, last), (140734597, 140734616))
                normalize = lambda rows: sorted((row["tx_ac"], row["start_i"], row["end_i"],
                                                 row["alt_strand"]) for row in rows)
                for start, end in queries:
                    with self.subTest(build=build, start=start, end=end):
                        self.assertEqual(
                            normalize(region_provider.get_tx_for_region(contig, "splign", start, end)),
                            normalize(json_provider.get_tx_for_region(contig, "splign", start, end)),
                        )
