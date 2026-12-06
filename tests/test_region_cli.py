import gzip
import json
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
import tempfile
import unittest

from tests.test_cdot_index import document, transcript
from tx_diff_viz.__main__ import main
from tx_diff_viz.cdot_index import CdotSource, build_index
from tx_diff_viz.cdot_regions import CdotRegionIndex


class RegionCliTests(unittest.TestCase):
    def test_explicit_region_index_setup_preserves_source_and_refuses_overwrite(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source, database, sidecar = (root / name for name in ("source.json.gz", "cdot.sqlite", "regions.sqlite"))
            with gzip.open(source, "wt", encoding="utf-8") as file:
                json.dump(document(transcript("NM_000001.2")), file)
            build_index(database, [CdotSource(source, "RefSeq")])
            before = database.read_bytes()
            with redirect_stdout(StringIO()):
                self.assertEqual(main(["index-regions", "--index", str(database), "--out", str(sidecar)]), 0)
            self.assertEqual(database.read_bytes(), before)
            with CdotRegionIndex(database, sidecar) as region_index:
                self.assertTrue(list(region_index.overlapping("GRCh38", "NC_000007.14", 100, 100)))
            with redirect_stderr(StringIO()):
                self.assertEqual(main(["index-regions", "--index", str(database), "--out", str(sidecar)]), 1)


if __name__ == "__main__":
    unittest.main()
