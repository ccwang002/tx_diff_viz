from __future__ import annotations

import hashlib
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from tx_diff_viz.reference_fasta import (
    MAX_WINDOW_BASES,
    FastaIndexError,
    InvalidReferenceBaseError,
    ReferenceChangedError,
    ReferenceFasta,
    ReferenceFastaError,
)


class ReferenceFastaTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory(
            prefix="reference-fasta-", dir=Path(__file__).resolve().parent
        )
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.path = self.directory / "tiny.fa"
        self.index = self.directory / "tiny.fa.fai"
        self.contents = (
            b">chr1 first contig\nACGT\nnRys\nKMBD\nHV\n"
            b">NC_000001.11 description\r\nacg\r\nTNy\r\n"
        )
        self.index_contents = (
            f"chr1\t14\t{self.contents.index(b'ACGT')}\t4\t5\n"
            f"NC_000001.11\t6\t{self.contents.index(b'acg')}\t3\t5\n"
        ).encode()
        self.path.write_bytes(self.contents)
        self.index.write_bytes(self.index_contents)

    def test_exact_half_open_boundaries_and_line_breaks(self) -> None:
        reference = ReferenceFasta(self.path)
        expected = "ACGTnRysKMBDHV"
        for start in range(len(expected) + 1):
            for end in range(start, len(expected) + 1):
                with self.subTest(start=start, end=end):
                    self.assertEqual(reference.fetch("chr1", start, end), expected[start:end])
        self.assertEqual(reference.fetch("NC_000001.11", 0, 6), "acgTNy")
        self.assertEqual(reference.fetch("NC_000001.11", 2, 5), "gTN")
        self.assertEqual(reference.fetch("NC_000001.11", 6, 6), "")

    def test_reverse_complement_preserves_case_and_iupac_bases(self) -> None:
        reference = ReferenceFasta(self.path)
        self.assertEqual(reference.fetch("chr1", 0, 14, strand="-"), "BDHVKMsrYnACGT")
        self.assertEqual(reference.fetch("NC_000001.11", 0, 6, strand="-"), "rNAcgt")
        self.assertEqual(reference.fetch("chr1", 3, 8, strand="-"), "srYnA")
        self.assertEqual(reference.fetch("chr1", 14, 14, strand="-"), "")

    def test_single_line_with_all_iupac_bases_and_optional_final_newline(self) -> None:
        sequence = "ACGTRYSWKMBDHVNacgtryswkmbdhvn"
        expected = "nbdhvkmwsryacgtNBDHVKMWSRYACGT"
        header = b">only\n"
        for ending, extra_width in ((b"", 0), (b"", 1), (b"\n", 1), (b"\r\n", 2)):
            with self.subTest(ending=ending, extra_width=extra_width):
                self.path.write_bytes(header + sequence.encode() + ending)
                self.index.write_text(
                    f"only\t{len(sequence)}\t{len(header)}\t{len(sequence)}\t{len(sequence) + extra_width}\n"
                )
                reference = ReferenceFasta(self.path)
                self.assertEqual(reference.fetch("only", 0, len(sequence)), sequence)
                self.assertEqual(reference.fetch("only", 0, len(sequence), strand="-"), expected)

    def test_provenance_exact_names_and_explicit_index(self) -> None:
        alternate_index = self.directory / "custom.index"
        alternate_index.write_bytes(self.index_contents)
        self.index.unlink()
        reference = ReferenceFasta(self.path, index_path=alternate_index)
        self.assertEqual(reference.path, self.path.resolve())
        self.assertEqual(reference.index_path, alternate_index.resolve())
        self.assertEqual(reference.sha256, hashlib.sha256(self.contents).hexdigest())
        self.assertEqual(dict(reference.contigs), {"chr1": 14, "NC_000001.11": 6})
        with self.assertRaises(TypeError):
            reference.contigs["chr1"] = 1  # type: ignore[index]
        for name in ("1", "CHR1", "NC_000001", "NC_000001.10", "chr1 first contig"):
            with self.subTest(name=name), self.assertRaisesRegex(KeyError, "Exact contig"):
                reference.fetch(name, 0, 1)

    def test_symlink_path_provenance_and_default_index_follow_supplied_path(self) -> None:
        link = self.directory / "linked.fa"
        link.symlink_to(self.path)
        link_index = self.directory / "linked.fa.fai"
        link_index.write_bytes(self.index_contents)
        self.index.unlink()
        reference = ReferenceFasta(link)
        self.assertEqual(reference.path, link.absolute())
        self.assertEqual(reference.index_path, link_index.absolute())
        self.assertEqual(reference.fetch("chr1", 0, 4), "ACGT")
        alternate = self.directory / "alternate.fa"
        alternate.write_bytes(self.contents)
        link.unlink()
        link.symlink_to(alternate)
        with self.assertRaisesRegex(ReferenceChangedError, "changed"):
            reference.fetch("chr1", 0, 1)

    def test_coordinates_strand_and_window_limits(self) -> None:
        reference = ReferenceFasta(self.path, max_window_bases=4)
        self.assertEqual(reference.max_window_bases, 4)
        self.assertEqual(reference.fetch("chr1", 2, 6), "GTnR")
        for start, end in [(-1, 0), (0, 15), (5, 4), (15, 15)]:
            with self.subTest(start=start, end=end), self.assertRaisesRegex(ValueError, "Out-of-bounds"):
                reference.fetch("chr1", start, end)
        with self.assertRaisesRegex(ValueError, "Window exceeds"):
            reference.fetch("chr1", 0, 5)
        for start, end in [(False, 1), (0, True), (0.0, 1), ("0", 1)]:
            with self.subTest(start=start, end=end), self.assertRaises(TypeError):
                reference.fetch("chr1", start, end)  # type: ignore[arg-type]
        for strand in ("", "forward", ".", None):
            with self.subTest(strand=strand), self.assertRaisesRegex(ValueError, "strand"):
                reference.fetch("chr1", 0, 1, strand=strand)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            reference.fetch(1, 0, 1)  # type: ignore[arg-type]
        for limit in (0, -1, MAX_WINDOW_BASES + 1):
            with self.subTest(limit=limit), self.assertRaises(ValueError):
                ReferenceFasta(self.path, max_window_bases=limit)
        for limit in (True, 1.5):
            with self.subTest(limit=limit), self.assertRaises(TypeError):
                ReferenceFasta(self.path, max_window_bases=limit)  # type: ignore[arg-type]

    def test_missing_and_compressed_inputs_fail_explicitly(self) -> None:
        missing = self.directory / "missing.fa"
        with self.assertRaisesRegex(FileNotFoundError, "Reference FASTA not found"):
            ReferenceFasta(missing)
        self.index.unlink()
        with self.assertRaisesRegex(FileNotFoundError, "FASTA index not found"):
            ReferenceFasta(self.path)
        self.path.write_bytes(b"\x1f\x8bnot an uncompressed FASTA")
        with self.assertRaisesRegex(ReferenceFastaError, "uncompressed"):
            ReferenceFasta(self.path)
        with self.assertRaisesRegex(ReferenceFastaError, "regular file"):
            ReferenceFasta(self.directory)

    def test_malformed_indexes_and_record_boundaries(self) -> None:
        lines = self.index_contents.splitlines(keepends=True)
        cases = {
            "empty": b"",
            "wrong column count": b"chr1\t14\t19\t4\n",
            "negative": b"chr1\t-1\t19\t4\t5\n",
            "non-numeric": b"chr1\t14x\t19\t4\t5\n",
            "zero line width": b"chr1\t14\t19\t0\t0\n",
            "bad newline width": b"chr1\t14\t19\t4\t7\n",
            "no newline in multiline": b"chr1\t14\t19\t4\t4\n",
            "duplicate name": lines[0] + lines[0],
            "missing record": lines[0],
            "wrong name": self.index_contents.replace(b"chr1", b"chr2"),
            "incorrect offset": self.index_contents.replace(b"\t19\t", b"\t20\t"),
            "incorrect length": self.index_contents.replace(b"\t14\t", b"\t13\t"),
            "outside file": self.index_contents.replace(b"\t14\t", b"\t999999\t"),
        }
        for label, content in cases.items():
            with self.subTest(label=label):
                self.index.write_bytes(content)
                with self.assertRaises(FastaIndexError):
                    ReferenceFasta(self.path)

    def test_wrong_middle_line_layout_and_invalid_bases_are_detected(self) -> None:
        malformed_layout = self.contents.replace(b"ACGT\nnRys\n", b"ACG\nTnRys\n")
        self.assertEqual(len(malformed_layout), len(self.contents))
        self.path.write_bytes(malformed_layout)
        with self.assertRaisesRegex(FastaIndexError, "line layout"):
            ReferenceFasta(self.path)
        self.path.write_bytes(self.contents.replace(b"nRys", b"nR!s"))
        with self.assertRaisesRegex(InvalidReferenceBaseError, "Invalid DNA base.*chr1"):
            ReferenceFasta(self.path)
        self.path.write_bytes(self.contents.replace(b"nRys", b"nRus"))
        with self.assertRaises(InvalidReferenceBaseError):
            ReferenceFasta(self.path)

    def test_unterminated_final_line_and_reordered_index(self) -> None:
        self.path.write_bytes(self.contents.removesuffix(b"\r\n"))
        rows = self.index_contents.splitlines(keepends=True)
        self.index.write_bytes(rows[1] + rows[0])
        reference = ReferenceFasta(self.path)
        self.assertEqual(reference.fetch("NC_000001.11", 0, 6), "acgTNy")

    def test_reference_mutation_and_removal_reject_stale_provenance(self) -> None:
        reference = ReferenceFasta(self.path)
        self.path.write_bytes(self.contents + b"X")
        for start, end in ((0, 1), (0, 0)):
            with self.subTest(start=start, end=end), self.assertRaisesRegex(ReferenceChangedError, "changed"):
                reference.fetch("chr1", start, end)
        self.path.unlink()
        with self.assertRaisesRegex(ReferenceChangedError, "disappeared"):
            reference.fetch("chr1", 0, 1)

    def test_threaded_fetches_use_independent_handles(self) -> None:
        reference = ReferenceFasta(self.path)
        expected = "ACGTnRysKMBDHV"
        windows = [(start, end) for start in range(15) for end in range(start, 15)] * 4
        with ThreadPoolExecutor(max_workers=8) as executor:
            results = list(executor.map(lambda pair: reference.fetch("chr1", *pair), windows))
        self.assertEqual(results, [expected[start:end] for start, end in windows])

    def test_validation_crosses_streaming_block_boundaries(self) -> None:
        sequence = ("ACGTnRys" * 140_000)[:1_100_019]
        width = 73
        lines = [sequence[start:start + width] for start in range(0, len(sequence), width)]
        header = b">large\n"
        self.path.write_bytes(header + ("\n".join(lines) + "\n").encode())
        self.index.write_text(f"large\t{len(sequence)}\t{len(header)}\t{width}\t{width + 1}\n")
        reference = ReferenceFasta(self.path)
        self.assertEqual(reference.fetch("large", 1_020_000, 1_080_000), sequence[1_020_000:1_080_000])
        self.assertEqual(reference.fetch("large", 0, MAX_WINDOW_BASES), sequence[:MAX_WINDOW_BASES])
        self.assertEqual(reference.fetch("large", len(sequence) - 5, len(sequence)), sequence[-5:])
        with self.assertRaisesRegex(ValueError, "Window exceeds"):
            reference.fetch("large", 0, MAX_WINDOW_BASES + 1)
        raw = bytearray(self.path.read_bytes())
        position = 1_048_600
        while raw[position] in b"\r\n":
            position += 1
        raw[position] = ord("!")
        self.path.write_bytes(raw)
        with self.assertRaises(InvalidReferenceBaseError):
            ReferenceFasta(self.path)


if __name__ == "__main__":
    unittest.main()
