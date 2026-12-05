from contextlib import redirect_stderr
from copy import deepcopy
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch
from urllib.error import HTTPError, URLError
import uuid

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import BeforePosition, CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from tx_diff_vis.domain import ExactSequence
from tx_diff_vis.sequence_import import (
    SequenceImportError,
    import_ensembl_fasta,
    import_ensembl_rest,
    import_refseq_genbank,
    main,
    write_catalog,
)
from tx_diff_vis.sequences import SequenceCatalog


REFSEQ = "NM_000001.2"
ENST = "ENST00000000001.2"
SEQUENCE = "CCCATGAAATAAGG"
CDS = "ATGAAATAA"


def genbank_record():
    record = SeqRecord(Seq(SEQUENCE), id=REFSEQ, name="NM_000001", description="Homo sapiens test mRNA")
    record.annotations.update(
        molecule_type="mRNA", organism="Homo sapiens",
        accessions=["NM_000001"], sequence_version=2,
    )
    record.features = [
        SeqFeature(SimpleLocation(0, len(SEQUENCE), strand=1), type="source",
                   qualifiers={"organism": ["Homo sapiens"]}),
        SeqFeature(SimpleLocation(3, 12, strand=1), type="CDS",
                   qualifiers={"codon_start": ["1"], "translation": ["MK"]}),
    ]
    return record


def genbank_text(record=None):
    handle = io.StringIO()
    SeqIO.write(record or genbank_record(), handle, "genbank")
    return handle.getvalue()


def parse_genbank(text, ids=(REFSEQ,)):
    return import_refseq_genbank(io.StringIO(text), ids, provenance="NCBI test release")


def fasta(kind, sequence=SEQUENCE, accession=ENST, assembly="GRCh38", gene="ENSG00000000001.1"):
    return (
        f">{accession} {kind} chromosome:{assembly}:1:100:200:1 "
        f"gene:{gene} gene_biotype:protein_coding transcript_biotype:protein_coding\n"
        f"{sequence}\n"
    )


def bounds(accession=ENST, start=3, end=12):
    return {"records": [{"accession": accession, "cds_start": start, "cds_end": end,
                         "complete": True, "non_exceptional": True}]}


def parse_ensembl(cdna=None, cds=None, coordinates=None):
    return import_ensembl_fasta(
        io.StringIO(cdna if cdna is not None else fasta("cdna")),
        io.StringIO(cds if cds is not None else fasta("cds", CDS)),
        bounds() if coordinates is None else coordinates,
        release=115, assembly="GRCh38", provenance="Ensembl FTP and verified CDS annotation",
    )


class RefSeqImportTests(unittest.TestCase):
    def test_exact_record_and_provenance_match_catalog(self):
        record = parse_genbank(genbank_text())[0]
        self.assertEqual((record["accession"], record["sequence"], record["cds_start"], record["cds_end"]),
                         (REFSEQ, SEQUENCE, 3, 12))
        self.assertEqual(record["source"], "RefSeq")
        self.assertEqual(record["provenance"], "NCBI test release")
        self.assertEqual(record["sha256"], hashlib.sha256(SEQUENCE.encode("ascii")).hexdigest())
        self.assertEqual(SequenceCatalog([ExactSequence(**record)]).lookup(REFSEQ).sequence, SEQUENCE)

    def test_secondary_genbank_accession_is_allowed(self):
        record = genbank_record()
        record.annotations["accessions"] = ["NM_000001", "XM_000001"]
        self.assertEqual(parse_genbank(genbank_text(record))[0]["accession"], REFSEQ)

    def test_exact_ids_species_duplicates_and_corrupt_input(self):
        wrong_species = genbank_record()
        wrong_species.annotations["organism"] = "Mus musculus"
        mismatch_source = genbank_record()
        mismatch_source.features[0].qualifiers["organism"] = ["Mus musculus"]
        wrong_molecule = genbank_record()
        wrong_molecule.annotations["molecule_type"] = "DNA"
        inconsistent_version = genbank_text().replace("ACCESSION   NM_000001", "ACCESSION   NM_000002")
        cases = [
            (genbank_text(), ("NM_000001",)),
            (genbank_text(), ("NM_000001.3",)),
            (genbank_text(), (REFSEQ, REFSEQ)),
            (genbank_text() + genbank_text(), (REFSEQ,)),
            (genbank_text().replace("//\n", ""), (REFSEQ,)),
            (genbank_text(wrong_species), (REFSEQ,)),
            (genbank_text(mismatch_source), (REFSEQ,)),
            (genbank_text(wrong_molecule), (REFSEQ,)),
            (inconsistent_version, (REFSEQ,)),
            ("not a GenBank file\n", (REFSEQ,)),
        ]
        for text, ids in cases:
            with self.subTest(text=text[:50], ids=ids), self.assertRaises(SequenceImportError):
                parse_genbank(text, ids)

    def test_reject_partial_compound_multiple_and_exceptional_cds(self):
        records = []
        partial = genbank_record()
        partial.features[1].location = SimpleLocation(BeforePosition(3), 12, strand=1)
        records.append(partial)
        compound = genbank_record()
        compound.features[1].location = CompoundLocation(
            [SimpleLocation(3, 6, strand=1), SimpleLocation(6, 12, strand=1)]
        )
        records.append(compound)
        multiple = genbank_record()
        multiple.features.append(deepcopy(multiple.features[1]))
        records.append(multiple)
        reverse = genbank_record()
        reverse.features[1].location = SimpleLocation(3, 12, strand=-1)
        records.append(reverse)
        for qualifier in ("partial", "exception", "transl_except", "ribosomal_slippage"):
            record = genbank_record()
            record.features[1].qualifiers[qualifier] = ["example"]
            records.append(record)
        codon_start = genbank_record()
        codon_start.features[1].qualifiers["codon_start"] = ["2"]
        records.append(codon_start)
        translation = genbank_record()
        translation.features[1].qualifiers["translation"] = ["XX"]
        records.append(translation)
        ambiguous = genbank_record()
        ambiguous.seq = Seq("CCCATGNAATAAGG")
        records.append(ambiguous)
        no_stop = genbank_record()
        no_stop.seq = Seq("CCCATGAAACAAGG")
        records.append(no_stop)
        for record in records:
            with self.subTest(record=record), self.assertRaises(SequenceImportError):
                parse_genbank(genbank_text(record))

    def test_reject_missing_provenance(self):
        with self.assertRaises(SequenceImportError):
            import_refseq_genbank(io.StringIO(genbank_text()), [REFSEQ], provenance=" ")


class EnsemblImportTests(unittest.TestCase):
    def test_pinned_fasta_exact_sequence(self):
        record = parse_ensembl()[0]
        self.assertEqual((record["accession"], record["cds_start"], record["cds_end"]), (ENST, 3, 12))
        self.assertEqual(record["sequence"], SEQUENCE)
        self.assertEqual(record["source"], "Ensembl")
        self.assertIn("release 115", record["provenance"])
        self.assertEqual(record["sha256"], hashlib.sha256(SEQUENCE.encode()).hexdigest())

    def test_no_version_fallback_and_reject_mismatch_or_duplicates(self):
        cases = [
            (fasta("cdna", accession="ENST00000000001.3"), fasta("cds", CDS), bounds()),
            (fasta("cdna"), fasta("cds", CDS, accession="ENST00000000001"), bounds()),
            (fasta("cdna") * 2, fasta("cds", CDS), bounds()),
            (fasta("cdna"), fasta("cds", CDS) * 2, bounds()),
            (fasta("cdna"), fasta("cds", CDS, gene="ENSG00000000002.1"), bounds()),
            (fasta("cdna", assembly="GRCh37"), fasta("cds", CDS), bounds()),
            (fasta("cdna"), fasta("cds", "ATGXXXTAA"), bounds()),
            (fasta("cdna"), fasta("cds", CDS), bounds(start=2, end=11)),
            (fasta("cdna", CDS + "CC" + CDS), fasta("cds", CDS), bounds(start=0, end=9)),
        ]
        for cdna, cds, coords in cases:
            with self.subTest(cdna=cdna[:60], cds=cds[:60], coords=coords):
                with self.assertRaises(SequenceImportError):
                    parse_ensembl(cdna, cds, coords)

    def test_bounds_require_independent_complete_nonexceptional_annotation(self):
        bad_bounds = []
        for key in ("complete", "non_exceptional"):
            value = bounds()
            value["records"][0][key] = False
            bad_bounds.append(value)
        value = bounds()
        value["records"][0]["cds_start"] = True
        bad_bounds.append(value)
        value = bounds()
        value["records"].append(deepcopy(value["records"][0]))
        bad_bounds.append(value)
        bad_bounds.extend([{"records": []}, {}, {"records": ["invalid"]}])
        for value in bad_bounds:
            with self.subTest(value=value), self.assertRaises(SequenceImportError):
                parse_ensembl(coordinates=value)

    def test_rest_exact_ids_species_bounds_and_provenance(self):
        lookup = {"id": ENST.rsplit(".", 1)[0], "version": 2, "species": "homo_sapiens",
                  "object_type": "Transcript", "assembly_name": "GRCh38"}
        cdna = {"id": ENST, "version": 2, "seq": SEQUENCE}
        cds = {"id": ENST, "version": 2, "seq": CDS}
        with patch("tx_diff_vis.sequence_import._rest_json", side_effect=[lookup, cdna, cds]) as request, \
             patch("tx_diff_vis.sequence_import.time.sleep") as sleep:
            record = import_ensembl_rest(
                ENST, bounds(), assembly="GRCh38", provenance="verified independent annotation"
            )[0]
        self.assertEqual(record["sequence"], SEQUENCE)
        self.assertEqual(record["cds_start"], 3)
        self.assertIn("retrieved", record["provenance"])
        self.assertIn("/sequence/id/" + ENST.rsplit(".", 1)[0], record["provenance"])
        self.assertEqual(len(request.call_args_list), 3)
        self.assertTrue(all(ENST.rsplit(".", 1)[0] in call.args[0] for call in request.call_args_list))
        self.assertEqual(sleep.call_count, 2)

        for index in range(3):
            replies = deepcopy([lookup, cdna, cds])
            replies[index]["version"] = 3
            with self.subTest(index=index), patch("tx_diff_vis.sequence_import._rest_json", side_effect=replies), \
                 patch("tx_diff_vis.sequence_import.time.sleep"), self.assertRaises(SequenceImportError):
                import_ensembl_rest(ENST, bounds(), assembly="GRCh38", provenance="annotation")
        wrong_species = dict(lookup, species="mus_musculus")
        with patch("tx_diff_vis.sequence_import._rest_json", side_effect=[wrong_species, cdna, cds]) as request, \
             patch("tx_diff_vis.sequence_import.time.sleep"), self.assertRaises(SequenceImportError):
            import_ensembl_rest(ENST, bounds(), assembly="GRCh38", provenance="annotation")
        self.assertEqual(request.call_count, 1)
        repeated = dict(cdna, seq=CDS + "CC" + CDS)
        with patch("tx_diff_vis.sequence_import._rest_json", side_effect=[lookup, repeated, cds]), \
             patch("tx_diff_vis.sequence_import.time.sleep"), self.assertRaises(SequenceImportError):
            import_ensembl_rest(ENST, bounds(start=0, end=9), assembly="GRCh38", provenance="annotation")

    def test_rest_errors_are_explicit(self):
        from tx_diff_vis.sequence_import import _rest_json

        with patch("tx_diff_vis.sequence_import.urlopen", side_effect=URLError("offline")):
            with self.assertRaisesRegex(SequenceImportError, "offline"):
                _rest_json("https://rest.ensembl.org/test")
        rate_limit = HTTPError("https://rest.ensembl.org/test", 429, "Too Many Requests",
                               {"Retry-After": "42"}, None)
        with patch("tx_diff_vis.sequence_import.urlopen", side_effect=rate_limit):
            with self.assertRaisesRegex(SequenceImportError, "wait 42 seconds"):
                _rest_json("https://rest.ensembl.org/test")


class CatalogAndCliTests(unittest.TestCase):
    def setUp(self):
        self.prefix = Path("tests") / (".sequence-import-" + uuid.uuid4().hex)
        self.paths = []

    def path(self, extension):
        path = self.prefix.with_suffix(extension)
        self.paths.append(path)
        return path

    def tearDown(self):
        for path in self.paths:
            path.unlink(missing_ok=True)

    def test_atomic_no_overwrite_and_duplicate_rejection(self):
        output = self.path(".json")
        record = parse_genbank(genbank_text())[0]
        with self.assertRaises(SequenceImportError):
            write_catalog(output, [record, record])
        self.assertFalse(output.exists())
        write_catalog(output, [record])
        before = output.read_bytes()
        with self.assertRaises(SequenceImportError):
            write_catalog(output, [record])
        self.assertEqual(output.read_bytes(), before)
        self.assertEqual(SequenceCatalog.from_file(output).lookup(REFSEQ).sequence, SEQUENCE)
        self.assertEqual(list(output.parent.glob(f".{output.name}.*.stage")), [])

    def test_existing_output_prevents_rest_requests(self):
        output = self.path(".json")
        output.write_text("existing", encoding="utf-8")
        with patch("tx_diff_vis.sequence_import._rest_json") as request, redirect_stderr(io.StringIO()):
            status = main([
                "ensembl-rest", "--accession", ENST, "--bounds", "unused.json",
                "--assembly", "GRCh38", "--provenance", "test", "--output", str(output),
            ])
        self.assertEqual(status, 1)
        request.assert_not_called()
        self.assertEqual(output.read_text(encoding="utf-8"), "existing")

    def test_refseq_cli_creates_loadable_catalog_and_reports_mismatch(self):
        source = self.path(".gb")
        output = self.path(".json")
        source.write_text(genbank_text(), encoding="utf-8")
        command = [
            sys.executable, "-m", "tx_diff_vis.sequence_import", "refseq",
            "--genbank", str(source), "--accession", REFSEQ,
            "--provenance", "synthetic test source", "--output", str(output),
        ]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        loaded = SequenceCatalog.from_file(output).lookup(REFSEQ)
        self.assertIn(hashlib.sha256(source.read_bytes()).hexdigest(), loaded.provenance)
        repeated = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertNotEqual(repeated.returncode, 0)
        self.assertIn("Cannot create catalog", repeated.stderr)
        output.unlink()
        command[command.index(REFSEQ)] = "NM_000001.3"
        mismatch = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertNotEqual(mismatch.returncode, 0)
        self.assertIn("Unexpected GenBank accession", mismatch.stderr)
        self.assertFalse(output.exists())

    def test_ensembl_cli_creates_loadable_catalog(self):
        cdna_path = self.path(".cdna.fa")
        cds_path = self.path(".cds.fa")
        bounds_path = self.path(".bounds.json")
        output = self.path(".catalog.json")
        cdna_path.write_text(fasta("cdna"), encoding="utf-8")
        cds_path.write_text(fasta("cds", CDS), encoding="utf-8")
        bounds_path.write_text(json.dumps(bounds()), encoding="utf-8")
        command = [
            sys.executable, "-m", "tx_diff_vis.sequence_import", "ensembl",
            "--cdna", str(cdna_path), "--cds", str(cds_path), "--bounds", str(bounds_path),
            "--release", "115", "--assembly", "GRCh38",
            "--provenance", "synthetic input", "--output", str(output),
        ]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        loaded = SequenceCatalog.from_file(output).lookup(ENST)
        self.assertEqual(loaded.sequence, SEQUENCE)
        self.assertIn(hashlib.sha256(bounds_path.read_bytes()).hexdigest(), loaded.provenance)
        output.unlink()
        bounds_path.write_text('{"records": [], "records": []}', encoding="utf-8")
        invalid = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertNotEqual(invalid.returncode, 0)
        self.assertIn("Duplicate JSON field", invalid.stderr)
        self.assertFalse(output.exists())

    def test_rest_cli_writes_catalog_using_only_mocked_http(self):
        bounds_path = self.path(".bounds.json")
        output = self.path(".json")
        bounds_path.write_text(json.dumps(bounds()), encoding="utf-8")
        replies = [
            {"id": ENST.split(".")[0], "version": 2, "species": "homo_sapiens",
             "object_type": "Transcript", "assembly_name": "GRCh38"},
            {"id": ENST, "version": 2, "seq": SEQUENCE},
            {"id": ENST, "version": 2, "seq": CDS},
        ]
        responses = [io.BytesIO(json.dumps(reply).encode()) for reply in replies]
        with patch("tx_diff_vis.sequence_import.urlopen", side_effect=responses) as request, \
             patch("tx_diff_vis.sequence_import.time.sleep"), redirect_stderr(io.StringIO()):
            status = main([
                "ensembl-rest", "--accession", ENST, "--bounds", str(bounds_path),
                "--assembly", "GRCh38", "--provenance", "synthetic annotation",
                "--output", str(output),
            ])
        self.assertEqual(status, 0)
        self.assertEqual(request.call_count, 3)
        for call in request.call_args_list:
            self.assertIn(ENST.rsplit(".", 1)[0], call.args[0].full_url)
            self.assertEqual(call.args[0].get_header("Content-type"), "application/json")
        loaded = SequenceCatalog.from_file(output).lookup(ENST)
        self.assertEqual(loaded.sequence, SEQUENCE)
        self.assertIn("retrieved", loaded.provenance)


if __name__ == "__main__":
    unittest.main()
