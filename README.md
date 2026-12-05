# Transcript CDS comparison

Local, human-only transcript comparison using cDOT annotations, a shared Python
library, FastAPI and a small browser view. This is a research prototype, not a
clinical interpretation tool.

## Status

Synthetic integration tests exercise the index, Python service and API. The
full cDOT index and BRAF comparisons were also checked on the development Mac;
Raspberry Pi performance has not yet been measured. The browser is an
uncommitted preview; the API can run without it. The browser has known
limitations: incomplete coding projections are not always classified clearly,
and nucleotide-level differences are not displayed. Do not rely on the browser
for incomplete alignments; use the API's `structure.complete` and warnings.

## Install

Use Python 3.11 or newer. With [uv](https://docs.astral.sh/uv/):

```sh
uv sync --extra test
```

No reference is downloaded when the application starts. cDOT 0.2.39 supplies
annotations but not exact transcript sequences. Its merged files are snapshots;
their metadata is not necessarily the historical annotation for each version.
An exact-sequence comparison requires a separately prepared sequence catalog
with matching CDS boundaries.

## Prepare annotation data

Download the cDOT 0.2.39 all-build Ensembl and RefSeq `.json.gz` files from the
[release](https://github.com/SACGF/cdot/releases/tag/data_v0.2.39), then run:

```sh
.venv/bin/python -m tx_diff_vis index \
  --ensembl data/cdot-ensembl.json.gz \
  --refseq data/cdot-refseq.json.gz \
  --out data/cdot.sqlite
```

The importer streams the compressed files into a local SQLite index and
records their SHA-256 checksums. It refuses to overwrite an existing index
without `--overwrite`. On the development Mac, the two full releases took
123.85 seconds and 38.3 MiB peak process RSS to import, producing an
approximately 4.5 GiB database. These are not Raspberry Pi measurements.
The local `data/` directory and the old `hgvs/` prototype are ignored by Git.

The project reads cDOT's published data format directly with `ijson`. The
optional cDOT Python package is not required: its full-file provider loads the
annotation files into memory, whereas this importer builds a disk index.

An optional local uncompressed, indexed genome FASTA provides reference windows.
Use the exact NCBI contig accessions corresponding to the selected assembly;
chromosome aliases are not guessed. For example, after downloading and
decompressing the NCBI GRCh38.p14 genomic FASTA:

```sh
.venv/bin/python -c "from pyfaidx import Fasta; f = Fasta('data/GRCh38.p14.fna'); f.close()"
```

Supply `--reference GRCh38=data/GRCh38.p14.fna` to the server if needed. The
same applies to GRCh37 with its own matching FASTA. Building the index and
hashing the FASTA are explicit, potentially long-running local operations.

## Python and HTTP

The Python API and FastAPI routes use the same comparison service:

```python
from tx_diff_vis import open_service

service = open_service("data/cdot.sqlite", sequences="data/sequences.json")
result = service.compare("ENST00000646891.2", "NM_001354609.2", "GRCh38")
print(result["sequence"]["status"])
```

The `sequences` argument is optional; without verified exact sequence and
compatible CDS boundaries, the sequence result is `unknown`. A pinned HGNC
complete TSV can be supplied as `hgnc=...` when cross-source IDs need a
crosswalk. The service rejects different or unresolved gene identities rather
than treating a matching symbol as proof.

To prepare exact sequence catalogs, import local RefSeq GenBank records or
pinned Ensembl cDNA/CDS FASTA files. The Ensembl importer also requires
independently verified CDS bounds and completeness assertions:

```sh
.venv/bin/python -m tx_diff_vis.sequence_import --help
.venv/bin/python -m tx_diff_vis.sequence_import refseq \
  --genbank data/NM_001354609.2.gb --accession NM_001354609.2 \
  --provenance 'NCBI GenBank NM_001354609.2' --output data/nm-sequence.json
```

The explicit `ensembl-rest` import mode makes network requests; the other
modes are local. REST results must report the requested exact version, and
the CDS must agree with the independently supplied bounds. Multiple catalogs
can be supplied as `sequences=["a.json", "b.json"]` in Python or repeated
`--sequences` options on the server command.

```sh
.venv/bin/python -m tx_diff_vis serve --index data/cdot.sqlite \
  --sequences data/sequences.json --reference GRCh38=data/GRCh38.p14.fna
```

Omit options for data not available locally. Open `http://127.0.0.1:8000/` for
the UI and `/docs` for the FastAPI documentation. Endpoints include
`/api/v1/transcripts/{accession}`, `/api/v1/compare`, and
`/api/v1/reference`. Coordinates in JSON are zero-based, half-open; the UI
ruler is one-based, inclusive. Transcript lookup returns placement keys;
optional `left_record_key` and `right_record_key` query parameters select an
alternative alignment. The default is the unique primary alignment.

Exact sequence records must include accession.version, sequence, zero-based
half-open CDS bounds, source, provenance and sequence SHA-256. A genome-derived
sequence is not treated as an exact RefSeq transcript: a transcript may have
substitutions, gaps or unaligned bases relative to the reference.

For the requested BRAF example, a separate check of the public
[Ensembl REST sequence](https://rest.ensembl.org/sequence/id/ENST00000646891?type=cds)
and [RefSeq GenBank record](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_001354609.2&rettype=gb&retmode=text)
on 2026-12-05 found different CDS sequences, of 2,301 and 2,304 bases
respectively. Ensembl reported version `.2`; its CDS bounds were checked
against the published MANE-matched `NM_004333.6` record. On GRCh38 contig
`NC_000007.14`, the loaded cDOT snapshot reports Ensembl-only coding bases
140734597–140734616 and RefSeq-only coding bases 140726494–140726516
(1-based inclusive). The MANE pair has matching CDS and coding structure.
`ENST00000646891.2` is not present on GRCh37 in this snapshot.

## Tests

```sh
.venv/bin/python -m unittest discover -s tests -p 'test_*.py'
node --test tests/simple_ui.test.mjs
```

The default Python tests use synthetic data. To check the BRAF API and library
against the separately prepared, local reference assets:

```sh
TX_DIFF_VIS_TEST_REAL_INDEX=data/cdot.sqlite \
TX_DIFF_VIS_TEST_SEQUENCE_CATALOGS=data/ensembl-braf-sequence.json:data/nm-sequence.json:data/mane-refseq-sequence.json \
  .venv/bin/python -m unittest tests.test_real_data
```

The sequence catalog list uses the operating system's path separator (`:` on
macOS/Linux). The current UI regression suite has three known failing cases
for incomplete CDS projections and nucleotide-difference display.
