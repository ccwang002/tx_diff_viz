# tx_diff_viz

Local, human-only transcript comparison using cDOT annotations, a shared Python
library, FastAPI and a small browser view. This is a research prototype, not a
clinical interpretation tool.

## Status

Synthetic integration tests exercise the index, Python service and API. The
full cDOT index and BRAF comparisons were also checked on the development Mac;
Raspberry Pi performance has not yet been measured. Incomplete coding
projections are marked as unknown. Sequence differences are display alignments,
not normalized variants.

## Install

Use Python 3.11 or newer. With [uv](https://docs.astral.sh/uv/):

```sh
git clone https://github.com/ccwang002/tx_diff_viz.git
cd tx_diff_viz
uv sync --extra test
```

The installed `.venv/bin/tx-diff-viz` command is equivalent to
`.venv/bin/python -m tx_diff_viz` in the examples below.

No reference is downloaded when the application starts. cDOT 0.2.39 supplies
annotations but not exact transcript sequences. Its merged files are snapshots;
their metadata is not necessarily the historical annotation for each version.
An exact-sequence comparison requires a separately prepared sequence catalog
with matching CDS boundaries.

## Prepare annotation data

Create the data directory with `mkdir -p data`, then download the cDOT 0.2.39
all-build Ensembl and RefSeq `.json.gz` files from the
[release](https://github.com/SACGF/cdot/releases/tag/data_v0.2.39). Save them
as `data/cdot-ensembl.json.gz` and `data/cdot-refseq.json.gz`, then run:

```sh
.venv/bin/python -m tx_diff_viz index \
  --ensembl data/cdot-ensembl.json.gz \
  --refseq data/cdot-refseq.json.gz \
  --out data/cdot.sqlite
```

The importer streams the compressed files into a local SQLite index and
records their SHA-256 checksums. It refuses to overwrite an existing index
without `--overwrite`. On the development Mac, the two full releases took
123.85 seconds and 38.3 MiB peak process RSS to import, producing an
approximately 4.5 GiB database. These are not Raspberry Pi measurements.
The local `data/` directory is ignored by Git.

cDOT software is [MIT licensed](https://github.com/SACGF/cdot/blob/main/LICENSE).
The annotations and reference sequences come from Ensembl and NCBI; consult
their respective distribution and attribution terms for the releases used.

The comparison service reads cDOT's published data format directly with
`ijson` and does not require the cDOT Python package. An optional
SQLite-backed biocommons provider uses cDOT's conversion logic without loading
the release files into memory.

### Optional biocommons provider

The provider is experimental. Tests against cDOT 0.2.40 and biocommons HGVS
1.5.7 cover synthetic data and an end-to-end variant mapping. Real BRAF
records from cDOT 0.2.39 also matched cDOT's JSON provider, including region
queries on a small extracted index. The full database's region sidecar has not
been tested. These checks used already cached packages; installing the `hgvs`
extra on this Mac failed because a transitive `psycopg2` build could not find
`pg_config`. In a suitably configured environment, use
`uv sync --extra hgvs --extra test`. No PostgreSQL server or database is needed.

Genomic-region lookup requires a separate, explicitly built SQLite sidecar:

```sh
.venv/bin/python -m tx_diff_viz index-regions \
  --index data/cdot.sqlite --out data/cdot-regions.sqlite
```

The sidecar is bound to the source file's device, inode, size and timestamps
to detect changes. Rebuild it after copying the cDOT database to another
machine, or after changing the database file. This operation does not modify
the existing cDOT database and will not overwrite a sidecar. It requires a
SQLite build with the `rtree_i32` extension; availability on the target
Raspberry Pi has not yet been checked. Close database writers and checkpoint
or recover any SQLite WAL/journal before creating or using a sidecar.

The intended Python usage is:

```python
from tx_diff_viz.cdot_provider import SQLiteDataProvider
from tx_diff_viz.sequences import SequenceCatalog

provider = SQLiteDataProvider(
    "data/cdot.sqlite", assembly="GRCh38",
    region_index="data/cdot-regions.sqlite",
    catalog=SequenceCatalog.from_files(["data/nm-sequence.json"]),
)
exons = provider.get_tx_exons("NM_001354609.2", "NC_000007.14", "splign")
```

By default, the provider never fetches sequences from the network. Missing
exact sequences and missing region sidecars are reported explicitly.
An optional reference FASTA must match the chosen assembly; fetches are
restricted to exact contigs in cDOT's assembly map, but the provider does not
independently establish the FASTA's provenance.
For gene information, equivalent records from the selected build are
combined only when their stable identity and HGVS-facing metadata agree;
conflicting records remain ambiguous.
RefSeqGene/LRG mappings and full cDOT provider parity are not yet established.

An optional local uncompressed, indexed genome FASTA provides reference windows.
Use the exact NCBI contig accessions corresponding to the selected assembly;
chromosome aliases are not guessed. For example, after downloading and
decompressing the NCBI GRCh38.p14 genomic FASTA:

```sh
.venv/bin/python -c "from pyfaidx import Fasta; f = Fasta('data/GRCh38.p14.fna'); f.close()"
```

Supply `--reference GRCh38=data/GRCh38.p14.fna` to the server, or pass
`references={"GRCh38": "data/GRCh38.p14.fna"}` to `open_service` in Python.
The same applies to GRCh37 with its own matching FASTA. Building the FASTA
index is an explicit local operation. When a reference is configured, the
service validates and hashes the complete FASTA during startup, which can take
some time. The caller must ensure it is the correct assembly: the application
does not verify an assembly report or the origin of the reference bases.
The local IGV.js browser requires the indexed reference for the selected build.
It shows both transcripts, including annotated CDS and UTR intervals, in one
track and their differences in another. Only the input contigs appear in the
reference selector. The IGV differences track shows base spans, while exon
boundary changes are listed in the schematic. IGV draws UTRs thinner than CDS;
click an exon to see its classification. Unprojectable regions are identified
as unknown. A joint table lists both transcripts' projected exon, CDS and UTR
segments side by side, split at feature boundaries, with a status for each
genomic interval. The schematic gives
exon blocks equal widths, expands small features within them and shortens
intervening gaps. Shared positions line up,
but widths do not indicate genomic length. Differences in CDS and UTRs are
highlighted; hover over a feature for its genomic breakpoints. Direction and
difference labels follow the transcript's strand.
The bundled IGV.js 3.8.10 is MIT-licensed; its license is in
`tx_diff_viz/static/vendor/IGV-LICENSE`. It uses local reference endpoints and
does not load hosted genomes or search services by default.

## Python and HTTP

The Python API and FastAPI routes use the same comparison service:

```python
from tx_diff_viz import open_service

service = open_service(
    "data/cdot.sqlite",
    sequences="data/nm-sequence.json",
    references={"GRCh38": "data/GRCh38.p14.fna"},
)
result = service.compare("ENST00000646891.2", "NM_001354609.2", "GRCh38")
print(result["sequence"]["status"])
print(result["summary"])
```

The shared `summarize_transcripts(left_annotation, right_annotation, sequences=..., references=...)`
function is also available from `tx_diff_viz`; its `references` mapping holds
`ReferenceFasta` objects. The summary compares CDS and UTR exon intervals and
boundaries and reports separate transcript and CDS matching percentages for
each input. Exact results use catalog sequences for the requested accession
versions; CDS results use the catalog's source-record CDS bounds even when cDOT's
UTR annotation is incomplete, with warnings for conflicting or partial
annotation. Each percentage is the number of identical bases in the first
optimal global alignment divided by that input's full transcript or CDS length.
The alignment uses scores of 2 for a match, −1 for a mismatch, −3 to open a gap
and −1 to extend it, with a 75-million-cell limit.

When an exact result is unavailable, the service attempts a separately labeled
reference-spliced estimate using the configured assembly FASTA and cDOT exon
alignments. Transcript estimates compare only annotated aligned portions and
divide by the reconstructed lengths; unaligned or unannotated ends are excluded,
so these are not percentages of the full transcripts. CDS estimates require
the entire annotated CDS to map and use each reconstructed CDS length as the
denominator. Reference bases can differ from curated transcript sequences, and
these estimates do not establish exact sequence identity. Warnings identify
unverified ends, partial annotations and reported reference mismatches; result
provenance includes annotation and reference checksums. Missing references,
unsupported gaps, ambiguous bases or resource limits make the affected estimate
unavailable with a reason.
3′ UTR definitions can be compared from cDOT's projected annotation without an
exact transcript sequence. In that case, the result identifies unverified
transcript ends; it does not establish exact sequence or terminal completeness.

The `sequences` and `references` arguments are optional. The detailed sequence
comparison remains `unknown` without verified exact sequence and compatible CDS
boundaries, even if a reference-spliced estimate is available in the summary.
A pinned HGNC
complete TSV can be supplied as `hgnc=...` when cross-source IDs need a
crosswalk. The service rejects different or unresolved gene identities rather
than treating a matching symbol as proof. When the crosswalk is consulted,
transcript lookup and comparison results include its path and SHA-256, the
source gene ID, and whether it resolved or validated the HGNC ID or found no
mapping. Retain the pinned file for later auditing.

To prepare exact sequence catalogs, import local RefSeq GenBank records or
pinned Ensembl cDNA/CDS FASTA files. The Ensembl importer also requires
independently verified CDS bounds and completeness assertions:

```sh
.venv/bin/python -m tx_diff_viz.sequence_import --help
.venv/bin/python -m tx_diff_viz.sequence_import refseq \
  --genbank data/NM_001354609.2.gb --accession NM_001354609.2 \
  --provenance 'NCBI GenBank NM_001354609.2' --output data/nm-sequence.json
```

The explicit `ensembl-rest` import mode makes network requests; the other
modes are local. REST results must report the requested exact version, and
the CDS must agree with the independently supplied bounds. Multiple catalogs
can be supplied as `sequences=["a.json", "b.json"]` in Python or repeated
`--sequences` options on the server command.

## Start the server

From the project directory, after installing and preparing the cDOT index:

To start with annotations only:

```sh
.venv/bin/python -m tx_diff_viz serve --index data/cdot.sqlite
```

Add optional local assets as they become available:

```sh
.venv/bin/python -m tx_diff_viz serve --index data/cdot.sqlite \
  --sequences data/nm-sequence.json --reference GRCh38=data/GRCh38.p14.fna
```

The single RefSeq catalog prepared above enables an exact sequence result only
when a compatible exact sequence for the other transcript is also supplied.

Omit options for data not available locally. Open `http://127.0.0.1:8000/` for
the UI and `/docs` for the FastAPI documentation. The example buttons fill
and compare BRAF isoforms, the BRAF MANE pair, and IDH1 version history. More
examples include VEGFA exon skipping, APOE and CFTR UTR changes, BCL2 and TP53
isoforms, coding versus noncoding TP53, a partially aligned TP53 record, and
single-exon noncoding MAPT. The annotations must be available locally, and
sequence catalogs enable exact sequence results. IGV also needs the selected
assembly's reference FASTA. Endpoints include
`/api/v1/transcripts/{accession}`, `/api/v1/compare`, and
`/api/v1/reference`. Coordinates in JSON are zero-based, half-open; schematic
tooltips and IGV use one-based, inclusive coordinates. Transcript lookup returns
placement keys;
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
`ENST00000646891.2` is not present on GRCh37 in this snapshot. On GRCh38,
versions `.1` and `.2` have matching coding structure, but exact CDS equality
is unknown until the `.1` sequence is supplied.

## Tests

```sh
.venv/bin/python -m unittest discover -s tests -p 'test_*.py'
node --test tests/simple_ui.test.mjs tests/igv_view.test.mjs
```

The default Python tests use synthetic data. To check the BRAF API and library
against the separately prepared, local reference assets:

```sh
TX_DIFF_VIZ_TEST_REAL_INDEX=data/cdot.sqlite \
TX_DIFF_VIZ_TEST_SEQUENCE_CATALOGS=data/ensembl-braf-sequence.json:data/nm-sequence.json:data/mane-refseq-sequence.json \
  .venv/bin/python -m unittest tests.test_real_data tests.test_cdot_provider_real_data
```

The sequence catalog list uses the operating system's path separator (`:` on
macOS/Linux). The optional provider parity test also needs the `hgvs` extra and
builds a temporary region index from a small BRAF subset.
