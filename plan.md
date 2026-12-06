# Plan: human transcript CDS comparison

## Goal and scope

Build a local Python API and lightweight web UI where a user enters two
transcript accessions, selects GRCh38 or GRCh37, and sees how their coding
exons differ on a common genomic reference. The principal example is
`ENST00000646891.2` versus `NM_001354609.2`.

The application must verify that the transcripts belong to the same gene
before comparing them. It must distinguish **the annotated genomic CDS
structure** from **the actual CDS nucleotide sequence**; one is not proof of
the other. This is a research tool, not a clinical interpretation system.

Implementation is in progress; the provider-specific status and remaining
validation are recorded below. The superseded `hgvs/` prototype was removed.

## Research findings and decisions

1. **cDOT is the annotation source, not a transcript-sequence archive.** Its
   [0.2.39 release files](https://github.com/SACGF/cdot/blob/main/docs/release_files.md)
   include two all-builds Ensembl and RefSeq files, with GRCh37, GRCh38 and
   T2T-CHM13v2.0 mappings. They provide exons, strand, CDS bounds, and other
   metadata. Use the two files for annotations; T2T is outside the initial UI
   scope.
2. **Historical provenance needs care.** The cDOT release documentation says
   its historical merged files use gene/transcript information from the most
   recent GTF. A versioned ID being present does not establish that its CDS
   annotation matches a particular historical release; Ensembl says
   [linked annotation changes do not increment stable-ID versions](https://www.ensembl.org/info/genome/stable_ids/index.html).
   Show the cDOT snapshot, do not invent an original release, and use a
   release-specific annotation when exact historical annotation is needed.
3. **A genome FASTA alone cannot always establish curated CDS identity.**
   Reference-spliced sequence can differ from a RefSeq transcript; gaps,
   mismatches and unaligned transcript bases cannot necessarily be recovered
   from the genome. The [cDOT schema](https://github.com/SACGF/cdot/blob/main/docs/json_data_format.md)
   records mismatch indicators and alignment gaps, not necessarily the missing
   bases; its [version-safety analysis](https://github.com/SACGF/cdot/blob/main/docs/transcript_version_safety.md)
   also distinguishes alignment drift from sequence identity. Exact
   accession-version transcript sequences and compatible CDS
   annotations are sometimes necessary. Cache those records individually,
   with provenance, rather than requiring another whole-genome-scale download.
   Never label a reference reconstruction as an exact curated sequence without
   independent verification.
4. **Gene and reference identity are explicit.** cDOT can supply HGNC IDs;
   use them when present, or a pinned, auditable
   [HGNC crosswalk](https://www.genenames.org/help/statistics-and-downloads/)
   from source gene IDs. Symbols alone do not prove that two records are the
   same gene. Do not equate reference sequences just by renaming contigs:
   [UCSC describes differences](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/)
   between hg19 and NCBI GRCh37, including mitochondrial sequences. Use a
   matching assembly report and versioned contig accession.
5. **MANE is a useful validation example, not a general equivalence rule.**
   [NCBI describes MANE pairs](https://www.ncbi.nlm.nih.gov/refseq/MANE/)
   as matched in sequence, exon coordinates and coding region on GRCh38; they
   are a subset of transcripts. The [MANE v1.5 summary](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz)
   confirms `ENST00000646891.2`/`NM_004333.6` as the BRAF MANE Select pair.
   Do not assume that relationship for the user's `NM_001354609.2` pair.
6. **Use complementary views.** A local SVG schematic equalizes exon blocks,
   expands their features and shortens introns while preserving shared genomic
   alignment. Label differences by exon, CDS and UTR location, using each
   transcript's strand for 5′ and 3′; do not imply a proportional scale.
   A locally bundled
   [IGV.js](https://igv.org/doc/igvjs/Browser-Creation/) view provides an
   uncompressed genomic scale using a locally configured indexed FASTA. Its
   transcript track shows both records' CDS and annotated UTRs, with a separate
   differences track for base spans. Exon-boundary changes remain in the
   schematic. Its reference contains only the selected contigs. Hosted
   genome and search defaults are disabled.

The cDOT schema documentation linked above is generated from cDOT 0.2.40; check
the actual 0.2.39 files and their versioned schema before relying on any field.
For the requested example, [NCBI's exact `NM_001354609.2` record](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_001354609.2&rettype=gb&retmode=text)
provides a sequence and CDS annotation. An
[Ensembl lookup](https://rest.ensembl.org/lookup/id/ENST00000646891?expand=1)
reported version 2 during this research; it is not a historical archive.
The requested pair's independently sourced CDS sequences differ, as recorded
in the acceptance checks below.

## Existing data

Local cDOT and BRAF assets have been prepared and used for the checks below.
The superseded prototype and its virtual environment have been removed.

## Proposed design

### Shared Python library and FastAPI

- Implement transcript lookup, gene validation, reference access and
  comparison once in a reusable Python library. Its public interface accepts
  explicit configuration and returns typed domain results; scripts call it
  directly without an HTTP server. Keep domain models and exceptions
  independent of FastAPI and HTTP status codes.
- FastAPI is a thin adapter around that same library. Validate and serialize
  requests and responses at the boundary, translate domain errors into
  explicit HTTP errors, and publish OpenAPI documentation. Serve the static UI
  locally through the same app; use Uvicorn to run it.
- Keep reference configuration and resource lifetimes explicit. Ensure
  concurrent requests use safe SQLite connections, and run blocking SQLite
  and FASTA operations without blocking FastAPI's event loop. Neither library
  calls nor server startup download data.
- Expose a documented Python entry point for constructing the service and
  comparing two accessions on a selected build. The same domain result and
  failure semantics must reach scripts and HTTP clients; do not duplicate
  biological comparison logic in routes or JavaScript.

### SQLite-backed cDOT provider

- Add a local biocommons-compatible data provider that reuses cDOT's provider
  base and coordinate/CIGAR conversion rather than implementing a second HGVS
  mapping engine. Its data comes from the disk-backed SQLite index, not
  `JSONDataProvider`'s in-memory copy of both releases.
- Support exact accession versions, source/assembly provenance, gene and
  indexed genomic-region queries, primary and alternate alignments, and
  explicit ambiguity and missing-data errors. Do not silently substitute
  versions. An offline sequence fetcher must be explicit; genomic
  reconstruction is not automatically equivalent to a curated transcript.
- Region search must not build unbounded chromosome-wide in-memory trees.
  Add a persistent, migration-safe overlap index with explicit setup, not an
  automatic rebuild on app startup. Validate the exact interval boundaries
  against the cDOT provider, including strand, gaps and split exons.
  The current SQLite `rtree_i32` sidecar is generated separately with
  `index-regions`; it must be rebuilt after copying or otherwise changing the
  source database, and refuses a source with a SQLite WAL or journal. Synthetic
  sidecar tests pass, but permission to build it against the real cDOT
  database was denied, so real-data region queries are not verified.
- Use SQLite for the interactive workload. DuckDB may be evaluated separately
  for bulk analytics, but adds no demonstrated advantage for the current
  indexed point lookups. No local PostgreSQL server or database is needed or
  planned for this provider. Preserve one Python comparison implementation
  shared by scripts and FastAPI.
- Target 64-bit Raspberry Pi 5 with 4 GiB RAM. Start with one server process,
  bounded SQLite and cDOT caches, and local indexed data. The full all-build
  SQLite import on the Mac was reported at 123.85 seconds and 38.3 MiB peak
  process RSS, with a roughly 4.5 GiB database; those are not Pi measurements.
  Measure import and query memory, disk usage and latency on the Pi before
  claiming support.
- `SQLiteDataProvider` has passed synthetic parity and variant-mapping tests
  against locally cached cDOT 0.2.40 and biocommons HGVS 1.5.7, including
  strand, gaps, alternate placements and region boundaries. An independent
  check of the real 0.2.39 BRAF records passed 44 comparisons, including
  GRCh37/GRCh38 lookups and region queries against a small extracted index.
  This does not validate a region sidecar built over the full database.
- cDOT remains optional. A normal installation of its HGVS dependency failed
  on this Mac because the transitive `psycopg2` build could not find
  `pg_config`; the tests above used already cached packages without installing
  them. The installation path still needs verification. A PostgreSQL server
  is not used, even though HGVS declares a PostgreSQL driver dependency.
- Reference FASTA fetches are restricted to exact contigs in cDOT's selected
  assembly map. The caller is responsible for supplying a matching reference;
  an accession check alone does not independently verify its assembly or bases.
- cDOT contains multiple historical versions of the same BRAF gene. Gene
  information must combine records only when their stable identity and
  HGVS-facing metadata agree, while reporting genuinely conflicting genes or
  metadata as ambiguous.

The comparison service can be used directly from Python:

```python
from tx_diff_vis import open_service

service = open_service("data/cdot.sqlite", sequences="data/sequences.json")
result = service.compare(
    "ENST00000646891.2", "NM_001354609.2", assembly="GRCh38"
)
print(result["sequence"]["status"])
```

### Data and setup

- Pin the two cDOT all-builds files and record their filenames, checksums and
  cDOT data version. A separate setup command streams them into SQLite with
  `ijson`, retaining source family, exact accession.version, build, gene IDs,
  exon alignments, CDS bounds, alternative placements, suppression status,
  warnings and raw provenance. Surface suppressed RefSeq records as such.
  Do not load either complete JSON into memory or parse them at server startup.
- Index by accession, source and assembly. Preserve distinct records and
  placements rather than silently overwriting conflicts; select the primary
  placement by default and surface alternative or ambiguous mappings.
  Build the index separately and replace it atomically only after successful
  import. The initial importer may skip T2T mappings while retaining the
  source-file provenance.
- Configure a matching indexed genome FASTA for each supported build, with its
  checksum, assembly identifier and sequence/alias report. An
  [FASTA index](https://www.htslib.org/doc/faidx.html) enables bounded random
  access. Reference setup is explicit; app startup never downloads data.
  Both builds can display annotation tracks without FASTA; sequence operations
  require the appropriate configured reference or exact transcript records.
- Support an optional local cache of exact accession.version transcript
  sequences **and compatible CDS annotations** obtained from a pinned source.
  RefSeq records may be retrieved by exact accession.version via NCBI; historical
  Ensembl records require a verified matching release/archive. The
  [Ensembl archive endpoint](https://rest.ensembl.org/documentation/info/archive_id_get)
  documents the latest version, not arbitrary historical sequence retrieval.
  Never strip a version and substitute a current sequence.
- Record checksums, source and retrieval/release information for sequences,
  the cDOT snapshot and the genome/assembly report. A pinned small HGNC
  crosswalk can supplement missing IDs; unresolved, conflicting, or withdrawn
  mappings remain explicit. No network request is made automatically for user
  inputs.

### Validation and comparison

1. Resolve exact accessions on the requested build. Return an explicit
   not-found or ambiguity result, with candidates, rather than guessing a
   version or placement. An unversioned query may list candidates but must
   not silently select a version.
2. Compare stable gene identities, including source namespace and crosswalk
   provenance. Confirm the same gene only when the mapping is unambiguous;
   distinguish different genes from unresolved identity. Matching gene symbols
   alone is insufficient. Reject a comparison in both cases with a useful
explanation.
3. Compare genomic features only when both records have compatible assembly,
   versioned contig and strand. Verify any contig aliases against the configured
   assembly report. If a placement or reference is incompatible or ambiguous,
   explain why there is no shared axis; do not compare raw coordinates across
   assemblies.
4. Normalize coordinates once: genomic exon intervals and transcript-level
   `start_codon`/`stop_codon` are 0-based half-open; exon `cds_start`/`cds_end`
   are **1-based inclusive positions along the entire transcript**, not just
   its CDS. Follow transcript order on the minus strand. The
   [cDOT exon documentation](https://github.com/SACGF/cdot/blob/main/docs/coordinates_and_exons.md)
   also describes gaps and holes between alignments: never derive transcript
   offsets just by adding exon lengths.
5. Return two complementary results:
   - **Structure:** exon and CDS intervals, common and transcript-specific
     coding spans, exon boundaries and splice junctions. Equal unions of
     genomic CDS bases do not by themselves establish equal splice structure.
     For gapped/unaligned regions, project only supported portions and label the
     rest unavailable.
   - **Sequence:** equal, different, or unknown for exact CDS sequences, with
     source and annotation provenance. A separate reference-reconstructed
     result may be displayed as such, never as exact curated equality.
     Extract CDS using the selected annotation's documented bounds and
     stop-codon convention. Missing sequence, incompatible CDS annotation,
     partial coding regions and unsupported gaps produce an explicit reason,
     not a guessed equality. If exact sequences are available, report
     nucleotide differences; do not call display alignments normalized variants.

Provide a reusable high-level summary in the Python comparison result and UI:
whether CDS exon definitions, 5′ UTR definitions and 3′ UTR definitions match,
plus separate transcript and CDS sequence-matching percentages for each
record when available. Exact accession-version sequences use their source CDS
bounds even when the cDOT UTR annotation is incomplete, with a warning for
conflicting or partial annotation. When exact sequences are unavailable, an
explicitly configured reference may supply a separately labeled estimate from
the reconstructable aligned portions; its denominator is the reconstructed
portion, not the full transcript. Report reference provenance and excluded or
unverified sequence, and reject unsupported gaps or missing bases. Define the
denominators and the sequence alignment method explicitly. Incomplete or
incompatible annotation and unavailable or unsafe-to-align exact sequences must
produce an unknown result with a reason; no sequence equality may be inferred
from genomic structure alone.

The high-level summary uses a bounded global transcript alignment for matching
percentages; this is not a full-transcript variant display. Do not add protein
translation, MANE tagging, HGVS normalization, or c./p./g. navigation to the
first milestone.

### API and UI

Define a small documented FastAPI JSON contract, preserving compatible
existing routes where reasonable:

- transcript lookup for an accession and build, including ambiguity candidates;
- comparison of two selected records on one build, returning gene identity,
  provenance, structure, sequence status and warnings independently;
- a bounded reference-sequence window for the browser when a matching FASTA is
  configured.

Use structured errors for invalid IDs, unknown exact versions, ambiguous
records, different/unresolved genes and missing reference data. Do not return a
successful-looking empty comparison. Internally use 0-based half-open ranges;
show 1-based inclusive coordinates in schematic tooltips and the IGV ruler,
converting only at their boundaries.

The page has two accession fields, a build selector, selectable example pairs,
a compare button, a
same-gene/provenance summary, two closely stacked strand-aware exon/CDS tracks
on the same genomic axis, a difference legend and a compact sequence-status
panel. A joint interval table splits exons at CDS, UTR and exon boundaries,
aligns the two transcripts by genomic segment, and labels matching, different,
one-sided and unknown annotations. Incompatible axes are listed independently.
Highlight common and unique coding spans; make UTRs distinct. At close zoom,
show reference bases if configured. Clearly identify unavailable sequence or
incompatible placements instead of drawing a misleading shared view. Render
labels as text, serve local assets, and bind to loopback by default.

## Implementation and delegation

Complete the interface and data semantics before parallel implementation:

1. **Data feasibility and contract.** Validate the actual 0.2.39 files, BRAF
   IDs, schema and gene-ID coverage. Verify the requested BRAF pair and a MANE
   control against exact source records and a pinned GRCh38 reference; document
   any missing historical data. Define the shared Python interface, normalized
   domain records and API result shapes before parallel implementation. Do not
   rely solely on findings copied from the old plan.
2. **Index and reference access.** Implement the streaming SQLite importer,
   gene mapping and indexed FASTA access. Independently validate input
   checksums, duplicate handling, build selection and bounded memory. Target
   peak RSS below 512 MiB when importing the real files on the previously
   described 4-GiB machine; measure and report the actual result.
3. **Comparison library and REST.** Implement same-gene enforcement, structure
   comparison, exact versus reconstructed sequence states, and domain errors
   in the shared Python library. Add FastAPI routes that invoke that library
   and translate its errors. Reuse existing code after verifying its
   assumptions.
4. **UI.** Against the agreed API contract, implement the compact local genomic
   view, difference highlights and accessibility/error states. This can run in
   parallel with step 3 after step 1; integrate only after both are tested.
5. **Validate and simplify.** Exercise real BRAF records and both builds,
   then remove ferro-specific adapters, superseded GENCODE import paths,
   redundant catalogs and dependencies only when their replacements are proven.
   Do not delete the user's reference files or unrelated data. Update setup
   and limitations documentation.

Delegate the independent index/reference, comparison/API and UI work to
separate agents once the shared contract and prerequisites are agreed. Keep
integration, acceptance and final cleanup coordinated; avoid overlapping edits.

## Acceptance checks

- The supplied `ENST00000646891.2`/`NM_001354609.2` pair is resolved on
  GRCh38 and its exon/CDS differences are displayed. With verified exact
  sequences and compatible CDS annotations, report actual CDS equality or
  inequality and show the differing bases. If inputs are unavailable, report
  precisely what is missing; that is not evidence that the exact comparison
  succeeded.
- Check the reported BRAF MANE pair as a positive cross-source control and
  `.1` versus `.2` as a version-history case, using pinned input data. Repeat
  on GRCh37 with its own configured reference; do not assume all versions map
  on every build.
- A local GRCh38 check now resolves the supplied BRAF pair and reports
  different exact CDS sequences, plus distinct coding spans at
  `NC_000007.14:140734597-140734616` and
  `NC_000007.14:140726494-140726516` (1-based inclusive). The MANE control
  has equal CDS and coding structure. `ENST00000646891.2` has no GRCh37
  alignment in the loaded cDOT snapshot; return not-found for that build.
  The `.1`/`.2` annotations have equal coding structure in GRCh38, but their
  exact CDS sequence comparison remains unknown until `.1` sequence is loaded.
- The high-level summary reports different CDS exon definitions, matching
  5′ UTR and different 3′ UTR for the requested GRCh38 pair. The specified
  global sequence alignment has 5,554 identical bases, giving 85.99% and
  57.33% for the full Ensembl and RefSeq transcript sequences respectively.
  The MANE control reports matching CDS and UTR definitions and 100% sequence
  matching for both transcripts.
- Focused tests cover exact versions, ambiguous IDs and placements, distinct
  and unresolved genes, both strands, exon junctions, CDS boundaries and stop
  convention, gapped/unaligned exons, mismatches, missing FASTA or sequence,
  and provenance. Include cases where the same CDS sequence has different
  structure and vice versa.
- Integration tests exercise import, API and browser against small checked-in
  synthetic fixtures. For the same inputs, verify direct Python calls and
  FastAPI responses agree on results and failure reasons; test concurrent
  requests against the configured index. A separate opt-in real-data test uses
  pinned cDOT/FASTA inputs and measures peak memory; it must not download data
  during tests. Verify the browser renders the expected features and clearly
  labels partial results. Document Python usage, API and server commands,
  data licensing/provenance and known limits.
- The IDH1 Ensembl history example `ENST00000345146.7`/`.6` resolves on GRCh38
  to the minus strand of `NC_000002.12` in the local cDOT snapshot. Their
  coding structure matches and both annotated UTR definitions differ. Exact
  transcript sequences are not configured locally for either version, so the
  annotation comparison is labeled as having unverified transcript ends. With
  the local GRCh38 reference, the reference-spliced annotated portions match
  100% and 97.31%, and the annotated CDSs match 100% on both sides. These are
  estimates rather than verified full-transcript or curated-sequence matches.
- Additional local examples exercise VEGFA exon skipping, APOE 5′ and 3′ UTR
  changes, BCL2 isoforms on GRCh37, a partially aligned TP53 record, TP53
  coding/noncoding and alternative isoforms, single-exon noncoding MAPT, and
  cross-source CFTR UTR differences on GRCh38.
  Exact sequence results remain unknown unless the relevant sequence catalogs
  are configured; GRCh37 IGV additionally needs its own reference FASTA.
- The Python suite passes with the local real-data checks enabled. The UI
  regression suite now checks incomplete coding projections, displayed
  sequence differences, compressed axes and the local IGV integration.

## Remaining work after implementation review

- Verify the full-database region sidecar and measure import, query latency,
  storage and memory on a Raspberry Pi 5. Previous sidecar validation used
  synthetic data and a small extracted index; the full build was denied by
  automatic approval review.
- Verify a clean installation of the optional cDOT/HGVS extra. The earlier Mac
  install failed while building its PostgreSQL driver dependency; a local
  PostgreSQL server is not required. Full provider parity, including
  RefSeqGene/LRG mappings, also remains unverified.
- Add configured assembly-report provenance and validation for references.
  The present application requires exact versioned contigs and hashes FASTA
  files, but relies on the user to choose the correct assembly. It does not
  infer contig aliases. HGNC crosswalk usage and file checksums are now included
  in lookup and comparison results when consulted.
- Extend the opt-in real-data validation to measure resource usage and check
  an independently sourced assembly report. Browser rendering was not visually
  inspected in this environment because local browser access was unavailable.
