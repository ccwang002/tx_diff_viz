"""Optional, offline-by-default biocommons provider backed by the cDOT index.

Requires the ``hgvs`` extra. Construct ``SQLiteDataProvider(path, assembly=...)``
for one exact assembly. ``source`` and ``annotation_sha256`` select a source
snapshot; ambiguous records or multiple placements on one contig are rejected.
``build_region_index`` in :mod:`tx_diff_viz.cdot_regions` creates the optional
sidecar explicitly, without modifying the existing index.
"""
from __future__ import annotations

import functools
from pathlib import Path
from threading import RLock

from cdot.hgvs.dataproviders import LocalDataProvider
from hgvs.exceptions import HGVSDataNotAvailableError

from .cdot_store import (
    CdotStore, CdotStoreAmbiguityError, CdotStoreContigError, is_exact_accession,
)
from .reference_fasta import ReferenceFasta
from .sequences import SequenceCatalog


class AmbiguousCdotDataError(HGVSDataNotAvailableError):
    """Multiple source snapshots or placements cannot be selected implicitly."""


def _translate_store_errors(method):
    @functools.wraps(method)
    def wrapped(*args, **kwargs):
        try:
            return method(*args, **kwargs)
        except CdotStoreAmbiguityError as exc:
            raise AmbiguousCdotDataError(str(exc)) from exc
        except CdotStoreContigError as exc:
            raise HGVSDataNotAvailableError(str(exc)) from exc
    return wrapped


class _ExplicitFetcher:
    """Always truthy, so cDOT can never construct its default network fetcher."""

    def __init__(self, fetcher):
        self.fetcher = fetcher

    @property
    def source(self):
        return self.fetcher.source

    def set_data_provider(self, provider):
        setter = getattr(self.fetcher, "set_data_provider", None)
        if setter is not None:
            setter(provider)

    def fetch_seq(self, ac, start_i=None, end_i=None):
        return self.fetcher.fetch_seq(ac, start_i, end_i)


class _OfflineFetcher:
    def __init__(self, catalog: SequenceCatalog | None, reference: ReferenceFasta | None):
        self.catalog = catalog
        self.reference = reference
        self.provider = None
        self.source = ("exact SequenceCatalog" if catalog else "no transcript sequences")
        if reference is not None:
            self.source += f"; reference SHA-256 {reference.sha256}"

    def set_data_provider(self, provider):
        self.provider = provider

    def fetch_seq(self, ac, start_i=None, end_i=None):
        record = self.catalog.lookup(ac) if self.catalog is not None else None
        if record is not None:
            provider = self.provider
            if provider is None:
                raise HGVSDataNotAvailableError("The offline sequence fetcher has no configured provider.")
            candidate = provider.provenance(ac)
            if candidate is None or candidate.source.casefold() != record.source.casefold():
                raise HGVSDataNotAvailableError(f"Sequence source does not match annotation for {ac}")
            sequence = record.sequence
            start = 0 if start_i is None else start_i
            end = len(sequence) if end_i is None else end_i
            if type(start) is not int or type(end) is not int or not 0 <= start <= end <= len(sequence):
                raise ValueError("Invalid sequence interval.")
            return sequence[start:end]
        if self.reference is not None and ac in self.reference.contigs:
            if self.provider is None or ac not in self.provider.assembly_by_contig:
                raise HGVSDataNotAvailableError(
                    f"Contig {ac} is not recognized for the selected assembly"
                )
            start = 0 if start_i is None else start_i
            end = self.reference.contigs[ac] if end_i is None else end_i
            return self.reference.fetch(ac, start, end)
        raise HGVSDataNotAvailableError(f"No explicitly configured exact sequence for {ac}")


class SQLiteDataProvider(LocalDataProvider):
    """cDOT conversion over read-only, per-operation SQLite connections.

    ``assembly`` is GRCh37 or GRCh38. A source family and/or the full source
    file SHA-256 may be specified to resolve source ambiguity. ``seqfetcher``
    must implement cDOT's ``source`` and ``fetch_seq`` interface and preserve
    exact accessions; it is mutually exclusive with ``catalog``/``reference``.
    No fetcher means sequence requests fail offline. Reference contigs must
    have exact accessions recognized for the selected assembly by cDOT's
    assembly map. ``region_index`` is an explicitly built
    sidecar; without it region queries raise an error, never a partial answer.

    ``cache_size`` limits each provider-local HGVS method cache; sequence and
    region results are never cached. The default disables caching.
    """

    TX_EXONS_CACHE_SIZE = 0

    def __init__(self, path: str | Path, *, assembly: str = "GRCh38",
                 source: str | None = None, annotation_sha256: str | None = None,
                 seqfetcher=None, catalog: SequenceCatalog | None = None,
                 reference: ReferenceFasta | None = None,
                 region_index: str | Path | None = None, cache_size: int = 0):
        if type(cache_size) is not int or cache_size < 0:
            raise ValueError("cache_size must be a nonnegative integer.")
        if seqfetcher is not None and (catalog is not None or reference is not None):
            raise ValueError("Use either seqfetcher or catalog/reference, not both.")
        self.store = CdotStore(path, assembly=assembly, source=source,
                               annotation_sha256=annotation_sha256, region_index=region_index)
        self.path = self.store.path
        self.assembly = self.store.assembly
        self.source = self.store.source
        self.annotation_sha256 = self.store.annotation_sha256
        self.region_index = self.store.region_index
        self._tx_exons_lock = RLock()
        for version in self.store.data_versions():
            self._validate_schema_compatibility(version)
        fetcher = _ExplicitFetcher(seqfetcher if seqfetcher is not None else
                                   _OfflineFetcher(catalog, reference))
        super().__init__(assemblies=[assembly], seqfetcher=fetcher)
        # HGVS's Interface installs per-instance caches, which can be unbounded
        # under pytest. Re-wrap only this instance, without global configuration.
        for name in ("data_version", "schema_version", "get_acs_for_protein_seq",
                     "get_gene_info", "get_pro_ac_for_tx_ac", "get_seq",
                     "get_similar_transcripts", "get_tx_exons", "get_tx_for_gene",
                     "get_tx_for_region", "get_tx_identity_info", "get_tx_info",
                     "get_tx_mapping_options"):
            wrapped = getattr(self, name)
            method = getattr(wrapped, "__wrapped__", None)
            if method is None:
                raise RuntimeError(f"Unsupported HGVS cache wrapper for {name}.")
            setattr(self, name, functools.lru_cache(
                maxsize=0 if name in ("get_seq", "get_tx_for_region") else cache_size)(method))

    @_translate_store_errors
    def _get_transcript(self, tx_ac):
        return self.store.transcript(tx_ac)

    @_translate_store_errors
    def provenance(self, tx_ac):
        """Return the selected primary candidate including full source provenance."""
        return self.store.provenance(tx_ac)

    @_translate_store_errors
    def _get_gene(self, gene):
        return self.store.gene(gene)

    @_translate_store_errors
    def _get_transcript_ids_for_gene(self, gene):
        return list(self.store.transcript_ids_for_gene(gene))

    def _get_contig_interval_tree(self, alt_ac):
        raise NotImplementedError("Whole-contig interval trees are not built.")

    @staticmethod
    @_translate_store_errors
    def _get_first_alignment_by_contig(build_data):
        return CdotStore.first_alignments(build_data)

    @_translate_store_errors
    def _get_transcript_coordinates_for_contig(self, transcript, alt_ac):
        return self.store.coordinates(transcript, alt_ac)

    def get_seq(self, ac, start_i=None, end_i=None):
        if not is_exact_accession(ac):
            raise HGVSDataNotAvailableError(f"An exact versioned sequence accession is required: {ac!r}")
        return self.seqfetcher.fetch_seq(ac, start_i, end_i)

    def get_tx_exons(self, tx_ac, alt_ac, alt_aln_method):
        # cDOT mutates its OrderedDict even when its cache size is zero.
        with self._tx_exons_lock:
            return super().get_tx_exons(tx_ac, alt_ac, alt_aln_method)

    def get_tx_ac_tags_for_gene(self, gene, genome_build):
        if genome_build != self.assembly:
            raise ValueError(f"Provider is restricted to {self.assembly}.")
        return super().get_tx_ac_tags_for_gene(gene, genome_build)

    def get_tx_versions(self, accession, genome_build=None):
        return self.store.versions(accession, genome_build)

    @_translate_store_errors
    def get_tx_for_region(self, alt_ac, alt_aln_method, start_i, end_i):
        if alt_aln_method != self.NCBI_ALN_METHOD:
            return []
        return [{"alt_ac": placement.contig, "alt_aln_method": self.NCBI_ALN_METHOD,
                 "alt_strand": 1 if placement.strand == "+" else -1,
                 "start_i": placement.start, "end_i": placement.stop, "tx_ac": placement.accession}
                for placement in self.store.region(alt_ac, start_i, end_i)]
