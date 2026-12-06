/* Offline IGV.js view of the two selected cDOT transcript alignments. */
(() => {
  "use strict";

  const states = new WeakMap();
  const MAX_EXONS = 400;
  const MAX_DIFFERENCES = 2000;
  const IDENTIFIER = /^[A-Za-z0-9_.-]+$/;

  function stateFor(container) {
    let state = states.get(container);
    if (!state) {
      state = { generation: 0, browser: null, library: null };
      states.set(container, state);
    }
    return state;
  }

  function dispose(library, browser) {
    if (browser && library && typeof library.removeBrowser === "function") {
      library.removeBrowser(browser);
    }
  }

  function clear(container, status) {
    if (!container || !status) return;
    const state = stateFor(container);
    state.generation += 1;
    const oldBrowser = state.browser;
    state.browser = null;
    dispose(state.library, oldBrowser);
    state.library = null;
    container.replaceChildren();
    status.textContent = "";
  }

  function merge(spans) {
    const result = [];
    for (const span of spans.slice().sort((a, b) => a.start - b.start || a.end - b.end)) {
      const last = result[result.length - 1];
      if (last && span.start <= last.end) last.end = Math.max(last.end, span.end);
      else result.push({ start: span.start, end: span.end });
    }
    return result;
  }

  function subtract(span, others) {
    let cursor = span.start;
    const parts = [];
    for (const other of others) {
      if (other.end <= cursor) continue;
      if (other.start >= span.end) break;
      if (cursor < other.start) parts.push({ start: cursor, end: Math.min(span.end, other.start) });
      cursor = Math.max(cursor, other.end);
      if (cursor >= span.end) break;
    }
    if (cursor < span.end) parts.push({ start: cursor, end: span.end });
    return parts;
  }

  function exonAnnotation(exon) {
    const drawn = { start: exon.start, end: exon.end };
    const parts = [];
    for (const [key, label] of [["coding", "CDS"], ["utr5", "5′ UTR"], ["utr3", "3′ UTR"]]) {
      if (!Array.isArray(exon[key])) return { drawn, parts: [], known: false };
      for (const span of exon[key]) {
        if (!span || !Number.isSafeInteger(span.start) || !Number.isSafeInteger(span.end) ||
            span.start < exon.start || span.end > exon.end || span.start >= span.end) {
          return { drawn, parts: [], known: false };
        }
        parts.push({ start: span.start, end: span.end, label });
      }
    }
    if (exon.coding_unknown || exon.utr_unknown) return { drawn, parts: [], known: false };
    parts.sort((a, b) => a.start - b.start || a.end - b.end);
    let cursor = exon.start;
    for (const part of parts) {
      if (part.start !== cursor) return { drawn, parts: [], known: false };
      cursor = part.end;
    }
    const coding = merge(parts.filter((part) => part.label === "CDS"));
    if (cursor !== exon.end || coding.length > 1) return { drawn, parts: [], known: false };
    if (!coding.length) drawn.utr = true;
    else {
      // IGV draws the flanking untranslated parts at half height. Only set
      // interior boundaries: IGV treats coordinate zero as false.
      if (coding[0].start > exon.start) drawn.cdStart = coding[0].start;
      if (coding[0].end < exon.end) drawn.cdEnd = coding[0].end;
    }
    return { drawn, parts, known: true };
  }

  function transcript(record, side) {
    if (!record || typeof record.accession !== "string" || !IDENTIFIER.test(record.accession) ||
        typeof record.contig !== "string" || !IDENTIFIER.test(record.contig) ||
        !["+", "-"].includes(record.strand) || !Array.isArray(record.exons) ||
        !record.exons.length || record.exons.length > MAX_EXONS) {
      throw new Error("Transcript coordinates are unavailable for IGV.");
    }
    const annotations = record.exons.map((exon) => {
      if (!exon || !Number.isSafeInteger(exon.start) || !Number.isSafeInteger(exon.end) ||
          exon.start < 0 || exon.start >= exon.end) {
        throw new Error("Transcript coordinates are unavailable for IGV.");
      }
      return exonAnnotation(exon);
    }).sort((a, b) => a.drawn.start - b.drawn.start || a.drawn.end - b.drawn.end);
    const exons = annotations.map((annotation) => annotation.drawn);
    if (exons.some((exon, i) => i && exon.start < exons[i - 1].end)) {
      throw new Error("Overlapping exons cannot be represented as an IGV transcript track.");
    }
    const uncertain = annotations.some((annotation) => !annotation.known);
    const feature = { chr: record.contig, start: exons[0].start, end: exons[exons.length - 1].end,
      name: `${side} · ${record.accession}`, strand: record.strand, exons,
      color: uncertain ? "#7b8794" : side === "A" ? "#246da0" : "#b74d35",
      popupData(genomicLocation) {
        const position = Math.floor(genomicLocation);
        const exonIndex = exons.findIndex((exon) => exon.start <= position && position < exon.end);
        let region = "Intron";
        let regionCoordinates = null;
        if (exonIndex >= 0) {
          const annotation = annotations[exonIndex];
          const part = annotation.known && annotation.parts.find((item) => item.start <= position && position < item.end);
          region = part ? part.label : "Unclassified exon";
          const range = part || annotation.drawn;
          regionCoordinates = `${record.contig}:${range.start + 1}-${range.end}`;
        }
        const info = [{ name: "Transcript", value: `${side} · ${record.accession}` },
                      { name: "Region", value: region }];
        if (regionCoordinates) info.push({ name: "Region coordinates", value: regionCoordinates });
        return info;
      },
    };
    return { feature, annotations, uncertain, complete: record.cds_complete === true };
  }

  function differenceFeatures(left, right, codingComplete) {
    const features = [];
    let limited = false;
    const tracks = [left, right];
    const add = (span, track, label, extra = {}) => {
      if (features.length >= MAX_DIFFERENCES) { limited = true; return; }
      features.push({ chr: track.feature.chr, start: span.start, end: span.end,
        name: `${track === left ? "A" : "B"} · ${label}`,
        color: track === left ? "#a23c32" : "#6740a2", ...extra });
    };
    const codingComparable = codingComplete && tracks.every((track) => track.complete && !track.uncertain);
    for (const track of tracks) {
      const other = track === left ? right : left;
      const otherExons = merge(other.feature.exons);
      for (const exon of track.feature.exons) {
        for (const span of subtract(exon, otherExons)) {
          const entire = span.start === exon.start && span.end === exon.end;
          add(span, track, entire ? "whole exon only" : "exon bases only");
        }
      }
      const otherBoundaries = new Set(other.feature.exons.flatMap((exon) => [exon.start, exon.end]));
      const ownBoundaries = new Set(track.feature.exons.flatMap((exon) => [exon.start, exon.end]));
      for (const boundary of ownBoundaries) {
        if (otherBoundaries.has(boundary) || !other.feature.exons.some((e) => e.start < boundary && boundary < e.end)) continue;
        add({ start: boundary, end: boundary + 1 }, track, "exon boundary", {
          popupData: () => [{ name: "Difference", value: `${track === left ? "A" : "B"} exon boundary` },
                            { name: "Boundary", value: `Between bases ${boundary} and ${boundary + 1}` }],
        });
      }
      if (codingComparable) {
        for (const label of ["CDS", "5′ UTR", "3′ UTR"]) {
          const own = track.annotations.flatMap((annotation) => annotation.parts.filter((part) => part.label === label));
          const others = merge(other.annotations.flatMap((annotation) => annotation.parts.filter((part) => part.label === label)));
          for (const part of own) for (const span of subtract(part, others)) add(span, track, `${label} only`);
        }
      }
    }
    return { features, codingComparable, limited };
  }

  function locus(feature) {
    return `${feature.chr}:${feature.start + 1}-${feature.end}`;
  }

  function localPath(value) {
    // Do not let a reference descriptor silently introduce a remote genome.
    return typeof value === "string" && value.startsWith("/") && !value.startsWith("//") &&
      !value.includes("\\") && !/[\u0000-\u001f]/.test(value);
  }

  async function render(container, status, data) {
    if (!container || !status) return;
    clear(container, status);
    const state = stateFor(container);
    const generation = state.generation;
    const library = globalThis.igv;
    if (!library || typeof library.createBrowser !== "function") {
      status.textContent = "IGV.js is unavailable. Check the local installation.";
      return;
    }
    try {
      if (!data || !["GRCh37", "GRCh38"].includes(data.assembly) || !data.records) {
        throw new Error("Transcript coordinates are unavailable for IGV.");
      }
      const left = transcript(data.records.left, "A");
      const right = transcript(data.records.right, "B");
      status.textContent = "Loading the local IGV.js genome browser…";
      const response = await fetch(`/api/v1/igv/reference/${encodeURIComponent(data.assembly)}`);
      if (generation !== state.generation) return;
      if (!response.ok) throw new Error(`No indexed reference FASTA is configured for ${data.assembly}.`);
      const reference = await response.json();
      if (generation !== state.generation) return;
      if (!reference || !localPath(reference.fasta_url) || !localPath(reference.index_url)) {
        throw new Error("The configured IGV reference is unavailable.");
      }
      let loci;
      if (left.feature.chr === right.feature.chr) {
        loci = locus({ chr: left.feature.chr, start: Math.min(left.feature.start, right.feature.start),
          end: Math.max(left.feature.end, right.feature.end) });
      } else {
        loci = [locus(left.feature), locus(right.feature)];
      }
      const query = new URLSearchParams();
      for (const contig of new Set([left.feature.chr, right.feature.chr])) query.append("contig", contig);
      const indexURL = `${reference.index_url}${reference.index_url.includes("?") ? "&" : "?"}${query}`;
      const comparable = data.structure && data.structure.comparable === true &&
        left.feature.chr === right.feature.chr && left.feature.strand === right.feature.strand;
      const differences = comparable ? differenceFeatures(left, right, data.structure.complete === true)
        : { features: [], codingComparable: false };
      const host = document.createElement("div");
      container.replaceChildren(host);
      const browser = await library.createBrowser(host, {
        loadDefaultGenomes: false,
        search: false,
        showGenomeWidget: false,
        showIdeogram: false,
        reference: { id: data.assembly, fastaURL: reference.fasta_url, indexURL },
        locus: loci,
        tracks: [
          { type: "annotation", name: "Transcripts A and B", displayMode: "EXPANDED",
            features: [left.feature, right.feature] },
          { type: "annotation", name: "Differences", displayMode: "EXPANDED", features: differences.features },
        ],
      });
      if (generation !== state.generation) {
        dispose(library, browser);
        return;
      }
      state.browser = browser;
      state.library = library;
      const explanation = "IGV shows genomic coordinates: thick exons are CDS, thin exons are UTR; click an exon for its 5′ or 3′ label. " +
        "Differences in projected annotations are red for A and purple for B; click a feature for details. Unmapped transcript bases are not shown.";
      const warning = (left.uncertain || right.uncertain)
        ? " Gray transcripts contain unclassified exons; their thick boxes do not establish CDS." : "";
      const differenceWarning = !comparable ? " Differences are unavailable for incompatible contigs or strands."
        : !differences.codingComparable ? " CDS and UTR differences are unavailable where projections are incomplete." : "";
      const limitWarning = differences.limited ? " Some difference features were omitted because the display limit was reached." : "";
      const noDifferences = comparable && differences.codingComparable && !differences.features.length
        ? " No projected exon, CDS, or UTR differences were found." : "";
      status.textContent = explanation + warning + differenceWarning + limitWarning + noDifferences;
    } catch (error) {
      if (generation !== state.generation) return;
      container.replaceChildren();
      status.textContent = error && error.message ? error.message : "Could not open the local IGV.js browser.";
    }
  }

  globalThis.TxDiffIgvView = { render, clear };
})();
