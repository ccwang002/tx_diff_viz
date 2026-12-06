/* Offline IGV.js view of the two selected cDOT transcript alignments. */
(() => {
  "use strict";

  const states = new WeakMap();
  const MAX_EXONS = 5000;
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

  function transcript(record) {
    if (!record || typeof record.accession !== "string" || !IDENTIFIER.test(record.accession) ||
        typeof record.contig !== "string" || !IDENTIFIER.test(record.contig) ||
        !["+", "-"].includes(record.strand) || !Array.isArray(record.exons) ||
        !record.exons.length || record.exons.length > MAX_EXONS) {
      throw new Error("Transcript coordinates are unavailable for IGV.");
    }
    const exons = record.exons.map((exon) => {
      if (!exon || !Number.isSafeInteger(exon.start) || !Number.isSafeInteger(exon.end) ||
          exon.start < 0 || exon.start >= exon.end) {
        throw new Error("Transcript coordinates are unavailable for IGV.");
      }
      return { start: exon.start, end: exon.end };
    }).sort((a, b) => a.start - b.start || a.end - b.end);
    if (exons.some((exon, i) => i && exon.start < exons[i - 1].end)) {
      throw new Error("Overlapping exons cannot be represented as an IGV transcript track.");
    }
    return { chr: record.contig, start: exons[0].start, end: exons[exons.length - 1].end,
      name: record.accession, strand: record.strand, exons };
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
      const left = transcript(data.records.left);
      const right = transcript(data.records.right);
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
      if (left.chr === right.chr) {
        loci = locus({ chr: left.chr, start: Math.min(left.start, right.start),
          end: Math.max(left.end, right.end) });
      } else {
        loci = [locus(left), locus(right)];
      }
      const host = document.createElement("div");
      container.replaceChildren(host);
      const browser = await library.createBrowser(host, {
        loadDefaultGenomes: false,
        search: false,
        showGenomeWidget: false,
        showIdeogram: false,
        reference: { id: data.assembly, fastaURL: reference.fasta_url, indexURL: reference.index_url },
        locus: loci,
        tracks: [
          { type: "annotation", name: `A · ${left.name} (exons)`, features: [left], color: "#246da0" },
          { type: "annotation", name: `B · ${right.name} (exons)`, features: [right], color: "#b74d35" },
        ],
      });
      if (generation !== state.generation) {
        dispose(library, browser);
        return;
      }
      state.browser = browser;
      state.library = library;
      status.textContent = "IGV shows the two exon alignments on an uncompressed genomic scale; CDS classification is shown in the schematic above.";
    } catch (error) {
      if (generation !== state.generation) return;
      container.replaceChildren();
      status.textContent = error && error.message ? error.message : "Could not open the local IGV.js browser.";
    }
  }

  globalThis.TxDiffIgvView = { render, clear };
})();
