import test from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import vm from "node:vm";

const source = await readFile(new URL("../tx_diff_vis/static/igv_view.js", import.meta.url), "utf8");

function fixture({ response, createBrowser } = {}) {
  const calls = [];
  const removed = [];
  const requests = [];
  const container = { children: [], replaceChildren(...children) { this.children = children; } };
  const status = { textContent: "" };
  const igv = {
    createBrowser: createBrowser || (async (host, options) => {
      calls.push({ host, options });
      return { host, options };
    }),
    removeBrowser: (browser) => removed.push(browser),
  };
  const context = {
    igv,
    document: { createElement: () => ({}) },
    fetch: async (url) => {
      requests.push(url);
      return response || { ok: true, json: async () => ({
        fasta_url: "/api/v1/igv/reference/GRCh38/fasta",
        index_url: "/api/v1/igv/reference/GRCh38/fai",
      }) };
    },
    encodeURIComponent,
  };
  vm.runInNewContext(source, context);
  return { view: context.TxDiffIgvView, container, status, calls, removed, requests };
}

function comparison() {
  return { assembly: "GRCh38", records: {
    left: { accession: "ENST00000646891.2", contig: "NC_000007.14", strand: "-", exons: [
      { start: 1000, end: 1010, coding_unknown: true }, { start: 100, end: 110 },
    ] },
    right: { accession: "NM_004333.6", contig: "NC_000007.14", strand: "+", exons: [
      { start: 102, end: 112 }, { start: 900, end: 910 },
    ] },
  } };
}

test("uses an offline IGV reference and two aligned local exon features", async () => {
  const app = fixture();
  const data = comparison();
  await app.view.render(app.container, app.status, data);
  assert.deepEqual(app.requests, ["/api/v1/igv/reference/GRCh38"]);
  const options = app.calls[0].options;
  assert.equal(options.loadDefaultGenomes, false);
  assert.equal(options.search, false);
  assert.equal(options.reference.fastaURL, "/api/v1/igv/reference/GRCh38/fasta");
  assert.equal(options.reference.indexURL, "/api/v1/igv/reference/GRCh38/fai");
  assert.equal(options.locus, "NC_000007.14:101-1010");
  assert.equal(options.tracks.length, 2);
  assert.equal(options.tracks[0].type, "annotation");
  assert.equal(options.tracks[0].features[0].strand, "-");
  assert.equal(options.tracks[0].features[0].exons[0].start, 100);
  assert.equal(options.tracks[0].features[0].exons[1].start, 1000);
  assert.equal(data.records.left.exons[0].start, 1000); // Do not mutate the comparison result.
  assert.match(options.tracks[0].name, /exons/);
  assert.match(app.status.textContent, /uncompressed genomic scale/);
});

test("uses separate IGV loci when transcript contigs differ", async () => {
  const app = fixture();
  const data = comparison();
  data.records.right.contig = "NC_000008.11";
  await app.view.render(app.container, app.status, data);
  assert.deepEqual(Array.from(app.calls[0].options.locus), ["NC_000007.14:101-1010", "NC_000008.11:103-910"]);
});

test("reports missing reference, malformed records and remote reference URLs", async () => {
  const missing = fixture({ response: { ok: false } });
  await missing.view.render(missing.container, missing.status, comparison());
  assert.match(missing.status.textContent, /No indexed reference FASTA/);
  assert.equal(missing.calls.length, 0);

  const remote = fixture({ response: { ok: true, json: async () => ({
    fasta_url: "https://example.com/genome.fa", index_url: "/index.fai",
  }) } });
  await remote.view.render(remote.container, remote.status, comparison());
  assert.match(remote.status.textContent, /reference is unavailable/);
  assert.equal(remote.calls.length, 0);

  const bad = fixture();
  const data = comparison();
  data.records.left.exons = [{ start: 100, end: 200 }, { start: 150, end: 250 }];
  await bad.view.render(bad.container, bad.status, data);
  assert.match(bad.status.textContent, /Overlapping exons/);
  assert.equal(bad.requests.length, 0);
});

test("clear disposes the browser and cancels late browser initialization", async () => {
  let resolveBrowser;
  const pending = fixture({ createBrowser: () => new Promise((resolve) => { resolveBrowser = resolve; }) });
  const render = pending.view.render(pending.container, pending.status, comparison());
  while (!resolveBrowser) await Promise.resolve();
  pending.view.clear(pending.container, pending.status);
  const browser = { id: 1 };
  resolveBrowser(browser);
  await render;
  assert.deepEqual(pending.removed, [browser]);
  assert.equal(pending.container.children.length, 0);
  assert.equal(pending.status.textContent, "");

  const finished = fixture();
  await finished.view.render(finished.container, finished.status, comparison());
  finished.view.clear(finished.container, finished.status);
  assert.equal(finished.removed.length, 1);
  assert.equal(finished.container.children.length, 0);
});
