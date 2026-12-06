import test from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import vm from "node:vm";

const source = await readFile(new URL("../tx_diff_viz/static/igv_view.js", import.meta.url), "utf8");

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
    URLSearchParams,
  };
  vm.runInNewContext(source, context);
  return { view: context.TxDiffIgvView, container, status, calls, removed, requests };
}

function comparison() {
  return { assembly: "GRCh38", structure: { comparable: true, complete: true }, records: {
    left: { accession: "ENST00000646891.2", contig: "NC_000007.14", strand: "-", cds_complete: true, exons: [
      { start: 1000, end: 1010, coding: [{start: 1000, end: 1006}], utr5: [{start:1006,end:1010}], utr3: [] },
      { start: 100, end: 110, coding: [{start:104,end:110}], utr5: [], utr3: [{start:100,end:104}] },
    ] },
    right: { accession: "NM_004333.6", contig: "NC_000007.14", strand: "-", cds_complete: true, exons: [
      { start: 102, end: 112, coding: [{start:104,end:112}], utr5: [], utr3: [{start:102,end:104}] },
      { start: 1000, end: 1010, coding: [{start:1000,end:1007}], utr5: [{start:1007,end:1010}], utr3: [] },
    ] },
  } };
}

test("uses one transcript track, a difference track and only the selected contig", async () => {
  const app = fixture();
  const data = comparison();
  await app.view.render(app.container, app.status, data);
  assert.deepEqual(app.requests, ["/api/v1/igv/reference/GRCh38"]);
  const options = app.calls[0].options;
  assert.equal(options.loadDefaultGenomes, false);
  assert.equal(options.search, false);
  assert.equal(options.reference.fastaURL, "/api/v1/igv/reference/GRCh38/fasta");
  const index = new URL(options.reference.indexURL, "http://localhost");
  assert.equal(index.pathname, "/api/v1/igv/reference/GRCh38/fai");
  assert.deepEqual(index.searchParams.getAll("contig"), ["NC_000007.14"]);
  assert.equal(options.locus, "NC_000007.14:101-1010");
  assert.equal(options.tracks.length, 2);
  assert.equal(options.tracks[0].type, "annotation");
  const [track, differences] = options.tracks;
  assert.equal(track.displayMode, "EXPANDED");
  assert.equal(track.features.length, 2);
  assert.match(track.features[0].name, /A · ENST/);
  assert.match(track.features[1].name, /B · NM_/);
  assert.equal(track.features[0].strand, "-");
  assert.equal(track.features[0].exons[0].start, 100);
  assert.equal(track.features[0].exons[0].cdStart, 104);
  assert.equal(track.features[0].exons[1].start, 1000);
  assert.equal(track.features[0].exons[1].cdEnd, 1006);
  assert.equal(track.features[0].popupData(1001)[1].value, "CDS");
  assert.equal(track.features[0].popupData(1008)[1].value, "5′ UTR");
  assert.equal(track.features[0].popupData(101)[1].value, "3′ UTR");
  assert.equal(track.features[0].popupData(101)[2].value, "NC_000007.14:101-104");
  assert.match(differences.name, /Differences/);
  assert.ok(differences.features.some((f) => f.name === "A · exon bases only" && f.start === 100 && f.end === 102));
  assert.ok(differences.features.some((f) => f.name === "B · CDS only" && f.start === 1006 && f.end === 1007));
  assert.ok(differences.features.some((f) => f.name === "A · 5′ UTR only" && f.start === 1006 && f.end === 1007));
  assert.ok(differences.features.some((f) => f.name === "A · 3′ UTR only" && f.start === 100 && f.end === 102));
  assert.equal(data.records.left.exons[0].start, 1000); // Do not mutate the comparison result.
  assert.match(app.status.textContent, /thick exons are CDS, thin exons are UTR/);
  assert.match(app.status.textContent, /5′ or 3′ label/);
});

test("uses separate IGV loci when transcript contigs differ", async () => {
  const app = fixture();
  const data = comparison();
  data.records.right.contig = "NC_000008.11";
  data.structure.comparable = false;
  await app.view.render(app.container, app.status, data);
  const options = app.calls[0].options;
  assert.deepEqual(Array.from(options.locus), ["NC_000007.14:101-1010", "NC_000008.11:103-1010"]);
  assert.deepEqual(new URL(options.reference.indexURL, "http://localhost").searchParams.getAll("contig"),
                   ["NC_000007.14", "NC_000008.11"]);
  assert.equal(options.tracks[1].features.length, 0);
  assert.match(app.status.textContent, /Differences are unavailable/);
});

test("renders whole UTR exons at half height with strand-specific click labels", async () => {
  const app = fixture();
  const data = comparison();
  data.records.left.strand = data.records.right.strand = "+";
  data.records.left.exons[0] = { start: 1000, end: 1010, coding: [], utr5: [], utr3: [{start:1000,end:1010}] };
  data.records.left.exons[1] = { start: 100, end: 110, coding: [], utr5: [{start:100,end:110}], utr3: [] };
  await app.view.render(app.container, app.status, data);
  const feature = app.calls[0].options.tracks[0].features[0];
  assert.equal(feature.exons[0].utr, true);
  assert.equal(feature.exons[1].utr, true);
  assert.equal(feature.popupData(105)[1].value, "5′ UTR");
  assert.equal(feature.popupData(1005)[1].value, "3′ UTR");
});

test("incomplete or missing classification never claims UTR or CDS differences", async () => {
  const app = fixture();
  const data = comparison();
  const exon = data.records.left.exons[0];
  exon.coding_unknown = true;
  exon.utr_unknown = true;
  data.records.left.cds_complete = false;
  await app.view.render(app.container, app.status, data);
  const [transcripts, differences] = app.calls[0].options.tracks;
  const feature = transcripts.features[0];
  assert.equal(feature.color, "#7b8794");
  assert.equal(feature.popupData(1003)[1].value, "Unclassified exon");
  assert.equal(feature.exons[1].utr, undefined);
  assert.equal(feature.exons[1].cdStart, undefined);
  assert.equal(feature.exons[1].cdEnd, undefined);
  assert.ok(differences.features.some((f) => /exon bases only/.test(f.name)));
  assert.ok(differences.features.every((f) => !/CDS|UTR/.test(f.name)));
  assert.match(app.status.textContent, /unclassified exons/);
  assert.match(app.status.textContent, /CDS and UTR differences are unavailable/);
});

test("incomplete comparison with individually known exons still suppresses CDS and UTR differences", async () => {
  const app = fixture();
  const data = comparison();
  data.structure.complete = false;
  await app.view.render(app.container, app.status, data);
  const differences = app.calls[0].options.tracks[1].features;
  assert.ok(differences.some((f) => /exon bases only/.test(f.name)));
  assert.ok(differences.every((f) => !/CDS|UTR/.test(f.name)));
  assert.match(app.status.textContent, /CDS and UTR differences are unavailable/);
});

test("identical annotations leave an empty difference track", async () => {
  const app = fixture();
  const data = comparison();
  data.records.right = { ...data.records.left, accession: "NM_004333.6" };
  await app.view.render(app.container, app.status, data);
  assert.equal(app.calls[0].options.tracks[1].features.length, 0);
  assert.match(app.status.textContent, /No differences in projected exon, CDS, or UTR bases were found/);
});

test("difference track shows a whole exon without split-boundary markers", async () => {
  const app = fixture();
  const data = comparison();
  data.records.left.exons = [{ start: 100, end: 200, coding: [{start:100,end:200}], utr5: [], utr3: [] }];
  data.records.right.exons = [
    { start: 100, end: 150, coding: [{start:100,end:150}], utr5: [], utr3: [] },
    { start: 150, end: 200, coding: [{start:150,end:200}], utr5: [], utr3: [] },
    { start: 300, end: 320, coding: [{start:300,end:320}], utr5: [], utr3: [] },
  ];
  await app.view.render(app.container, app.status, data);
  const differences = app.calls[0].options.tracks[1].features;
  const whole = differences.find((f) => f.name === "B · whole exon only");
  assert.equal(whole.start, 300);
  assert.equal(whole.end, 320);
  assert.ok(differences.every((feature) => !feature.name.includes("boundary")));
  assert.ok(differences.some((feature) => feature.name === "B · CDS only"));
});

test("a split boundary alone leaves the difference track empty", async () => {
  const app = fixture();
  const data = comparison();
  data.records.left.exons = [{ start: 100, end: 200, coding: [{start:100,end:200}], utr5: [], utr3: [] }];
  data.records.right.exons = [
    { start: 100, end: 150, coding: [{start:100,end:150}], utr5: [], utr3: [] },
    { start: 150, end: 200, coding: [{start:150,end:200}], utr5: [], utr3: [] },
  ];
  await app.view.render(app.container, app.status, data);
  assert.equal(app.calls[0].options.tracks[1].features.length, 0);
  assert.match(app.status.textContent, /No differences in projected exon, CDS, or UTR bases/);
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
