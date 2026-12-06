import test from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import vm from "node:vm";

const source = await readFile(new URL("../tx_diff_vis/static/simple.js", import.meta.url), "utf8");

class Element {
  constructor(tag = "div") {
    this.tagName = tag;
    this.children = [];
    this.attributes = {};
    this.listeners = {};
    this.className = "";
    this.value = "";
    this.hidden = false;
    this.disabled = false;
    this._text = "";
  }
  set textContent(value) { this._text = String(value ?? ""); this.children = []; }
  get textContent() { return this._text + this.children.map((child) => child.textContent).join(""); }
  append(...children) { this.children.push(...children); }
  replaceChildren(...children) { this._text = ""; this.children = children; }
  setAttribute(name, value) { this.attributes[name] = String(value); }
  addEventListener(name, callback) { this.listeners[name] = callback; }
}

function find(node, predicate) {
  return [...(predicate(node) ? [node] : []), ...node.children.flatMap((child) => find(child, predicate))];
}
const byClass = (node, name) => find(node, (child) =>
  (child.className || child.attributes.class || "").split(" ").includes(name));
const tag = (node, name) => find(node, (child) => child.tagName === name);
const action = (node, name) => find(node, (child) => child.attributes["data-action"] === name)[0];

function fixture(fetch, igv = undefined) {
  const ids = new Map();
  const document = {
    getElementById(id) {
      if (!ids.has(id)) ids.set(id, new Element());
      return ids.get(id);
    },
    createElement: (name) => new Element(name),
    createElementNS: (_namespace, name) => new Element(name),
  };
  document.getElementById("left").value = "TX+A.1";
  document.getElementById("right").value = "TX&B.2";
  document.getElementById("assembly").value = "GRCh38";
  vm.runInNewContext(source, { document, fetch, URLSearchParams, AbortController, console,
                               TxDiffIgvView: igv });
  return {
    document,
    submit() { return document.getElementById("compare-form").listeners.submit({ preventDefault() {} }); },
    get result() { return document.getElementById("result"); },
    get summary() { return document.getElementById("summary"); },
    get tracks() { return document.getElementById("tracks"); },
    get error() { return document.getElementById("error"); },
  };
}

function comparison(overrides = {}) {
  return {
    status: "ok", assembly: "GRCh38",
    gene: { id: "HGNC:1097", symbol: "BRAF" },
    records: {
      left: {
        accession: "TX+A.1", source: "Ensembl", source_release: "112", contig: "7", strand: "+",
        exons: [
          { start: 100, end: 110, coding: [{ start: 102, end: 109 }] },
          { start: 200, end: 210, coding: [{ start: 200, end: 205 }] },
        ], warnings: ["Left warning"],
      },
      right: {
        accession: "TX&B.2", source: "RefSeq", source_release: "1", contig: "7", strand: "-",
        exons: [{ start: 105, end: 120, coding: [{ start: 105, end: 115 }] },
          { start: 200, end: 220, coding: [{ start: 200, end: 205 }] }], warnings: [],
      },
    },
    structure: {
      comparable: true, reason: "same assembly and contig", complete: true,
      common: [{ start: 105, end: 109 }, { start: 200, end: 205 }],
      left_only: [{ start: 102, end: 105 }], right_only: [{ start: 109, end: 115 }],
    },
    sequence: { status: "unknown", reason: "No exact sequences loaded." },
    ...overrides,
  };
}
const response = (body, status = 200) => ({ ok: status >= 200 && status < 300, status, json: async () => body });

test("fetches encoded exact versions and renders two aligned tracks with CDS and 1-based coordinates", async () => {
  const requests = [];
  const app = fixture(async (url) => { requests.push(url); return response(comparison()); });
  await app.submit();
  const url = new URL(requests[0], "http://localhost");
  assert.equal(url.pathname, "/api/v1/compare");
  assert.equal(url.searchParams.get("left"), "TX+A.1");
  assert.equal(url.searchParams.get("right"), "TX&B.2");
  assert.equal(url.searchParams.get("assembly"), "GRCh38");
  assert.equal(app.result.hidden, false);
  assert.match(app.summary.textContent, /Exact sequence: unknown.*No exact sequences/);
  assert.match(app.tracks.textContent, /Left warning/);
  assert.match(app.tracks.textContent, /Strand: \+/);
  assert.match(app.tracks.textContent, /Strand: −/);
  assert.match(app.tracks.textContent, /Exon 1: 101–110; CDS 103–109/);
  assert.equal(tag(app.tracks, "svg").length, 2);
  assert.equal(byClass(app.tracks, "axis-group").length, 1);
  assert.equal(byClass(app.tracks, "cds-common").length, 4);
  assert.equal(byClass(app.tracks, "cds-left").length, 1);
  assert.equal(byClass(app.tracks, "cds-right").length, 1);
  assert.equal(byClass(app.tracks, "exon-edge").length, 8);
  const trackTexts = tag(tag(app.tracks, "svg")[0], "text").map((node) => node.textContent);
  assert.equal(trackTexts[0], "101");
  assert.equal(trackTexts.at(-1), "220");
  const exon = byClass(app.tracks, "exon-utr")[0];
  assert.ok(Number(exon.attributes.width) > 180);
  assert.match(app.tracks.textContent, /shortened.*not to scale/);
});

test("summarizes CDS, UTRs and the genomic exon overlap percentages", async () => {
  const data = comparison();
  data.summary = {
    cds: { match: true }, utr5: { match: false }, utr3: { match: null, reason: "partial CDS projection" },
    exon_overlap: { left_percent: 80, right_percent: 66.666, shared_bases: 80,
                    left_bases: 100, right_bases: 120 },
    sequence_overlap: { left_percent: 99.5, right_percent: 98.51, identical_bases: 199,
                        left_bases: 200, right_bases: 202, method: "global" },
  };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /CDS exon definitions: match/);
  assert.match(app.summary.textContent, /5′ UTR definitions: different/);
  assert.match(app.summary.textContent, /3′ UTR definitions: unknown — partial CDS projection/);
  assert.match(app.summary.textContent, /Genomic exon overlap: A 80% \(80 \/ 100 bases\); B 66\.67% \(80 \/ 120 bases\)/);
  assert.match(app.summary.textContent, /not sequence identity/);
  assert.match(app.summary.textContent, /Exact transcript sequence match: A 99\.5% \(199 \/ 200 bases\); B 98\.51% \(199 \/ 202 bases\)/);
  assert.match(app.summary.textContent, /global alignment divided by each full transcript sequence length/);
});

test("shows unavailable summary fields as unknown rather than assuming a match", async () => {
  const data = comparison();
  data.summary = { cds: {}, utr5: { match: null, reason: "missing data" }, utr3: null,
                   exon_overlap: { left_percent: NaN, right_percent: null, reason: "no common axis" },
                   sequence_overlap: { left_percent: null, right_percent: null, reason: "exact transcript sequence unavailable" } };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /CDS exon definitions: unknown/);
  assert.match(app.summary.textContent, /5′ UTR definitions: unknown — missing data/);
  assert.match(app.summary.textContent, /3′ UTR definitions: unknown/);
  assert.match(app.summary.textContent, /Genomic exon overlap: A unknown; B unknown/);
  assert.match(app.summary.textContent, /no common axis/);
  assert.match(app.summary.textContent, /Exact transcript sequence match: A unknown; B unknown/);
  assert.match(app.summary.textContent, /exact transcript sequence unavailable/);
});

test("independent axes, bounded navigation, and reset", async () => {
  const data = comparison();
  data.structure = { ...data.structure, comparable: false, reason: "Different contigs" };
  data.records.right.contig = "8";
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /No common genomic axis.*Different contigs/);
  assert.equal(byClass(app.tracks, "axis-group").length, 2);
  assert.equal(byClass(app.tracks, "cds-common").length, 0);
  const [first, second] = byClass(app.tracks, "axis-group");
  const firstRange = byClass(first, "axis-range")[0];
  const secondRange = byClass(second, "axis-range")[0];
  assert.match(firstRange.textContent, /101–210/);
  assert.match(secondRange.textContent, /106–220/);
  action(first, "zoom-in").listeners.click();
  assert.match(firstRange.textContent, /Viewing 106–205 of 101–210/);
  action(first, "pan-left").listeners.click();
  assert.match(firstRange.textContent, /Viewing 103–202/);
  assert.match(secondRange.textContent, /Viewing 106–220/);
  for (let i = 0; i < 50; i++) action(first, "pan-left").listeners.click();
  assert.match(firstRange.textContent, /Viewing 101–155/);
  assert.equal(action(first, "pan-left").disabled, true);
  action(first, "reset").listeners.click();
  assert.match(firstRange.textContent, /Viewing 101–210/);
});

test("long introns are shortened on one axis without collapsing alternative exons", async () => {
  const data = comparison();
  data.records.left.exons = [
    { start: 100, end: 200, coding: [{ start: 120, end: 180 }] },
    { start: 1_000_000, end: 1_000_100, coding: [{ start: 1_000_020, end: 1_000_080 }] },
  ];
  data.records.right.exons = [
    { start: 150, end: 250, coding: [{ start: 150, end: 200 }] },
    { start: 500_000, end: 500_100, coding: [{ start: 500_010, end: 500_090 }] },
    { start: 1_000_000, end: 1_000_100, coding: [{ start: 1_000_020, end: 1_000_080 }] },
  ];
  data.structure.common = [{ start: 1_000_020, end: 1_000_080 }];
  data.structure.left_only = [{ start: 120, end: 150 }];
  data.structure.right_only = [{ start: 500_010, end: 500_090 }];
  const app = fixture(async () => response(data));
  await app.submit();
  const [left, right] = tag(app.tracks, "svg");
  const [leftFirst, leftShared] = byClass(left, "exon-utr");
  const [rightFirst, rightAlternative, rightShared] = byClass(right, "exon-utr");
  assert.ok(Number(leftFirst.attributes.width) > 100);
  assert.equal(leftShared.attributes.x, rightShared.attributes.x);
  assert.equal(leftShared.attributes.width, rightShared.attributes.width);
  assert.equal(leftShared.attributes.width, rightAlternative.attributes.width);
  assert.ok(Number(rightFirst.attributes.x) > Number(leftFirst.attributes.x));
  assert.ok(Number(rightAlternative.attributes.x) > Number(rightFirst.attributes.x));
  assert.ok(Number(rightAlternative.attributes.x) < Number(rightShared.attributes.x));
  assert.equal(byClass(left, "intron-break").length, 4);
  assert.equal(byClass(right, "intron-break").length, 4);
  assert.equal(byClass(left, "cds-common")[0].attributes.x, byClass(right, "cds-common")[0].attributes.x);
  assert.equal(byClass(left, "cds-common")[0].attributes.width, byClass(right, "cds-common")[0].attributes.width);
  action(app.tracks, "zoom-in").listeners.click();
  assert.match(byClass(app.tracks, "axis-range")[0].textContent, /Viewing .* of 101–1,000,100/);
  action(app.tracks, "reset").listeners.click();
  assert.equal(byClass(left, "exon-utr")[1].attributes.x, byClass(right, "exon-utr")[2].attributes.x);
});

test("opposite strands on the same contig retain an aligned axis without comparison colors", async () => {
  const data = comparison();
  data.structure = { ...data.structure, comparable: false, reason: "Different strands" };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /Shared genomic axis.*Different strands/);
  assert.equal(byClass(app.tracks, "axis-group").length, 1);
  assert.equal(byClass(app.tracks, "cds-common").length, 0);
  assert.equal(byClass(app.tracks, "cds-left").length, 0);
  assert.equal(byClass(app.tracks, "cds-right").length, 0);
  const [left, right] = tag(app.tracks, "svg");
  assert.equal(byClass(left, "exon-utr")[1].attributes.x,
               byClass(right, "exon-utr")[1].attributes.x);
});

test("renders unknown coding and incomplete structure honestly", async () => {
  const data = comparison();
  data.records.left.exons[0].coding_unknown = true;
  data.structure.complete = false;
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /incomplete/i);
  assert.match(app.tracks.textContent, /coding.*unknown/i);
  assert.equal(byClass(app.tracks, "exon-unknown").length, 1);
});

test("does not claim side-only CDS when structure is incomplete", async () => {
  const data = comparison();
  data.structure.complete = false;
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /incomplete/i);
  assert.equal(byClass(app.tracks, "cds-left").length, 0);
  assert.equal(byClass(app.tracks, "cds-right").length, 0);
  assert.doesNotMatch(app.tracks.textContent, /A-only CDS|B-only CDS/);
});

test("reports display alignment differences as text with CDS offsets, never HTML", async () => {
  const data = comparison();
  data.sequence = {
    status: "different", reason: "exact sequences differ",
    differences: [{ kind: "insertion", left: { start: 2, end: 2, bases: "" },
      right: { start: 2, end: 3, bases: "<img src=x onerror=alert(1)>" } }],
  };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /display alignment \(not HGVS\)/);
  assert.match(app.summary.textContent, /zero-based, half-open CDS offsets/);
  assert.match(app.summary.textContent, /A \[2, 2\).*B \[2, 3\)/);
  assert.match(app.summary.textContent, /<img src=x onerror=alert\(1\)>/);
  assert.equal(tag(app.summary, "img").length, 0);
});

test("bounds the number and length of displayed sequence differences", async () => {
  const data = comparison();
  data.sequence = {
    status: "different",
    differences: Array.from({ length: 55 }, (_, index) => ({
      kind: "replace", left: { start: index, end: index + 1, bases: "A".repeat(500) },
      right: { start: index, end: index + 1, bases: "G" },
    })),
  };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /5 additional differences omitted/);
  assert.doesNotMatch(app.summary.textContent, /A{101}/);
});

test("displays server errors as text and handles invalid JSON and network failures", async () => {
  const malicious = "<img src=x onerror=alert(1)>";
  let fetch = async () => response({ detail: { code: "bad", message: malicious } }, 400);
  const app = fixture((...args) => fetch(...args));
  await app.submit();
  assert.equal(app.error.textContent, malicious);
  assert.equal(app.error.hidden, false);
  assert.equal(app.result.hidden, true);
  assert.equal(tag(app.error, "img").length, 0);
  fetch = async () => ({ ok: true, json: async () => { throw new Error("bad json"); } });
  await app.submit();
  assert.match(app.error.textContent, /invalid JSON/);
  fetch = async () => { throw new Error("offline"); };
  await app.submit();
  assert.match(app.error.textContent, /Could not reach/);
});

test("ignores stale requests after a newer request has finished", async () => {
  let resolveFirst;
  let count = 0;
  const app = fixture(() => ++count === 1
    ? new Promise((resolve) => { resolveFirst = resolve; })
    : Promise.resolve(response(comparison())));
  const first = app.submit();
  await app.submit();
  resolveFirst(response({ detail: { message: "old error" } }, 400));
  await first;
  assert.equal(app.error.hidden, true);
  assert.equal(app.result.hidden, false);
  assert.match(app.summary.textContent, /BRAF/);
});

test("clears IGV for a new request and renders only successful comparisons", async () => {
  const calls = [];
  const igv = {
    clear(container, status) { calls.push(["clear", container, status]); },
    render(container, status, data) { calls.push(["render", container, status, data]); },
  };
  let fetch = async () => response(comparison());
  const app = fixture((...args) => fetch(...args), igv);
  await app.submit();
  assert.equal(calls[0][0], "clear");
  assert.equal(calls[1][0], "render");
  assert.equal(calls[1][1], app.document.getElementById("igv-browser"));
  assert.equal(calls[1][2], app.document.getElementById("igv-status"));
  assert.equal(calls[1][3].gene.symbol, "BRAF");
  fetch = async () => response({ detail: { message: "Not found" } }, 404);
  await app.submit();
  assert.deepEqual(calls.map((entry) => entry[0]), ["clear", "render", "clear"]);
});

test("bounds large and malformed input and explains incomplete display", async () => {
  const data = comparison();
  data.records.left.exons = Array.from({ length: 410 }, (_, index) =>
    ({ start: index * 3, end: index * 3 + 2, coding: [] }));
  data.records.left.exons[0] = { start: -1, end: 1, coding: [] };
  data.structure.common = Array.from({ length: 2010 }, (_, index) =>
    ({ start: index * 3, end: index * 3 + 1 }));
  data.records.left.warnings = Array.from({ length: 55 }, (_, index) => `Warning ${index}`);
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /Display incomplete/);
  assert.match(app.tracks.textContent, /Display incomplete/);
  assert.match(app.tracks.textContent, /5 additional warnings omitted/);
  assert.equal(byClass(app.tracks, "exon-utr").length, 401);
});

test("requires both identifiers and a supported assembly before fetching", async () => {
  let calls = 0;
  const app = fixture(async () => { calls++; return response(comparison()); });
  app.document.getElementById("left").value = "   ";
  await app.submit();
  assert.match(app.error.textContent, /both exact transcript versions/);
  app.document.getElementById("left").value = "A.1";
  app.document.getElementById("assembly").value = "invalid";
  await app.submit();
  assert.match(app.error.textContent, /supported genome assembly/);
  assert.equal(calls, 0);
});
