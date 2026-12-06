import test from "node:test";
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import vm from "node:vm";

const source = await readFile(new URL("../tx_diff_viz/static/simple.js", import.meta.url), "utf8");
const html = await readFile(new URL("../tx_diff_viz/static/simple.html", import.meta.url), "utf8");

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
    example(id) { return document.getElementById(id).listeners.click(); },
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
    summary: { utr5: { match: false }, utr3: { match: false } },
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
  assert.match(app.tracks.textContent, /Exon 1 \(101–110\) · CDS/);
  assert.equal(tag(app.tracks, "svg").length, 2);
  assert.deepEqual(tag(app.tracks, "svg").map((svg) => svg.attributes.viewBox), ["0 20 1000 80", "0 20 1000 80"]);
  const groupChildren = byClass(app.tracks, "axis-group")[0].children;
  const secondTrack = groupChildren.findIndex((child) => child.className === "track" && child.textContent.includes("B ·"));
  assert.ok(groupChildren.findIndex((child) => child.className === "track-warnings") > secondTrack);
  assert.equal(byClass(app.tracks, "axis-group").length, 1);
  assert.equal(byClass(app.tracks, "cds-common").length, 4);
  assert.equal(byClass(app.tracks, "cds-left").length, 1);
  assert.equal(byClass(app.tracks, "cds-right").length, 1);
  assert.equal(byClass(app.tracks, "exon-edge").length, 0);
  const trackTexts = tag(tag(app.tracks, "svg")[0], "text").map((node) => node.textContent);
  assert.deepEqual(trackTexts, ["5′ → 3′ (+ strand)"]);
  assert.deepEqual(tag(tag(app.tracks, "svg")[1], "text").map((node) => node.textContent),
                   ["3′ ← 5′ (− strand)"]);
  const exon = byClass(app.tracks, "exon-shape")[0];
  assert.ok(Number(exon.attributes.width) > 180);
  assert.match(app.tracks.textContent, /shortened.*not to scale/);
});

test("summarizes CDS, UTRs and exact transcript sequence match", async () => {
  const data = comparison();
  data.summary = {
    cds: { match: true }, utr5: { match: false }, utr3: { match: null, reason: "partial CDS projection" },
    exon_overlap: { left_percent: 80, right_percent: 66.666, shared_bases: 80,
                    left_bases: 100, right_bases: 120 },
    sequence_overlap: { left_percent: 99.5, right_percent: 98.51, identical_bases: 199,
                        left_bases: 200, right_bases: 202, method: "global",
                        warnings: ["UTR alignment is incomplete."] },
    cds_overlap: { left_percent: 100, right_percent: 80, identical_bases: 8,
                   left_bases: 8, right_bases: 10, method: "global",
                   warnings: ["CDS annotations differ from cDOT."] },
  };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /CDS exon definitions: match/);
  assert.match(app.summary.textContent, /5′ UTR definitions: different/);
  assert.match(app.summary.textContent, /3′ UTR definitions: unknown — partial CDS projection/);
  assert.doesNotMatch(app.summary.textContent, /Genomic exon overlap/);
  assert.match(app.summary.textContent, /Exact full transcript sequence match: A 99\.5% \(199 \/ 200 bases\); B 98\.51% \(199 \/ 202 bases\)/);
  assert.match(app.summary.textContent, /Exact source-record CDS sequence match: A 100% \(8 \/ 8 bases\); B 80% \(8 \/ 10 bases\)/);
  assert.match(app.summary.textContent, /global alignment divided by each full transcript sequence length/);
  assert.match(app.summary.textContent, /independently annotated source-record CDS length/);
  assert.match(app.summary.textContent, /UTR alignment is incomplete/);
  assert.match(app.summary.textContent, /CDS annotations differ from cDOT/);
});

test("shows unavailable summary fields as unknown rather than assuming a match", async () => {
  const data = comparison();
  data.summary = { cds: {}, utr5: { match: null, reason: "missing data" }, utr3: null,
                   exon_overlap: { left_percent: NaN, right_percent: null, reason: "no common axis" },
                   sequence_overlap: { left_percent: null, right_percent: null, reason: "exact transcript sequence unavailable" },
                   cds_overlap: { left_percent: null, right_percent: null, reason: "exact CDS sequence unavailable" } };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /CDS exon definitions: unknown/);
  assert.match(app.summary.textContent, /5′ UTR definitions: unknown — missing data/);
  assert.match(app.summary.textContent, /3′ UTR definitions: unknown/);
  assert.doesNotMatch(app.summary.textContent, /Genomic exon overlap/);
  assert.match(app.summary.textContent, /Exact full transcript sequence match: A unknown; B unknown/);
  assert.match(app.summary.textContent, /Exact source-record CDS sequence match: A unknown; B unknown/);
  assert.match(app.summary.textContent, /exact transcript sequence unavailable/);
  assert.match(app.summary.textContent, /exact CDS sequence unavailable/);
});

test("sequence percentages and warnings remain independent and render as text", async () => {
  const data = comparison();
  const warning = "<img src=x onerror=alert(1)>";
  data.summary = {
    utr3: { match: null, reason: "Incomplete 3′ UTR annotation." },
    sequence_overlap: { left_percent: 100, right_percent: 90, identical_bases: 9,
                        left_bases: 9, right_bases: 10, warnings: [warning] },
    cds_overlap: { left_percent: null, right_percent: null, reason: "CDS unavailable." },
  };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /3′ UTR definitions: unknown — Incomplete 3′ UTR annotation/);
  assert.match(app.summary.textContent, /Exact full transcript sequence match: A 100% \(9 \/ 9 bases\); B 90% \(9 \/ 10 bases\)/);
  assert.match(app.summary.textContent, /Exact source-record CDS sequence match: A unknown; B unknown/);
  assert.match(app.summary.textContent, /CDS unavailable/);
  assert.ok(app.summary.textContent.includes(warning));
  assert.equal(tag(app.summary, "img").length, 0);

  data.summary.sequence_overlap = { left_percent: null, right_percent: null, reason: "Transcript unavailable." };
  data.summary.cds_overlap = { left_percent: 100, right_percent: 100, identical_bases: 6,
                               left_bases: 6, right_bases: 6 };
  await app.submit();
  assert.match(app.summary.textContent, /Exact full transcript sequence match: A unknown; B unknown/);
  assert.match(app.summary.textContent, /Transcript unavailable/);
  assert.match(app.summary.textContent, /Exact source-record CDS sequence match: A 100% \(6 \/ 6 bases\); B 100% \(6 \/ 6 bases\)/);
});

test("shows labeled reference-spliced estimates and partial-UTR warnings when exact sequences are unavailable", async () => {
  const data = comparison();
  const warning = "<img src=x onerror=alert(1)>";
  data.summary = {
    sequence_overlap: { left_percent: null, right_percent: null, reason: "Exact transcript unavailable." },
    cds_overlap: { left_percent: null, right_percent: null, reason: "Exact CDS unavailable." },
    reference_sequence_overlap: { left_percent: 90, right_percent: 75, identical_bases: 9,
      left_bases: 10, right_bases: 12, warnings: ["UTR annotation is partial.", warning] },
    reference_cds_overlap: { left_percent: 100, right_percent: 80, identical_bases: 8,
      left_bases: 8, right_bases: 10, warnings: ["CDS is reconstructed from the reference."] },
  };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /Exact full transcript sequence match: A unknown; B unknown/);
  assert.match(app.summary.textContent, /Reference-spliced annotated transcript portion: A 90% \(9 \/ 10 bases\); B 75% \(9 \/ 12 bases\)/);
  assert.match(app.summary.textContent, /Reference-spliced CDS: A 100% \(8 \/ 8 bases\); B 80% \(8 \/ 10 bases\)/);
  assert.match(app.summary.textContent, /UTR annotation is partial/);
  assert.match(app.summary.textContent, /Reference-spliced estimates may differ from curated transcript sequences/);
  assert.ok(app.summary.textContent.includes(warning));
  assert.equal(tag(app.summary, "img").length, 0);
});

test("prefers exact percentages independently and reports missing references without estimates", async () => {
  const data = comparison();
  data.summary = {
    sequence_overlap: { left_percent: 100, right_percent: 100, identical_bases: 10, left_bases: 10, right_bases: 10 },
    cds_overlap: { left_percent: null, right_percent: null, reason: "Exact CDS unavailable." },
    reference_sequence_overlap: { left_percent: 80, right_percent: 80, identical_bases: 8,
      left_bases: 10, right_bases: 10, warnings: ["Unused transcript estimate."] },
    reference_cds_overlap: { left_percent: 80, right_percent: null, reason: "Configure a reference FASTA for GRCh38." },
  };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /Exact full transcript sequence match: A 100% \(10 \/ 10 bases\)/);
  assert.doesNotMatch(app.summary.textContent, /Reference-spliced annotated transcript portion|Unused transcript estimate/);
  assert.match(app.summary.textContent, /Exact source-record CDS sequence match: A unknown; B unknown/);
  assert.match(app.summary.textContent, /Reference-spliced CDS unavailable: Configure a reference FASTA for GRCh38/);
  assert.doesNotMatch(app.summary.textContent, /Reference-spliced CDS: A/);

  data.summary.reference_cds_overlap = { left_percent: 70, right_percent: 70,
    reason: "Reference CDS lengths are unavailable." };
  await app.submit();
  assert.match(app.summary.textContent, /Reference-spliced CDS unavailable: Reference CDS lengths are unavailable/);
  assert.doesNotMatch(app.summary.textContent, /Reference-spliced CDS: A/);

  data.summary.sequence_overlap = { left_percent: null, right_percent: null };
  data.summary.cds_overlap = { left_percent: 100, right_percent: 100, identical_bases: 8, left_bases: 8, right_bases: 8 };
  data.summary.reference_cds_overlap = { left_percent: 70, right_percent: 70, identical_bases: 7,
    left_bases: 10, right_bases: 10, warnings: ["Unused CDS estimate."] };
  await app.submit();
  assert.match(app.summary.textContent, /Reference-spliced annotated transcript portion: A 80%/);
  assert.doesNotMatch(app.summary.textContent, /Reference-spliced CDS: A|Unused CDS estimate/);
});

test("labels matching or different 3′ UTR annotations when transcript ends are unverified", async () => {
  const data = comparison();
  data.summary = { utr3: { match: true, end_verified: false,
    reason: "cDOT annotations match; transcript ends are not independently verified." } };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /3′ UTR definitions: match — cDOT annotations match; transcript ends are not independently verified/);
  data.summary.utr3 = { match: false, end_verified: false,
    reason: "cDOT annotations differ; transcript ends are not independently verified." };
  await app.submit();
  assert.match(app.summary.textContent, /3′ UTR definitions: different — cDOT annotations differ; transcript ends are not independently verified/);
  data.summary.utr3 = { match: true, end_verified: true, reason: "Verified ends." };
  await app.submit();
  assert.match(app.summary.textContent, /3′ UTR definitions: match\./);
  assert.doesNotMatch(app.summary.textContent, /Verified ends/);
});

test("example buttons fill accessions and selected build, then compare immediately", async () => {
  const requests = [];
  const app = fixture(async (url) => { requests.push(url); return response(comparison()); });
  assert.equal(requests.length, 0);
  const examples = [
    ["example-braf-isoforms", "ENST00000646891.2", "NM_001354609.2", "GRCh38", "BRAF isoforms"],
    ["example-braf-mane", "ENST00000646891.2", "NM_004333.6", "GRCh38", "BRAF MANE pair"],
    ["example-idh1-versions", "ENST00000345146.7", "ENST00000345146.6", "GRCh38", "IDH1 version history"],
    ["example-vegfa-skipping", "NM_001025366.3", "NM_001025368.3", "GRCh38", "VEGFA · exon skipping · GRCh38"],
    ["example-apoe-utr", "NM_000041.4", "NM_001302689.2", "GRCh38", "APOE · 5′ UTR difference · GRCh38"],
    ["example-apoe-utr3", "NM_001302689.1", "NM_001302689.2", "GRCh38", "APOE · 3′ UTR version change · GRCh38"],
    ["example-bcl2-isoforms", "NM_000633.3", "NM_000657.3", "GRCh37", "BCL2 · isoforms · GRCh37"],
    ["example-tp53-partial", "NM_000546.2", "ENST00000269305.8", "GRCh38", "TP53 · incomplete alignment · GRCh38"],
    ["example-tp53-noncoding", "NM_000546.6", "NR_176326.1", "GRCh38", "TP53 · coding and noncoding · GRCh38"],
    ["example-tp53-isoforms", "ENST00000269305.9", "ENST00000359597.8", "GRCh38", "TP53 · alternative isoforms · GRCh38"],
    ["example-mapt-single", "ENST00000572440.1", "ENST00000576238.1", "GRCh38", "MAPT · single-exon noncoding · GRCh38"],
    ["example-cftr-utr", "ENST00000003084.10", "NM_000492.4", "GRCh38", "CFTR · cross-source 5′ UTR difference · GRCh38"],
  ];
  for (const [id, left, right, assembly, label] of examples) {
    assert.ok(html.includes(`<button id="${id}" type="button">${label}</button>`));
    app.document.getElementById("assembly").value = assembly === "GRCh37" ? "GRCh38" : "GRCh37";
    await app.example(id);
    assert.equal(app.document.getElementById("left").value, left);
    assert.equal(app.document.getElementById("right").value, right);
    assert.equal(app.document.getElementById("assembly").value, assembly);
    const query = new URL(requests.at(-1), "http://localhost").searchParams;
    assert.equal(query.get("left"), left);
    assert.equal(query.get("right"), right);
    assert.equal(query.get("assembly"), assembly);
  }
  assert.equal(requests.length, examples.length);
  assert.match(html, /role="group" aria-label="Example comparisons"/);
  assert.match(html, /<details class="more-examples">\s*<summary>Explore 9 more examples<\/summary>/);
  assert.match(html, /role="group" aria-label="More example comparisons"/);
  assert.match(html, /require local cDOT annotations/);
  assert.match(html, /exact sequences may be unavailable/);
});

test("an example supersedes a pending manual comparison", async () => {
  let resolveFirst;
  let count = 0;
  const app = fixture(() => ++count === 1
    ? new Promise((resolve) => { resolveFirst = resolve; })
    : Promise.resolve(response(comparison())));
  const first = app.submit();
  await app.example("example-bcl2-isoforms");
  resolveFirst(response({ detail: { message: "stale error" } }, 400));
  await first;
  assert.equal(app.error.hidden, true);
  assert.equal(app.result.hidden, false);
  assert.equal(app.document.getElementById("right").value, "NM_000657.3");
  assert.equal(app.document.getElementById("assembly").value, "GRCh37");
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
  assert.equal(firstRange.textContent, "Schematic view: 0–100% (1× zoom).");
  assert.equal(secondRange.textContent, "Schematic view: 0–100% (1× zoom).");
  const originalRange = firstRange.textContent;
  action(first, "zoom-in").listeners.click();
  assert.notEqual(firstRange.textContent, originalRange);
  assert.equal(firstRange.textContent, "Schematic view: 25–75% (2× zoom).");
  const zoomedRange = firstRange.textContent;
  action(first, "pan-left").listeners.click();
  assert.notEqual(firstRange.textContent, zoomedRange);
  assert.equal(secondRange.textContent, "Schematic view: 0–100% (1× zoom).");
  for (let i = 0; i < 50; i++) action(first, "pan-left").listeners.click();
  assert.match(firstRange.textContent, /Schematic view: 0–/);
  assert.equal(action(first, "pan-left").disabled, true);
  action(first, "reset").listeners.click();
  assert.equal(firstRange.textContent, "Schematic view: 0–100% (1× zoom).");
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
  const [leftFirst, leftShared] = byClass(left, "exon-shape");
  const [rightFirst, rightAlternative, rightShared] = byClass(right, "exon-shape");
  assert.ok(Number(leftFirst.attributes.width) > 100);
  assert.equal(leftShared.attributes.x, rightShared.attributes.x);
  assert.equal(leftShared.attributes.width, rightShared.attributes.width);
  assert.ok(Math.abs(Number(leftShared.attributes.width) - Number(rightAlternative.attributes.width)) < 1e-9);
  assert.ok(Number(rightFirst.attributes.x) > Number(leftFirst.attributes.x));
  assert.ok(Number(rightAlternative.attributes.x) > Number(rightFirst.attributes.x));
  assert.ok(Number(rightAlternative.attributes.x) < Number(rightShared.attributes.x));
  assert.equal(byClass(left, "intron-break").length, 4);
  assert.equal(byClass(right, "intron-break").length, 4);
  assert.equal(byClass(left, "cds-common")[0].attributes.x, byClass(right, "cds-common")[0].attributes.x);
  assert.equal(byClass(left, "cds-common")[0].attributes.width, byClass(right, "cds-common")[0].attributes.width);
  action(app.tracks, "zoom-in").listeners.click();
  assert.equal(byClass(app.tracks, "axis-range")[0].textContent, "Schematic view: 25–75% (2× zoom).");
  action(app.tracks, "reset").listeners.click();
  assert.equal(byClass(left, "exon-shape")[1].attributes.x, byClass(right, "exon-shape")[2].attributes.x);
});

test("unequal genomic exon and UTR lengths use equal schematic widths", async () => {
  const data = comparison();
  const exons = [
    { start: 100, end: 110, coding: [{ start: 100, end: 105 }] },
    { start: 1_000_000, end: 1_001_000, coding: [{ start: 1_000_000, end: 1_000_500 }] },
  ];
  data.records.left.exons = exons;
  data.records.right.exons = exons;
  data.records.right.strand = "+";
  data.structure = { comparable: true, complete: true, reason: "same reference", common: [
    { start: 100, end: 105 }, { start: 1_000_000, end: 1_000_500 },
  ], left_only: [], right_only: [] };
  const app = fixture(async () => response(data));
  await app.submit();
  const [a, b] = tag(app.tracks, "svg");
  const exonsA = byClass(a, "exon-shape");
  const exonsB = byClass(b, "exon-shape");
  const cds = byClass(a, "cds-base");
  assert.ok(Math.abs(Number(exonsA[0].attributes.width) - Number(exonsA[1].attributes.width)) < 1e-9);
  assert.ok(Math.abs(Number(cds[0].attributes.width) - Number(cds[1].attributes.width)) < 1e-9);
  assert.ok(Math.abs((Number(exonsA[0].attributes.width) - Number(cds[0].attributes.width)) -
                     (Number(exonsA[1].attributes.width) - Number(cds[1].attributes.width))) < 1e-9);
  assert.equal(exonsA[0].attributes.x, exonsB[0].attributes.x);
  assert.equal(exonsA[1].attributes.x, exonsB[1].attributes.x);
  assert.equal(byClass(app.tracks, "exon-edge").length, 0);
  assert.match(app.tracks.textContent, /equal schematic widths.*not to scale/);
});

test("BRAF-style minus-strand differences identify CDS edges and a whole exon", async () => {
  const data = comparison();
  data.records.left.strand = data.records.right.strand = "-";
  data.records.left.exons = [{ start: 140_730_664, end: 140_734_770,
    coding: [{ start: 140_734_596, end: 140_734_770 }], utr5: [],
    utr3: [{ start: 140_730_664, end: 140_734_596 }], utr_unknown: false }];
  data.records.right.exons = [
    { start: 140_734_616, end: 140_734_770, coding: [{ start: 140_734_616, end: 140_734_770 }],
      utr5: [], utr3: [], utr_unknown: false },
    { start: 140_719_336, end: 140_726_516, coding: [{ start: 140_726_493, end: 140_726_516 }],
      utr5: [], utr3: [{ start: 140_719_336, end: 140_726_493 }], utr_unknown: false },
  ];
  data.structure = { comparable: true, complete: true, reason: "same reference",
    common: [{ start: 140_734_616, end: 140_734_770 }],
    left_only: [{ start: 140_734_596, end: 140_734_616 }],
    right_only: [{ start: 140_726_493, end: 140_726_516 }] };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.tracks.textContent, /A: 3′ end of CDS segment, 140,734,597–140,734,616 \(20 bp\)/);
  assert.match(app.tracks.textContent, /B: whole exon, 140,719,337–140,726,516 \(7,180 bp\)/);
  assert.match(app.tracks.textContent, /A: entire 3′ UTR segment/);
  const [a, b] = tag(app.tracks, "svg");
  assert.equal(byClass(a, "cds-common")[0].attributes.x, byClass(b, "cds-common")[0].attributes.x);
  assert.ok(Number(byClass(a, "cds-left")[0].attributes.width) > 20);
});

test("labels internal exon loss and boundaries even when exon unions match", async () => {
  const data = comparison();
  data.records.right.strand = "+";
  data.records.left.exons = [{ start: 100, end: 200, coding: [{ start: 100, end: 200 }] }];
  data.records.right.exons = [
    { start: 100, end: 140, coding: [{ start: 100, end: 140 }] },
    { start: 160, end: 200, coding: [{ start: 160, end: 200 }] },
  ];
  data.structure = { comparable: true, complete: true, reason: "same reference",
    common: [{ start: 100, end: 140 }, { start: 160, end: 200 }],
    left_only: [{ start: 140, end: 160 }], right_only: [] };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.tracks.textContent, /A: internal exon, 141–160 \(20 bp\)/);
  assert.match(app.tracks.textContent, /A: internal CDS segment, 141–160 \(20 bp\)/);
  data.records.right.exons[0].end = 150;
  data.records.right.exons[0].coding[0].end = 150;
  data.records.right.exons[1].start = 150;
  data.records.right.exons[1].coding[0].start = 150;
  data.structure.left_only = [];
  data.structure.common = [{ start: 100, end: 200 }];
  await app.submit();
  assert.match(app.tracks.textContent, /B: exon boundary between 150 and 151; A exon continues/);
  assert.doesNotMatch(app.tracks.textContent, /A: internal exon/);
});

test("compares UTR to CDS and suppresses coding claims for incomplete projections", async () => {
  const data = comparison();
  data.records.right.strand = "+";
  data.records.left.exons = [{ start: 100, end: 200, coding: [{ start: 120, end: 180 }],
    utr5: [{ start: 100, end: 120 }], utr3: [{ start: 180, end: 200 }], utr_unknown: false }];
  data.records.right.exons = [{ start: 100, end: 200, coding: [{ start: 130, end: 180 }],
    utr5: [{ start: 100, end: 130 }], utr3: [{ start: 180, end: 200 }], utr_unknown: false }];
  data.structure = { comparable: true, complete: true, reason: "same reference",
    common: [{ start: 130, end: 180 }], left_only: [{ start: 120, end: 130 }], right_only: [] };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.tracks.textContent, /A: 5′ end of CDS segment, 121–130 \(10 bp\)/);
  assert.match(app.tracks.textContent, /B: 3′ end of 5′ UTR segment, 121–130 \(10 bp\)/);
  data.records.right.exons[0].utr_unknown = true;
  await app.submit();
  assert.match(app.tracks.textContent, /A: 5′ end of CDS segment, 121–130 \(10 bp\)/);
  assert.match(app.tracks.textContent, /UTR differences are unavailable/);
  assert.doesNotMatch(app.tracks.textContent, /B: 3′ end of 5′ UTR segment/);
  data.structure.complete = false;
  data.records.right.exons[0].coding_unknown = true;
  await app.submit();
  assert.match(app.tracks.textContent, /CDS and UTR differences are unavailable/);
  assert.doesNotMatch(app.tracks.textContent, /A: 5′ end of CDS segment|B: 3′ end of 5′ UTR segment/);
});

test("highlights a 5′ UTR difference against CDS with accessible breakpoint tooltips", async () => {
  const data = comparison();
  data.records.left.strand = data.records.right.strand = "+";
  data.records.left.contig = data.records.right.contig = "NC_000001.11";
  data.records.left.exons = [{ start: 100, end: 200, coding: [{ start: 120, end: 180 }],
    utr5: [{ start: 100, end: 120 }], utr3: [{ start: 180, end: 200 }], utr_unknown: false }];
  data.records.right.exons = [{ start: 100, end: 200, coding: [{ start: 130, end: 180 }],
    utr5: [{ start: 100, end: 130 }], utr3: [{ start: 180, end: 200 }], utr_unknown: false }];
  data.structure = { comparable: true, complete: true, reason: "same reference",
    common: [{ start: 130, end: 180 }], left_only: [{ start: 120, end: 130 }], right_only: [] };
  const app = fixture(async () => response(data));
  await app.submit();
  const [a, b] = tag(app.tracks, "svg");
  assert.equal(a.attributes.role, "group");
  assert.match(a.attributes["aria-label"], /Exon, CDS and UTR intervals/);
  const codingDifference = byClass(a, "cds-left")[0];
  const utrDifference = byClass(b, "utr-right")[0];
  assert.equal(byClass(a, "utr-left").length, 0);
  assert.equal(byClass(b, "utr-right").length, 1);
  assert.equal(utrDifference.attributes.x, codingDifference.attributes.x);
  assert.equal(utrDifference.attributes.width, codingDifference.attributes.width);
  assert.match(utrDifference.attributes["aria-label"], /B-only annotated 5′ UTR: NC_000001\.11:121–130/);
  assert.match(utrDifference.attributes["aria-label"], /Exon 1: NC_000001\.11:101–200/);
  assert.match(utrDifference.attributes["aria-label"], /CDS: NC_000001\.11:131–180/);
  assert.match(utrDifference.attributes["aria-label"], /5′ UTR: NC_000001\.11:101–130/);
  assert.match(utrDifference.attributes["aria-label"], /3′ UTR: NC_000001\.11:181–200/);
  assert.equal(utrDifference.attributes.tabindex, "0");
  assert.equal(utrDifference.attributes.role, "img");
  assert.equal(tag(utrDifference, "title")[0].textContent, utrDifference.attributes["aria-label"]);
  for (const rect of tag(app.tracks, "rect")) {
    assert.equal(rect.attributes.tabindex, "0");
    assert.equal(tag(rect, "title")[0].textContent, rect.attributes["aria-label"]);
  }
  assert.deepEqual(tag(a, "text").map((node) => node.textContent), ["5′ → 3′ (+ strand)"]);
});

test("shows IDH1-style 5′ and 3′ annotated UTR differences on the minus strand", async () => {
  const data = comparison();
  for (const record of [data.records.left, data.records.right]) {
    record.strand = "-";
    record.contig = "NC_000002.12";
  }
  const exon = (start, end, coding, utr5, utr3) => ({ start, end, coding, utr5, utr3, utr_unknown: false });
  const cds = [{ start: 208_240_000, end: 208_240_100 }];
  data.records.left.exons = [
    exon(208_254_938, 208_255_071, [], [{ start: 208_254_938, end: 208_255_071 }], []),
    exon(208_240_000, 208_240_100, cds, [], []),
    exon(208_236_228, 208_237_078, [], [], [{ start: 208_236_228, end: 208_237_078 }]),
  ];
  data.records.right.exons = [
    exon(208_254_938, 208_255_133, [], [{ start: 208_254_938, end: 208_255_133 }], []),
    exon(208_240_000, 208_240_100, cds, [], []),
    exon(208_236_226, 208_237_078, [], [], [{ start: 208_236_226, end: 208_237_078 }]),
  ];
  data.structure = { comparable: true, complete: true, reason: "same reference", common: cds, left_only: [], right_only: [] };
  data.summary = { utr5: { match: false }, utr3: { match: false, end_verified: false } };
  const app = fixture(async () => response(data));
  await app.submit();
  const [a, b] = tag(app.tracks, "svg");
  assert.equal(byClass(a, "utr-left").length, 0);
  const highlights = byClass(b, "utr-right");
  assert.equal(highlights.length, 2);
  assert.ok(highlights.some((part) => /5′ UTR: NC_000002\.12:208,255,072–208,255,133/.test(part.attributes["aria-label"])));
  assert.ok(highlights.some((part) => /3′ UTR: NC_000002\.12:208,236,227–208,236,228/.test(part.attributes["aria-label"])));
  assert.deepEqual(tag(b, "text").map((node) => node.textContent), ["3′ ← 5′ (− strand)"]);
  assert.equal(byClass(app.tracks, "axis-range")[0].textContent, "Schematic view: 0–100% (1× zoom).");

  data.summary.utr3.match = null; // A known unaligned or incomplete 3′ end.
  await app.submit();
  const remaining = byClass(tag(app.tracks, "svg")[1], "utr-right");
  assert.equal(remaining.length, 1);
  assert.match(remaining[0].attributes["aria-label"], /5′ UTR/);
  assert.doesNotMatch(app.tracks.textContent, /B: 3′ end of 3′ UTR segment/);
});

test("suppresses UTR difference coloring for missing or incomplete projections", async () => {
  const data = comparison();
  data.records.left.strand = data.records.right.strand = "+";
  data.records.left.exons = [{ start: 100, end: 200, coding: [{ start: 120, end: 180 }],
    utr5: [{ start: 100, end: 120 }], utr3: [{ start: 180, end: 200 }], utr_unknown: false }];
  data.records.right.exons = [{ start: 100, end: 200, coding: [{ start: 130, end: 180 }],
    utr5: [{ start: 100, end: 130 }], utr3: [{ start: 180, end: 200 }], utr_unknown: false }];
  data.structure = { comparable: true, complete: true, reason: "same reference",
    common: [{ start: 130, end: 180 }], left_only: [{ start: 120, end: 130 }], right_only: [] };
  const app = fixture(async () => response(data));
  await app.submit();
  assert.equal(byClass(app.tracks, "utr-right").length, 1);

  data.summary = {}; // A missing summary cannot establish UTR comparability.
  await app.submit();
  assert.equal(byClass(app.tracks, "utr-left").length + byClass(app.tracks, "utr-right").length, 0);
  data.summary = { utr5: { match: false }, utr3: { match: false } };
  data.records.right.exons[0].utr_unknown = true;
  await app.submit();
  assert.equal(byClass(app.tracks, "utr-left").length + byClass(app.tracks, "utr-right").length, 0);
  data.records.right.exons[0].utr_unknown = false;
  data.structure.complete = false;
  await app.submit();
  assert.equal(byClass(app.tracks, "utr-left").length + byClass(app.tracks, "utr-right").length, 0);
});

test("the joint table splits mixed exons, aligns alternative boundaries and shows skipped exons", async () => {
  const data = comparison();
  data.records.left.exons = [
    { start: 100, end: 110, coding: [{ start: 104, end: 110 }], utr5: [{ start: 100, end: 104 }], utr3: [], utr_unknown: false },
    { start: 200, end: 210, coding: [{ start: 200, end: 210 }], utr5: [], utr3: [], utr_unknown: false },
    { start: 300, end: 310, coding: [], utr5: [], utr3: [{ start: 300, end: 310 }], utr_unknown: false },
    { start: 400, end: 410, coding: [{ start: 400, end: 410 }], utr5: [], utr3: [], utr_unknown: false },
  ];
  data.records.right.strand = "+";
  data.records.right.exons = [
    { start: 100, end: 104, coding: [], utr5: [{ start: 100, end: 104 }], utr3: [], utr_unknown: false },
    { start: 104, end: 110, coding: [{ start: 104, end: 110 }], utr5: [], utr3: [], utr_unknown: false },
    { start: 300, end: 310, coding: [], utr5: [], utr3: [{ start: 300, end: 310 }], utr_unknown: false },
    { start: 400, end: 410, coding: [{ start: 400, end: 405 }], utr5: [], utr3: [{ start: 405, end: 410 }], utr_unknown: false },
  ];
  const app = fixture(async () => response(data));
  await app.submit();
  const sections = byClass(app.tracks, "interval-comparison");
  assert.equal(sections.length, 1);
  assert.equal(tag(sections[0], "table").length, 1);
  const rows = tag(sections[0], "tbody")[0].children.map((row) => row.children.map((cell) => cell.textContent));
  assert.deepEqual(rows.map((row) => row[0]), ["7:101–104", "7:105–110", "7:201–210", "7:301–310", "7:401–405", "7:406–410"]);
  assert.deepEqual(rows[0].slice(1), ["Exon 1 (101–110) · 5′ UTR", "Exon 1 (101–104) · 5′ UTR", "Shared 5′ UTR; exon boundaries differ"]);
  assert.deepEqual(rows[1].slice(1), ["Exon 1 (101–110) · CDS", "Exon 2 (105–110) · CDS", "Shared CDS; exon boundaries differ"]);
  assert.deepEqual(rows[2].slice(1), ["Exon 2 (201–210) · CDS", "—", "A-only exonic segment"]);
  assert.equal(rows[3][3], "Shared 3′ UTR");
  assert.equal(rows[5][3], "Different: CDS / 3′ UTR");
  assert.equal(byClass(sections[0], "status-different").length, 4);
  assert.equal(byClass(sections[0], "status-shared").length, 2);
  assert.doesNotMatch(app.tracks.textContent, /Exon boundaries, CDS and UTR intervals|CDS comparison intervals/);
});

test("the table lists incompatible strands independently with transcript-order numbering", async () => {
  const data = comparison();
  data.records.left.strand = "+";
  data.records.left.exons = [
    { start: 100, end: 110, coding: [{ start: 104, end: 110 }],
      utr5: [{ start: 100, end: 104 }], utr3: [], utr_unknown: false },
    { start: 200, end: 210, coding: [{ start: 200, end: 210 }],
      utr5: [], utr3: [], utr_unknown: false },
    { start: 300, end: 310, coding: [],
      utr5: [], utr3: [{ start: 300, end: 310 }], utr_unknown: false },
  ];
  data.records.right.strand = "-";
  data.records.right.exons = [
    { start: 300, end: 310, coding: [{ start: 300, end: 306 }],
      utr5: [{ start: 306, end: 310 }], utr3: [], utr_unknown: false },
    { start: 200, end: 210, coding: [{ start: 200, end: 210 }],
      utr5: [], utr3: [], utr_unknown: false },
    { start: 100, end: 110, coding: [],
      utr5: [], utr3: [{ start: 100, end: 110 }], utr_unknown: false },
  ];
  data.structure = { ...data.structure, comparable: false, reason: "Different strands" };
  const app = fixture(async () => response(data));
  await app.submit();
  const table = byClass(app.tracks, "interval-comparison")[0];
  const rows = tag(table, "tbody")[0].children.map((row) => row.children.map((cell) => cell.textContent));
  assert.match(table.textContent, /intervals are listed separately/);
  assert.deepEqual(rows[0], ["7:101–104", "Exon 1 (101–110) · 5′ UTR", "Not compared", "Comparison unknown"]);
  assert.deepEqual(rows[4], ["7:307–310", "Not compared", "Exon 1 (301–310) · 5′ UTR", "Comparison unknown"]);
  assert.ok(rows.some((row) => row[0] === "7:101–110" && row[2] === "Exon 3 (101–110) · 3′ UTR"));
});

test("exon details preserve known UTR pieces and report unprojectable pieces as unknown", async () => {
  const data = comparison();
  data.records.left.exons = [
    { start: 100, end: 110, coding: [], coding_unknown: true,
      utr5: [{ start: 100, end: 102 }], utr3: [], utr_unknown: true },
    { start: 200, end: 210, coding: [], utr5: [], utr3: [], utr_unknown: true },
    { start: 300, end: 310, coding: [], utr5: [{ start: 299, end: 302 }],
      utr3: [], utr_unknown: false },
    { start: 400, end: 410, coding: [] },
    { start: 500, end: 510, coding: [{ start: 500, end: 505 }],
      utr5: [{ start: 502, end: 506 }], utr3: [], utr_unknown: false },
  ];
  const app = fixture(async () => response(data));
  await app.submit();
  const left = byClass(app.tracks, "track")[0];
  assert.equal(byClass(left, "exon-unknown").length, 5);
  assert.equal(byClass(left, "utr-base").length, 1);
  assert.equal(byClass(left, "cds-base").length, 1);
  const table = byClass(app.tracks, "interval-comparison")[0];
  assert.match(table.textContent, /Exon 1 \(101–110\) · 5′ UTR \(other UTR positions unknown\)/);
  assert.match(table.textContent, /Exon 2 \(201–210\) · classification unknown/);
  assert.match(table.textContent, /Exon 3 \(301–310\) · classification unknown/);
  assert.match(table.textContent, /Exon 4 \(401–410\) · classification unknown/);
  assert.match(table.textContent, /Exon 5 \(501–510\) · CDS \(other UTR positions unknown\)/);
  assert.doesNotMatch(table.textContent, /Shared CDS|A-only exonic segment|B-only exonic segment/);
});

test("joint table follows minus-strand order and suppresses unverified UTR comparisons", async () => {
  const data = comparison();
  data.records.left.strand = "-";
  const exons = [
    { start: 200, end: 210, coding: [{ start: 200, end: 206 }],
      utr5: [{ start: 206, end: 210 }], utr3: [], utr_unknown: false },
    { start: 100, end: 110, coding: [], utr5: [],
      utr3: [{ start: 100, end: 110 }], utr_unknown: false },
  ];
  data.records.left.exons = exons;
  data.records.right.exons = exons;
  data.summary.utr3 = { match: null };
  const app = fixture(async () => response(data));
  await app.submit();
  const rows = tag(byClass(app.tracks, "interval-comparison")[0], "tbody")[0].children
    .map((row) => row.children.map((cell) => cell.textContent));
  assert.deepEqual(rows.map((row) => row[0]), ["7:207–210", "7:201–206", "7:101–110"]);
  assert.deepEqual(rows.map((row) => row[3]), ["Shared 5′ UTR", "Shared CDS", "Comparison unknown"]);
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
  assert.equal(byClass(left, "exon-shape")[1].attributes.x,
               byClass(right, "exon-shape")[1].attributes.x);
});

test("renders unknown coding and incomplete structure honestly", async () => {
  const data = comparison();
  data.records.left.exons[0].coding_unknown = true;
  data.structure.complete = false;
  const app = fixture(async () => response(data));
  await app.submit();
  assert.match(app.summary.textContent, /incomplete/i);
  assert.match(app.tracks.textContent, /classification unknown/i);
  assert.equal(byClass(app.tracks, "exon-unknown").length, 4);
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
  assert.equal(byClass(app.tracks, "exon-shape").length, 401);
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
