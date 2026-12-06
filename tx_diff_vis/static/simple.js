(() => {
  "use strict";

  const SVG_NS = "http://www.w3.org/2000/svg";
  const MAX_COORD = 1_000_000_000_000;
  const MAX_EXONS = 400;
  const MAX_CODING = 1200;
  const MAX_SEGMENTS = 2000;
  const MAX_OVERLAYS = 2500;
  const form = document.getElementById("compare-form");
  const status = document.getElementById("request-status");
  const error = document.getElementById("error");
  const result = document.getElementById("result");
  const summary = document.getElementById("summary");
  const tracks = document.getElementById("tracks");
  let requestNumber = 0;
  let controller = null;

  function element(tag, text, className) {
    const node = document.createElement(tag);
    if (text !== undefined) node.textContent = text;
    if (className) node.className = className;
    return node;
  }

  function svgElement(tag, attributes = {}, text) {
    const node = document.createElementNS(SVG_NS, tag);
    for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, String(value));
    if (text !== undefined) node.textContent = text;
    return node;
  }

  function text(value, fallback = "Not provided") {
    return typeof value === "string" && value.length ? value : fallback;
  }

  function interval(value) {
    return value && Number.isSafeInteger(value.start) && Number.isSafeInteger(value.end) &&
      value.start >= 0 && value.end <= MAX_COORD && value.start < value.end
      ? { start: value.start, end: value.end } : null;
  }

  function coordinates(span) {
    return `${(span.start + 1).toLocaleString("en-US")}–${span.end.toLocaleString("en-US")}`;
  }

  function mergeIntervals(spans) {
    const sorted = spans.slice().sort((a, b) => a.start - b.start || a.end - b.end);
    const merged = [];
    for (const span of sorted) {
      const last = merged[merged.length - 1];
      if (last && span.start <= last.end) last.end = Math.max(last.end, span.end);
      else merged.push({ ...span });
    }
    return merged;
  }

  function readIntervals(values, state) {
    if (!Array.isArray(values)) {
      state.limited = true;
      return [];
    }
    if (values.length > MAX_SEGMENTS) state.limited = true;
    const spans = [];
    for (const value of values.slice(0, MAX_SEGMENTS)) {
      const span = interval(value);
      if (span) spans.push(span);
      else state.limited = true;
    }
    return mergeIntervals(spans);
  }

  function readRecord(record) {
    const state = { limited: false };
    const exons = [];
    let remainingCoding = MAX_CODING;
    const sourceExons = Array.isArray(record.exons) ? record.exons : [];
    if (!Array.isArray(record.exons) || sourceExons.length > MAX_EXONS) state.limited = true;
    for (const [index, raw] of sourceExons.slice(0, MAX_EXONS).entries()) {
      const span = interval(raw);
      if (!span) {
        state.limited = true;
        continue;
      }
      const unknown = raw.coding_unknown === true;
      let known = !unknown && Array.isArray(raw.coding) && raw.coding.length <= remainingCoding;
      const coding = [];
      if (known) {
        remainingCoding -= raw.coding.length;
        for (const item of raw.coding) {
          const part = interval(item);
          if (!part || part.start < span.start || part.end > span.end) {
            known = false;
            break;
          }
          coding.push(part);
        }
      }
      if (!known && !unknown) state.limited = true;
      exons.push({ ...span, number: index + 1, known, coding: known ? mergeIntervals(coding) : [] });
    }
    return { record, exons, limited: state.limited };
  }

  function intersection(a, b) {
    const out = [];
    let i = 0;
    let j = 0;
    while (i < a.length && j < b.length) {
      const start = Math.max(a[i].start, b[j].start);
      const end = Math.min(a[i].end, b[j].end);
      if (start < end) out.push({ start, end });
      if (a[i].end < b[j].end) i++;
      else j++;
    }
    return out;
  }

  function strandLabel(strand) {
    if (strand === "+" || strand === 1 || strand === "1") return "+ (→ increasing genomic coordinates)";
    if (strand === "-" || strand === -1 || strand === "-1") return "− (← decreasing genomic coordinates)";
    return `${text(strand, "unknown")} (direction unknown)`;
  }

  function showError(message) {
    error.textContent = message;
    error.hidden = false;
    result.hidden = true;
    status.textContent = "";
  }

  function makeDetails(title, lines) {
    const details = element("details");
    details.append(element("summary", title));
    const list = element("ul", undefined, "interval-list");
    for (const line of lines.slice(0, 100)) list.append(element("li", line));
    if (lines.length > 100) list.append(element("li", `Showing the first 100 of ${lines.length} entries.`));
    if (!lines.length) list.append(element("li", "None available."));
    details.append(list);
    return details;
  }

  function sequenceDifferences(sequence) {
    if (sequence.status !== "different" || !Array.isArray(sequence.differences)) return null;
    const lines = [];
    for (const difference of sequence.differences.slice(0, 50)) {
      const format = (side, label) => {
        if (!side || !Number.isSafeInteger(side.start) || !Number.isSafeInteger(side.end) ||
            side.start < 0 || side.end < side.start || typeof side.bases !== "string") {
          return `${label} unavailable`;
        }
        const bases = side.bases.length > 100 ? `${side.bases.slice(0, 100)}…` : side.bases;
        return `${label} [${side.start}, ${side.end}): ${bases || "∅"}`;
      };
      const item = difference && typeof difference === "object" ? difference : {};
      lines.push(`${text(item.kind, "difference")}: ${format(item.left, "A")}; ${format(item.right, "B")}`);
    }
    if (sequence.differences.length > 50) {
      lines.push(`${sequence.differences.length - 50} additional differences omitted.`);
    }
    const details = makeDetails("Sequence differences — display alignment (not HGVS)", lines);
    const hint = element("p", "Positions use zero-based, half-open CDS offsets. Long sequences are truncated.");
    details.append(hint);
    return details;
  }

  function comparisonOverview(data) {
    const overview = data && typeof data === "object" ? data : {};
    const section = element("section", undefined, "comparison-overview");
    section.append(element("h3", "Transcript summary"));
    for (const [field, label] of [["cds", "CDS exon definitions"],
                                   ["utr5", "5′ UTR definitions"],
                                   ["utr3", "3′ UTR definitions"]]) {
      const result = overview[field];
      const match = result && result.match;
      const status = match === true ? "match" : match === false ? "different" : "unknown";
      const reason = status === "unknown" && result && typeof result.reason === "string" && result.reason
        ? ` — ${result.reason}` : ".";
      section.append(element("p", `${label}: ${status}${reason}`, "summary-line"));
    }
    const overlap = overview.exon_overlap && typeof overview.exon_overlap === "object"
      ? overview.exon_overlap : {};
    function percentage(value) {
      if (typeof value !== "number" || !Number.isFinite(value) || value < 0 || value > 100) return "unknown";
      const rounded = value > 0 && value < 0.01 ? "<0.01" : value < 100 && value > 99.99 ? ">99.99"
        : value.toLocaleString("en-US", { maximumFractionDigits: 2 });
      return `${rounded}%`;
    }
    function overlapPercentage(value, shared, total) {
      if (typeof value !== "number" || !Number.isFinite(value) || value < 0 || value > 100 || total === 0) return "unknown";
      const counts = Number.isSafeInteger(shared) && Number.isSafeInteger(total) &&
        shared >= 0 && total > 0 && shared <= total ? ` (${shared.toLocaleString("en-US")} / ${total.toLocaleString("en-US")} bases)` : "";
      return `${percentage(value)}${counts}`;
    }
    section.append(element("p", `Genomic exon overlap: A ${overlapPercentage(overlap.left_percent, overlap.shared_bases, overlap.left_bases)}; B ${overlapPercentage(overlap.right_percent, overlap.shared_bases, overlap.right_bases)}.`, "summary-line"));
    section.append(element("p", "Each percentage is shared genomic exon bases divided by that transcript’s annotated aligned exon bases; this is not sequence identity.", "hint"));
    if (typeof overlap.reason === "string" && overlap.reason) {
      section.append(element("p", overlap.reason, "hint"));
    }
    const sequence = overview.sequence_overlap && typeof overview.sequence_overlap === "object"
      ? overview.sequence_overlap : {};
    section.append(element("p", `Exact transcript sequence match: A ${overlapPercentage(sequence.left_percent, sequence.identical_bases, sequence.left_bases)}; B ${overlapPercentage(sequence.right_percent, sequence.identical_bases, sequence.right_bases)}.`, "summary-line"));
    section.append(element("p", "Matching bases in a global alignment divided by each full transcript sequence length.", "hint"));
    if ((sequence.left_percent == null || sequence.right_percent == null) &&
        typeof sequence.reason === "string" && sequence.reason) {
      section.append(element("p", sequence.reason, "hint"));
    }
    return section;
  }

  function makeTrack(data, side, common, unique, comparable) {
    const { record, exons } = data;
    const card = element("section", undefined, "track");
    const sideLabel = side === "left" ? "A" : "B";
    card.append(element("h3", `${sideLabel} · ${text(record.accession)}`));
    card.append(element("p",
      `Source: ${text(record.source)} · Release: ${text(record.source_release)} · Contig: ${text(record.contig)} · Strand: ${strandLabel(record.strand)}`,
      "metadata"));
    const warnings = Array.isArray(record.warnings) ? record.warnings : [];
    if (warnings.length) {
      card.append(element("p", "Warnings:"));
      const list = element("ul", undefined, "warnings");
      for (const warning of warnings.slice(0, 50)) {
        list.append(element("li", typeof warning === "string" ? warning : JSON.stringify(warning)));
      }
      if (warnings.length > 50) list.append(element("li", `${warnings.length - 50} additional warnings omitted.`));
      card.append(list);
    }
    if (data.limited) {
      card.append(element("p", "Display incomplete: some exons or coding intervals were invalid or exceeded the display limit. Unclassified exons are outlined.", "notice"));
    }
    const svg = svgElement("svg", {
      viewBox: "0 0 1000 135",
      role: "img",
      "aria-label": `Genomic track ${sideLabel} for ${text(record.accession)}. Exon and CDS intervals are listed below.`,
    });
    card.append(svg);
    const coding = mergeIntervals(exons.flatMap((exon) => exon.coding));
    const commonCoding = comparable ? intersection(coding, common) : [];
    const uniqueCoding = comparable ? intersection(coding, unique) : [];
    const overlays = [
      ...commonCoding.map((span) => ({ ...span, kind: "common" })),
      ...uniqueCoding.map((span) => ({ ...span, kind: side })),
    ];
    if (overlays.length > MAX_OVERLAYS) {
      card.append(element("p", "Display incomplete: some CDS classification spans exceed the display limit and are not drawn.", "notice"));
    }
    const exonLines = exons.map((exon) =>
      `Exon ${exon.number}: ${coordinates(exon)}; ${exon.known
        ? (exon.coding.length ? `CDS ${exon.coding.map(coordinates).join(", ")}` : "no CDS")
        : "coding classification unknown"}`);
    card.append(makeDetails("Exon boundaries and CDS intervals", exonLines));
    if (comparable) {
      const lines = [
        ...commonCoding.map((span) => `Common CDS: ${coordinates(span)}`),
        ...uniqueCoding.map((span) => `${sideLabel}-only CDS: ${coordinates(span)}`),
      ];
      card.append(makeDetails("CDS comparison intervals", lines));
    }
    return { card, svg, exons, coding, overlays: overlays.slice(0, MAX_OVERLAYS), sideLabel };
  }

  // Build one monotonic axis from the union of displayed exons. A gap is
  // compressed only if neither transcript has an exon there, so homologous
  // genomic positions always retain the same x-coordinate in both tracks.
  function schematicAxis(exons) {
    const spans = mergeIntervals(exons);
    const sizes = spans.map((span) => span.end - span.start).sort((a, b) => a - b);
    const gapCap = Math.max(1, sizes[Math.floor(sizes.length / 2)] / 4);
    const segments = [];
    let length = 0;
    function add(start, end, compressed) {
      const genomicLength = end - start;
      const displayLength = compressed ? Math.min(genomicLength, gapCap) : genomicLength;
      segments.push({ start, end, displayStart: length, displayEnd: length + displayLength,
                      compressed: compressed && displayLength < genomicLength });
      length += displayLength;
    }
    for (const [index, span] of spans.entries()) {
      if (index) add(spans[index - 1].end, span.start, true);
      add(span.start, span.end, false);
    }
    function locate(value, key) {
      let low = 0;
      let high = segments.length;
      while (low + 1 < high) {
        const middle = Math.floor((low + high) / 2);
        if (segments[middle][key] <= value) low = middle;
        else high = middle;
      }
      return segments[low];
    }
    function display(position) {
      const part = locate(position, "start");
      return part.displayStart + (position - part.start) / (part.end - part.start) *
        (part.displayEnd - part.displayStart);
    }
    function genomic(position) {
      const part = locate(position, "displayStart");
      return part.start + (position - part.displayStart) / (part.displayEnd - part.displayStart) *
        (part.end - part.start);
    }
    return { segments, length, display, genomic };
  }

  function drawTrack(track, view, axis, bounds, genomicView) {
    const svg = track.svg;
    svg.replaceChildren();
    svg.append(svgElement("title", {}, `Track ${track.sideLabel}, genomic coordinates ${coordinates(genomicView)}`));
    svg.append(svgElement("desc", {}, "Exons are shown as rectangles with coding regions overlaid. Vertical marks denote exon boundaries. Gaps between displayed exons are shortened."));
    const left = 80;
    const width = 840;
    const x = (position) => left + (position - view.start) / (view.end - view.start) * width;
    const line = (x1, y1, x2, y2, className) => {
      const attrs = { x1, y1, x2, y2 };
      if (className) attrs.class = className;
      svg.append(svgElement("line", attrs));
    };
    const rectangle = (span, y, height, className, label) => {
      const start = Math.max(axis.display(span.start), view.start);
      const end = Math.min(axis.display(span.end), view.end);
      if (start >= end) return;
      const rect = svgElement("rect", {
        x: x(start), y, width: x(end) - x(start), height, class: className,
      });
      rect.append(svgElement("title", {}, `${label}: ${coordinates(span)}`));
      svg.append(rect);
    };
    line(left, 54, left + width, 54);
    for (const part of axis.segments) {
      if (!part.compressed) continue;
      const middle = (part.displayStart + part.displayEnd) / 2;
      if (middle < view.start || middle > view.end) continue;
      const position = x(middle);
      line(position - 5, 58, position - 1, 50, "intron-break");
      line(position + 1, 58, position + 5, 50, "intron-break");
    }
    for (const exon of track.exons) {
      rectangle(exon, 44, 20, exon.known ? "exon-utr" : "exon-unknown", `Exon ${exon.number}`);
    }
    for (const span of track.coding) rectangle(span, 39, 30, "cds-base", "CDS");
    for (const span of track.overlays) {
      const label = span.kind === "common" ? "Common CDS" : `${track.sideLabel}-only CDS`;
      rectangle(span, 39, 30, `cds-${span.kind}`, label);
    }
    for (const exon of track.exons) {
      const start = axis.display(exon.start);
      const end = axis.display(exon.end);
      if (start >= view.start && start < view.end) line(x(start), 35, x(start), 73, "exon-edge");
      if (end > view.start && end <= view.end) line(x(end), 35, x(end), 73, "exon-edge");
    }
    line(left, 92, left + width, 92);
    const ticks = new Set();
    for (let i = 0; i <= 4; i++) {
      const displayPosition = view.start + (view.end - view.start) * i / 4;
      const base = Math.min(bounds.end - 1, Math.max(bounds.start, Math.floor(axis.genomic(displayPosition))));
      if (ticks.has(base)) continue;
      ticks.add(base);
      const position = x(displayPosition);
      line(position, 92, position, 99);
      const anchor = position < left + 40 ? "start" : position > left + width - 40 ? "end" : "middle";
      svg.append(svgElement("text", { x: position, y: 121, "text-anchor": anchor },
        (base + 1).toLocaleString("en-US")));
    }
  }

  function axisGroup(trackViews, label) {
    const group = element("section", undefined, "axis-group");
    group.append(element("p", label, "axis-heading"));
    const exons = trackViews.flatMap((track) => track.exons);
    if (!exons.length) {
      group.append(element("p", "No valid exon coordinates are available for this axis.", "notice"));
      for (const track of trackViews) {
        track.svg.hidden = true;
        group.append(track.card);
      }
      return group;
    }
    const bounds = {
      start: Math.min(...exons.map((exon) => exon.start)),
      end: Math.max(...exons.map((exon) => exon.end)),
    };
    const axis = schematicAxis(exons);
    let view = { start: 0, end: axis.length };
    group.append(element("p", "Gaps between the shown exons are shortened; the axis is not to scale.", "notice"));
    const controls = element("div", undefined, "axis-controls");
    controls.setAttribute("role", "group");
    controls.setAttribute("aria-label", `${label} navigation`);
    const range = element("p", "", "axis-range");
    range.setAttribute("aria-live", "polite");
    const buttons = {};
    for (const [action, labelText] of [
      ["zoom-in", "Zoom in"], ["zoom-out", "Zoom out"],
      ["pan-left", "Pan left"], ["pan-right", "Pan right"], ["reset", "Reset view"],
    ]) {
      const button = element("button", labelText);
      button.setAttribute("type", "button");
      button.setAttribute("data-action", action);
      button.addEventListener("click", () => changeView(action));
      buttons[action] = button;
      controls.append(button);
    }
    group.append(controls, range);
    for (const track of trackViews) group.append(track.card);

    function update() {
      const span = view.end - view.start;
      const full = axis.length;
      buttons["zoom-in"].disabled = span <= 1;
      buttons["zoom-out"].disabled = span >= full;
      buttons["pan-left"].disabled = view.start <= 0;
      buttons["pan-right"].disabled = view.end >= full;
      buttons.reset.disabled = span === full;
      const genomicView = {
        start: Math.max(bounds.start, Math.floor(axis.genomic(view.start))),
        end: Math.min(bounds.end, Math.ceil(axis.genomic(view.end))),
      };
      range.textContent = `Viewing ${coordinates(genomicView)} of ${coordinates(bounds)} (1-based inclusive).`;
      for (const track of trackViews) drawTrack(track, view, axis, bounds, genomicView);
    }

    function changeView(action) {
      const full = axis.length;
      const span = view.end - view.start;
      if (action === "reset") view = { start: 0, end: full };
      else if (action === "pan-left" || action === "pan-right") {
        const shift = span / 4 * (action === "pan-left" ? -1 : 1);
        const start = Math.min(full - span, Math.max(0, view.start + shift));
        view = { start, end: start + span };
      } else {
        const newSpan = action === "zoom-in"
          ? Math.max(1, span / 2) : Math.min(full, span * 2);
        const center = view.start + span / 2;
        const start = Math.min(full - newSpan, Math.max(0, center - newSpan / 2));
        view = { start, end: start + newSpan };
      }
      update();
    }
    update();
    return group;
  }

  function render(data) {
    if (!data || data.status !== "ok" || !data.records || !data.records.left || !data.records.right ||
        typeof data.records.left !== "object" || typeof data.records.right !== "object" ||
        !data.structure || typeof data.structure !== "object" ||
        !data.sequence || typeof data.sequence !== "object" ||
        !["equal", "different", "unknown"].includes(data.sequence.status)) {
      throw new Error("Invalid comparison response");
    }
    const structure = data.structure;
    const comparable = structure.comparable === true;
    const limits = { limited: false };
    const common = comparable ? readIntervals(structure.common, limits) : [];
    const leftOnly = comparable && structure.complete === true ? readIntervals(structure.left_only, limits) : [];
    const rightOnly = comparable && structure.complete === true ? readIntervals(structure.right_only, limits) : [];
    const left = readRecord(data.records.left);
    const right = readRecord(data.records.right);
    const sameContig = typeof data.records.left.contig === "string" &&
      data.records.left.contig.length > 0 && data.records.left.contig === data.records.right.contig;
    const gene = data.gene || {};
    summary.replaceChildren();
    tracks.replaceChildren();
    summary.append(element("p", `Gene: ${text(gene.symbol)} (${text(gene.id)}) · Assembly: ${text(data.assembly)}`, "summary-line"));
    summary.append(comparisonOverview(data.summary));
    summary.append(element("p", `Exact sequence: ${data.sequence.status}. ${text(data.sequence.reason, "")}`, "summary-line"));
    const differences = sequenceDifferences(data.sequence);
    if (differences) summary.append(differences);
    summary.append(element("p", `${sameContig ? "Shared genomic axis." : "No common genomic axis; tracks use independent scales."} ${text(structure.reason, "")}`, "summary-line"));
    if (structure.complete !== true) {
      summary.append(element("p", "Structure comparison is incomplete; absence of a marked difference does not establish equivalence.", "notice"));
    }
    if (limits.limited) {
      summary.append(element("p", "Display incomplete: some structural intervals were invalid or exceeded the display limit; unmarked CDS is not necessarily unique or common.", "notice"));
    }
    const leftTrack = makeTrack(left, "left", common, leftOnly, comparable);
    const rightTrack = makeTrack(right, "right", common, rightOnly, comparable);
    if (sameContig) tracks.append(axisGroup([leftTrack, rightTrack], "Shared genomic axis"));
    else {
      tracks.append(axisGroup([leftTrack], "Transcript A independent genomic axis"));
      tracks.append(axisGroup([rightTrack], "Transcript B independent genomic axis"));
    }
    result.hidden = false;
    if (globalThis.TxDiffIgvView) {
      globalThis.TxDiffIgvView.render(document.getElementById("igv-browser"),
                                      document.getElementById("igv-status"), data);
    }
  }

  form.addEventListener("submit", async (event) => {
    event.preventDefault();
    const number = ++requestNumber;
    if (globalThis.TxDiffIgvView) {
      globalThis.TxDiffIgvView.clear(document.getElementById("igv-browser"),
                                     document.getElementById("igv-status"));
    }
    if (controller) controller.abort();
    controller = typeof AbortController === "function" ? new AbortController() : null;
    const left = document.getElementById("left").value.trim();
    const right = document.getElementById("right").value.trim();
    const assembly = document.getElementById("assembly").value;
    error.hidden = true;
    result.hidden = true;
    if (!left || !right) {
      showError("Enter both exact transcript versions.");
      return;
    }
    if (assembly !== "GRCh38" && assembly !== "GRCh37") {
      showError("Select a supported genome assembly.");
      return;
    }
    status.textContent = "Comparing records…";
    const params = new URLSearchParams({ left, right, assembly });
    let response;
    try {
      response = await fetch(`/api/v1/compare?${params}`, controller ? { signal: controller.signal } : {});
    } catch (failure) {
      if (number === requestNumber) showError("Could not reach the server. Please try again.");
      return;
    }
    if (number !== requestNumber) return;
    let body;
    try {
      body = await response.json();
    } catch (failure) {
      if (number === requestNumber) showError(response.ok
        ? "The server returned invalid JSON."
        : `Request failed (HTTP ${response.status}).`);
      return;
    }
    if (number !== requestNumber) return;
    if (!response.ok) {
      showError(text(body && body.detail && body.detail.message, `Request failed (HTTP ${response.status}).`));
      return;
    }
    try {
      render(body);
      status.textContent = "Comparison complete.";
    } catch (failure) {
      showError("The server returned an invalid comparison response.");
    }
  });
})();
