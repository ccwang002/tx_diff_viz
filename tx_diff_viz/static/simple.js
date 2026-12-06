(() => {
  "use strict";

  const SVG_NS = "http://www.w3.org/2000/svg";
  const MAX_COORD = 1_000_000_000_000;
  const MAX_EXONS = 400;
  const MAX_CODING = 1200;
  const MAX_SEGMENTS = 2000;
  const MAX_OVERLAYS = 2500;
  const MAX_TABLE_ROWS = 5000;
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
    let remainingUtr = MAX_CODING;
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
      // UTRs are projected by the server using transcript offsets and strand.
      // Never infer their identity from genomic exon position alone: an exon
      // may be gapped, partial, or belong to a noncoding transcript.
      let utrKnown = typeof raw.utr_unknown === "boolean" &&
        Array.isArray(raw.utr5) && Array.isArray(raw.utr3) &&
        raw.utr5.length + raw.utr3.length <= remainingUtr;
      const utr5 = [], utr3 = [];
      if (utrKnown) {
        remainingUtr -= raw.utr5.length + raw.utr3.length;
        for (const [input, output] of [[raw.utr5, utr5], [raw.utr3, utr3]]) {
          for (const item of input) {
            const part = interval(item);
            if (!part || part.start < span.start || part.end > span.end) {
              utrKnown = false;
              break;
            }
            output.push(part);
          }
          if (!utrKnown) break;
        }
      }
      if (utrKnown && (intersection(mergeIntervals(utr5), mergeIntervals(utr3)).length ||
          (known && intersection(mergeIntervals([...utr5, ...utr3]), mergeIntervals(coding)).length))) {
        utrKnown = false;
      }
      exons.push({ ...span, number: index + 1, known, coding: known ? mergeIntervals(coding) : [],
        utr5: utrKnown ? mergeIntervals(utr5) : [], utr3: utrKnown ? mergeIntervals(utr3) : [],
        utrUnknown: !utrKnown || raw.utr_unknown });
    }
    const ordered = exons.slice().sort((a, b) => a.start - b.start || a.end - b.end);
    if (ordered.some((exon, index) => index && exon.start < ordered[index - 1].end)) state.limited = true;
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

  function subtractIntervals(span, others) {
    let cursor = span.start;
    const result = [];
    for (const other of others) {
      if (other.end <= cursor) continue;
      if (other.start >= span.end) break;
      if (cursor < other.start) result.push({ start: cursor, end: Math.min(span.end, other.start) });
      cursor = Math.max(cursor, other.end);
      if (cursor >= span.end) break;
    }
    if (cursor < span.end) result.push({ start: cursor, end: span.end });
    return result;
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
      const unverified = field === "utr3" && result && result.end_verified === false;
      const showReason = status === "unknown" || unverified;
      const detail = result && typeof result.reason === "string" && result.reason
        ? result.reason : unverified ? "Transcript ends are not independently verified." : "";
      const reason = showReason && detail ? ` — ${detail}` : ".";
      section.append(element("p", `${label}: ${status}${reason}`, "summary-line"));
    }
    function percentage(value) {
      if (typeof value !== "number" || !Number.isFinite(value) || value < 0 || value > 100) return "unknown";
      const rounded = value > 0 && value < 0.01 ? "<0.01" : value < 100 && value > 99.99 ? ">99.99"
        : value.toLocaleString("en-US", { maximumFractionDigits: 2 });
      return `${rounded}%`;
    }
    function sequencePercentage(value, shared, total) {
      if (typeof value !== "number" || !Number.isFinite(value) || value < 0 || value > 100 || total === 0) return "unknown";
      const counts = Number.isSafeInteger(shared) && Number.isSafeInteger(total) &&
        shared >= 0 && total > 0 && shared <= total ? ` (${shared.toLocaleString("en-US")} / ${total.toLocaleString("en-US")} bases)` : "";
      return `${percentage(value)}${counts}`;
    }
    function showWarnings(metric) {
      if (!Array.isArray(metric.warnings)) return;
      for (const warning of metric.warnings.slice(0, 50)) {
        if (typeof warning === "string" && warning) section.append(element("p", warning, "notice"));
      }
      if (metric.warnings.length > 50) {
        section.append(element("p", `${metric.warnings.length - 50} additional warnings omitted.`, "notice"));
      }
    }
    for (const [field, label, description, referenceField, referenceLabel, referenceDescription] of [
      ["sequence_overlap", "Exact full transcript sequence match",
       "Matching bases in a global alignment divided by each full transcript sequence length.",
       "reference_sequence_overlap", "Reference-spliced annotated transcript portion",
       "Estimated matching bases divided by each annotated, reference-spliced portion length."],
      ["cds_overlap", "Exact source-record CDS sequence match",
       "Matching bases in a global alignment divided by each independently annotated source-record CDS length.",
       "reference_cds_overlap", "Reference-spliced CDS",
       "Estimated matching bases divided by each reference-spliced CDS length."],
    ]) {
      const metric = overview[field] && typeof overview[field] === "object" ? overview[field] : {};
      const left = sequencePercentage(metric.left_percent, metric.identical_bases, metric.left_bases);
      const right = sequencePercentage(metric.right_percent, metric.identical_bases, metric.right_bases);
      section.append(element("p", `${label}: A ${left}; B ${right}.`, "summary-line"));
      section.append(element("p", description, "hint"));
      if ((left === "unknown" || right === "unknown") && typeof metric.reason === "string" && metric.reason) {
        section.append(element("p", metric.reason, "hint"));
      }
      showWarnings(metric);
      const reference = overview[referenceField];
      if ((left === "unknown" || right === "unknown") && reference && typeof reference === "object") {
        const refLeft = sequencePercentage(reference.left_percent, reference.identical_bases, reference.left_bases);
        const refRight = sequencePercentage(reference.right_percent, reference.identical_bases, reference.right_bases);
        const countsKnown = Number.isSafeInteger(reference.identical_bases) && reference.identical_bases >= 0 &&
          Number.isSafeInteger(reference.left_bases) && reference.left_bases > 0 &&
          Number.isSafeInteger(reference.right_bases) && reference.right_bases > 0 &&
          reference.identical_bases <= reference.left_bases && reference.identical_bases <= reference.right_bases;
        if (refLeft !== "unknown" && refRight !== "unknown" && countsKnown) {
          section.append(element("p", `${referenceLabel}: A ${refLeft}; B ${refRight}.`, "summary-line"));
          section.append(element("p", referenceDescription, "hint"));
          section.append(element("p", "Reference-spliced estimates may differ from curated transcript sequences.", "notice"));
        } else if (typeof reference.reason === "string" && reference.reason) {
          section.append(element("p", `${referenceLabel} unavailable: ${reference.reason}`, "hint"));
        }
        showWarnings(reference);
      }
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
    const notices = [];
    const warnings = Array.isArray(record.warnings) ? record.warnings : [];
    if (warnings.length) {
      const block = element("div", undefined, "track-warnings");
      block.append(element("p", `Transcript ${sideLabel} warnings:`));
      const list = element("ul", undefined, "warnings");
      for (const warning of warnings.slice(0, 50)) {
        list.append(element("li", typeof warning === "string" ? warning : JSON.stringify(warning)));
      }
      if (warnings.length > 50) list.append(element("li", `${warnings.length - 50} additional warnings omitted.`));
      block.append(list);
      notices.push(block);
    }
    if (data.limited) {
      notices.push(element("p", `Transcript ${sideLabel}: Display incomplete; some exons or coding intervals were invalid or exceeded the display limit. Unclassified exons are outlined.`, "notice"));
    }
    const svg = svgElement("svg", {
      viewBox: "0 20 1000 80",
      role: "group",
      "aria-label": `Transcript ${sideLabel} schematic for ${text(record.accession)}. Exon, CDS and UTR intervals are listed below.`,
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
      notices.push(element("p", "Display incomplete: some CDS classification spans exceed the display limit and are not drawn.", "notice"));
    }
    return { card, svg, exons, coding, overlays: overlays.slice(0, MAX_OVERLAYS), utrOverlays: [],
             sideLabel, strand: record.strand, contig: record.contig,
             cardAccession: record.accession, limited: data.limited, notices };
  }

  // Normalize each connected union-of-exons block to equal width. Within each
  // block, split at both records' exon and CDS edges, then give every piece
  // equal width. The same monotonic mapping is used by both tracks: this
  // preserves genomic alignment even for overlapping alternative exons.
  function schematicAxis(exons, tracks) {
    const spans = mergeIntervals(exons);
    const boundaries = tracks.flatMap((track) => [
      ...track.exons.flatMap((exon) => [exon.start, exon.end]),
      ...track.coding.flatMap((span) => [span.start, span.end]),
      ...track.overlays.flatMap((span) => [span.start, span.end]),
      ...track.exons.flatMap((exon) => [...exon.utr5, ...exon.utr3].flatMap((span) => [span.start, span.end])),
      ...track.utrOverlays.flatMap((span) => [span.start, span.end]),
    ]).sort((a, b) => a - b);
    const segments = [];
    let length = 0;
    function add(start, end, displayLength, compressed) {
      segments.push({ start, end, displayStart: length, displayEnd: length + displayLength,
                      compressed });
      length += displayLength;
    }
    for (const [index, span] of spans.entries()) {
      if (index) add(spans[index - 1].end, span.start, 18, true);
      const cuts = [span.start, ...boundaries.filter((p) => p > span.start && p < span.end), span.end];
      const unique = [...new Set(cuts)];
      const width = 100 / (unique.length - 1);
      for (let i = 0; i < unique.length - 1; i++) add(unique[i], unique[i + 1], width, false);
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
    return { segments, length, display };
  }

  function exonTooltip(track, exon) {
    const location = (spans, unknown) => spans.length
      ? spans.map((span) => `${text(track.contig)}:${coordinates(span)}`).join(", ") + (unknown ? "; other coordinates unknown" : "")
      : unknown ? "unknown" : "none";
    return `Transcript ${track.sideLabel}, strand ${strandLabel(track.strand)}; Exon ${exon.number}: ` +
      `${text(track.contig)}:${coordinates(exon)} (1-based inclusive). ` +
      `CDS: ${location(exon.coding, !exon.known)}; 5′ UTR: ${location(exon.utr5, exon.utrUnknown)}; ` +
      `3′ UTR: ${location(exon.utr3, exon.utrUnknown)}.`;
  }

  function drawTrack(track, view, axis) {
    const svg = track.svg;
    svg.replaceChildren();
    svg.append(svgElement("title", {}, `Transcript ${track.sideLabel} schematic`));
    svg.append(svgElement("desc", {}, "Exons are shown as rectangles with CDS and annotated UTR regions overlaid. Hover or focus a feature for genomic breakpoints. The axis is not to scale."));
    const left = 80;
    const width = 840;
    const x = (position) => left + (position - view.start) / (view.end - view.start) * width;
    const line = (x1, y1, x2, y2, className) => {
      const attrs = { x1, y1, x2, y2 };
      if (className) attrs.class = className;
      svg.append(svgElement("line", attrs));
    };
    const rectangle = (span, y, height, className, label, exon) => {
      const start = Math.max(axis.display(span.start), view.start);
      const end = Math.min(axis.display(span.end), view.end);
      if (start >= end) return;
      const description = `${label}: ${text(track.contig)}:${coordinates(span)} (1-based inclusive). ${exonTooltip(track, exon)}`;
      const rect = svgElement("rect", {
        x: x(start), y, width: x(end) - x(start), height, class: className,
        tabindex: 0, role: "img", "aria-label": description,
      });
      rect.append(svgElement("title", {}, description));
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
      const background = exon.known && !exon.utrUnknown ? "exon-utr" : "exon-unknown";
      rectangle(exon, 44, 20, `exon-shape ${background}`, `Exon ${exon.number}`, exon);
      for (const [name, spans] of [["5′ UTR", exon.utr5], ["3′ UTR", exon.utr3]]) {
        for (const span of spans) rectangle(span, 44, 20, "utr-base", name, exon);
      }
      for (const span of exon.coding) rectangle(span, 39, 30, "cds-base", "CDS", exon);
    }
    for (const span of track.overlays) {
      const label = span.kind === "common" ? "Common CDS" : `${track.sideLabel}-only CDS`;
      for (const exon of track.exons) {
        for (const part of intersection([span], exon.coding)) rectangle(part, 39, 30, `cds-${span.kind}`, label, exon);
      }
    }
    for (const span of track.utrOverlays) {
      rectangle(span, 44, 20, `utr-${track.sideLabel === "A" ? "left" : "right"}`,
                `${track.sideLabel}-only annotated ${span.type === "utr5" ? "5′" : "3′"} UTR`, span.exon);
    }
    const direction = track.strand === "+" ? "5′ → 3′ (+ strand)" : track.strand === "-" ? "3′ ← 5′ (− strand)" : "Strand unknown";
    svg.append(svgElement("text", { x: left, y: 90, class: "strand-label" }, direction));
  }

  function utrFeatures(track) {
    return { utr5: track.exons.flatMap((exon) => exon.utr5),
             utr3: track.exons.flatMap((exon) => exon.utr3) };
  }

  function differenceAnnotations(tracks, codingComparable, utrAvailability) {
    const labels = [];
    const utrComparable = codingComparable && tracks.every((track) =>
      track.exons.every((exon) => !exon.utrUnknown));
    function describe(track, feature, others, name) {
      for (const span of subtractIntervals(feature, others)) {
        const whole = span.start === feature.start && span.end === feature.end;
        let location;
        if (whole) location = name === "exon" ? "whole exon" : `entire ${name} segment`;
        else if (span.start === feature.start || span.end === feature.end) {
          const lowEnd = span.start === feature.start;
          const fivePrime = track.strand === "+" ? lowEnd : !lowEnd;
          location = `${fivePrime ? "5′" : "3′"} end of ${name}${name === "exon" ? "" : " segment"}`;
        } else location = `internal ${name}${name === "exon" ? "" : " segment"}`;
        labels.push(`${track.sideLabel}: ${location}, ${coordinates(span)} (${(span.end - span.start).toLocaleString("en-US")} bp)`);
      }
    }
    for (let index = 0; index < 2; index++) {
      const track = tracks[index];
      const other = tracks[1 - index];
      const otherExons = mergeIntervals(other.exons);
      for (const exon of track.exons) describe(track, exon, otherExons, "exon");

      // An exon boundary can differ even when both exon unions are identical.
      const otherBoundaries = new Set(other.exons.flatMap((exon) => [exon.start, exon.end]));
      const ownBoundaries = new Set(track.exons.flatMap((exon) => [exon.start, exon.end]));
      for (const boundary of [...ownBoundaries].sort((a, b) => a - b)) {
        if (!otherBoundaries.has(boundary) && other.exons.some((exon) => exon.start < boundary && boundary < exon.end)) {
          labels.push(`${track.sideLabel}: exon boundary between ${boundary.toLocaleString("en-US")} and ${(boundary + 1).toLocaleString("en-US")}; ${other.sideLabel} exon continues`);
        }
      }
      if (codingComparable) {
        for (const exon of track.exons) {
          for (const coding of exon.coding) describe(track, coding, other.coding, "CDS");
        }
        if (utrComparable) {
          const ownUtr = utrFeatures(track);
          const otherUtr = utrFeatures(other);
          for (const [key, name] of [["utr5", "5′ UTR"], ["utr3", "3′ UTR"]]) {
            if (!utrAvailability[key]) continue;
            const others = mergeIntervals(otherUtr[key]);
            for (const feature of ownUtr[key]) describe(track, feature, others, name);
          }
        }
      }
    }
    const section = element("section", undefined, "difference-annotations");
    section.append(element("p", "Annotated structural differences", "axis-heading"));
    section.append(element("p", "5′ and 3′ positions follow each transcript’s strand; coordinates and base counts are genomic.", "hint"));
    if (labels.length) {
      const list = element("ul", undefined, "interval-list");
      for (const label of labels.slice(0, 100)) list.append(element("li", label));
      if (labels.length > 100) list.append(element("li", `${labels.length - 100} additional differences omitted.`));
      section.append(list);
    } else section.append(element("p", "No differences in the comparable exon annotations.", "hint"));
    if (!codingComparable) {
      section.append(element("p", "CDS and UTR differences are unavailable because coding projections are incomplete or unclassified.", "notice"));
    } else if (!utrComparable || !utrAvailability.utr5 || !utrAvailability.utr3) {
      section.append(element("p", "UTR differences are unavailable because one or more UTR projections are incomplete or unclassified.", "notice"));
    }
    return section;
  }

  function axisGroup(trackViews, label, codingComparable = false, utrAvailability = {}) {
    const group = element("section", undefined, "axis-group");
    group.append(element("p", label, "axis-heading"));
    const exons = trackViews.flatMap((track) => track.exons);
    if (!exons.length) {
      group.append(element("p", "No valid exon coordinates are available for this axis.", "notice"));
      for (const track of trackViews) {
        track.svg.hidden = true;
        group.append(track.card);
      }
      for (const track of trackViews) group.append(...track.notices);
      return group;
    }
    const paired = trackViews.length === 2 && trackViews.every((track) => !track.limited && track.exons.length) &&
      ["+", "-"].includes(trackViews[0].strand) && trackViews[0].strand === trackViews[1].strand;
    const usableCoding = paired && codingComparable && trackViews.every((track) =>
      track.coding.length && track.exons.every((exon) => exon.known));
    const usableUtr = usableCoding && trackViews.every((track) =>
      track.exons.every((exon) => !exon.utrUnknown));
    if (usableUtr) {
      for (const [index, track] of trackViews.entries()) {
        const other = trackViews[1 - index];
        for (const key of ["utr5", "utr3"]) {
          if (!utrAvailability[key]) continue;
          const others = mergeIntervals(other.exons.flatMap((exon) => exon[key]));
          for (const exon of track.exons) for (const utr of exon[key]) {
            for (const difference of subtractIntervals(utr, others)) {
              track.utrOverlays.push({ ...difference, type: key, exon });
            }
          }
        }
        if (track.utrOverlays.length > MAX_OVERLAYS) {
          track.notices.push(element("p", "Display incomplete: some UTR difference spans exceed the display limit and are not drawn.", "notice"));
          track.utrOverlays = track.utrOverlays.slice(0, MAX_OVERLAYS);
        }
      }
    }
    const axis = schematicAxis(exons, trackViews);
    let view = { start: 0, end: axis.length };
    group.append(element("p", "Exon blocks have equal schematic widths; feature segments within each block are evenly sized, and gaps are shortened. The axis is not to scale.", "notice"));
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
    for (const track of trackViews) group.append(...track.notices);
    if (paired) {
      group.append(differenceAnnotations(trackViews, usableCoding, utrAvailability));
    }

    function update() {
      const span = view.end - view.start;
      const full = axis.length;
      buttons["zoom-in"].disabled = span <= 1;
      buttons["zoom-out"].disabled = span >= full;
      buttons["pan-left"].disabled = view.start <= 0;
      buttons["pan-right"].disabled = view.end >= full;
      buttons.reset.disabled = span === full;
      const start = Math.round(100 * view.start / full);
      const end = Math.round(100 * view.end / full);
      const zoom = Number((full / span).toFixed(1));
      range.textContent = `Schematic view: ${start}–${end}% (${zoom}× zoom).`;
      for (const track of trackViews) drawTrack(track, view, axis);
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

  function intervalTable(left, right, comparable, complete, utrAvailability) {
    const section = element("section", undefined, "interval-comparison");
    section.append(element("h3", "Exon, CDS and UTR comparison"));
    section.append(element("p", "Each row is split at exon and feature boundaries. Coordinates are 1-based and inclusive; exon numbers follow each transcript from 5′ to 3′.", "hint"));
    const aligned = comparable && left.strand === right.strand && ["+", "-"].includes(left.strand);
    const safe = aligned && complete && !left.limited && !right.limited;
    if (!aligned) section.append(element("p", "The records cannot be compared on one axis; their intervals are listed separately.", "notice"));
    else if (!safe) section.append(element("p", "Some projections are incomplete; interval differences are unknown.", "notice"));

    function pieces(group) {
      const boundaries = new Set();
      for (const track of group) for (const exon of track.exons) {
        for (const span of [exon, ...exon.coding, ...exon.utr5, ...exon.utr3]) {
          boundaries.add(span.start);
          boundaries.add(span.end);
        }
      }
      const sorted = [...boundaries].sort((a, b) => a - b);
      const spans = [];
      for (let i = 1; i < sorted.length; i++) {
        const span = { start: sorted[i - 1], end: sorted[i] };
        if (group.some((track) => track.exons.some((exon) => exon.start <= span.start && exon.end >= span.end))) spans.push(span);
      }
      if (group[0].strand === "-") spans.reverse();
      return spans;
    }
    function feature(track, span) {
      const exons = track.exons.filter((exon) => exon.start <= span.start && exon.end >= span.end);
      if (!exons.length) return null;
      if (exons.length !== 1) return { label: "Overlapping exons · classification unknown", kind: "unknown" };
      const exon = exons[0];
      const contains = (parts) => parts.some((part) => part.start <= span.start && part.end >= span.end);
      let kind = "unknown";
      if (contains(exon.coding)) kind = "CDS";
      else if (contains(exon.utr5)) kind = "5′ UTR";
      else if (contains(exon.utr3)) kind = "3′ UTR";
      const uncertainty = exon.utrUnknown && kind !== "unknown" ? " (other UTR positions unknown)" : "";
      return { exon, kind, uncertain: !exon.known || exon.utrUnknown,
        label: `Exon ${exon.number} (${coordinates(exon)}) · ${kind === "unknown" ? "classification unknown" : kind}${uncertainty}` };
    }
    function status(a, b) {
      if (!safe) return "Comparison unknown";
      if (!a) return "B-only exonic segment";
      if (!b) return "A-only exonic segment";
      const permitted = (item) => item.kind === "CDS" ? item.exon.known :
        item.kind === "5′ UTR" ? !item.uncertain && utrAvailability.utr5 :
        item.kind === "3′ UTR" ? !item.uncertain && utrAvailability.utr3 : false;
      if (!permitted(a) || !permitted(b)) return "Comparison unknown";
      const boundary = a.exon.start !== b.exon.start || a.exon.end !== b.exon.end
        ? "; exon boundaries differ" : "";
      return (a.kind === b.kind ? `Shared ${a.kind}` : `Different: ${a.kind} / ${b.kind}`) + boundary;
    }

    const table = element("table");
    const caption = element("caption", "Genomic segments and transcript annotations");
    table.append(caption);
    const head = element("thead"), header = element("tr");
    for (const label of ["Genomic interval", `Transcript A · ${text(left.cardAccession)}`,
                         `Transcript B · ${text(right.cardAccession)}`, "Status"]) {
      const cell = element("th", label);
      cell.setAttribute("scope", "col");
      header.append(cell);
    }
    head.append(header);
    table.append(head);
    const body = element("tbody");
    const rows = [];
    if (aligned) {
      for (const span of pieces([left, right])) rows.push({ span, a: feature(left, span), b: feature(right, span), contig: left.contig });
    } else {
      for (const [track, side] of [[left, "a"], [right, "b"]]) {
        for (const span of pieces([track])) rows.push({ span, [side]: feature(track, span), contig: track.contig });
      }
    }
    for (const row of rows.slice(0, MAX_TABLE_ROWS)) {
      const tr = element("tr");
      const outcome = status(row.a, row.b);
      for (const value of [`${text(row.contig)}:${coordinates(row.span)}`,
                           row.a ? row.a.label : aligned ? (left.limited ? "Unknown" : "—") : "Not compared",
                           row.b ? row.b.label : aligned ? (right.limited ? "Unknown" : "—") : "Not compared"]) {
        tr.append(element("td", value));
      }
      const statusClass = outcome === "Comparison unknown" ? "status-unknown" :
        outcome.startsWith("Shared") && !outcome.includes("boundaries differ") ? "status-shared" : "status-different";
      tr.append(element("td", outcome, statusClass));
      body.append(tr);
    }
    table.append(body);
    const wrapper = element("div", undefined, "table-scroll");
    wrapper.append(table);
    section.append(wrapper);
    if (!rows.length) section.append(element("p", "No valid exon intervals are available.", "notice"));
    if (rows.length > MAX_TABLE_ROWS) section.append(element("p", `Showing the first ${MAX_TABLE_ROWS.toLocaleString("en-US")} of ${rows.length.toLocaleString("en-US")} interval rows.`, "notice"));
    return section;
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
    const overview = data.summary && typeof data.summary === "object" ? data.summary : {};
    const utrAvailability = Object.fromEntries(["utr5", "utr3"].map((key) => [key,
      overview[key] && typeof overview[key].match === "boolean"]));
    if (sameContig) tracks.append(axisGroup([leftTrack, rightTrack], "Shared genomic axis",
                                          comparable && structure.complete === true && !limits.limited,
                                          utrAvailability));
    else {
      tracks.append(axisGroup([leftTrack], "Transcript A independent genomic axis"));
      tracks.append(axisGroup([rightTrack], "Transcript B independent genomic axis"));
    }
    tracks.append(intervalTable(leftTrack, rightTrack, comparable,
                                structure.complete === true && !limits.limited, utrAvailability));
    result.hidden = false;
    if (globalThis.TxDiffIgvView) {
      globalThis.TxDiffIgvView.render(document.getElementById("igv-browser"),
                                      document.getElementById("igv-status"), data);
    }
  }

  async function compare() {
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
  }

  form.addEventListener("submit", (event) => {
    event.preventDefault();
    return compare();
  });

  for (const [id, left, right, assembly] of [
    ["example-braf-isoforms", "ENST00000646891.2", "NM_001354609.2", "GRCh38"],
    ["example-braf-mane", "ENST00000646891.2", "NM_004333.6", "GRCh38"],
    ["example-idh1-versions", "ENST00000345146.7", "ENST00000345146.6", "GRCh38"],
    ["example-vegfa-skipping", "NM_001025366.3", "NM_001025368.3", "GRCh38"],
    ["example-apoe-utr", "NM_000041.4", "NM_001302689.2", "GRCh38"],
    ["example-apoe-utr3", "NM_001302689.1", "NM_001302689.2", "GRCh38"],
    ["example-bcl2-isoforms", "NM_000633.3", "NM_000657.3", "GRCh37"],
    ["example-tp53-partial", "NM_000546.2", "ENST00000269305.8", "GRCh38"],
    ["example-tp53-noncoding", "NM_000546.6", "NR_176326.1", "GRCh38"],
    ["example-tp53-isoforms", "ENST00000269305.9", "ENST00000359597.8", "GRCh38"],
    ["example-mapt-single", "ENST00000572440.1", "ENST00000576238.1", "GRCh38"],
    ["example-cftr-utr", "ENST00000003084.10", "NM_000492.4", "GRCh38"],
  ]) {
    document.getElementById(id).addEventListener("click", () => {
      document.getElementById("left").value = left;
      document.getElementById("right").value = right;
      document.getElementById("assembly").value = assembly;
      return compare();
    });
  }
})();
