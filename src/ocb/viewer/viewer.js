/*
 * Operon Correlation Browser viewer.
 *
 * Plain JavaScript, no framework, no build step. Reads window.OCB_DATA (written
 * by `ocb build` into data.js) and draws everything as SVG. Layout, top to bottom:
 * correlation triangle, operon tracks and start-site lane, reference gene row,
 * reverse-strand site lane and more operon tracks, then one row per comparison genome.
 */
(function () {
  "use strict";

  const D = window.OCB_DATA;
  const SVGNS = "http://www.w3.org/2000/svg";

  // ---- Constants -----------------------------------------------------------
  const TILE_W = 60;          // gene tile width
  const GAP = 12;             // gap between tiles (room for site marks)
  const PITCH = TILE_W + GAP; // distance between gene centers
  const GENE_H = 20;          // gene arrow height
  const ARROW = 9;            // length of arrow point
  const X0 = 96;              // left margin, holds operon track labels
  const DIAMOND_HH = 18;      // diamond half-height (the original squashes diamonds vertically)
  const SUBROW_H = 5, SUBROW_GAP = 2, TRACK_GAP = 4;
  const LANE_H = 16;          // height of each transcript-site lane
  const NO_DATA = "#5c5c5c";
  const NO_ORTHOLOG = "#000000";

  // Gene palette sampled from the original screenshot (15 colors), extended for larger views.
  const GENE_PALETTE = [
    "#00dfff", "#00ff00", "#0088ff", "#cdffaa", "#ff23ff", "#ffffe1", "#ff6f72", "#c6ffff",
    "#ffa700", "#d8d8ff", "#fffc00", "#00e438", "#ffb7e4", "#00d3da", "#ffffff",
    "#b38cff", "#ff9e5e", "#9be0a0", "#e6c27a", "#a0c4ff", "#ff5c9e", "#c8e65a", "#7fd6c2",
    "#f2a7a7", "#d9b3ff", "#ffd27f", "#8fe3ff", "#e0e0a0", "#ffb38c", "#b0f0d0", "#f0c0f0",
  ];
  const OPERON_PALETTE = ["#d62728", "#e6c300", "#2ca02c", "#17becf", "#8c564b", "#1f77b4", "#9467bd", "#e377c2"];
  const RAMPS = {
    // MATLAB "jet": dark blue, blue, cyan, green, yellow, orange, red, dark red.
    original: [[0, "#00008f"], [0.125, "#0000ff"], [0.375, "#00ffff"], [0.5, "#80ff80"],
               [0.625, "#ffff00"], [0.75, "#ff8000"], [0.875, "#ff0000"], [1, "#800000"]],
    // Viridis: perceptually uniform and color-blind safe.
    viridis: [[0, "#440154"], [0.11, "#482878"], [0.22, "#3e4a89"], [0.33, "#31688e"],
              [0.44, "#26828e"], [0.56, "#1f9e89"], [0.67, "#35b779"], [0.78, "#6ece58"],
              [0.89, "#b5de2b"], [1, "#fde725"]],
  };
  const SITE_COLOR = { start: "#1a7a34", end: "#b2182b" };
  const EXPECTED_WINDOW = { start: 500, end: 300 }; // bp around operon ends counted as "expected"

  const meta = D.meta;
  const N = meta.genes_in_view;
  const HALF = (N - 1) >> 1;
  const CMIN = meta.color_min, CMAX = meta.color_max;
  const WIDTH = X0 + N * PITCH + 24;

  // ---- Indexes built once at load -------------------------------------------
  const ref = D.reference;
  ref.replicons.forEach(function (rep) {
    rep.index = new Map(rep.genes.map(function (g, i) { return [g.id, i]; }));
    if (!rep.length) rep.length = Math.max.apply(null, rep.genes.map(function (g) { return g.end; })) + 1;
  });
  const geneLookup = new Map(); // lower-cased id or name -> {rep, idx}
  ref.replicons.forEach(function (rep, r) {
    rep.genes.forEach(function (g, i) {
      geneLookup.set(g.id.toLowerCase(), { rep: r, idx: i });
      [g.name].concat(g.aliases || []).forEach(function (a) {
        if (a && !geneLookup.has(a.toLowerCase())) geneLookup.set(a.toLowerCase(), { rep: r, idx: i });
      });
    });
  });
  D.comparisons.forEach(function (c) {
    c.index = new Map();
    c.replicons.forEach(function (rep, r) {
      rep.genes.forEach(function (g, i) { c.index.set(g.id, { rep: r, idx: i }); });
    });
    const orth = D.orthologs[c.key] || {};
    c.orth = orth;
    c.rev = new Map(Object.keys(orth).map(function (k) { return [orth[k], k]; }));
  });
  const NO_CORR = { key: null, name: "no correlation data", k: 0, bands: {} };
  let corrSet = NO_CORR;
  function selectDataset(key) {
    const sets = D.correlations.datasets;
    corrSet = sets.find(function (d) { return d.key === key; }) ||
      sets.find(function (d) { return d.key === D.correlations.default; }) || sets[0] || NO_CORR;
  }

  D.operon_sets.forEach(function (set) {
    // Map gene -> units, and give each unit a color that differs from its neighbors.
    set.byGene = new Map();
    const order = set.units.map(function (u) {
      let first = Infinity;
      u.genes.forEach(function (id) {
        const hit = geneLookup.get(id.toLowerCase());
        if (hit) first = Math.min(first, hit.rep * 1e7 + hit.idx);
      });
      return [first, u];
    }).sort(function (a, b) { return a[0] - b[0]; });
    order.forEach(function (pair, n) {
      const u = pair[1];
      u.color = OPERON_PALETTE[n % OPERON_PALETTE.length];
      u.genes.forEach(function (id) {
        if (!set.byGene.has(id)) set.byGene.set(id, []);
        set.byGene.get(id).push(u);
      });
    });
  });
  const siteConditions = new Set();
  D.site_sets.forEach(function (set) {
    set.byReplicon = new Map();
    set.sites.forEach(function (s) {
      if (!set.byReplicon.has(s.replicon)) set.byReplicon.set(s.replicon, []);
      set.byReplicon.get(s.replicon).push(s);
      if (s.condition) siteConditions.add(s.condition);
    });
  });

  // ---- State, kept in the URL hash -------------------------------------------
  const state = {
    rep: 0,
    center: 0,
    ops: new Set(D.operon_sets.map(function (s) { return s.key; })),
    sites: new Set(D.site_sets.map(function (s) { return s.key; })),
    starts: true, ends: true, antisense: true,
    conds: new Set(siteConditions),
    flip: meta.auto_flip !== false,
    ramp: "original",
    tracks: "split",
    dataset: D.correlations.default,
  };

  function readHash() {
    const parts = decodeURIComponent(location.hash.replace(/^#/, "")).split("&");
    if (parts[0]) {
      const hit = geneLookup.get(parts[0].toLowerCase());
      if (hit) { state.rep = hit.rep; state.center = hit.idx; }
    }
    parts.slice(1).forEach(function (p) {
      const kv = p.split("="), k = kv[0], v = kv[1] || "";
      const list = v ? v.split(",") : [];
      if (k === "ops") state.ops = new Set(list);
      else if (k === "sites") state.sites = new Set(list);
      else if (k === "cond") state.conds = new Set(list);
      else if (k === "flip") state.flip = v === "1";
      else if (k === "ramp" && RAMPS[v]) state.ramp = v;
      else if (k === "tracks" && ["above", "below", "split"].indexOf(v) >= 0) state.tracks = v;
      else if (k === "ds") state.dataset = v;
      else if (k === "st") state.starts = v === "1";
      else if (k === "en") state.ends = v === "1";
      else if (k === "as") state.antisense = v === "1";
    });
  }

  function writeHash() {
    const g = ref.replicons[state.rep].genes[state.center];
    const parts = [g.id, "ops=" + Array.from(state.ops).join(","), "sites=" + Array.from(state.sites).join(",")];
    if (siteConditions.size && state.conds.size !== siteConditions.size) parts.push("cond=" + Array.from(state.conds).join(","));
    if (!state.starts) parts.push("st=0");
    if (!state.ends) parts.push("en=0");
    if (!state.antisense) parts.push("as=0");
    if (state.flip !== (meta.auto_flip !== false)) parts.push("flip=" + (state.flip ? 1 : 0));
    if (state.ramp !== "original") parts.push("ramp=" + state.ramp);
    if (state.tracks !== "split") parts.push("tracks=" + state.tracks);
    if (corrSet.key && corrSet.key !== D.correlations.default) parts.push("ds=" + corrSet.key);
    const h = "#" + parts.join("&");
    if (location.hash !== h) history.replaceState(null, "", h);
  }

  // ---- Small helpers --------------------------------------------------------
  function el(tag, attrs, parent) {
    const e = document.createElementNS(SVGNS, tag);
    for (const k in attrs) if (attrs[k] !== undefined && attrs[k] !== null) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function esc(s) {
    return String(s === undefined || s === null ? "" : s).replace(/[&<>"]/g, function (c) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c];
    });
  }
  function hexToRgb(h) { return [1, 3, 5].map(function (i) { return parseInt(h.substr(i, 2), 16); }); }
  function rampColor(r) {
    if (r === null || r === undefined) return NO_DATA;
    const stops = RAMPS[state.ramp];
    const t = Math.max(0, Math.min(1, (r - CMIN) / (CMAX - CMIN)));
    for (let i = 1; i < stops.length; i++) {
      if (t <= stops[i][0]) {
        const a = stops[i - 1], b = stops[i], f = (t - a[0]) / (b[0] - a[0]);
        const ca = hexToRgb(a[1]), cb = hexToRgb(b[1]);
        return "rgb(" + ca.map(function (v, k) { return Math.round(v + f * (cb[k] - v)); }).join(",") + ")";
      }
    }
    return stops[stops.length - 1][1];
  }
  function tileX(col) { return X0 + col * PITCH + GAP / 2; }
  function centerX(col) { return X0 + col * PITCH + PITCH / 2; }

  /** Gene index shown at each column for a replicon, anchored at column `anchorCol`. */
  function neighborhood(rep, anchorIdx, anchorCol, reverse) {
    const n = rep.genes.length, out = [];
    for (let c = 0; c < N; c++) {
      let i = anchorIdx + (reverse ? -(c - anchorCol) : c - anchorCol);
      if (rep.topology === "linear") { out.push(i >= 0 && i < n ? i : null); continue; }
      out.push(((i % n) + n) % n);
    }
    return out;
  }

  function corr(rep, i, d) {
    const band = corrSet.bands[rep.id];
    if (!band || d < 1 || d > corrSet.k) return null;
    const v = band[i][d - 1];
    return v === undefined ? null : v;
  }

  function selfCorr(rep, i) {
    // 1 for any gene with expression data (some defined correlation), otherwise "no data".
    const band = corrSet.bands[rep.id];
    return band && band[i].some(function (v) { return v !== null; }) ? 1 : null;
  }

  // ---- Tooltip --------------------------------------------------------------
  const tip = document.getElementById("tip");
  function showTip(evt, html) {
    tip.innerHTML = html;
    tip.style.display = "block";
    const pad = 14, w = tip.offsetWidth, h = tip.offsetHeight;
    let x = evt.clientX + pad, y = evt.clientY + pad;
    if (x + w > window.innerWidth) x = evt.clientX - w - pad;
    if (y + h > window.innerHeight) y = evt.clientY - h - pad;
    tip.style.left = x + "px"; tip.style.top = y + "px";
  }
  function hideTip() { tip.style.display = "none"; }
  function hover(node, htmlFn, onEnter, onLeave) {
    node.addEventListener("mousemove", function (e) { showTip(e, htmlFn()); });
    node.addEventListener("mouseenter", function () { if (onEnter) onEnter(); });
    node.addEventListener("mouseleave", function () { hideTip(); if (onLeave) onLeave(); });
  }
  function geneHtml(g, extra) {
    return "<b>" + esc(g.id) + "</b>" + (g.name ? " (" + esc(g.name) + ")" : "") +
      "<br>" + esc(g.product || "") +
      "<br><span class='dim'>" + g.start.toLocaleString() + "&ndash;" + g.end.toLocaleString() +
      ", " + (g.strand === "+" ? "forward" : "reverse") + " strand" +
      (g.type !== "CDS" ? ", " + esc(g.type) : "") + (g.pseudo ? ", pseudogene" : "") + "</span>" +
      (extra || "");
  }

  // ---- Drawing primitives ---------------------------------------------------
  function arrowPath(x, y, forward) {
    const w = TILE_W, h = GENE_H, a = ARROW;
    return forward
      ? "M" + x + "," + y + "h" + (w - a) + "l" + a + "," + h / 2 + "l" + -a + "," + h / 2 + "h" + -(w - a) + "z"
      : "M" + (x + w) + "," + y + "h" + -(w - a) + "l" + -a + "," + h / 2 + "l" + a + "," + h / 2 + "h" + (w - a) + "z";
  }
  function drawGene(parent, g, col, y, fill, forward, cls) {
    const grp = el("g", { class: cls }, parent);
    const x = tileX(col);
    el("path", { d: arrowPath(x, y, forward), fill: fill }, grp);
    const dark = fill === NO_ORTHOLOG;
    const t = el("text", {
      x: x + TILE_W / 2 + (forward ? -ARROW / 3 : ARROW / 3), y: y + GENE_H / 2 + 4,
      "text-anchor": "middle", "font-size": 9, "font-weight": "bold", fill: dark ? "#fff" : "#000",
    }, grp);
    t.textContent = g.id;
    if (g.id.length * 5.8 > TILE_W - ARROW - 4) { t.setAttribute("textLength", TILE_W - ARROW - 6); t.setAttribute("lengthAdjust", "spacingAndGlyphs"); }
    return grp;
  }
  function startMark(parent, x, base, dir, up, opacity, width) {
    // Bent arrow: stem away from the gene row, then a horizontal arrow in the direction of transcription.
    const s = up ? -1 : 1, top = base + s * 11, tipX = x + dir * 8;
    el("path", {
      d: "M" + x + "," + base + "V" + top + "H" + tipX + "M" + (tipX - dir * 3) + "," + (top - 3) + "L" + tipX + "," + top + "L" + (tipX - dir * 3) + "," + (top + 3),
      stroke: SITE_COLOR.start, "stroke-width": width, fill: "none", opacity: opacity,
    }, parent);
  }
  function endMark(parent, x, base, up, opacity, width) {
    const s = up ? -1 : 1, top = base + s * 11;
    el("path", { d: "M" + x + "," + base + "V" + top + "M" + (x - 4) + "," + top + "H" + (x + 4),
      stroke: SITE_COLOR.end, "stroke-width": width, fill: "none", opacity: opacity }, parent);
  }

  // ---- Reference view model -------------------------------------------------
  function refView() {
    const rep = ref.replicons[state.rep];
    const cols = neighborhood(rep, state.center, HALF, false);
    const colOf = new Map();
    cols.forEach(function (i, c) { if (i !== null) colOf.set(rep.genes[i].id, c); });
    return { rep: rep, cols: cols, colOf: colOf };
  }

  // ---- Operon tracks ---------------------------------------------------------
  function trackLayout(set, view) {
    // Units with at least two genes that touch the view, packed into sub-rows so overlaps stay visible.
    const seen = new Set(), bars = [];
    view.cols.forEach(function (i) {
      if (i === null) return;
      (set.byGene.get(view.rep.genes[i].id) || []).forEach(function (u) {
        if (seen.has(u) || u.genes.length < 2) return;
        seen.add(u);
        const cs = u.genes.map(function (id) { return view.colOf.get(id); }).filter(function (c) { return c !== undefined; });
        const lo = Math.min.apply(null, cs), hi = Math.max.apply(null, cs);
        const partial = cs.length < u.genes.length;
        bars.push({ unit: u, lo: lo, hi: hi, openLeft: partial && lo === 0, openRight: partial && hi === N - 1 });
      });
    });
    bars.sort(function (a, b) { return a.lo - b.lo || b.hi - a.hi; });
    const rowEnds = [];
    bars.forEach(function (b) {
      let r = rowEnds.findIndex(function (end) { return end < b.lo; });
      if (r < 0) { r = rowEnds.length; rowEnds.push(-1); }
      rowEnds[r] = b.hi;
      b.row = r;
    });
    const rows = Math.max(1, rowEnds.length);
    return { set: set, bars: bars, rows: rows, height: rows * (SUBROW_H + SUBROW_GAP) };
  }

  function drawTrack(svg, tl, y, nearAbove, view) {
    // nearAbove: track sits above the gene row, so sub-row 0 is the lowest (nearest the genes).
    const lbl = el("text", { x: X0 - 6, y: y + tl.height / 2 + 3, "text-anchor": "end", class: "tracklabel" }, svg);
    lbl.textContent = tl.set.name;
    tl.bars.forEach(function (b) {
      const ry = nearAbove ? y + tl.height - (b.row + 1) * (SUBROW_H + SUBROW_GAP) + SUBROW_GAP : y + b.row * (SUBROW_H + SUBROW_GAP);
      const x1 = b.openLeft ? X0 : tileX(b.lo) + 2;
      const x2 = b.openRight ? X0 + N * PITCH : tileX(b.hi) + TILE_W - 2;
      const r = el("rect", { x: x1, y: ry, width: x2 - x1, height: SUBROW_H, fill: b.unit.color, class: "opbar" }, svg);
      hover(r, function () {
        const names = b.unit.genes.join(", ");
        return "<b>" + esc(tl.set.name) + "</b>: operon " + esc(b.unit.id) +
          (b.unit.condition ? " <span class='dim'>(" + esc(b.unit.condition) + ")</span>" : "") +
          "<br>" + b.unit.genes.length + " genes: " + esc(names) +
          "<br><span class='dim'>" + esc(tl.set.source || "") + "</span>";
      }, function () { highlightGenes(view, b.unit.genes, true); }, function () { highlightGenes(view, b.unit.genes, false); });
    });
  }

  // ---- Transcript sites ------------------------------------------------------
  function siteX(view, p, strand) {
    // Map a genomic coordinate to x on the schematic row (genes are not to scale).
    const genes = view.cols.map(function (i) { return i === null ? null : view.rep.genes[i]; });
    let best = null;
    genes.forEach(function (g, c) {
      if (!g || p < g.start || p > g.end) return;
      if (best === null || (g.strand === strand && genes[best].strand !== strand)) best = c;
    });
    if (best !== null) {
      const g = genes[best], f = g.end > g.start ? (p - g.start) / (g.end - g.start) : 0.5;
      return { x: tileX(best) + f * TILE_W, gene: g };
    }
    const L = view.rep.length;
    for (let c = 0; c + 1 < N; c++) {
      const a = genes[c], b = genes[c + 1];
      if (!a || !b || b.start <= a.end && b.start > a.end - L / 2) continue;
      const span = b.start > a.end ? b.start - a.end : L - a.end + b.start; // wraps across the origin
      const off = p > a.end ? p - a.end : L - a.end + p;
      if (off > 0 && off < span) return { x: tileX(c) + TILE_W + (off / span) * GAP, gene: null };
    }
    return null;
  }

  function classifySite(s, view) {
    // Relative to each visible operon set: "internal", "expected" (at the operon's start or end), or none.
    const per = [];
    D.operon_sets.forEach(function (set) {
      if (!state.ops.has(set.key)) return;
      const units = new Set();
      view.cols.forEach(function (i) {
        if (i !== null) (set.byGene.get(view.rep.genes[i].id) || []).forEach(function (u) { units.add(u); });
      });
      let verdict = null;
      units.forEach(function (u) {
        const gs = u.genes.map(function (id) { const k = view.rep.index.get(id); return k === undefined ? null : view.rep.genes[k]; })
          .filter(Boolean);
        if (!gs.length || gs[0].strand !== s.strand) return;
        const lo = Math.min.apply(null, gs.map(function (g) { return g.start; }));
        const hi = Math.max.apply(null, gs.map(function (g) { return g.end; }));
        const plus = s.strand === "+", p = s.position, multi = gs.length >= 2;
        let v = null;
        if (s.type === "start") {
          const first = plus ? lo : hi; // start of the first gene in the direction of transcription
          if (multi && (plus ? p > first && p <= hi : p < first && p >= lo)) v = "internal";
          else if (plus ? p <= first && p >= first - EXPECTED_WINDOW.start : p >= first && p <= first + EXPECTED_WINDOW.start) v = "expected";
        } else {
          const lastEnd = plus ? hi : lo;
          if (multi && (plus ? p >= lo && p < lastEnd : p <= hi && p > lastEnd)) v = "internal";
          else if (plus ? p >= lastEnd && p <= lastEnd + EXPECTED_WINDOW.end : p <= lastEnd && p >= lastEnd - EXPECTED_WINDOW.end) v = "expected";
        }
        if (v === "internal" || (v === "expected" && verdict !== "internal")) verdict = v;
      });
      per.push([set.name, verdict || "outside"]);
    });
    const all = per.map(function (x) { return x[1]; });
    const overall = all.indexOf("internal") >= 0 ? "internal" : all.indexOf("expected") >= 0 ? "expected" : "outside";
    return { overall: overall, per: per };
  }

  function visibleSites(view) {
    const out = [];
    D.site_sets.forEach(function (set) {
      if (!state.sites.has(set.key)) return;
      (set.byReplicon.get(view.rep.id) || []).forEach(function (s) {
        if (s.type === "start" && !state.starts) return;
        if (s.type === "end" && !state.ends) return;
        if (s.condition && !state.conds.has(s.condition)) return;
        const m = siteX(view, s.position, s.strand);
        if (!m) return;
        const antisense = !!(m.gene && m.gene.strand !== s.strand);
        if (antisense && !state.antisense) return;
        out.push({ site: s, set: set, x: m.x, antisense: antisense, cls: classifySite(s, view) });
      });
    });
    return out;
  }

  function drawSites(svg, marks, plusBase, minusBase) {
    ["+", "-"].forEach(function (strand) {
      const lane = marks.filter(function (m) { return m.site.strand === strand; }).sort(function (a, b) { return a.x - b.x; });
      const groups = [];
      lane.forEach(function (m) {
        const g = groups[groups.length - 1];
        if (g && m.x - g[0].x < 6) g.push(m); else groups.push([m]);
      });
      groups.forEach(function (grp) {
        // The strongest member decides how the collapsed mark is drawn.
        const rank = function (m) { return m.antisense ? 0 : { expected: 1, outside: 2, internal: 3 }[m.cls.overall]; };
        const lead = grp.slice().sort(function (a, b) { return rank(b) - rank(a); })[0];
        const opacity = lead.antisense ? 0.3 : { internal: 1, outside: 0.7, expected: 0.4 }[lead.cls.overall];
        const width = lead.cls.overall === "internal" && !lead.antisense ? 2.2 : 1.4;
        const up = strand === "+", base = up ? plusBase : minusBase;
        const g = el("g", { class: "sitemark" }, svg);
        if (lead.site.type === "start") startMark(g, lead.x, base, up ? 1 : -1, up, opacity, width);
        else endMark(g, lead.x, base, up, opacity, width);
        if (grp.length > 1) {
          const t = el("text", { x: lead.x + 3, y: up ? base - 12 : base + 19, "font-size": 8, fill: "#333" }, g);
          t.textContent = grp.length;
        }
        el("rect", { x: lead.x - 5, y: up ? base - LANE_H : base, width: 12, height: LANE_H, fill: "transparent" }, g);
        hover(g, function () {
          return grp.map(function (m) {
            const s = m.site;
            return "<b>" + (s.type === "start" ? "Transcription start site" : "Mapped 3' end") + "</b> " +
              s.position.toLocaleString() + " (" + s.strand + ")" +
              "<br><span class='dim'>" + esc(m.set.name) +
              (s.class ? "; class: " + esc(s.class) : "") +
              (s.condition ? "; condition: " + esc(s.condition) : "") +
              (s.score !== undefined && s.score !== null ? "; score: " + esc(s.score) : "") + "</span>" +
              (m.antisense ? "<br>antisense to the gene it lies in" : "") +
              (m.cls.per.length ? "<br>" + m.cls.per.map(function (p) { return esc(p[0]) + ": " + p[1]; }).join("; ") : "");
          }).join("<hr>");
        });
      });
    });
  }

  // ---- Highlighting ---------------------------------------------------------
  let geneNodes = [];
  function highlightGenes(view, ids, on) {
    ids.forEach(function (id) {
      const c = view.colOf.get(id);
      if (c !== undefined && geneNodes[c]) geneNodes[c].classList.toggle("hl", on);
    });
  }

  // ---- Main render ----------------------------------------------------------
  function render() {
    selectDataset(state.dataset);
    hideTip(); // nodes under the pointer are about to be replaced
    writeHash();
    const view = refView();
    const rep = view.rep;
    document.getElementById("org-name").textContent = ref.display_name;
    document.getElementById("replicon-name").textContent = ref.replicons.length > 1 ? "(" + rep.name + ")" : "";

    const svg = document.getElementById("main");
    svg.innerHTML = "";
    const triH = (N + 1) * DIAMOND_HH; // includes the self-correlation row along the base
    const triTop = 6, base = triTop + triH;

    // Operon tracks: which go above and which below the gene row.
    const tracks = D.operon_sets.filter(function (s) { return state.ops.has(s.key); }).map(function (s) { return trackLayout(s, view); });
    const above = [], below = [];
    tracks.forEach(function (t, k) {
      if (state.tracks === "above" || (state.tracks === "split" && k % 2 === 1)) above.push(t); else below.push(t);
    });
    const aboveH = above.reduce(function (h, t) { return h + t.height + TRACK_GAP; }, 0);
    const geneY = base + 6 + aboveH + LANE_H;
    const belowStart = geneY + GENE_H + LANE_H;
    const belowH = below.reduce(function (h, t) { return h + t.height + TRACK_GAP; }, 0);
    const totalH = belowStart + belowH + 8;
    svg.setAttribute("width", WIDTH);
    svg.setAttribute("height", totalH);

    // Correlation triangle on a black ground.
    el("rect", { x: X0, y: triTop - 4, width: N * PITCH, height: triH + 8, fill: "#000" }, svg);
    const tri = el("g", {}, svg);
    const guides = el("g", { "pointer-events": "none" }, svg);
    geneNodes = [];
    for (let a = 0; a < N; a++) {
      for (let b = a; b < N; b++) {
        const ia = view.cols[a], ib = view.cols[b];
        if (ia === null || ib === null) continue;
        const d = b - a, r = d === 0 ? selfCorr(rep, ia) : corr(rep, ia, d);
        const cx = (centerX(a) + centerX(b)) / 2, cy = base - (d + 1) * DIAMOND_HH;
        const hw = PITCH / 2;
        const p = el("path", {
          d: "M" + cx + "," + (cy - DIAMOND_HH) + "L" + (cx + hw) + "," + cy + "L" + cx + "," + (cy + DIAMOND_HH) + "L" + (cx - hw) + "," + cy + "Z",
          fill: rampColor(r), class: "diamond",
        }, tri);
        const ga = rep.genes[ia], gb = rep.genes[ib];
        hover(p, function () {
          if (d === 0) return "<b>" + esc(ga.id) + "</b> with itself" + (r === null ? ": no expression data" : "");
          return "<b>" + esc(ga.id) + "</b> &times; <b>" + esc(gb.id) + "</b><br>Pearson r = " +
            (r === null ? "no data" : r.toFixed(3)) + " <span class='dim'>(" + esc(corrSet.name) + ")</span>" +
            (corrSet.scatter ? "<br><span class='dim'>click for scatter plot</span>" : "");
        }, function () {
          highlightGenes(view, [ga.id, gb.id], true);
          [a, b].forEach(function (c) {
            // Follow the diagonal through diamond centers to the gene's self-correlation
            // diamond, then drop straight down into the gene, so the line stays in its column.
            const gx = centerX(c), selfY = base - DIAMOND_HH;
            const pts = cx + "," + cy + " " + gx + "," + selfY + " " + gx + "," + geneY;
            el("polyline", { points: pts, fill: "none", stroke: "#333", "stroke-width": 2.4 }, guides); // visible on white
            el("polyline", { points: pts, fill: "none", stroke: "#fff", "stroke-width": 1.2, "stroke-dasharray": "3,2" }, guides);
          });
        }, function () { highlightGenes(view, [ga.id, gb.id], false); guides.innerHTML = ""; });
        if (d > 0) p.addEventListener("click", function () { openScatter(ga, gb, r); });
      }
    }

    // Tracks above (nearest the gene row first), then the gene row with its site lanes, then tracks below.
    let y = geneY - LANE_H;
    above.forEach(function (t) { y -= t.height + TRACK_GAP; drawTrack(svg, t, y, true, view); });
    view.cols.forEach(function (i, c) {
      if (i === null) return;
      const g = rep.genes[i];
      const node = drawGene(svg, g, c, geneY, GENE_PALETTE[c % GENE_PALETTE.length], g.strand === "+", "gene");
      geneNodes[c] = node;
      hover(node, function () { return geneHtml(g, c === HALF ? "<br><i>center gene</i>" : "<br><span class='dim'>click to center</span>"); });
      node.addEventListener("click", function () { state.center = i; render(); });
    });
    y = belowStart;
    below.forEach(function (t) { drawTrack(svg, t, y + TRACK_GAP, false, view); y += t.height + TRACK_GAP; });
    drawSites(svg, visibleSites(view), geneY, geneY + GENE_H);

    renderComparisons(view);
  }

  // ---- Comparison rows ------------------------------------------------------
  function chooseAnchor(c, view) {
    // The center gene's ortholog; otherwise the nearest gene in view that has one (plan section 6.5).
    const hasOrth = function (col) { const i = view.cols[col]; return i !== null && c.orth[view.rep.genes[i].id] !== undefined; };
    if (hasOrth(HALF)) return HALF;
    const center = view.rep.genes[view.cols[HALF]];
    const firstSet = D.operon_sets.find(function (s) { return state.ops.has(s.key); });
    const centerUnits = firstSet ? (firstSet.byGene.get(center.id) || []) : [];
    const sameOperon = function (col) {
      const id = view.rep.genes[view.cols[col]].id;
      return centerUnits.some(function (u) { return u.genes.indexOf(id) >= 0; });
    };
    for (let d = 1; d <= HALF; d++) {
      const left = hasOrth(HALF - d), right = hasOrth(HALF + d);
      if (left && right) {
        if (sameOperon(HALF - d) !== sameOperon(HALF + d)) return sameOperon(HALF - d) ? HALF - d : HALF + d;
        return center.strand === "+" ? HALF - d : HALF + d; // upstream of the center gene
      }
      if (left) return HALF - d;
      if (right) return HALF + d;
    }
    return null;
  }

  function renderComparisons(view) {
    const svg = document.getElementById("cmp");
    svg.innerHTML = "";
    const ROW_H = 58;
    svg.setAttribute("width", WIDTH);
    svg.setAttribute("height", D.comparisons.length * ROW_H + 6);
    const refCenter = view.rep.genes[view.cols[HALF]];
    D.comparisons.forEach(function (c, k) {
      const y = 6 + k * ROW_H;
      const notes = [];
      const anchorCol = chooseAnchor(c, view);
      if (anchorCol === null) {
        el("line", { x1: X0, x2: X0 + N * PITCH, y1: y + GENE_H / 2, y2: y + GENE_H / 2, stroke: "#999", "stroke-width": 2 }, svg);
        notes.push("no ortholog anchor in this region");
      } else {
        const refAnchor = view.rep.genes[view.cols[anchorCol]];
        const hit = c.index.get(c.orth[refAnchor.id]);
        const rep = c.replicons[hit.rep];
        const anchorGene = rep.genes[hit.idx];
        const reverse = state.flip && anchorGene.strand !== refAnchor.strand;
        const cols = neighborhood(rep, hit.idx, anchorCol, reverse);
        if (anchorCol !== HALF) notes.push("anchored on " + refAnchor.id + " (no ortholog of " + refCenter.id + ")");
        if (reverse) notes.push("reversed to match reference orientation");
        if (c.replicons.length > 1) notes.push(rep.name);
        cols.forEach(function (i, col) {
          if (i === null) return;
          const g = rep.genes[i];
          const refId = c.rev.get(g.id);
          const refCol = refId === undefined ? undefined : view.colOf.get(refId);
          const fill = refCol === undefined ? NO_ORTHOLOG : GENE_PALETTE[refCol % GENE_PALETTE.length];
          const forward = (g.strand === "+") !== reverse;
          const node = drawGene(svg, g, col, y, fill, forward, "cmp-gene");
          if (col === anchorCol && anchorCol !== HALF) {
            el("rect", { x: tileX(col) - 2, y: y - 3, width: TILE_W + 4, height: GENE_H + 6, fill: "none",
              stroke: "#c0392b", "stroke-width": 1.5, "stroke-dasharray": "4,2" }, svg);
          }
          hover(node, function () {
            return geneHtml(g, refId !== undefined ? "<br>ortholog of <b>" + esc(refId) + "</b>" : "<br><span class='dim'>no ortholog among reference genes in view</span>");
          });
        });
      }
      const label = el("text", { x: X0 + (N * PITCH) / 2, y: y + GENE_H + 16, "text-anchor": "middle", class: "rowname" }, svg);
      label.textContent = c.display_name;
      if (notes.length) {
        const t = el("tspan", { class: "rownote" }, label);
        t.textContent = "  (" + notes.join("; ") + ")";
      }
    });
  }

  // ---- Header: color scale and legend ----------------------------------------
  function renderScale() {
    const svg = document.getElementById("scale");
    svg.innerHTML = "";
    const x = 14, w = 330, h = 10;
    const steps = 80;
    for (let s = 0; s < steps; s++) {
      const r = CMIN + (s + 0.5) / steps * (CMAX - CMIN);
      el("rect", { x: x + s * w / steps, y: 2, width: w / steps + 0.5, height: h, fill: rampColor(r) }, svg);
    }
    const ticks = [];
    for (let v = Math.ceil(CMIN * 5) / 5; v <= CMAX + 1e-9; v += 0.2) ticks.push(Math.round(v * 10) / 10);
    ticks.forEach(function (v) {
      const tx = x + (v - CMIN) / (CMAX - CMIN) * w;
      el("line", { x1: tx, x2: tx, y1: 12, y2: 15, stroke: "#666" }, svg);
      const t = el("text", { x: tx, y: 25, "text-anchor": "middle", "font-size": 9, fill: "#444" }, svg);
      t.textContent = v;
    });
    el("rect", { x: 360, y: 2, width: 14, height: h, fill: NO_DATA }, svg);
    const nd = el("text", { x: 378, y: 11, "font-size": 9, fill: "#444" }, svg);
    nd.textContent = "no data";
  }

  function renderLegend() {
    // A miniature of the display: five genes, the triangle, one diamond traced back to its two genes.
    const svg = document.getElementById("legend");
    svg.innerHTML = "";
    const n = 5, p = 32, x0 = 30, hh = 9, base = 70;
    el("rect", { x: x0, y: base - n * hh - 3, width: n * p, height: n * hh + 6, fill: "#000" }, svg);
    const demo = [[0.9, 0.7, 0.2, -0.2], [0.8, 0.3, 0], [0.4, 0.1], [0.95]];
    for (let a = 0; a < n; a++) for (let b = a + 1; b < n; b++) {
      const cx = x0 + (a + b + 1) * p / 2, cy = base - (b - a) * hh;
      el("path", { d: "M" + cx + "," + (cy - hh) + "l" + p / 2 + "," + hh + "l" + -p / 2 + "," + hh + "l" + -p / 2 + "," + -hh + "z",
        fill: rampColor(demo[a][b - a - 1]), stroke: a === 0 && b === 3 ? "#fff" : "none", "stroke-width": 1.5 }, svg);
    }
    const cx = x0 + 2 * p, cy = base - 3 * hh;
    [0, 3].forEach(function (c) {
      const gx = x0 + c * p + p / 2;
      el("polyline", { points: cx + "," + cy + " " + gx + "," + base + " " + gx + "," + (base + 8),
        fill: "none", stroke: "#fff", "stroke-dasharray": "2,2" }, svg);
    });
    for (let c = 0; c < n; c++) {
      el("rect", { x: x0 + c * p + 2, y: base + 8, width: p - 4, height: 9, fill: GENE_PALETTE[c], stroke: "#333", "stroke-width": 0.6 }, svg);
    }
    el("rect", { x: x0 + 2, y: base + 21, width: 2 * p - 4, height: 4, fill: OPERON_PALETTE[3] }, svg);
    el("rect", { x: x0 + 2 * p + 2, y: base + 21, width: 3 * p - 4, height: 4, fill: OPERON_PALETTE[0] }, svg);
    const lines = ["diamond = correlation of the two", "genes at the ends of its diagonals;", "colored bars = predicted operons"];
    lines.forEach(function (s, k) {
      const t = el("text", { x: x0 + n * p / 2, y: base + 40 + k * 12, "text-anchor": "middle", "font-size": 9, fill: "#666" }, svg);
      t.textContent = s;
    });
  }

  // ---- Options and About panels ---------------------------------------------
  function checkbox(parent, label, checked, onChange) {
    const l = document.createElement("label");
    const i = document.createElement("input");
    i.type = "checkbox"; i.checked = checked;
    i.addEventListener("change", function () { onChange(i.checked); render(); });
    l.appendChild(i); l.appendChild(document.createTextNode(" " + label));
    parent.appendChild(l);
    return i;
  }
  function fieldset(parent, title) {
    const f = document.createElement("fieldset");
    const lg = document.createElement("legend");
    lg.textContent = title;
    f.appendChild(lg); parent.appendChild(f);
    return f;
  }
  function select(parent, label, options, value, onChange) {
    const l = document.createElement("label");
    l.appendChild(document.createTextNode(label + " "));
    const s = document.createElement("select");
    options.forEach(function (o) {
      const op = document.createElement("option");
      op.value = o[0]; op.textContent = o[1]; op.selected = o[0] === value;
      s.appendChild(op);
    });
    s.addEventListener("change", function () { onChange(s.value); renderScale(); renderLegend(); render(); });
    l.appendChild(s); parent.appendChild(l);
  }
  function setToggle(set, key) { return function (on) { if (on) set.add(key); else set.delete(key); }; }

  function renderOptions() {
    const body = document.getElementById("options-body");
    body.innerHTML = "";
    const ops = fieldset(body, "Operon predictions");
    D.operon_sets.forEach(function (s) {
      checkbox(ops, s.name + (s.kind === "builtin" ? " (heuristic)" : ""), state.ops.has(s.key), setToggle(state.ops, s.key));
    });
    select(ops, "Tracks", [["split", "split above and below"], ["below", "all below genes"], ["above", "all above genes"]],
      state.tracks, function (v) { state.tracks = v; });

    const sites = fieldset(body, "Transcript sites");
    D.site_sets.forEach(function (s) { checkbox(sites, s.name, state.sites.has(s.key), setToggle(state.sites, s.key)); });
    checkbox(sites, "Start sites", state.starts, function (v) { state.starts = v; });
    checkbox(sites, "Mapped 3' ends", state.ends, function (v) { state.ends = v; });
    checkbox(sites, "Antisense sites", state.antisense, function (v) { state.antisense = v; });
    if (siteConditions.size) {
      const conds = fieldset(body, "Site conditions");
      Array.from(siteConditions).sort().forEach(function (c) { checkbox(conds, c, state.conds.has(c), setToggle(state.conds, c)); });
    }
    const other = fieldset(body, "Display");
    if (D.correlations.datasets.length > 1) {
      select(other, "Expression data", D.correlations.datasets.map(function (d) {
        return [d.key, d.name + (d.samples ? " (" + d.samples + " samples)" : "")];
      }), state.dataset || D.correlations.default, function (v) { state.dataset = v; });
    }
    checkbox(other, "Reverse comparison rows to match reference orientation", state.flip, function (v) { state.flip = v; });
    select(other, "Color scale", [["original", "original (rainbow)"], ["viridis", "color-blind safe (viridis)"]],
      state.ramp, function (v) { state.ramp = v; });
  }

  function renderAbout() {
    const body = document.getElementById("about-body");
    const list = function (items) { return "<ul>" + items.map(function (s) { return "<li>" + esc(s) + "</li>"; }).join("") + "</ul>"; };
    body.innerHTML =
      "<p>Built " + esc(meta.built) + " with Operon Correlation Browser " + esc(meta.tool_version) + ".</p>" +
      list(meta.summary || []) +
      "<b>Correlation data</b>" + list(D.correlations.datasets.map(function (d) { return d.name + ": " + (d.source || ""); })) +
      "<b>Operon predictions</b>" + list(D.operon_sets.map(function (s) { return s.name + ": " + (s.source || ""); })) +
      "<b>Transcript sites</b>" + list(D.site_sets.map(function (s) { return s.name + ": " + (s.source || "") + " (coordinates on " + (s.genome_version || "?") + ")"; })) +
      "<b>Input files</b>" + list(meta.inputs || []) +
      "<b>Citations</b>" + list(meta.citations || []);
  }


  // ---- Scatter plot of two genes across samples -------------------------------
  // Per-sample values are loaded on demand from expr/<dataset>/ (script files, so this
  // also works from file://): samples.js once, then one chunk file per 100 genes.
  const CATEGORY_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b",
    "#e377c2", "#17becf", "#bcbd22", "#393b79", "#e7ba52", "#637939", "#ad494a", "#6b6ecf"];
  const GREY_CATEGORY = /^(other|uncategorized|all samples)/i;
  function categoryColors(names) {
    // Grey is reserved for catch-all categories so it never stands for a real condition.
    let j = 0;
    return names.map(function (n) { return GREY_CATEGORY.test(n) ? "#9a9a9a" : CATEGORY_COLORS[j++ % CATEGORY_COLORS.length]; });
  }
  const exprStore = {};   // dataset -> {samples, chunks: {idx: Int8Array}, waiting: {}}
  function store(ds) { return exprStore[ds] || (exprStore[ds] = { samples: null, chunks: {}, waiting: {} }); }
  function loadScript(src, key, ds, cb) {
    const st = store(ds);
    if (st.waiting[key]) { st.waiting[key].push(cb); return; }
    st.waiting[key] = [cb];
    const s = document.createElement("script");
    s.src = src;
    s.onerror = function () { const w = st.waiting[key]; delete st.waiting[key]; w.forEach(function (f) { f(new Error("could not load " + src)); }); };
    document.head.appendChild(s);
  }
  function settle(ds, key) {
    const st = store(ds), w = st.waiting[key] || [];
    delete st.waiting[key];
    w.forEach(function (f) { f(null); });
  }
  window.OCB_SAMPLES = function (ds, meta) { store(ds).samples = meta; settle(ds, "samples"); };
  window.OCB_EXPR_CHUNK = function (ds, idx, b64) {
    const bin = atob(b64), arr = new Int8Array(bin.length);
    for (let i = 0; i < bin.length; i++) arr[i] = bin.charCodeAt(i) << 24 >> 24;
    store(ds).chunks[idx] = arr;
    settle(ds, "chunk" + idx);
  };
  function geneValues(set, geneId, cb) {
    const sc = set.scatter, st = store(set.key);
    if (!sc.index) { sc.index = new Map(sc.genes.map(function (g, i) { return [g, i]; })); }
    const gi = sc.index.get(geneId);
    if (gi === undefined) { cb(null); return; }
    const ci = Math.floor(gi / sc.chunk), off = (gi % sc.chunk) * sc.n_samples;
    const done = function (err) {
      if (err) { cb(null, err); return; }
      const raw = st.chunks[ci], out = new Float32Array(sc.n_samples);
      for (let k = 0; k < sc.n_samples; k++) { const v = raw[off + k]; out[k] = v === -128 ? NaN : v / sc.scale; }
      cb(out);
    };
    if (st.chunks[ci]) done(null);
    else loadScript(sc.path + "/chunk_" + String(ci).padStart(4, "0") + ".js", "chunk" + ci, set.key, done);
  }
  function samplesMeta(set, cb) {
    const st = store(set.key);
    if (st.samples) cb(null); else loadScript(set.scatter.path + "/samples.js", "samples", set.key, cb);
  }
  function pearson(x, y, mask) {
    let n = 0, sx = 0, sy = 0;
    for (let i = 0; i < x.length; i++) if (mask(i)) { n++; sx += x[i]; sy += y[i]; }
    if (n < 3) return null;
    const mx = sx / n, my = sy / n;
    let sxy = 0, sxx = 0, syy = 0;
    for (let i = 0; i < x.length; i++) if (mask(i)) {
      const dx = x[i] - mx, dy = y[i] - my; sxy += dx * dy; sxx += dx * dx; syy += dy * dy;
    }
    return sxx > 0 && syy > 0 ? sxy / Math.sqrt(sxx * syy) : null;
  }

  function openScatter(ga, gb, r) {
    const set = corrSet;
    if (!set.scatter) return;
    const panel = document.getElementById("scatter");
    const body = document.getElementById("scatter-body");
    document.getElementById("scatter-title").innerHTML = "<b>" + esc(ga.id) + "</b>" + (ga.name ? " (" + esc(ga.name) + ")" : "") +
      " vs <b>" + esc(gb.id) + "</b>" + (gb.name ? " (" + esc(gb.name) + ")" : "") +
      " &nbsp; <span class='dim'>Pearson r = " + (r === null ? "no data" : r.toFixed(3)) + ", " + esc(set.name) + "</span>";
    body.innerHTML = "<p class='dim'>Loading expression values&hellip;</p>";
    panel.hidden = false;
    let x = null, y = null, pending = 3, failed = null;
    const step = function (err) { if (err) failed = err; if (--pending === 0) drawScatter(set, ga, gb, x, y, failed); };
    samplesMeta(set, step);
    geneValues(set, ga.id, function (v, err) { x = v; step(err); });
    geneValues(set, gb.id, function (v, err) { y = v; step(err); });
  }

  function drawScatter(set, ga, gb, x, y, err) {
    const body = document.getElementById("scatter-body");
    const meta = store(set.key).samples;
    if (err || !x || !y || !meta) {
      body.innerHTML = "<p>Per-sample values are not available for this gene pair" + (err ? " (" + esc(err.message) + ")" : "") + ".</p>";
      return;
    }
    body.innerHTML = "";
    const hidden = new Set();
    const colors = categoryColors(meta.categories);
    const W = 440, H = 440, M = 46;
    const ok = function (i) { return !isNaN(x[i]) && !isNaN(y[i]); };
    let lo = Infinity, hi = -Infinity;
    for (let i = 0; i < x.length; i++) if (ok(i)) { lo = Math.min(lo, x[i], y[i]); hi = Math.max(hi, x[i], y[i]); }
    const pad = (hi - lo) * 0.04 || 1; lo -= pad; hi += pad;
    const sx = function (v) { return M + (v - lo) / (hi - lo) * (W - M - 10); };
    const sy = function (v) { return H - M - (v - lo) / (hi - lo) * (H - M - 10); };
    const wrap = document.createElement("div"); wrap.className = "scatter-wrap"; body.appendChild(wrap);
    const svg = el("svg", { width: W, height: H, class: "scatter-svg" });
    wrap.appendChild(svg);
    const legend = document.createElement("div"); legend.className = "scatter-legend"; wrap.appendChild(legend);
    const note = document.createElement("p"); note.className = "dim scatter-note"; body.appendChild(note);

    function draw() {
      svg.innerHTML = "";
      // axes and ticks (same scale on both axes, so the diagonal means equal change)
      el("line", { x1: M, y1: H - M, x2: W - 10, y2: H - M, stroke: "#999" }, svg);
      el("line", { x1: M, y1: 10, x2: M, y2: H - M, stroke: "#999" }, svg);
      el("line", { x1: sx(lo), y1: sy(lo), x2: sx(hi), y2: sy(hi), stroke: "#ddd", "stroke-dasharray": "4,3" }, svg);
      const step = Math.max(0.5, Math.ceil((hi - lo) / 6));
      for (let v = Math.ceil(lo / step) * step; v <= hi; v += step) {
        el("text", { x: sx(v), y: H - M + 14, "text-anchor": "middle", "font-size": 10, fill: "#666" }, svg).textContent = v;
        el("text", { x: M - 6, y: sy(v) + 3, "text-anchor": "end", "font-size": 10, fill: "#666" }, svg).textContent = v;
      }
      el("text", { x: (M + W) / 2, y: H - 10, "text-anchor": "middle", "font-size": 12 }, svg).textContent = ga.id + (ga.name ? " (" + ga.name + ")" : "");
      const yl = el("text", { x: 14, y: (H - M) / 2, "text-anchor": "middle", "font-size": 12, transform: "rotate(-90 14 " + (H - M) / 2 + ")" }, svg);
      yl.textContent = gb.id + (gb.name ? " (" + gb.name + ")" : "");
      const pts = el("g", {}, svg);
      for (let i = 0; i < x.length; i++) {
        if (!ok(i) || hidden.has(meta.category[i])) continue;
        const c = el("circle", { cx: sx(x[i]), cy: sy(y[i]), r: 2.6, fill: colors[meta.category[i]], "fill-opacity": 0.7 }, pts);
        c.dataset.i = i;
      }
      const shown = function (i) { return ok(i) && !hidden.has(meta.category[i]); };
      const rv = pearson(x, y, shown);
      let n = 0; for (let i = 0; i < x.length; i++) if (shown(i)) n++;
      note.textContent = "Values are as used for the correlation (" + (set.source || set.name) +
        "). Shown: " + n + " samples, r = " + (rv === null ? "n/a" : rv.toFixed(3)) +
        ". Click a category to hide or show it; the r in each row is within that category alone.";
    }
    svg.addEventListener("mousemove", function (e) {
      const t = e.target;
      if (t.tagName !== "circle") { hideTip(); return; }
      const i = +t.dataset.i;
      showTip(e, "<b>" + esc(meta.ids[i]) + "</b> " + esc(meta.gse[i] || "") + "<br>" + esc(meta.title[i] || "") +
        "<br><span class='dim'>" + esc(meta.categories[meta.category[i]]) + "</span><br>" +
        esc(ga.id) + ": " + x[i].toFixed(2) + ", " + esc(gb.id) + ": " + y[i].toFixed(2));
    });
    svg.addEventListener("mouseleave", hideTip);

    // Legend: one row per category with its count and within-category r.
    const rows = meta.categories.map(function (name, k) {
      const inCat = function (i) { return ok(i) && meta.category[i] === k; };
      let n = 0; for (let i = 0; i < x.length; i++) if (inCat(i)) n++;
      return { k: k, name: name, n: n, r: pearson(x, y, inCat) };
    }).filter(function (row) { return row.n > 0; }).sort(function (a, b) { return b.n - a.n; });
    const head = document.createElement("div"); head.className = "legend-head";
    head.innerHTML = "<span>Condition</span><span>n</span><span>r</span>";
    legend.appendChild(head);
    rows.forEach(function (row) {
      const item = document.createElement("button");
      item.type = "button"; item.className = "legend-row";
      item.innerHTML = "<span class='sw' style='background:" + colors[row.k] + "'></span>" +
        "<span class='nm'>" + esc(row.name) + "</span><span class='num'>" + row.n + "</span><span class='num'>" +
        (row.r === null ? "&ndash;" : row.r.toFixed(2)) + "</span>";
      item.addEventListener("click", function () {
        if (hidden.has(row.k)) hidden.delete(row.k); else hidden.add(row.k);
        item.classList.toggle("off", hidden.has(row.k));
        draw();
      });
      legend.appendChild(item);
    });
    draw();
  }
  function closeScatter() { document.getElementById("scatter").hidden = true; hideTip(); }
  document.getElementById("scatter-close").addEventListener("click", closeScatter);
  document.getElementById("scatter").addEventListener("click", function (e) { if (e.target.id === "scatter") closeScatter(); });
  document.addEventListener("keydown", function (e) { if (e.key === "Escape") closeScatter(); });

  // ---- Navigation and search ------------------------------------------------
  function move(step) {
    const rep = ref.replicons[state.rep], n = rep.genes.length;
    let c = state.center + step;
    c = rep.topology === "linear" ? Math.max(0, Math.min(n - 1, c)) : ((c % n) + n) % n;
    state.center = c;
    render();
  }
  document.querySelectorAll("#nav button").forEach(function (b) {
    b.addEventListener("click", function () { move(parseInt(b.dataset.step, 10)); });
  });
  document.getElementById("search").addEventListener("submit", function (e) {
    e.preventDefault();
    const q = document.getElementById("search-box").value.trim().toLowerCase();
    const msg = document.getElementById("search-msg");
    const hit = geneLookup.get(q);
    if (!hit) { msg.textContent = q ? "No gene “" + q + "” in " + ref.display_name : ""; return; }
    msg.textContent = "";
    state.rep = hit.rep; state.center = hit.idx;
    render();
  });
  window.addEventListener("hashchange", function () { readHash(); renderOptions(); render(); });

  // ---- Start ------------------------------------------------------------------
  readHash();
  renderScale();
  renderLegend();
  renderOptions();
  renderAbout();
  render();
  window.OCB_VIEWER = { state: state, render: render, move: move }; // for scripted checks
})();
