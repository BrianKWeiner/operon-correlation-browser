/*
 * Operon Correlation Browser viewer.
 *
 * Plain JavaScript, no framework, no build step. Reads window.OCB_DATA (written
 * by `ocb build` into data.js) and draws everything as SVG. Layout, top to bottom:
 * correlation triangle (with the color key in its empty upper corners), operon tracks
 * and start-site lane, reference gene row, reverse-strand site lane and more operon
 * tracks, then one row per comparison genome.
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
  const ARROW = 11;           // length of arrow point
  const X0 = 96;              // left margin, holds operon track labels
  const DIAMOND_HH = 18;      // diamond half-height (the original squashes diamonds vertically)
  const SUBROW_H = 5, SUBROW_GAP = 2, TRACK_GAP = 4;
  const LANE_H = 16;          // height of each transcript-site lane
  const NAME_H = 11;          // gene-name line under the reference row
  const NO_DATA = "#5c5c5c";
  const NO_ORTHOLOG = "#000000";

  // Gene palette chosen by search in OKLab space (one color per 24-degree hue sector):
  // maximizes the smallest color difference between any two of the 15 genes in view, also
  // under simulated deuteranopia and protanopia (Machado 2009); lightness stays high enough
  // for black labels and well away from the black "no ortholog" tile; ordered so each gene
  // differs most from its nearest three neighbors. Colors 16-31 serve wider views.
  const GENE_PALETTE = [
    "#e2b75c", "#45fafc", "#ed8da5", "#d5e89d", "#6ebefd", "#c772f6", "#d58777", "#85e3c6",
    "#9898cf", "#b3e22b", "#e770a9", "#5bd8fb", "#ea7d2e", "#53dc91", "#cda6d6",
    "#dd9f6b", "#eb9a04", "#78fbc5", "#96fd5a", "#bbdd72", "#fcbda7", "#eaa9bb", "#84d6da",
    "#ff60c7", "#b98eed", "#ddbc1a", "#8ff4e0", "#3ecb82", "#49ba4e", "#b7a0e4", "#48b68a",
  ];
  // Operon bars alternate two grays, as in the original, so strong color stays with correlation.
  const OPERON_PALETTE = ["#4d4d4d", "#a3a3a3"];
  const RAMPS = {
    // MATLAB "jet": dark blue, blue, cyan, green, yellow, orange, red, dark red.
    original: [[0, "#00008f"], [0.125, "#0000ff"], [0.375, "#00ffff"], [0.5, "#80ff80"],
               [0.625, "#ffff00"], [0.75, "#ff8000"], [0.875, "#ff0000"], [1, "#800000"]],
    // Diverging blue-white-red (ColorBrewer RdBu), color-blind safe, white at r = 0.
    diverging: [[0, "#2166ac"], [0.25, "#67a9cf"], [0.5, "#f7f7f7"], [0.75, "#ef8a62"], [1, "#b2182b"]],
    // "Correlation vs typical": purple-white-green (ColorBrewer PRGn), distinct from both r scales.
    resid: [[0, "#762a83"], [0.25, "#af8dc3"], [0.5, "#f7f7f7"], [0.75, "#7fbf7b"], [1, "#1b7837"]],
  };
  const RAMP_DOMAIN = { diverging: [-1, 1] }; // others use the build's color_min..color_max
  const RESID_DOMAIN = [-0.5, 0.5];           // r minus typical r (95% of |differences| are below 0.35)
  const GAP_BINS = [0, 21, 51, 101, 201, 501]; // neighbors' expected r also depends on the gap (bp)
  const SITE_COLOR = { start: "#1a7a34", end: "#b2182b" };
  const EXPECTED_WINDOW = { start: 500, end: 300 }; // bp around operon ends counted as "expected"

  const meta = D.meta;
  // NV genes are visible. While a recentering animates, the view is drawn wider (N columns,
  // centered on column HALF) and slides under a fixed window; otherwise N = NV, HALF = HALFV.
  const NV = meta.genes_in_view;
  const HALFV = (NV - 1) >> 1;
  const CMIN = meta.color_min, CMAX = meta.color_max;
  const WIDTHV = 2 * X0 + NV * PITCH;
  let N = NV, HALF = HALFV, WIDTH = WIDTHV;
  document.documentElement.style.setProperty("--fig-w", (WIDTH + 32) + "px");
  document.documentElement.style.setProperty("--x0", (100 * X0 / WIDTH).toFixed(3) + "%");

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

  // Gene pairs that share long stretches of DNA sequence (their r is partly technical).
  const similar = new Map(); // "rep|a|b" (a < b) -> shared fraction of 25-mers
  (D.similar_pairs || []).forEach(function (p) { similar.set(p[0] + "|" + p[1] + "|" + p[2], p[3]); });
  function similarOf(r, ia, ib) { return similar.get(r + "|" + Math.min(ia, ib) + "|" + Math.max(ia, ib)); }
  // Junction features between same-strand neighbors, keyed "upstream|downstream".
  const JX = D.junctions || null;
  const JX_FEATURES = ["start", "antisense", "terminator", "readthrough"];
  const jxFeatures = JX ? JX_FEATURES.filter(function (f) { return JX.features.indexOf(f) >= 0; }) : [];
  const geneTables = D.gene_tables || [];
  const REG = D.regulators || null;   // TF binding, perturbation effect and TF-target correlation
  // What the site track is called. Motif scans are predictions; ChIP peaks are
  // measurements, and labelling the second "predicted" would misreport the evidence.
  const SITES_LABEL = (REG && REG.sites_label) || "Predicted binding sites";
  /** Find a reference gene by id across replicons: {rep, idx, gene} or null. */
  function findRefGene(id) {
    for (let r = 0; r < ref.replicons.length; r++) {
      const k = ref.replicons[r].index.get(id);
      if (k !== undefined) return { rep: r, idx: k, gene: ref.replicons[r].genes[k] };
    }
    return null;
  }

  // ---- State, kept in the URL hash -------------------------------------------
  function defaults() {
    return {
      rep: 0,
      center: 0,
      ops: new Set(D.operon_sets.map(function (s) { return s.key; })),
      sites: new Set(), // transcript sites are off by default (dense); turned on in Display options
      starts: true, ends: true, antisense: true,
      conds: new Set(siteConditions),
      flip: meta.auto_flip !== false,
      ramp: "original",
      dataset: D.correlations.default,
      color: "r",          // "r", or "resid": r minus the r expected at that distance and orientation
      simMark: false,      // hatch diamonds of gene pairs that share long stretches of sequence
      ctest: false,        // condition-class test in scatter plots (exploratory)
      jx: new Set(),       // junction features shown in the strip under the genes
      tfsites: false,      // predicted regulator binding sites in promoters
      tfsAll: false,       // include regulators whose predictions are rarely confirmed
    };
  }
  const state = defaults();
  let hashMiss = null; // gene named in the URL that does not exist

  function sameSet(a, b) { return a.size === b.size && Array.from(a).every(function (x) { return b.has(x); }); }

  function readHash() {
    const parts = decodeURIComponent(location.hash.replace(/^#/, "")).split("&");
    const keep = { rep: state.rep, center: state.center };
    Object.assign(state, defaults(), keep);
    hashMiss = null;
    if (parts[0]) {
      const hit = geneLookup.get(parts[0].toLowerCase());
      if (hit) { state.rep = hit.rep; state.center = hit.idx; } else hashMiss = parts[0];
    }
    parts.slice(1).forEach(function (p) {
      const kv = p.split("="), k = kv[0], v = kv[1] || "";
      const list = v ? v.split(",") : [];
      if (k === "ops") state.ops = new Set(list);
      else if (k === "sites") state.sites = new Set(list);
      else if (k === "cond") state.conds = new Set(list);
      else if (k === "flip") state.flip = v === "1";
      else if (k === "ramp" && RAMPS[v]) state.ramp = v;
      else if (k === "ds") state.dataset = v;
      else if (k === "st") state.starts = v === "1";
      else if (k === "en") state.ends = v === "1";
      else if (k === "as") state.antisense = v === "1";
      else if (k === "col" && v === "resid") state.color = v;
      else if (k === "sim") state.simMark = v === "1";
      else if (k === "ct") state.ctest = v === "1";
      else if (k === "jx") state.jx = new Set(list.filter(function (f) { return JX_FEATURES.indexOf(f) >= 0; }));
      else if (k === "tfs") state.tfsites = v === "1";
      else if (k === "tfsall") state.tfsAll = v === "1";
    });
  }

  function changedOptions() {
    const d = defaults();
    let n = 0;
    if (!sameSet(state.ops, d.ops)) n++;
    if (!sameSet(state.sites, d.sites)) n++;
    if (!sameSet(state.conds, d.conds)) n++;
    ["starts", "ends", "antisense", "flip", "ramp", "tracks", "color", "simMark", "ctest"].forEach(function (k) { if (state[k] !== d[k]) n++; });
    if (state.jx.size) n++;
    if (state.tfsites) n++;
    if (state.tfsAll) n++;
    if (corrSet.key && corrSet.key !== D.correlations.default) n++;
    return n;
  }

  /** Write the view into the URL. push=true makes a history entry (the center gene changed). */
  function writeHash(push) {
    const g = ref.replicons[state.rep].genes[state.center];
    const d = defaults();
    const parts = [g.id];
    if (!sameSet(state.ops, d.ops)) parts.push("ops=" + Array.from(state.ops).join(","));
    if (!sameSet(state.sites, d.sites)) parts.push("sites=" + Array.from(state.sites).join(","));
    if (!sameSet(state.conds, d.conds)) parts.push("cond=" + Array.from(state.conds).join(","));
    if (!state.starts) parts.push("st=0");
    if (!state.ends) parts.push("en=0");
    if (!state.antisense) parts.push("as=0");
    if (state.flip !== d.flip) parts.push("flip=" + (state.flip ? 1 : 0));
    if (state.ramp !== "original") parts.push("ramp=" + state.ramp);
    if (state.tfsites) parts.push("tfs=1");
    if (state.tfsAll) parts.push("tfsall=1");
    if (corrSet.key && corrSet.key !== D.correlations.default) parts.push("ds=" + corrSet.key);
    if (state.color !== "r") parts.push("col=" + state.color);
    if (state.simMark) parts.push("sim=1");
    if (state.ctest) parts.push("ct=1");
    if (state.jx.size) parts.push("jx=" + Array.from(state.jx).join(","));
    const h = "#" + parts.join("&");
    if (location.hash !== h) {
      if (push && location.hash) history.pushState(null, "", h); else history.replaceState(null, "", h);
    }
    document.title = g.id + (g.name ? " " + g.name : "") + " · " + ref.display_name + " · Operon Correlation Browser";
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
  function isDark(hex) { const c = hexToRgb(hex); return 0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2] < 110; }
  // ---- Guided tour ----------------------------------------------------------------
  // Each step points at something on the page and may move the view first. The tightly
  // co-expressed operons it visits are computed at build time, not hard-coded here.
  const TOUR_SPOTS = D.tour || [];
  let tourAt = -1;

  function tourSteps() {
    const steps = [
      { el: "#main", title: "The triangle",
        html: "Every diamond is the correlation between two genes across thousands of public "
          + "samples. The bottom row compares next-door neighbours; higher rows compare genes "
          + "further apart. <b>Red means they rise and fall together.</b>" },
      { el: "#genome-bar", title: "Where you are",
        html: "This bar is the whole chromosome. The red caret marks the genes on screen, and "
          + "the coloured marks are groups of neighbouring genes of one kind. Click a mark to "
          + "jump to it, or anywhere else to go to the nearest gene." },
      { el: "#nav .navgroup:not(.right)", title: "Going back",
        html: "These step back along the chromosome, by one gene, five or ten. "
          + "<b>Scrolling up anywhere over the figure does the same thing</b>, which is the "
          + "quickest way to walk a neighbourhood; the little mouse beside the arrows shows "
          + "which way its wheel turns." },
      { el: "#nav .navgroup.right", title: "Going forward",
        html: "The mirror image: forward by one, five or ten, or <b>scroll down over the "
          + "figure</b>. The arrows light up in the direction you are scrolling. You can also "
          + "click any gene to centre on it, or type a gene name, an Rv number or a product "
          + "(\"ATP synthase\") in the search box." },
      { el: "#ds-switch", title: "Which data",
        html: "The same genes, measured three ways: RNA-seq, microarrays, or both pooled. "
          + "Switching here redraws every diamond, so you can see which results survive a "
          + "change of technology." },
    ];
    TOUR_SPOTS.slice(0, 3).forEach(function (h, i) {
      steps.push({
        el: "#main", title: i === 0 ? "A real operon" : "Another one",
        go: h.middle,
        html: "<b>" + esc(h.first) + " to " + esc(h.last) + "</b>, " + h.n + " genes"
          + (h.names ? " (" + esc(h.names) + ")" : "") + ". Mean correlation between neighbours "
          + "<b>r = " + h.mean_r.toFixed(2) + "</b>, which is why the bottom row here is solid "
          + "red. " + esc(h.set) + " calls these one unit.",
      });
    });
    steps.push({ el: "#options-btn", title: "Everything else",
      html: "Display options add the extras: predicted binding sites, junction features, "
        + "promoter maps, and a colour mode that shows how far each pair sits from the typical "
        + "correlation at that spacing. All off by default." });
    steps.push({ el: null, title: "That's the tour",
      html: "Click a diamond for the samples behind it, or click the centred gene for its "
        + "protein domains, its orthologs and, if it is a regulator, what it binds." });
    return steps;
  }

  function tourShow(i) {
    const steps = tourSteps();
    if (i < 0 || i >= steps.length) { tourEnd(); return; }
    tourAt = i;
    const st = steps[i];
    const wrap = document.getElementById("tour");
    wrap.hidden = false;
    if (st.go) {
      const hit = findRefGene(st.go);
      if (hit) { state.rep = hit.rep; state.center = hit.idx; render(true); }
    }
    document.getElementById("tour-step").textContent = "Step " + (i + 1) + " of " + steps.length;
    document.getElementById("tour-title").textContent = st.title;
    document.getElementById("tour-text").innerHTML = st.html;
    document.getElementById("tour-back").disabled = i === 0;
    document.getElementById("tour-next").textContent = i === steps.length - 1 ? "Done" : "Next";
    const spot = document.getElementById("tour-spot"), card = document.getElementById("tour-card");
    const target = st.el ? document.querySelector(st.el) : null;
    if (target) {
      const b = target.getBoundingClientRect();
      const pad = 6;
      const h = Math.min(b.height, window.innerHeight * 0.52);
      spot.style.display = "block";
      spot.style.left = (b.left - pad) + "px";
      spot.style.top = (b.top - pad) + "px";
      spot.style.width = (b.width + 2 * pad) + "px";
      spot.style.height = (h + 2 * pad) + "px";
      const below = b.top + h + 18;
      const fits = below + 190 < window.innerHeight;
      card.style.top = (fits ? below : Math.max(12, b.top - 200)) + "px";
      card.style.left = Math.max(12, Math.min(window.innerWidth - 400,
        b.left + b.width / 2 - 190)) + "px";
    } else {
      spot.style.display = "none";
      card.style.top = "50%";
      card.style.left = "50%";
      card.style.transform = "translate(-50%, -50%)";
    }
    if (target) card.style.transform = "none";
    document.getElementById("tour-next").focus();
  }

  function tourEnd() {
    tourAt = -1;
    const wrap = document.getElementById("tour");
    if (wrap) wrap.hidden = true;
    const b = document.getElementById("tour-btn");
    if (b) b.focus();
  }

  (function initTour() {
    const btn = document.getElementById("tour-btn");
    if (!btn) return;
    btn.addEventListener("click", function () { tourShow(0); });
    // With the explanatory paragraph gone, the tour button is the only pointer to the tour, so
    // it asks for attention briefly on load. Once someone has opened the tour it stays quiet.
    let taken = false;
    try { taken = localStorage.getItem("ocb-tour-seen") === "1"; } catch (e) { taken = false; }
    if (!taken) {
      btn.classList.add("calling");
      setTimeout(function () { btn.classList.remove("calling"); }, 2600);
    }
    btn.addEventListener("click", function () {
      btn.classList.remove("calling");
      try { localStorage.setItem("ocb-tour-seen", "1"); } catch (e) { /* private window */ }
    });
    document.getElementById("tour-next").addEventListener("click", function () { tourShow(tourAt + 1); });
    document.getElementById("tour-back").addEventListener("click", function () { tourShow(tourAt - 1); });
    document.getElementById("tour-end").addEventListener("click", tourEnd);
    document.addEventListener("keydown", function (e) {
      if (tourAt < 0) return;
      if (e.key === "Escape") { e.preventDefault(); tourEnd(); }
      else if (e.key === "ArrowRight") { e.preventDefault(); tourShow(tourAt + 1); }
      else if (e.key === "ArrowLeft" && tourAt > 0) { e.preventDefault(); tourShow(tourAt - 1); }
    });
    window.addEventListener("resize", function () { if (tourAt >= 0) tourShow(tourAt); });
  })();

  // ---- Light and dark -------------------------------------------------------------
  function applyTheme(mode) {
    document.documentElement.setAttribute("data-theme", mode);
    const b = document.getElementById("theme-btn");
    if (b) {
      b.setAttribute("aria-pressed", mode === "dark" ? "true" : "false");
      b.title = mode === "dark" ? "Switch to light" : "Switch to dark";
    }
    try { localStorage.setItem("ocb-theme", mode); } catch (e) { /* private window */ }
  }
  (function initTheme() {
    let mode = null;
    try { mode = localStorage.getItem("ocb-theme"); } catch (e) { /* private window */ }
    if (!mode) {
      mode = window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches
        ? "dark" : "light";
    }
    applyTheme(mode);
    const b = document.getElementById("theme-btn");
    if (b) {
      b.addEventListener("click", function () {
        const now = document.documentElement.getAttribute("data-theme") === "dark" ? "light" : "dark";
        applyTheme(now);
        render();
      });
    }
  })();

  function residMode() { return state.color === "resid" && !!corrSet.key; }
  /** Genes this data set never measured, so every diamond touching them is blank. */
  /**
   * Some Rv numbers survive from the first H37Rv annotation but no longer carry a protein: the
   * record either tags them /pseudo or keeps a bare gene entry with no coding sequence at all
   * (Rv2280 is one of these). Either way there is often nothing for an expression study to
   * measure, so the gene says what it is rather than leaving an empty plot unexplained.
   */
  function pseudoKind(g) {
    if (!g) return null;
    if (g.pseudo || g.type === "pseudogene") {
      return { label: "PSEUDOGENE",
               why: "The annotation tags " + g.id + " as a pseudogene: a disrupted copy that is " +
                    "no longer expected to make a working protein." };  // fmt: skip
    }
    if (g.type === "gene") {
      return { label: "PSEUDOGENE",
               why: "The annotation keeps a gene entry for " + g.id + " but no coding sequence, " +
                    "so it carries no protein and no product. It is an Rv number held over from " +
                    "the original annotation." };  // fmt: skip
    }
    return null;
  }
  function pseudoBadge(g) {
    const k = pseudoKind(g);
    return k ? "<span class='pseudo-badge' title='" + esc(k.why) + "'>" + k.label + "</span> " : "";
  }

  function noDataSet() {
    if (!corrSet._nodata) {
      corrSet._nodata = new Set(corrSet.no_data || []);
    }
    return corrSet._nodata;
  }
  function missingIn(ga, gb) {
    const nd = noDataSet();
    const out = [];
    if (nd.has(ga.id)) out.push(ga);
    if (gb && gb !== ga && nd.has(gb.id)) out.push(gb);
    return out;
  }
  function missingText(ga, gb) {
    const m = missingIn(ga, gb);
    if (!m.length) return "";
    const names = m.map(function (g) {
      return g.id + (g.name ? " " + g.name : "") + (g.type && g.type !== "CDS" ? " (" + g.type + ")" : "");
    });
    return names.join(" and ") + (m.length > 1 ? " are" : " is") +
      " not measured in " + (corrSet.short_name || corrSet.name);
  }
  function rampDomain() { return residMode() ? RESID_DOMAIN : RAMP_DOMAIN[state.ramp] || [CMIN, CMAX]; }
  function rampColor(r) {
    if (r === null || r === undefined) return NO_DATA;
    const stops = RAMPS[residMode() ? "resid" : state.ramp], dom = rampDomain();
    const t = Math.max(0, Math.min(1, (r - dom[0]) / (dom[1] - dom[0])));
    for (let i = 1; i < stops.length; i++) {
      if (t <= stops[i][0]) {
        const a = stops[i - 1], b = stops[i], f = (t - a[0]) / (b[0] - a[0]);
        const ca = hexToRgb(a[1]), cb = hexToRgb(b[1]);
        return "rgb(" + ca.map(function (v, k) { return Math.round(v + f * (cb[k] - v)); }).join(",") + ")";
      }
    }
    return stops[stops.length - 1][1];
  }
  function diamondFill(r) { return r === null || r === undefined ? "url(#nodata)" : rampColor(r); }
  /** Color of the reference gene shown at a column. Colors follow genes, not columns, so a
   *  gene keeps its color when the view moves: the gene's position along the replicon
   *  (unwrapped from the center, so the window stays distinct across the origin) picks the
   *  palette entry. Any 15 consecutive genes get 15 different colors. */
  const PAL_N = Math.max(15, NV);
  function colColor(col) {
    const k = ((state.center + col - HALF) % PAL_N + PAL_N) % PAL_N;
    return GENE_PALETTE[k % GENE_PALETTE.length];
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

  // ---- Expected r: the genome-wide median for pairs alike in distance and orientation ----
  // Distance in genes, orientation (same strand, convergent or divergent) and, for neighbors,
  // the intergenic gap. "Unexpected coupling" colors r minus this value, so pairs that are more
  // or less coupled than their spacing alone predicts stand out.
  function orientOf(ga, gb) { return ga.strand === gb.strand ? "s" : ga.strand === "+" ? "c" : "v"; }
  function gapOf(rep, ga, gb) {
    let gap = gb.start - ga.end - 1;
    if (gap < -rep.length / 2) gap += rep.length; // across the origin
    return gap;
  }
  function gapBin(gap) { let b = 0; while (b < GAP_BINS.length && gap >= GAP_BINS[b]) b++; return b; }
  function expectedTable(set) {
    if (set._expected) return set._expected;
    const groups = new Map();
    const add = function (key, v) { if (!groups.has(key)) groups.set(key, []); groups.get(key).push(v); };
    ref.replicons.forEach(function (rep) {
      const band = set.bands[rep.id];
      if (!band) return;
      const n = rep.genes.length, circ = rep.topology !== "linear";
      for (let i = 0; i < n; i++) {
        for (let d = 1; d <= set.k; d++) {
          let j = i + d;
          if (j >= n) { if (!circ) break; j -= n; }
          const v = band[i][d - 1];
          if (v === null || v === undefined) continue;
          const ga = rep.genes[i], gb = rep.genes[j], o = orientOf(ga, gb);
          add(String(d), v);
          add(d + o, v);
          if (d === 1) add(d + o + gapBin(gapOf(rep, ga, gb)), v);
        }
      }
    });
    const med = new Map();
    groups.forEach(function (vs, key) {
      if (vs.length < 20) return;
      vs.sort(function (a, b) { return a - b; });
      const m = vs.length >> 1;
      med.set(key, vs.length % 2 ? vs[m] : (vs[m - 1] + vs[m]) / 2);
    });
    set._expected = med;
    return med;
  }
  function expectedR(rep, i, j, d) {
    if (!corrSet.key || d < 1) return null;
    const t = expectedTable(corrSet), ga = rep.genes[i], gb = rep.genes[j], o = orientOf(ga, gb);
    const v = d === 1 ? t.get(d + o + gapBin(gapOf(rep, ga, gb))) : undefined;
    if (v !== undefined) return v;
    if (t.has(d + o)) return t.get(d + o);
    return t.has(String(d)) ? t.get(String(d)) : null;
  }

  // ---- Protein annotation (Pfam domains, COGs), optional --------------------------
  const ANN = D.annotation || null;
  function annOf(genomeKey, id) { return ANN && ANN.genes[genomeKey] ? ANN.genes[genomeKey][id] || null : null; }

  // ---- Tooltip --------------------------------------------------------------
  const tip = document.getElementById("tip");
  function placeTip(x0, y0, html) {
    tip.innerHTML = html;
    tip.style.display = "block";
    const pad = 14, w = tip.offsetWidth, h = tip.offsetHeight;
    let x = x0 + pad, y = y0 + pad;
    if (x + w > window.innerWidth) x = x0 - w - pad;
    if (y + h > window.innerHeight) y = y0 - h - pad;
    tip.style.left = Math.max(4, x) + "px"; tip.style.top = Math.max(4, y) + "px";
  }
  function showTip(evt, html) { placeTip(evt.clientX, evt.clientY, html); }
  function showTipAt(node, html) { const b = node.getBoundingClientRect(); placeTip(b.right - 6, b.top + b.height / 2, html); }
  function hideTip() { tip.style.display = "none"; }
  const srStatus = document.getElementById("sr-status");
  function announce(html) { const t = document.createElement("div"); t.innerHTML = html.replace(/<br>|<hr>/g, ". "); srStatus.textContent = t.textContent; }
  /** Hover and keyboard focus show the same information. */
  function hover(node, htmlFn, onEnter, onLeave) {
    node.addEventListener("mousemove", function (e) { showTip(e, htmlFn()); });
    node.addEventListener("mouseenter", function () { if (onEnter) onEnter(); });
    node.addEventListener("mouseleave", function () { hideTip(); if (onLeave) onLeave(); });
    node.addEventListener("focus", function () { if (onEnter) onEnter(); const h = htmlFn(); showTipAt(node, h); announce(h); });
    node.addEventListener("blur", function () { hideTip(); if (onLeave) onLeave(); });
  }
  function geneHtml(g, extra, genomeKey) {
    const an = annOf(genomeKey || ref.key, g.id);
    let annLine = "";
    if (an) {
      const bits = [];
      if (an[1] && ANN.cog[an[1]]) bits.push("COG " + esc(an[1].replace(/^COG/, "")) + " [" + esc(ANN.cog[an[1]][1]) + "] " + esc(ANN.cog[an[1]][0]));
      if (an[2].length) bits.push("Pfam: " + an[2].map(function (d) { return esc((ANN.pfam[d[0]] || [d[0]])[0]); }).join(", "));
      if (bits.length) annLine = "<br><span class='dim'>" + bits.join("<br>") + "</span>";
    }
    return "<b>" + esc(g.id) + "</b>" + (g.name ? " (" + esc(g.name) + ")" : "") +
      "<br>" + esc(g.product || "") + annLine +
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
  function drawGene(parent, g, col, y, fill, forward, cls, label) {
    const grp = el("g", { class: cls }, parent);
    const x = tileX(col);
    el("path", { d: arrowPath(x, y, forward), fill: fill }, grp);
    const text = label || g.id;
    const t = el("text", {
      x: x + TILE_W / 2 + (forward ? -ARROW / 3 : ARROW / 3), y: y + GENE_H / 2 + 4,
      "text-anchor": "middle", "font-size": 9, "font-weight": "bold", fill: isDark(fill) ? "#fff" : "#000",
    }, grp);
    t.textContent = text;
    if (text.length * 5.8 > TILE_W - ARROW - 4) { t.setAttribute("textLength", TILE_W - ARROW - 6); t.setAttribute("lengthAdjust", "spacingAndGlyphs"); }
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

  /** One coloured letter standing in for an operon track's name, drawn at (x, cy). */
  function trackGlyph(g, letter, color, x, cy) {
    const t = el("text", { x: x + 9, y: cy + 3.6, "text-anchor": "middle", "font-size": 11,
                           "font-weight": 700, fill: color || "var(--ink-2)" }, g);  // fmt: skip
    t.textContent = letter || "?";
  }

  /** Small chevrons inside an operon bar, pointing the way the unit is transcribed. */
  function unitChevrons(g, b, x1, x2, ry, view) {
    const first = b.unit.genes
      .map(function (id) { const k = view.rep.index.get(id); return k === undefined ? null : view.rep.genes[k]; })
      .filter(Boolean)[0];  // fmt: skip
    if (!first) return;
    const fwd = first.strand === "+";
    const midY = ry + SUBROW_H / 2, half = SUBROW_H / 2 - 0.6, step = 15;
    for (let x = x1 + 7; x < x2 - 5; x += step) {
      const tip = fwd ? x + 2.6 : x - 2.6;
      el("path", { d: "M" + (fwd ? x - 2.6 : x + 2.6) + "," + (midY - half) +
                      "L" + tip + "," + midY + "L" + (fwd ? x - 2.6 : x + 2.6) + "," + (midY + half),
                   fill: "none", stroke: "var(--fig-bg)", "stroke-width": 1.2,
                   "stroke-opacity": 0.95, "stroke-linecap": "round",
                   "pointer-events": "none" }, g);  // fmt: skip
    }
  }

  function drawTrack(svg, tl, y, nearAbove, view) {
    // nearAbove: track sits above the gene row, so sub-row 0 is the lowest (nearest the genes).
    const pinHost = svg.querySelector(":scope > g.pin") || svg;
    const host = tl.set.url ? el("a", { href: tl.set.url, target: "_blank", rel: "noopener", class: "tracklink" }, pinHost) : pinHost;
    // The left margin is narrow and these names are long, so each track is a small glyph.
    // Hovering gives the name and source; the glyph still links to the publication.
    const cy = y + tl.height / 2;
    const g = el("g", { class: "trackicon", role: "img", tabindex: tl.set.url ? "0" : "-1" }, host);
    trackGlyph(g, tl.set.letter || (tl.set.name || "?").charAt(0).toUpperCase(),
               tl.set.color, X0 - 28, cy);  // fmt: skip
    const hh = Math.max(8, Math.min(16, tl.height));
    el("rect", { x: X0 - 32, y: cy - hh / 2, width: 28, height: hh, fill: "transparent" }, g);
    g.setAttribute("aria-label", tl.set.name + (tl.set.url ? ", opens the publication" : ""));
    hover(g, function () {
      return "<b>" + esc(tl.set.name) + "</b>" +
        (tl.set.source ? "<br>" + esc(tl.set.source) : "") +
        (tl.set.url ? "<br><span class='dim'>click to open the publication</span>" : "");
    });
    tl.bars.forEach(function (b) {
      const ry = nearAbove ? y + tl.height - (b.row + 1) * (SUBROW_H + SUBROW_GAP) + SUBROW_GAP : y + b.row * (SUBROW_H + SUBROW_GAP);
      const x1 = b.openLeft ? X0 : tileX(b.lo) + 2;
      const x2 = b.openRight ? X0 + N * PITCH : tileX(b.hi) + TILE_W - 2;
      // The bar takes its track's colour; neighbouring units alternate in lightness so they
      // stay apart, and chevrons inside show which way the unit is transcribed.
      const base = tl.set.color || b.unit.color;
      const pale = b.unit.color === OPERON_PALETTE[1];
      const bg = el("g", { class: "opbar-g" }, svg);
      const r = el("rect", { x: x1, y: ry, width: x2 - x1, height: SUBROW_H, fill: base,
                             "fill-opacity": pale ? 0.5 : 1, stroke: "var(--bar-edge)",
                             "stroke-width": 0.7, class: "opbar" }, bg);  // fmt: skip
      unitChevrons(bg, b, x1, x2, ry, view);
      hover(r, function () {
        const names = b.unit.genes.join(", ");
        return "<b>" + esc(tl.set.name) + "</b>: operon " + esc(b.unit.id) +
          (b.unit.condition ? " <span class='dim'>(" + esc(b.unit.condition) + ")</span>" : "") +
          "<br>" + b.unit.genes.length + " genes: " + esc(names) +
          "<br><span class='dim'>" + esc(tl.set.source || "") + "</span>" +
          "<br><span class='dim'>click to center this operon</span>";
      }, function () {
        highlightGenes(view, b.unit.genes, true);
        outlineUnit(view, b.unit.genes, true);
        outlineUnitGenes(view, b.unit.genes, true);
      }, function () {
        highlightGenes(view, b.unit.genes, false);
        outlineUnit(view, b.unit.genes, false);
        outlineUnitGenes(view, b.unit.genes, false);
      });
      r.setAttribute("tabindex", "0");
      r.setAttribute("role", "button");
      r.setAttribute("aria-label", tl.set.name + " operon " + b.unit.id + ", " + b.unit.genes.length + " genes. Press Enter to center it");
      r.addEventListener("click", function () { centerOperon(b.unit, view); });
      r.addEventListener("keydown", function (e) { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); centerOperon(b.unit, view); } });
    });
  }

  /** Center an operon: its middle gene (the left-middle one for an even count) goes to the center. */
  function centerOperon(unit, view) {
    const idxs = unit.genes.map(function (id) { return view.rep.index.get(id); })
      .filter(function (i) { return i !== undefined; }).sort(function (a, b) { return a - b; });
    if (!idxs.length) return;
    // A unit spanning the origin of a circular replicon: order it from its start across the origin.
    let k = 0;
    for (let j = 1; j < idxs.length; j++) if (idxs[j] - idxs[j - 1] > idxs.length + 50) k = j;
    const ordered = idxs.slice(k).concat(idxs.slice(0, k));
    const mid = ordered[(ordered.length - 1) >> 1];
    if (mid === state.center) return;
    const col = view.colOf.get(view.rep.genes[mid].id);
    if (col !== undefined) slideTo(mid, col);
    else { state.center = mid; render(true); }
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

  /** Why a similar-sequence pair's r may be technical, worded for the data set on screen. */
  function similarText(sim) {
    const kind = datasetIcon(corrSet);
    const why = kind === "microarray" ? "array probes can cross-hybridize" : kind === "rnaseq" ? "sequencing reads can map to both genes" :
      "array probes can cross-hybridize and sequencing reads can map to both genes";
    return "Similar sequence: the two genes share long stretches of DNA (" + Math.round(100 * sim) +
      "% of the shorter gene's 25-mers), so part of this correlation may be technical: " + why + ".";
  }

  // ---- Predicted regulator binding sites -----------------------------------------
  // A motif match in a promoter. Drawn only where its regulator is also in view or searched;
  // each mark carries how often that regulator's predictions were confirmed by the experiment.
  const TFS_H = 13;
  const TFS_MIN_PRECISION = 0.2;   // a fifth confirmed is still about 17x the chance rate
  function predShown(st) { return state.tfsAll || (st.prec || 0) >= TFS_MIN_PRECISION; }
  const predIndex = (function () {
    const by = new Map();
    if (REG && REG.sites) REG.sites.forEach(function (st) {
      if (!by.has(st.g)) by.set(st.g, []);
      by.get(st.g).push(st);
    });
    return by;
  })();
  function tfSitesOn() { return state.tfsites && REG && REG.sites && REG.sites.length > 0; }

  /** Genome position of a predicted site: its offset is relative to the target's start codon. */
  function predPos(st, gene) {
    return gene.strand === "+" ? gene.start + st.o : gene.end - st.o;
  }

  function drawPredicted(svg, view, y) {
    if (!tfSitesOn()) return;
    el("rect", { x: X0, y: y, width: N * PITCH, height: TFS_H, fill: "#faf6ee" }, svg);
    const mid = y + TFS_H / 2;
    view.cols.forEach(function (i, c) {
      if (i === null) return;
      const gene = view.rep.genes[i];
      const list = predIndex.get(gene.id);
      if (!list) return;
      list.forEach(function (st) {
        if (!predShown(st)) return;
        const m = siteX(view, predPos(st, gene), gene.strand);
        if (!m) return;
        const g = el("g", { class: "tfsite", role: "img", tabindex: "-1" }, svg);
        const conf = st.chip;
        // Confidence of this regulator's predictions sets the fill strength.
        const op = 0.35 + 0.65 * Math.min(1, (st.prec || 0) / 0.5);
        el("path", { d: "M" + m.x + "," + (mid - 4.5) + "L" + (m.x + 4) + "," + mid +
                        "L" + m.x + "," + (mid + 4.5) + "L" + (m.x - 4) + "," + mid + "Z",
                     fill: conf ? "#8a4b00" : "#c9a227", "fill-opacity": op,
                     stroke: conf ? "#5e3300" : "#a8861a", "stroke-width": conf ? 1.1 : 0.8 }, g);  // fmt: skip
        el("rect", { x: m.x - 6, y: y, width: 12, height: TFS_H, fill: "transparent" }, g);
        const tfGene = findRefGene(st.tf);
        const label = st.tf + (tfGene && tfGene.gene.name ? " " + tfGene.gene.name : "") +
          " site upstream of " + gene.id;
        g.setAttribute("aria-label", label);
        hover(g, function () { return predHtml(st, gene, tfGene); });
        g.addEventListener("click", function (e) {
          e.stopPropagation();
          if (tfGene) openScatter(tfGene.gene, gene, rOf(st), g);
        });
      });
    });
    const ky = el("text", { x: X0 - 6, y: mid + 3, "text-anchor": "end", class: "tracklabel" },
                  svg.querySelector(":scope > g.pin") || svg);  // fmt: skip
    ky.textContent = "predicted";
  }

  function rOf(st) {
    const k = corrSet && corrSet.key;
    return st.r && k && st.r[k] !== undefined ? st.r[k] : null;
  }

  function predHtml(st, gene, tfGene) {
    const r = rOf(st);
    const nm = tfGene && tfGene.gene.name ? " <i>" + esc(tfGene.gene.name) + "</i>" : "";
    const pct = st.prec === null || st.prec === undefined ? null : Math.round(100 * st.prec);
    // A site from a motif scan carries a matched sequence and a p value; one read straight
    // off a ChIP experiment carries neither, and calling it "predicted", quoting an empty
    // match or reporting a confirmation rate for it would all misreport the evidence.
    const measured = !st.seq && st.p === null;
    return "<b>" + esc(st.tf) + nm + "</b> " + (measured ? "binding site" : "predicted site") +
      "<br>upstream of <b>" + esc(gene.id) + "</b>" + (gene.name ? " <i>" + esc(gene.name) + "</i>" : "") +
      "<ul class='tip-list'>" +
      "<li>" + (st.o < 0 ? minus(st.o) + " nt before" : st.o + " nt into") + " the start codon, " +
        (st.s === "+" ? "same" : "opposite") + " orientation</li>" +
      (measured ? "" :
        "<li>match <code>" + esc(st.seq) + "</code>, p = " + (st.p === null ? "?" : st.p.toExponential(1).replace("-", "−")) + "</li>") +
      "<li>" + (measured ? "<b>measured in a binding experiment</b>" :
                st.chip ? "<b>also seen in the binding experiment</b>" :
                "not seen in the binding experiment") + "</li>" +
      (pct === null || measured ? "" : "<li>" + pct + "% of " + esc(st.tf) + "'s predicted sites were confirmed</li>") +
      (r === null ? "" : "<li>r = <b>" + minus(r.toFixed(2)) + "</b> with " + esc(st.tf) +
        " across " + esc(corrSet.name) + "; click for the scatter plot</li>") +
      "</ul>";
  }

  // ---- Junction strip: features of the junction between same-strand neighbors -----
  // Drawn in a light band of its own, with glyphs that differ from the mapped-site marks above:
  // a teal TSS arrow (solid head = leaderless, open head = leadered), a purple antisense TSS arrow,
  // a gray stem-loop for a predicted hairpin and a readthrough meter. Up to four glyphs sit in a
  // 2 x 2 grid centered on the gap between the two genes, so each belongs visibly to its junction.
  const JX_CELL = 11;              // grid cell (px)
  const JX_KEY_H = 14;             // key line under the strip
  const JX_COLOR = { start: "#0f766e", antisense: "#7b3294", terminator: "#374151", readthrough: "#2b6cb0" };
  const JX_NAME = { start: "TSS before the next gene (solid head = leaderless)", antisense: "antisense TSS in the gap",
    terminator: "predicted hairpin", readthrough: "readthrough (fill = share)" };
  function jxShown() { return jxFeatures.filter(function (f) { return state.jx.has(f); }); }
  function jxRows() { return jxShown().length > 2 ? 2 : 1; }
  function jxHeight() { return jxRows() * JX_CELL + 6; }
  /** The junction record for two neighbors in gene order, or null. */
  function junctionOf(ga, gb) {
    if (!JX || ga.strand !== gb.strand) return null;
    const key = ga.strand === "+" ? ga.id + "|" + gb.id : gb.id + "|" + ga.id;
    const row = JX.rows[key];
    return row ? { row: row, up: ga.strand === "+" ? ga : gb, down: ga.strand === "+" ? gb : ga } : null;
  }
  function minus(v) { return String(v).replace(/^-/, "−"); }
  /** One line per shown feature (plain words, no citations: those are on the options' checkboxes). */
  function junctionBits(j) {
    const r = j.row, bits = [], on = jxShown();
    if (on.indexOf("start") >= 0) bits.push(r.s === "leaderless" ? "leaderless TSS at the start codon of " + esc(j.down.id) :
      r.s === "leadered" ? "TSS 4–300 nt before " + esc(j.down.id) + " (leadered); co-transcription from upstream is still possible" :
      "no TSS mapped before " + esc(j.down.id));
    if (on.indexOf("antisense") >= 0) bits.push(r.a ? "antisense TSS in the gap" : "no antisense TSS in the gap");
    if (on.indexOf("terminator") >= 0) bits.push(r.t === "canonical" ? "predicted hairpin with U-tract, ΔG " + minus(r.tm) + " kcal/mol" :
      r.t === "noncanonical" ? "hairpin without U-tract only (ΔG " + minus(r.tm) + " kcal/mol; not drawn)" : "no hairpin predicted");
    if (on.indexOf("readthrough") >= 0) bits.push(r.rt === undefined ? "readthrough not measured" :
      r.rn !== undefined && r.rn < JX.readthrough_min_n ? "readthrough not shown: only " + r.rn + " molecules" :
      Math.round(100 * r.rt) + "% of " + (r.rn !== undefined ? r.rn.toLocaleString() + " " : "") + "transcripts from " + esc(j.up.id) + " read through");
    return bits;
  }
  function junctionHtml(j, short) {
    const bits = junctionBits(j);
    if (short) return "Between " + j.up.id + " and " + j.down.id + ": " + bits.join("; ").replace(/<[^>]+>/g, "");
    return "<b>Between " + esc(j.up.id) + " and " + esc(j.down.id) + "</b><ul class='tip-list'>" +
      bits.map(function (b) { return "<li>" + b + "</li>"; }).join("") + "</ul>" +
      "<span class='dim'>Definitions and sources: Display options, Junction features (hover a checkbox)</span>";
  }
  /** Draw one glyph in a cell centered at (cx, cy); fwd: transcription runs left to right. */
  function jxGlyph(g, f, r, cx, cy, fwd) {
    const dir = fwd ? 1 : -1, c = JX_COLOR[f];
    if (f === "start" && r.s) {
      const x0 = cx - 3.5 * dir, x1 = cx + 1.5 * dir;
      el("path", { d: "M" + x0 + "," + (cy + 5) + "V" + (cy - 2) + "H" + x1, fill: "none", stroke: c, "stroke-width": 1.5 }, g);
      if (r.s === "leaderless") el("path", { d: "M" + x1 + "," + (cy - 5) + "L" + (x1 + 4 * dir) + "," + (cy - 2) + "L" + x1 + "," + (cy + 1) + "Z", fill: c }, g);
      else el("path", { d: "M" + x1 + "," + (cy - 5) + "L" + (x1 + 4 * dir) + "," + (cy - 2) + "L" + x1 + "," + (cy + 1), fill: "none", stroke: c, "stroke-width": 1.3 }, g);
    } else if (f === "antisense" && r.a) {
      const x0 = cx + 3.5 * dir, x1 = cx - 1.5 * dir;
      el("path", { d: "M" + x0 + "," + (cy - 5) + "V" + (cy + 2) + "H" + x1, fill: "none", stroke: c, "stroke-width": 1.5 }, g);
      el("path", { d: "M" + x1 + "," + (cy - 1) + "L" + (x1 - 4 * dir) + "," + (cy + 2) + "L" + x1 + "," + (cy + 5) + "Z", fill: c }, g);
    } else if (f === "terminator" && r.t === "canonical") {
      el("path", { d: "M" + cx + "," + (cy + 5) + "V" + (cy - 0.5), stroke: c, "stroke-width": 1.5, fill: "none" }, g);
      el("circle", { cx: cx, cy: cy - 2.8, r: 2.6, fill: "none", stroke: c, "stroke-width": 1.4 }, g);
    } else if (f === "readthrough" && r.rt !== undefined && !(r.rn !== undefined && r.rn < JX.readthrough_min_n)) {
      const h = JX_CELL - 1, top = cy - h / 2;
      el("rect", { x: cx - 3, y: top, width: 6, height: h, fill: "#e5e7eb", stroke: "#94a3b8", "stroke-width": 1 }, g);
      el("rect", { x: cx - 2.5, y: top + h * (1 - r.rt), width: 5, height: h * r.rt, fill: c }, g);
    }
  }
  /** Cell centers for n glyphs around (bx, mid): a row of up to two, or a 2 x 2 grid. */
  function jxCells(n, bx, mid) {
    const h = JX_CELL / 2;
    if (n === 1) return [[bx, mid]];
    if (n === 2) return [[bx - h, mid], [bx + h, mid]];
    return [[bx - h, mid - h], [bx + h, mid - h], [bx - h, mid + h], [bx + h, mid + h]];
  }
  let jxNodes = [];
  function drawJunctions(svg, view, y) {
    const shown = jxShown();
    jxNodes = [];
    if (!shown.length) return;
    el("rect", { x: X0, y: y, width: N * PITCH, height: jxHeight(), fill: "#f3f4f6" }, svg);
    const mid = y + jxHeight() / 2;
    for (let c = 0; c + 1 < N; c++) {
      const i = view.cols[c], k = view.cols[c + 1];
      if (i === null || k === null) continue;
      const ga = view.rep.genes[i], gb = view.rep.genes[k];
      const j = junctionOf(ga, gb);
      if (!j) continue;
      const bx = X0 + (c + 1) * PITCH, g = el("g", { class: "jxmark", role: "img", tabindex: "-1" }, svg);
      g.setAttribute("aria-label", junctionHtml(j, true));
      el("line", { x1: bx, x2: bx, y1: y, y2: y + 3, stroke: "#cbd5e1" }, g);
      const cells = jxCells(shown.length, bx, mid);
      shown.forEach(function (f, n) { jxGlyph(g, f, j.row, cells[n][0], cells[n][1], ga.strand === "+"); });
      el("rect", { x: bx - JX_CELL - 1, y: y, width: 2 * JX_CELL + 2, height: jxHeight(), fill: "transparent", class: "jxhit" }, g);
      hover(g, function () { return junctionHtml(j, false); });
      g.addEventListener("keydown", function (e) {
        const at = jxNodes.indexOf(g), step = e.key === "ArrowRight" ? 1 : e.key === "ArrowLeft" ? -1 : 0;
        if (!step) return;
        e.preventDefault(); e.stopPropagation();
        const next = jxNodes[Math.max(0, Math.min(jxNodes.length - 1, at + step))];
        g.setAttribute("tabindex", "-1"); next.setAttribute("tabindex", "0"); next.focus();
      });
      jxNodes.push(g);
    }
    // One tab stop for the strip; arrow keys move along it.
    if (jxNodes.length) jxNodes[Math.min(jxNodes.length - 1, jxNodes.length >> 1)].setAttribute("tabindex", "0");
    // Key line, drawn with the same glyphs.
    const ky = y + jxHeight() + JX_KEY_H / 2 + 1;
    let kx = X0 + 4;
    const kg = el("g", { class: "jxkey pin" }, svg.querySelector(":scope > g.pin") || svg);
    const sample = { s: "leaderless", a: 1, t: "canonical", rt: 0.6, rn: 999 };
    shown.forEach(function (f) {
      jxGlyph(kg, f, sample, kx + 5, ky, true);
      const t = el("text", { x: kx + 13, y: ky + 3.5, class: "jxkey-t" }, kg);
      t.textContent = JX_NAME[f];
      kx += 22 + JX_NAME[f].length * 5.3;
    });
  }

  // ---- Highlighting ---------------------------------------------------------
  let geneNodes = [];
  const cmpByRef = new Map(); // reference gene id -> its ortholog tiles in the comparison rows
  let nameNodes = [], triGeom = null;
  /** Outline, in red, the part of the triangle where every diamond compares two genes of one unit. */
  function outlineUnit(view, ids, on) {
    if (!triGeom) return;
    triGeom.guides.querySelectorAll(".unit-outline").forEach(function (n) { n.remove(); });
    if (!on) return;
    const cols = ids.map(function (id) { return view.colOf.get(id); }).filter(function (c) { return c !== undefined; });
    if (cols.length < 2) return;
    const lo = Math.min.apply(null, cols), hi = Math.max.apply(null, cols), y0 = triGeom.selfY;
    const pts = [[X0 + lo * PITCH, y0], [(centerX(lo) + centerX(hi)) / 2, y0 - (hi - lo + 1) * DIAMOND_HH], [X0 + (hi + 1) * PITCH, y0]]
      .map(function (p) { return p[0] + "," + p[1]; }).join(" ");
    el("polygon", { points: pts, class: "unit-outline", fill: "none", stroke: "#000", "stroke-width": 4.5, "stroke-linejoin": "round" }, triGeom.guides);
    el("polygon", { points: pts, class: "unit-outline", fill: "none", stroke: "#ff2a2a", "stroke-width": 2.5, "stroke-linejoin": "round" }, triGeom.guides);
  }
  /** A single big arrow around a whole unit, so one transcript is obvious at a glance. */
  function outlineUnitGenes(view, ids, on) {
    const svg = document.getElementById("main");
    svg.querySelectorAll(".unit-arrow").forEach(function (n) { n.remove(); });
    // The arrow's lower edge would cross the gene symbols, so they drop clear of it while it
    // is up rather than being half hidden behind it.
    nameNodes.forEach(function (n) { if (n) n.classList.remove("name-dropped"); });
    if (!on || !triGeom) return;
    ids.forEach(function (id) {
      const c = view.colOf.get(id);
      if (c !== undefined && nameNodes[c]) nameNodes[c].classList.add("name-dropped");
    });
    const cols = ids.map(function (id) { return view.colOf.get(id); })
      .filter(function (c) { return c !== undefined; });
    if (!cols.length) return;
    const lo = Math.min.apply(null, cols), hi = Math.max.apply(null, cols);
    const genes = ids.map(function (id) { return view.rep.genes[view.rep.index.get(id)]; })
      .filter(Boolean);
    const forward = genes.length ? genes[0].strand === "+" : true;
    // A wide arrow spanning the whole unit, outside the individual genes.
    // Hugs the genes: any more and the arrow's lower edge crosses the gene names.
    const pad = 2, x = tileX(lo) - pad, y = triGeom.geneY - pad;
    const w = tileX(hi) + TILE_W + pad - x, h = GENE_H + 2 * pad, a = Math.min(ARROW + 4, w / 2);
    const d = forward
      ? "M" + x + "," + y + "h" + (w - a) + "l" + a + "," + h / 2 + "l" + -a + "," + h / 2 +
        "h" + -(w - a) + "z"
      : "M" + (x + w) + "," + y + "h" + -(w - a) + "l" + -a + "," + h / 2 + "l" + a + "," + h / 2 +
        "h" + (w - a) + "z";
    // The same shape filled and placed behind the genes, so the gaps between them read as one
    // continuous transcript instead of white page showing through.
    const anchor = geneNodes.find(function (n) { return n && n.parentNode; });
    if (anchor) {
      const fillG = el("g", { class: "unit-arrow" }, null);
      el("path", { d: d, fill: "var(--unit-fill)", stroke: "none" }, fillG);
      anchor.parentNode.insertBefore(fillG, anchor);
    }
    const g = el("g", { class: "unit-arrow" }, svg);
    el("path", { d: d, fill: "none", stroke: "var(--fig-bg)", "stroke-width": 6,
                 "stroke-linejoin": "round" }, g);  // fmt: skip
    el("path", { d: d, fill: "none", stroke: "var(--fig-ink)", "stroke-width": 2.5,
                 "stroke-linejoin": "round" }, g);  // fmt: skip
  }

  function highlightGenes(view, ids, on) {
    ids.forEach(function (id) {
      const c = view.colOf.get(id);
      if (c !== undefined && geneNodes[c]) geneNodes[c].classList.toggle("hl", on);
      if (c !== undefined && nameNodes[c]) nameNodes[c].classList.toggle("hl", on);
      (cmpByRef.get(id) || []).forEach(function (n) { n.classList.toggle("hl", on); });
    });
  }

  // ---- Keyboard navigation of the triangle (roving tabindex) ----------------
  let diamonds = new Map(); // "a,b" -> path node
  let focusKey = HALF + "," + (HALF + 1);
  function moveFocus(a, b) {
    const next = diamonds.get(a + "," + b);
    if (!next) return;
    const cur = diamonds.get(focusKey);
    if (cur) cur.setAttribute("tabindex", "-1");
    focusKey = a + "," + b;
    next.setAttribute("tabindex", "0");
    next.focus();
  }
  document.getElementById("main").addEventListener("keydown", function (e) {
    const t = e.target;
    if (t.classList && t.classList.contains("diamond")) {
      const ab = focusKey.split(",").map(Number), a = ab[0], b = ab[1];
      const moves = {
        ArrowLeft: [a - 1, b - 1], ArrowRight: [a + 1, b + 1],
        ArrowUp: b + 1 < N ? [a, b + 1] : [a - 1, b], ArrowDown: b > a ? [a, b - 1] : null,
        Home: [HALF, HALF],
      };
      if (moves[e.key] !== undefined) { e.preventDefault(); if (moves[e.key]) moveFocus(moves[e.key][0], moves[e.key][1]); }
      else if (e.key === "Enter" || e.key === " ") { e.preventDefault(); t.dispatchEvent(new MouseEvent("click")); }
    } else if (t.closest && t.closest(".gene") && (e.key === "Enter" || e.key === " ")) {
      e.preventDefault(); t.closest(".gene").dispatchEvent(new MouseEvent("click"));
    }
  });

  function defs(svg) {
    const d = el("defs", {}, svg);
    // "No data" is hatched so it cannot be read as a value on the scale.
    const p = el("pattern", { id: "nodata", width: 6, height: 6, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" }, d);
    el("rect", { width: 6, height: 6, fill: NO_DATA }, p);
    el("line", { x1: 0, y1: 0, x2: 0, y2: 6, stroke: "#3a3a3a", "stroke-width": 3 }, p);
    // Shared-sequence pairs: thin dark stripes over the diamond's own color, so r stays readable.
    // Two-tone (white and black) so the stripes show on light and dark diamonds alike.
    const q = el("pattern", { id: "similar", width: 6, height: 6, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" }, d);
    el("line", { x1: 1, y1: 0, x2: 1, y2: 6, stroke: "#fff", "stroke-width": 1, "stroke-opacity": 0.8 }, q);
    el("line", { x1: 2, y1: 0, x2: 2, y2: 6, stroke: "#000", "stroke-width": 0.8, "stroke-opacity": 0.6 }, q);
    return d;
  }

  // ---- Centering on a clicked gene: the picture slides so the gene moves to the middle
  let sliding = false;
  /**
   * Recenter with a visible slide: draw a wide view holding both the old and the new window,
   * move the viewBox from one to the other while labels, the center band and the triangle's
   * outline stay put ("pinned"), then draw the new view normally.
   */
  function slideTo(idx, col) {
    if (sliding) return;
    const d = col - HALFV;
    const reduce = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    const done = function () { state.center = idx; render(true); const n = geneNodes[HALFV]; if (n && keyboardUsed) n.focus(); };
    if (reduce || d === 0) { done(); return; }
    sliding = true;
    hideTip();
    const P = Math.abs(d);
    N = NV + 2 * P; HALF = HALFV + P; WIDTH = 2 * X0 + N * PITCH;
    try { render(false, true); } finally { N = NV; HALF = HALFV; WIDTH = WIDTHV; }
    const svgs = [document.getElementById("main"), document.getElementById("cmp")];
    const x0 = P * PITCH, x1 = (P + d) * PITCH;
    const dur = Math.min(650, 300 + 35 * P);
    const t0 = performance.now();
    const frame = function (now) {
      const t = Math.min(1, (now - t0) / dur);
      const e = t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2; // ease in-out
      const vx = x0 + (x1 - x0) * e;
      svgs.forEach(function (sv) {
        const vb = sv.getAttribute("viewBox").split(" ");
        sv.setAttribute("viewBox", vx + " 0 " + WIDTHV + " " + vb[3]);
        sv.querySelectorAll(".pin").forEach(function (n) { n.setAttribute("transform", "translate(" + vx + ",0)"); });
      });
      if (t < 1) requestAnimationFrame(frame);
      else { sliding = false; done(); }
    };
    requestAnimationFrame(frame);
  }
  /** Wrap everything except defs and pinned items in a group clipped to the visible window. */
  function clipToWindow(svg, h, vx) {
    const id = svg.id + "-win";
    const cp = el("clipPath", { id: id }, svg.querySelector("defs") || el("defs", {}, svg));
    el("rect", { x: X0, y: -10, width: NV * PITCH, height: h + 20, class: "pin", transform: "translate(" + vx + ",0)" }, cp);
    Array.from(svg.childNodes).forEach(function (n) {
      if (n.nodeName === "defs" || (n.classList && n.classList.contains("pin"))) return;
      if (n.getAttribute && n.getAttribute("clip-path")) {
        const g = document.createElementNS(SVGNS, "g");
        g.setAttribute("clip-path", "url(#" + id + ")");
        svg.insertBefore(g, n); g.appendChild(n);
      } else if (n.setAttribute) n.setAttribute("clip-path", "url(#" + id + ")");
    });
  }
  let keyboardUsed = false;
  document.addEventListener("keydown", function () { keyboardUsed = true; }, true);
  document.addEventListener("mousedown", function () { keyboardUsed = false; }, true);

  // ---- Main render ----------------------------------------------------------
  /** Redraw everything. push=true when the center gene changed (adds a Back-button entry). */
  function render(push, wide) {
    selectDataset(state.dataset);
    hideTip(); // nodes under the pointer are about to be replaced
    if (!wide) writeHash(push === true);
    const vx = wide ? (HALF - HALFV) * PITCH : 0; // where the visible window starts
    const view = refView();
    const rep = view.rep;
    const center = rep.genes[view.cols[HALF]];
    // One line above the bar: what the genome is, how big, and where we are.
    const L0 = rep.length || 0;
    document.getElementById("organism-name").innerHTML =
      "<i>" + esc(shortOrganism(ref.display_name)) + "</i>" +
      (L0 ? " <span class='dim'>&middot; " + (L0 / 1e6).toFixed(2) + " Mb</span>" : "") +
      (ref.replicons.length > 1 && rep.name ? " <span class='dim'>&middot; " + esc(rep.name) + "</span>" : "");
    document.getElementById("center-status").innerHTML = "<b>" + esc(center.id) + "</b>" +
      (center.name ? " <i>" + esc(center.name) + "</i>" : "");
    drawGenomeBar(rep, center);
    const linear = rep.topology === "linear";
    document.querySelectorAll("#nav button").forEach(function (b) {
      const s = parseInt(b.dataset.step, 10);
      b.disabled = linear && (s < 0 ? state.center === 0 : state.center === rep.genes.length - 1);
    });
    updateOptionsCount();
    drawQuick();

    const svg = document.getElementById("main");
    svg.innerHTML = "";
    defs(svg);
    const triTop = 8;
    // The triangle is cut along the middle of the self-correlation row, as in the original:
    // each gene's diagonal ends in the upper half of its own (r = 1) diamond.
    const selfY = triTop + NV * DIAMOND_HH, base = selfY + DIAMOND_HH;

    // Operon tracks: which go above and which below the gene row.
    const tracks = D.operon_sets.filter(function (s) { return state.ops.has(s.key); }).map(function (s) { return trackLayout(s, view); });
    const above = [], below = [];
    // Operon bars always sit below the genes, in the configured order.
    tracks.forEach(function (t) { below.push(t); });
    const aboveH = above.reduce(function (h, t) { return h + t.height + TRACK_GAP; }, 0);
    const geneY = selfY + 8 + (aboveH ? aboveH + 8 : 0) + LANE_H;
    const jxOn = jxFeatures.some(function (f) { return state.jx.has(f); });
    const tfsY = geneY + GENE_H + NAME_H + LANE_H + 6;
    const tfsOn = tfSitesOn();
    const jxY = tfsY + (tfsOn ? TFS_H + 4 : 0);
    const belowStart = jxY + (jxOn ? 6 + jxHeight() + JX_KEY_H + 4 : 0);
    const belowH = below.reduce(function (h, t) { return h + t.height + TRACK_GAP; }, 0);
    const totalH = belowStart + belowH + 8;
    svg.removeAttribute("width"); svg.removeAttribute("height");
    svg.setAttribute("viewBox", vx + " 0 " + WIDTHV + " " + totalH);
    const pin = el("g", { class: "pin", transform: "translate(" + vx + ",0)" }, svg); // stays put while sliding

    // Correlation triangle on a black ground, clipped at the self-correlation diamonds' centers.
    el("rect", { x: X0, y: triTop - 4, width: N * PITCH, height: selfY - triTop + 4,
                 fill: "var(--fig-bg)" }, svg);  // fmt: skip
    // Clip to the triangle's outline, which is exact: the edge diamonds' outer corners lie on it.
    const clip = el("clipPath", { id: "tri-clip" }, svg.querySelector("defs"));
    el("polygon", { points: X0 + "," + selfY + " " + (X0 + NV * PITCH) + "," + selfY + " " + (X0 + NV * PITCH / 2) + "," + triTop,
      class: "pin", transform: "translate(" + vx + ",0)" }, clip);
    const tri = el("g", { "clip-path": "url(#tri-clip)" }, svg);
    const guides = el("g", { "pointer-events": "none" }, svg);
    triGeom = { selfY: selfY, geneY: geneY, guides: guides };
    // A build can carry genes, orthologs and operons but no expression yet. Filling the
    // triangle with "no data" hatching would read as a measurement; an empty space would
    // read as a bug. Draw the shape the data will occupy, and say so.
    const haveCorr = (D.correlations.datasets || []).length > 0;
    if (!haveCorr) {
      const g = el("g", { class: "pin tri-placeholder", "pointer-events": "none",
                          transform: "translate(" + vx + ",0)" }, svg);  // fmt: skip
      el("polygon", {
        points: X0 + "," + selfY + " " + (X0 + NV * PITCH) + "," + selfY + " " +
          (X0 + NV * PITCH / 2) + "," + triTop,
      }, g);  // fmt: skip
      const mid = X0 + (NV * PITCH) / 2, ty = triTop + (selfY - triTop) * 0.62;
      el("text", { x: mid, y: ty, "text-anchor": "middle", class: "ph-head" }, g)
        .appendChild(document.createTextNode("Expression correlations go here"));
      el("text", { x: mid, y: ty + 17, "text-anchor": "middle", class: "ph-sub" }, g)
        .appendChild(document.createTextNode(
          "one diamond per pair of nearby genes, once the compendium is built"));
    }
    nameNodes = [];
    geneNodes = [];
    diamonds = new Map();
    if (!/^\d+,\d+$/.test(focusKey)) focusKey = HALF + "," + (HALF + 1);
    // No expression data: the placeholder outline above stands in for the diamonds. Drawing
    // them would fill the triangle with "not measured" hatching, which says the pairs were
    // looked at and found wanting rather than never measured at all.
    for (let a = 0; haveCorr && a < N; a++) {
      for (let b = a; b < N && b - a < NV; b++) {
        const ia = view.cols[a], ib = view.cols[b];
        if (ia === null || ib === null) continue;
        const d = b - a, r = d === 0 ? selfCorr(rep, ia) : corr(rep, ia, d);
        const cx = (centerX(a) + centerX(b)) / 2, cy = base - (d + 1) * DIAMOND_HH;
        const hw = PITCH / 2;
        const ga = rep.genes[ia], gb = rep.genes[ib];
        const ex = d > 0 && r !== null && residMode() ? expectedR(rep, ia, ib, d) : null;
        const shown = residMode() ? (d === 0 ? (r === null ? null : 0) : ex === null ? null : r - ex) : r;
        const sim = d > 0 ? similarOf(state.rep, ia, ib) : undefined;
        const miss = r === null ? missingText(ga, gb) : "";
        const label = d === 0 ? ga.id + " with itself" : ga.id + " and " + gb.id + ", " +
          (r === null ? (miss || "no correlation") : "r = " + r.toFixed(2)) +
          (ex !== null ? ", typical " + ex.toFixed(2) + ", difference " + (r - ex >= 0 ? "+" : "−") + Math.abs(r - ex).toFixed(2) : "") +
          (sim !== undefined ? "; the genes share long stretches of sequence" : "");
        const shape = "M" + cx + "," + (cy - DIAMOND_HH) + "L" + (cx + hw) + "," + cy + "L" + cx + "," + (cy + DIAMOND_HH) + "L" + (cx - hw) + "," + cy + "Z";
        const p = el("path", {
          d: shape,
          fill: diamondFill(shown), class: "diamond", tabindex: a + "," + b === focusKey ? "0" : "-1",
          role: "button", "aria-label": label,
        }, tri);
        if (sim !== undefined && state.simMark) el("path", { d: shape, fill: "url(#similar)", class: "simmark", "pointer-events": "none" }, tri);
        diamonds.set(a + "," + b, p);
        p.addEventListener("focus", function () { focusKey = a + "," + b; });
        hover(p, function () {
          if (d === 0) return "<b>" + esc(ga.id) + "</b> with itself" +
            (r === null ? ": " + esc(missingText(ga, null) || "no expression data") : " (r = 1)");
          let ctx = d + " gene" + (d > 1 ? "s" : "") + " apart, " + (ga.strand === gb.strand ? "same" : "opposite") + " strand";
          if (d === 1) {
            const gap = gb.start - ga.end - 1;
            ctx += gap > -100000 ? (gap >= 0 ? ", " + gap.toLocaleString() + " bp apart" : ", overlapping by " + (-gap) + " bp") : "";
          }
          if (d === 1 && ga.strand === gb.strand && jxShown().length) {
            const jr = junctionOf(ga, gb);
            if (jr) ctx += "<br>" + esc(junctionHtml(jr, true));
          }
          const resid = ex !== null && r !== null
            ? "<br>Typical r at this spacing and orientation: " + minus(ex.toFixed(2)) + "; difference <b>" + (r - ex >= 0 ? "+" : "−") + Math.abs(r - ex).toFixed(2) + "</b>"
            : "";
          const simNote = sim !== undefined ? "<br><span class='warn'>" + similarText(sim) + "</span>" : "";
          return "<b>" + esc(ga.id) + "</b>" + (ga.name ? " " + esc(ga.name) : "") + " &times; <b>" + esc(gb.id) + "</b>" +
            (gb.name ? " " + esc(gb.name) : "") + "<br>Pearson r = " +
            (r === null ? "<span class='dim'>" + esc(miss || "not computed: too few samples with both genes") + "</span>"
                        : "<b>" + r.toFixed(3) + "</b>") +
            " <span class='dim'>(" + esc(corrSet.name) + ")</span>" + resid + simNote + "<br><span class='dim'>" + ctx + "</span>" +
            (corrSet.scatter && r !== null ? "<br><span class='dim'>click (or Enter) for the per-sample scatter plot</span>" : "");
        }, function () {
          highlightGenes(view, [ga.id, gb.id], true);
          [a, b].forEach(function (c) {
            // Follow the diagonal through diamond centers to the gene's self-correlation
            // diamond, then drop straight down into the gene, so the line stays in its column.
            const gx = centerX(c);
            const pts = cx + "," + cy + " " + gx + "," + selfY + " " + gx + "," + geneY;
            el("polyline", { points: pts, fill: "none", stroke: "#333", "stroke-width": 2.4 }, guides); // visible on white
            el("polyline", { points: pts, fill: "none", stroke: "#fff", "stroke-width": 1.2, "stroke-dasharray": "3,2" }, guides);
          });
        }, function () { highlightGenes(view, [ga.id, gb.id], false); guides.innerHTML = ""; });
        if (d > 0) p.addEventListener("click", function () { openScatter(ga, gb, r, p, sim); });
      }
    }

    // "You are here": a light band behind the center gene.
    const band = el("g", { class: "pin", transform: "translate(" + vx + ",0)" }, svg); // under the genes
    el("rect", { x: tileX(HALFV) - 5, y: geneY - 5, width: TILE_W + 10, height: GENE_H + NAME_H + 6, rx: 3, fill: "var(--band)" }, band);
    const rl = el("text", { x: X0 - 8, y: geneY + GENE_H / 2 + 4, "text-anchor": "end", class: "reflabel" }, pin);
    rl.textContent = "reference";

    // Tracks above (nearest the gene row first), then the gene row with its site lanes, then tracks below.
    let y = geneY - LANE_H;
    above.slice().reverse().forEach(function (t) { y -= t.height + TRACK_GAP; drawTrack(svg, t, y, true, view); });
    view.cols.forEach(function (i, c) {
      if (i === null) return;
      const g = rep.genes[i];
      const node = drawGene(svg, g, c, geneY, colColor(c), g.strand === "+", "gene" + (c === HALF ? " center" : ""));
      node.setAttribute("tabindex", "0");
      node.setAttribute("role", "button");
      node.setAttribute("aria-label", g.id + (g.name ? " " + g.name : "") + ", " + (g.product || "") + ", " +
        (g.strand === "+" ? "forward" : "reverse") + " strand" + (c === HALF ? ", center gene. Press Enter for protein domains and orthologs" : ". Press Enter to center on it"));
      if (c === HALF) node.setAttribute("aria-current", "true");
      geneNodes[c] = node;
      if (g.name && g.name !== g.id) {
        const nm = el("text", { x: centerX(c), y: geneY + GENE_H + 9, "text-anchor": "middle", class: "genename" }, svg);
        nameNodes[c] = nm;
        nm.textContent = g.name.length > 11 ? g.name.slice(0, 10) + "…" : g.name;
      }
      hover(node, function () {
        const nOrth = (cmpByRef.get(g.id) || []).length;
        return geneHtml(g, "<br><span class='dim'>" + (nOrth ? "orthologs outlined in " + nOrth + " of " + D.comparisons.length + " related genomes" : "no ortholog in the related genomes shown") +
          "</span><br><span class='dim'>" + (c === HALF ? "<i>center gene</i>: click for protein domains and orthologs" : "click to center here (click again for protein domains)") + "</span>");
      }, function () { highlightGenes(view, [g.id], true); }, function () { highlightGenes(view, [g.id], false); });
      node.addEventListener("click", function () {
        if (c === HALF) openGenePanel(g, i, node); else slideTo(i, c);
      });
    });
    // Circular replicons: mark where the view crosses the origin.
    if (!linear) {
      for (let c = 0; c + 1 < N; c++) {
        const i = view.cols[c], j = view.cols[c + 1];
        if (i !== null && j !== null && j < i) {
          const x = X0 + (c + 1) * PITCH;
          el("line", { x1: x, x2: x, y1: geneY - 8, y2: geneY + GENE_H + 8, stroke: "#777", "stroke-dasharray": "3,2" }, svg);
          const t = el("text", { x: x, y: geneY - 10, "text-anchor": "middle", "font-size": 9, fill: "#555" }, svg);
          t.textContent = "origin";
        }
      }
    }
    y = belowStart;
    below.forEach(function (t) { drawTrack(svg, t, y + TRACK_GAP, false, view); y += t.height + TRACK_GAP; });
    drawSites(svg, visibleSites(view), geneY, geneY + GENE_H + NAME_H);
    if (tfsOn) drawPredicted(svg, view, tfsY);
    if (jxOn) {
      drawJunctions(svg, view, jxY);
      const jl = el("text", { x: X0 - 6, y: jxY + jxHeight() / 2 + 3, "text-anchor": "end", class: "tracklabel" }, pin);
      jl.textContent = "intergenic";
    }
    // Drawn last so they sit on top; pinned, so they stay put while the rest slides.
    svg.appendChild(pin);
    drawKey(pin, triTop, selfY);
    renderDatasetSwitch();
    if (wide) clipToWindow(svg, totalH, vx);

    renderComparisons(view, wide, vx);
    if (!wide) { const hb = document.querySelector("#nav button:hover, #nav button:focus-visible"); if (hb) navTarget(hb, true); }
  }

  function updateOptionsCount() {
    const nc = changedOptions();
    document.getElementById("options-btn").textContent = "Display options" + (nc ? " (" + nc + " changed)" : "");
  }

  // ---- Comparison rows ------------------------------------------------------
  function chooseAnchor(c, view) {
    // The center gene's ortholog; otherwise the nearest gene in view that has one.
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

  function sharedPrefix(ids) {
    // The locus-tag prefix most genes in a row share (MSMEG_, MAV_...), shown once in the row label.
    const count = new Map();
    ids.forEach(function (id) { const m = /^[A-Za-z]+_/.exec(id); if (m) count.set(m[0], (count.get(m[0]) || 0) + 1); });
    let best = null, n = 0;
    count.forEach(function (v, k) { if (v > n) { best = k; n = v; } });
    const tooLong = ids.some(function (id) { return id.length * 5.8 > TILE_W - ARROW - 4; });
    return best && n >= ids.length / 2 && tooLong ? best : null;
  }

  function renderComparisons(view, wide, vx) {
    vx = vx || 0;
    const svg = document.getElementById("cmp");
    svg.innerHTML = "";
    cmpByRef.clear();
    const ROW_H = 54;
    const H = D.comparisons.length * ROW_H + 6;
    svg.removeAttribute("width"); svg.removeAttribute("height");
    svg.setAttribute("viewBox", vx + " 0 " + WIDTHV + " " + H);
    const pin = el("g", { class: "pin", transform: "translate(" + vx + ",0)" }, svg);
    el("rect", { x: tileX(HALFV) - 5, y: 0, width: TILE_W + 10, height: H, rx: 3,
                 fill: "var(--band-soft)" }, pin); // the column the view is centred on  // fmt: skip
    const labels = el("g", { class: "pin", transform: "translate(" + vx + ",0)" }, svg);
    const refCenter = view.rep.genes[view.cols[HALF]];
    D.comparisons.forEach(function (c, k) {
      const y = 6 + k * ROW_H;
      const notes = [];
      const anchorCol = chooseAnchor(c, view);
      let prefix = null;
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
        if (reverse) notes.push("⇄ order reversed to match the reference");
        if (c.replicons.length > 1) notes.push(rep.name);
        prefix = sharedPrefix(cols.filter(function (i) { return i !== null; }).map(function (i) { return rep.genes[i].id; }));
        cols.forEach(function (i, col) {
          if (i === null) return;
          const g = rep.genes[i];
          const refId = c.rev.get(g.id);
          const refCol = refId === undefined ? undefined : view.colOf.get(refId);
          const fill = refCol === undefined ? NO_ORTHOLOG : colColor(refCol);
          const forward = (g.strand === "+") !== reverse;
          const label = prefix && g.id.indexOf(prefix) === 0 ? g.id.slice(prefix.length) : g.id;
          const node = drawGene(svg, g, col, y, fill, forward, "cmp-gene", label);
          if (refCol !== undefined) {
            if (!cmpByRef.has(refId)) cmpByRef.set(refId, []);
            cmpByRef.get(refId).push(node);
          }
          if (col === anchorCol && anchorCol !== HALF) {
            el("rect", { x: tileX(col) - 2, y: y - 3, width: TILE_W + 4, height: GENE_H + 6, fill: "none",
              stroke: "#555", "stroke-width": 1.5, "stroke-dasharray": "4,2" }, svg);
          }
          node.addEventListener("click", function () {
            if (refId !== undefined && view.rep.index.has(refId)) openGenePanel(view.rep.genes[view.rep.index.get(refId)], view.rep.index.get(refId), node);
            else openGenePanel(null, null, node, { comp: c, gene: g });
          });
          hover(node, function () {
            return geneHtml(g, (refId !== undefined ? "<br>ortholog of <b>" + esc(refId) + "</b>" : "<br><span class='dim'>no ortholog among reference genes in view</span>") +
              "<br><span class='dim'>click for protein domains</span>", c.key);
          }, function () { if (refCol !== undefined) highlightGenes(view, [refId], true); },
          function () { if (refCol !== undefined) highlightGenes(view, [refId], false); });
        });
      }
      const label = el("text", { x: X0 + (NV * PITCH) / 2, y: y + GENE_H + 15, "text-anchor": "middle", class: "rowname" }, labels);
      label.textContent = c.display_name;
      if (prefix) notes.push("locus tags shown without “" + prefix + "”");
      if (notes.length) {
        const t = el("tspan", { class: "rownote" }, label);
        t.textContent = "  (" + notes.join("; ") + ")";
      }
    });
    if (wide) clipToWindow(svg, H, vx);
  }

  // ---- Color key and mini legend, drawn in the triangle's empty upper corners -
  // Expression dataset switch, over the triangle's top-right corner (shown with 2+ datasets).
  function renderDatasetSwitch() {
    const box = document.getElementById("ds-switch");
    const sets = D.correlations.datasets;
    box.hidden = sets.length < 2;
    if (box.hidden) return;
    box.innerHTML = "";
    sets.forEach(function (d) {
      const b = document.createElement("button");
      b.type = "button";
      b.innerHTML = "<span class='ds-name'>" + esc(d.short_name || d.name) + "</span>" + datasetIconHtml(d, 16);
      const dr = dynamicRangeNote(d);
      b.title = d.name + (d.samples ? " (" + d.samples.toLocaleString() + " samples)" : "") +
        (dr ? "\n\n" + dr : "") + (d.source ? "\n\n" + d.source : "");  // fmt: skip
      b.setAttribute("aria-pressed", d.key === corrSet.key ? "true" : "false");
      b.addEventListener("click", function () { state.dataset = d.key; renderOptions(); render(); });
      box.appendChild(b);
    });
  }
  // ---- Genome bar: the whole replicon, left to right -----------------------------
  // A map, not a progress bar: the track is never filled behind the caret, it carries a
  // megabase scale, and the class markers break its outline so it cannot read as a divider.
  const BAR_H = 44, BAR_TRACK = 10, BAR_MARK = 11, BAR_PAD = 2;
  const BAR_TOP = BAR_MARK + BAR_PAD;             // y of the top of the track
  const CLASSES = D.gene_classes || null;
  const MIN_MARK = 5;                             // px: narrowest drawable class marker

  function barWidth() {
    const svg = document.getElementById("genome-bar");
    return svg ? Math.max(320, svg.clientWidth || svg.getBoundingClientRect().width || 900) : 900;
  }
  /** "Mycobacterium tuberculosis H37Rv" becomes "M. tuberculosis H37Rv". */
  function shortOrganism(name) {
    const parts = String(name || "").split(/\s+/).filter(Boolean);
    if (parts.length < 2) return name || "";
    return parts[0][0].toUpperCase() + ". " + parts.slice(1).join(" ");
  }

  let barHover = null;
  function drawGenomeBar(rep, center) {
    const svg = document.getElementById("genome-bar");
    if (!svg) return;
    const W = barWidth();
    svg.setAttribute("viewBox", "0 0 " + W + " " + BAR_H);
    svg.setAttribute("height", BAR_H);
    svg.innerHTML = "";
    const L = rep.length || (rep.genes.length ? rep.genes[rep.genes.length - 1].end : 1);
    const xOf = function (pos) { return (pos / Math.max(1, L)) * W; };

    // Background catches every click; drawn first so markers and caret sit above it.
    const hit = el("rect", { x: 0, y: 0, width: W, height: BAR_H, fill: "transparent" }, svg);
    el("rect", { x: 0, y: BAR_TOP, width: W, height: BAR_TRACK, rx: 2, fill: "var(--track)",
                 stroke: "var(--fig-line)", "stroke-width": 1, "pointer-events": "none" }, svg);  // fmt: skip

    // Megabase scale: a map has coordinates, a progress bar does not.
    const step = L > 6e6 ? 1e6 : L > 2e6 ? 5e5 : 2e5;
    for (let pos = step; pos < L; pos += step) {
      const x = xOf(pos);
      el("line", { x1: x, y1: BAR_TOP + BAR_TRACK, x2: x, y2: BAR_TOP + BAR_TRACK + 3,
                   stroke: "var(--fig-line)", "pointer-events": "none" }, svg);  // fmt: skip
      const t = el("text", { x: x, y: BAR_H - 1, "text-anchor": "middle", "font-size": 8,
                             fill: "var(--ink-3)", "pointer-events": "none" }, svg);  // fmt: skip
      t.textContent = (pos / 1e6).toFixed(step < 1e6 ? 1 : 0);
    }
    // The origin is marked at both ends, so the wrap of a circular replicon is stated.
    if (rep.topology !== "linear") {
      ["0", "0"].forEach(function (lab, k) {
        const t = el("text", { x: k ? W - 1 : 1, y: BAR_H - 1, "text-anchor": k ? "end" : "start",
                               "font-size": 8, fill: "var(--ink-3)", "pointer-events": "none" }, svg);  // fmt: skip
        t.textContent = lab;
      });
    }

    // Class markers, straddling the top edge of the track.
    if (CLASSES && CLASSES.clusters) {
      const col = {};
      CLASSES.legend.forEach(function (c) { col[c.label] = c.color; });
      CLASSES.clusters.forEach(function (c) {
        if (c.rep !== rep.id) return;
        const sp = paintedSpan(c, L, W);
        const g = el("g", { class: "bar-mark", role: "img", tabindex: "-1" }, svg);
        el("rect", { x: xOf(sp[0]), y: BAR_MARK - 7, width: Math.max(MIN_MARK, xOf(sp[1]) - xOf(sp[0])),
                     height: 13, rx: 2, fill: col[c.label] || "#888" }, g);  // fmt: skip
        g.setAttribute("aria-label", c.label + ": " + c.n + " genes, " + c.first + " to " + c.last);
        g.addEventListener("keydown", function (e) {
          if (e.key === "Enter" || e.key === " ") { e.preventDefault(); goToCluster(c); }
        });
      });
    }

    // The current view: a caret descending onto the track from above.
    const mid = (center.start + center.end) / 2;
    const x = xOf(mid);
    el("path", { d: "M" + (x - 4) + "," + (BAR_TOP - 7) + "L" + (x + 4) + "," + (BAR_TOP - 7) +
                    "L" + x + "," + (BAR_TOP + 1) + "Z", fill: "var(--accent)",
                 "pointer-events": "none" }, svg);  // fmt: skip
    el("line", { x1: x, y1: BAR_TOP, x2: x, y2: BAR_TOP + BAR_TRACK, stroke: "var(--accent)",
                 "stroke-width": 2, "pointer-events": "none" }, svg);  // fmt: skip
    svg.setAttribute("tabindex", "0");
    svg.setAttribute("aria-label", "Chromosome map of " + rep.name + ", " + (L / 1e6).toFixed(2) +
      " Mb. Centred at " + (mid / 1e6).toFixed(2) + " Mb. Click to jump; arrow keys move along it.");  // fmt: skip

    const posAt = function (e) {
      const b = svg.getBoundingClientRect();
      return Math.max(0, Math.min(L, ((e.clientX - b.left) / b.width) * L));
    };
    const clusterAt = function (want) {
      if (!CLASSES || !CLASSES.clusters) return null;
      let best = null, bd = Infinity;
      CLASSES.clusters.forEach(function (c) {
        if (c.rep !== rep.id) return;
        const sp = paintedSpan(c, L, W);
        if (want < sp[0] || want > sp[1]) return;
        const d = Math.abs((sp[0] + sp[1]) / 2 - want);
        if (d < bd) { bd = d; best = c; }
      });
      return best;
    };
    const geneNear = function (want) {
      let best = 0, gd = Infinity;
      rep.genes.forEach(function (g, i) {
        const d = Math.abs((g.start + g.end) / 2 - want);
        if (d < gd) { gd = d; best = i; }
      });
      return best;
    };
    hover(hit, function () {
      if (barHover === null) return "";
      const c = clusterAt(barHover);
      if (c) {
        return "<b>" + esc(c.label) + "</b><br>" + c.n + " neighbouring genes, " + esc(c.first) +
          " to " + esc(c.last) + "<br><span class='dim'>click for its middle</span>";
      }
      const g = rep.genes[geneNear(barHover)];
      return g ? "<b>" + esc(g.id) + "</b>" + (g.name ? " <i>" + esc(g.name) + "</i>" : "") +
        "<br>" + (g.start / 1e6).toFixed(2) + " Mb &middot; click to go there" : "";
    });
    hit.addEventListener("mousemove", function (e) { barHover = posAt(e); });
    hit.addEventListener("click", function (e) {
      const want = posAt(e), c = clusterAt(want);
      if (c) { goToCluster(c); return; }
      state.center = geneNear(want);
      render(true);
    });
    svg.addEventListener("keydown", function (e) {
      const step2 = e.key === "ArrowRight" ? 40 : e.key === "ArrowLeft" ? -40 : 0;
      if (!step2) return;
      e.preventDefault();
      state.center = (state.center + step2 + rep.genes.length) % rep.genes.length;
      render(true);
    });
    drawBarKey();
  }

  /** A cluster's span in bases, widened so a short one is still a visible marker. */
  function paintedSpan(c, L, W) {
    const lo = Math.min(c.start, c.end), hi = Math.max(c.start, c.end);
    const mid = (lo + hi) / 2, minBases = (MIN_MARK / Math.max(1, W)) * L;
    const half = Math.max((hi - lo) / 2, minBases / 2);
    return [mid - half, mid + half];
  }

  /** Centre the view on the middle of a landmark cluster. */
  function goToCluster(c) {
    const a = findRefGene(c.first), b = findRefGene(c.last);
    if (!a) return;
    state.rep = a.rep;
    state.center = b && b.rep === a.rep ? Math.round((a.idx + b.idx) / 2) : a.idx;
    render(true);
  }

  /** The class key, one wrapping row under the bar, built once. */
  function drawBarKey() {
    const box = document.getElementById("dial-key");
    if (!box || !CLASSES || box.childElementCount) return;
    CLASSES.legend.forEach(function (c) {
      const row = document.createElement("span");
      row.className = "dk-row";
      row.innerHTML = "<span class='dk-sw' style='background:" + esc(c.color) + "'></span>" + esc(c.label);
      box.appendChild(row);
    });
  }

  function drawKey(svg, top, bottom) {
    // With no expression data there is no scale to read, and an empty ramp labelled
    // "no correlation data" is more confusing than no ramp at all.
    if (!(D.correlations.datasets || []).length) return;
    // Sits a row below the navigation arrows, in black the triangle never reaches.
    const x = X0 + 30, w = 220, h = 10, y = top + 84;
    const cap = el("text", { x: x, y: y - 6, fill: "var(--fig-ink)", "font-size": 11,
                             "font-weight": "bold", class: "keycap" }, svg);  // fmt: skip
    cap.textContent = residMode() ? "Correlation vs typical" : "Pearson r";
    if (residMode()) { const tt = el("title", {}, cap); tt.textContent = "r minus the median r of pairs at the same spacing (genes apart, orientation and, for neighbors, gap)"; }
    const n = corrSet.samples ? ", " + corrSet.samples.toLocaleString() + " samples" : "";
    const sub = el("tspan", { fill: "var(--fig-ink-2)", "font-weight": "normal", "font-size": 10 }, cap);
    sub.textContent = "  " + (corrSet.name || "") + n;
    const dom = rampDomain(), steps = 88;
    for (let s = 0; s < steps; s++) {
      const r = dom[0] + (s + 0.5) / steps * (dom[1] - dom[0]);
      el("rect", { x: x + s * w / steps, y: y, width: w / steps + 0.5, height: h, fill: rampColor(r) }, svg);
    }
    const xr = function (v) { return x + (v - dom[0]) / (dom[1] - dom[0]) * w; };
    for (let v = Math.ceil(dom[0] * 5 - 1e-9) / 5; v <= dom[1] + 1e-9; v += 0.2) {
      el("line", { x1: xr(v), x2: xr(v), y1: y + h, y2: y + h + 3, stroke: "#bbb" }, svg);
    }
    const labels = residMode()
      ? [[dom[0], "lower"], [0, "typical"], [dom[1], "higher"]]
      : [[dom[0], (dom[0] > -1 ? "≤ " : "") + String(dom[0]).replace("-", "−")], [0, "0"], [0.5, "0.5"], [dom[1], String(dom[1])]];
    labels.forEach(function (l) {
      const t = el("text", { x: xr(l[0]), y: y + h + 14, "text-anchor": "middle", "font-size": 10, fill: "var(--fig-ink)" }, svg);
      t.textContent = l[1];
    });
    // r = 0 notch: no relationship.
    el("rect", { x: xr(0) - 1.5, y: y - 3, width: 3, height: h + 6, fill: "var(--fig-bg)", stroke: "var(--fig-ink)", "stroke-width": 0.8 }, svg);
    el("rect", { x: x, y: y + h + 22, width: 16, height: 10, fill: "url(#nodata)" }, svg);
    const nd = el("text", { x: x + 22, y: y + h + 31, "font-size": 10, fill: "var(--fig-ink)",
                            class: "keycap" }, svg);  // fmt: skip
    nd.textContent = "not measured";
    if (state.simMark && similar.size) {
      el("rect", { x: x + 120, y: y + h + 22, width: 16, height: 10, fill: "#8a8a8a" }, svg);
      el("rect", { x: x + 120, y: y + h + 22, width: 16, height: 10, fill: "url(#similar)" }, svg);
      const sm = el("text", { x: x + 142, y: y + h + 31, "font-size": 10, fill: "var(--fig-ink)" }, svg);
      sm.textContent = "similar sequence: r may be technical";
    }

  }

  // ---- Options and About pop-overs --------------------------------------------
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
    s.addEventListener("change", function () { onChange(s.value); render(); });
    l.appendChild(s); parent.appendChild(l);
  }
  function setToggle(set, key) { return function (on) { if (on) set.add(key); else set.delete(key); }; }

  // ---- Display options panel ------------------------------------------------
  // Small inline icons (24 x 24 viewBox) so the panel reads at a glance.
  const ICONS = {
    microarray: '<rect x="2" y="2" width="20" height="20" rx="3" fill="#f3f3f3" stroke="#999"/>' +
      [[6, 6, "#d7301f"], [12, 6, "#fdae61"], [18, 6, "#4575b4"], [6, 12, "#91cf60"], [12, 12, "#d7301f"], [18, 12, "#fee08b"],
       [6, 18, "#4575b4"], [12, 18, "#91cf60"], [18, 18, "#fdae61"]].map(function (c) { return '<circle cx="' + c[0] + '" cy="' + c[1] + '" r="2.3" fill="' + c[2] + '"/>'; }).join(""),
    rnaseq: '<line x1="2" y1="20" x2="22" y2="20" stroke="#777" stroke-width="1.5"/>' +
      [[3, 16, 8, "#2b8cbe"], [7, 12, 9, "#2b8cbe"], [12, 16, 8, "#2b8cbe"], [5, 8, 8, "#7bccc4"], [13, 8, 8, "#7bccc4"], [9, 4, 9, "#a8ddb5"]]
        .map(function (r) { return '<rect x="' + r[0] + '" y="' + r[1] + '" width="' + r[2] + '" height="2.6" rx="1.3" fill="' + r[3] + '"/>'; }).join(""),
    combined: '<rect x="2" y="2" width="12" height="12" rx="2" fill="#f3f3f3" stroke="#999"/><circle cx="5.5" cy="5.5" r="1.8" fill="#d7301f"/>' +
      '<circle cx="10.5" cy="5.5" r="1.8" fill="#4575b4"/><circle cx="5.5" cy="10.5" r="1.8" fill="#91cf60"/><circle cx="10.5" cy="10.5" r="1.8" fill="#fdae61"/>' +
      '<rect x="10" y="15" width="10" height="2.6" rx="1.3" fill="#2b8cbe"/><rect x="13" y="19" width="9" height="2.6" rx="1.3" fill="#7bccc4"/>' +
      '<path d="M17 4v8M13 8h8" stroke="#555" stroke-width="2" stroke-linecap="round"/>',
    data: '<rect x="3" y="12" width="4" height="9" fill="#888"/><rect x="10" y="7" width="4" height="14" fill="#aaa"/><rect x="17" y="3" width="4" height="18" fill="#666"/>',
    palette: '<path d="M12 3a9 9 0 1 0 0 18c1.2 0 1.6-.9 1.2-1.8-.5-1 .1-2.2 1.3-2.2H17a4 4 0 0 0 4-4c0-5.5-4-10-9-10z" fill="#fff" stroke="#777"/>' +
      '<circle cx="7.5" cy="11" r="1.6" fill="#d7301f"/><circle cx="10" cy="7" r="1.6" fill="#fdae61"/><circle cx="14.5" cy="7" r="1.6" fill="#91cf60"/><circle cx="17" cy="11" r="1.6" fill="#4575b4"/>',
    flip: '<path d="M4 8h14l-3-3M20 16H6l3 3" fill="none" stroke="#555" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>',
    operon: '<path d="M2 7h6l2 3-2 3H2zM10 7h6l2 3-2 3h-6l2-3z" fill="#9ecae1" stroke="#555" stroke-width="0.8"/><rect x="2" y="17" width="16" height="3" fill="#4d4d4d"/>' +
      '<path d="M19 7h3v6h-3l1.5-3z" fill="#eee" stroke="#999" stroke-width="0.8"/>',
    start: '<path d="M5 20V9h11" fill="none" stroke="#1a7a34" stroke-width="2.2"/><path d="M14 5l5 4-5 4z" fill="#1a7a34"/>',
    end: '<path d="M4 6h16M12 6v14" stroke="#b2182b" stroke-width="2.6" stroke-linecap="round"/>',
    antisense: '<path d="M3 9h15l-3-3" fill="none" stroke="#666" stroke-width="2" stroke-linecap="round"/><path d="M21 16H6l3 3" fill="none" stroke="#b2182b" stroke-width="2" stroke-linecap="round"/>',
    flask: '<path d="M9 3h6M10 3v6l-5 9a2 2 0 0 0 2 3h10a2 2 0 0 0 2-3l-5-9V3" fill="#fff" stroke="#666" stroke-width="1.5" stroke-linejoin="round"/><path d="M7.5 15h9l2 4H5.5z" fill="#7bccc4"/>',
    diamond: '<path d="M12 3l8 9-8 9-8-9z" fill="#ff8000" stroke="#555" stroke-width="0.8"/>',
    resid: '<path d="M7 4l6 7-6 7-6-7z" fill="#762a83"/><path d="M17 6l6 7-6 7-6-7z" fill="#1b7837"/><path d="M12 9l4 4-4 4-4-4z" fill="#f7f7f7" stroke="#999" stroke-width="0.6"/>',
    junction: '<path d="M1 9h8l2 3-2 3H1zM13 9h8l2 3-2 3h-8z" fill="#9ecae1" stroke="#666" stroke-width="0.6"/><path d="M12 22v-4" stroke="#555" stroke-width="1.5"/><circle cx="12" cy="4" r="2.4" fill="#1a7a34"/>',
    tfsite: '<path d="M12 3l6 9-6 9-6-9z" fill="#c9a227" stroke="#8a4b00" stroke-width="1.5"/>',
    jstart: '<path d="M2 20V11h5" fill="none" stroke="#0f766e" stroke-width="2"/><path d="M7 7l4 4-4 4z" fill="#0f766e"/><path d="M13 20V11h5" fill="none" stroke="#0f766e" stroke-width="2"/><path d="M18 7l4 4-4 4" fill="none" stroke="#0f766e" stroke-width="1.6"/>',
    jantisense: '<path d="M19 5v9H9" fill="none" stroke="#7b3294" stroke-width="2"/><path d="M9 10l-5 4 5 4z" fill="#7b3294"/>',
    jterm: '<path d="M12 21v-9" stroke="#374151" stroke-width="2"/><circle cx="12" cy="7.5" r="4.5" fill="none" stroke="#374151" stroke-width="2"/>',
    jrt: '<rect x="8" y="3" width="8" height="18" fill="#e5e7eb" stroke="#94a3b8"/><rect x="9" y="11" width="6" height="9" fill="#2b6cb0"/>',
    check: '<circle cx="12" cy="12" r="9" fill="#fff" stroke="#777" stroke-width="1.5"/><path d="M7.5 12.5l3 3 6-7" fill="none" stroke="#1a7a34" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"/>',
    similar: '<path d="M12 3l8 9-8 9-8-9z" fill="#8a8a8a" stroke="#555" stroke-width="0.8"/><path d="M8 12l4-4M8 16l8-8M12 16l4-4" stroke="#fff" stroke-width="1.2"/>',
    stars: '<path d="M12 3l2.6 5.6 6 .7-4.5 4.1 1.2 6L12 16.5 6.7 19.4l1.2-6L3.4 9.3l6-.7z" fill="#fdd835" stroke="#8d6e00" stroke-width="0.8"/>',
    reset: '<path d="M5 12a7 7 0 1 0 2-5" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"/><path d="M4 3v5h5" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>',
    link: '<path d="M14 4h6v6M20 4l-9 9M18 14v5a1 1 0 0 1-1 1H5a1 1 0 0 1-1-1V7a1 1 0 0 1 1-1h5" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"/>',
  };
  function icon(name, size) {
    return '<svg class="ico" viewBox="0 0 24 24" width="' + (size || 18) + '" height="' + (size || 18) + '" aria-hidden="true">' + (ICONS[name] || ICONS.data) + "</svg>";
  }
  function datasetIcon(d) {
    const t = (d.key + " " + d.name).toLowerCase();
    if (/comb|merge|\+/.test(t)) return "combined";
    if (/rna|seq/.test(t)) return "rnaseq";
    if (/array|chip/.test(t)) return "microarray";
    return "data";
  }
  // Combined data shows both source icons joined by a plus sign.
  function datasetIconHtml(d, size) {
    const kind = datasetIcon(d);
    const inner = kind === "combined"
      ? icon("microarray", size) + "<span class='ds-plus' aria-hidden='true'>+</span>" + icon("rnaseq", size)
      : icon(kind, size);
    return "<span class='ds-ico'>" + inner + "</span>";
  }
  function section(parent, title, ic, wide) {
    const f = document.createElement("fieldset");
    f.className = "opt-sec" + (wide ? " wide" : "");
    const lg = document.createElement("legend");
    lg.innerHTML = icon(ic, 20) + "<span>" + esc(title) + "</span>";
    f.appendChild(lg); parent.appendChild(f);
    return f;
  }
  /** A row of radio cards: [{value, label, sub, icon (html)}]. */
  /**
   * Why r runs hotter on one technology than another. Dynamic range is the span between the
   * lowest and the highest expression a method can still tell apart; a narrow one squeezes real
   * differences together, which pulls correlations toward zero.
   */
  function dynamicRangeNote(d) {
    const k = ((d.key || "") + " " + (d.short_name || d.name || "")).toLowerCase();
    const combined = /combin|both|merged/.test(k);
    const rna = /rna.?seq|rnaseq/.test(k);
    const array = /array|chip|affy|agilent/.test(k);
    if (combined) {
      return "Both technologies pooled, so its dynamic range, and the spread of its " +
        "correlations, sits between the two, nearest whichever compendium contributes more " +
        "samples.";  // fmt: skip
    }
    if (rna) {
      return "RNA-seq counts reads, so it separates expression levels over a wide dynamic range: " +
        "the span between the faintest and the strongest signal it can still tell apart. Part of " +
        "why r reaches more extreme values here is that range, not tighter biology.";
    }
    if (array) {
      return "A microarray reads fluorescence from probes, which saturate at the top of their " +
        "range and sink into background at the bottom. That narrower dynamic range compresses " +
        "real differences between samples, so r is pulled toward zero relative to RNA-seq.";
    }
    return "";
  }

  function cards(parent, name, items, value, onChange, compact) {
    const row = document.createElement("div"); row.className = "cards" + (compact ? " compact" : ""); row.setAttribute("role", "radiogroup");
    items.forEach(function (it) {
      const l = document.createElement("label"); l.className = "card" + (it.value === value ? " on" : "");
      if (it.title) l.title = it.title;
      const i = document.createElement("input"); i.type = "radio"; i.name = name; i.value = it.value; i.checked = it.value === value;
      i.addEventListener("change", function () { if (i.checked) { onChange(it.value); renderOptions(); render(); } });
      l.appendChild(i);
      const v = document.createElement("span"); v.className = "card-body";
      v.innerHTML = '<span class="card-ico">' + it.icon + '</span><span class="card-txt"><b>' + esc(it.label) + "</b>" +
        (it.sub ? "<small>" + esc(it.sub) + "</small>" : "") + "</span>";
      l.appendChild(v); row.appendChild(l);
    });
    parent.appendChild(row);
  }
  /** A checkbox row with an icon and an optional link. */
  function toggle(parent, label, checked, onChange, ic, href, title) {
    const l = document.createElement("label"); l.className = "tog";
    const i = document.createElement("input"); i.type = "checkbox"; i.checked = checked;
    i.addEventListener("change", function () { onChange(i.checked); renderOptions(); render(); });
    l.appendChild(i);
    const t = document.createElement("span"); t.className = "tog-txt";
    t.innerHTML = (ic ? icon(ic, 16) : "") + "<span>" + esc(label) + "</span>";
    l.appendChild(t);
    if (title) l.title = title;
    parent.appendChild(l);
    if (href) {
      const a = document.createElement("a"); a.href = href; a.target = "_blank"; a.rel = "noopener"; a.className = "tog-link";
      a.innerHTML = icon("link", 12); a.title = "Open the publication"; a.setAttribute("aria-label", label + ": open the publication");
      t.appendChild(a);
    }
    return i;
  }
  function rampSwatch(key) {
    const stops = RAMPS[key].map(function (s) { return s[1] + " " + Math.round(100 * s[0]) + "%"; }).join(",");
    return '<span class="ramp-sw" style="background:linear-gradient(90deg,' + stops + ')"></span>';
  }

  function renderOptions() {
    const body = document.getElementById("options-body");
    body.innerHTML = "";
    const sets = D.correlations.datasets;
    if (sets.length > 1) {
      cards(section(body, "Expression data", "data", true), "opt-ds", sets.map(function (d) {
        return { value: d.key, label: d.short_name || d.name,
                 sub: d.samples ? d.samples.toLocaleString() + " samples" : "",
                 title: dynamicRangeNote(d),
                 icon: datasetIconHtml(d, datasetIcon(d) === "combined" ? 20 : 26) };  // fmt: skip
      }), (sets.find(function (d) { return d.key === state.dataset; }) || sets.find(function (d) { return d.key === D.correlations.default; }) || sets[0]).key,
      function (v) { state.dataset = v; });
    }
    const dia = section(body, "Diamonds show", "diamond", true);
    cards(dia, "opt-color", [
      { value: "r", label: "Correlation r", sub: "as measured", icon: icon("diamond", 22) },
      { value: "resid", label: "Correlation vs typical", sub: "r minus median r at that spacing", icon: icon("resid", 22) },
    ], state.color, function (v) { state.color = v; }, true);
    if (similar.size) toggle(dia, "Hatch pairs with similar sequence (r may be technical)", state.simMark, function (v) { state.simMark = v; }, "similar", null,
      "Gene pairs that share long stretches of DNA: array probes cross-hybridize and reads map to both genes. Their hover text always says so.");
    const colSec = section(body, "Colors", "palette", true);
    cards(colSec, "opt-ramp", [
      { value: "original", label: "Original", sub: "rainbow, as in 2007", icon: rampSwatch("original") },
      { value: "diverging", label: "Color-blind safe", sub: "blue–white–red", icon: rampSwatch("diverging") },
    ], state.ramp, function (v) { state.ramp = v; });
    // Operon predictions and related genomes share one full-width row: the operon maps take
    // two columns and the single genome toggle squeezes into a narrow third.
    let opRow = null;
    if (D.operon_sets.length) {
      opRow = document.createElement("div");
      opRow.className = "opt-row";
      body.appendChild(opRow);
      const ops = section(opRow, "Operon predictions", "operon");
      const opCols = document.createElement("div"); opCols.className = "two"; ops.appendChild(opCols);
      const opA = document.createElement("div"), opB = document.createElement("div");
      opCols.appendChild(opA); opCols.appendChild(opB);
      const half = Math.ceil(D.operon_sets.length / 2);
      D.operon_sets.forEach(function (s, oi) {
        toggle(oi < half ? opA : opB, s.name + (s.kind === "builtin" ? " (heuristic)" : ""),
               state.ops.has(s.key), setToggle(state.ops, s.key), null, s.url, s.source);  // fmt: skip
      });
    }
    const rel = section(opRow || body, "Related genomes", "flip");
    toggle(rel, "Flip rows to match the reference's direction", state.flip, function (v) { state.flip = v; }, null, null,
      "Reverse a comparison row when its region lies on the opposite strand");
    if (D.site_sets.length) {
      const sites = section(body, "Promoters and terminators (mapped sites)", "flask", true);
      const note = document.createElement("p"); note.className = "sub-note";
      note.textContent = "Off by default: they are dense. Turn on a map, then choose which marks to show.";
      sites.appendChild(note);
      // Three columns: which maps, which marks, and which conditions. The conditions are short
      // and would otherwise leave the right of this section empty.
      const cols = document.createElement("div");
      cols.className = siteConditions.size ? "three" : "two";
      sites.appendChild(cols);
      const left = document.createElement("div"), mid = document.createElement("div");
      cols.appendChild(left); cols.appendChild(mid);
      D.site_sets.forEach(function (s) { toggle(left, s.name, state.sites.has(s.key), setToggle(state.sites, s.key), null, s.url, s.source); });
      toggle(mid, "Start sites", state.starts, function (v) { state.starts = v; }, "start");
      toggle(mid, "Mapped 3' ends", state.ends, function (v) { state.ends = v; }, "end");
      toggle(mid, "Antisense sites", state.antisense, function (v) { state.antisense = v; }, "antisense");
      if (siteConditions.size) {
        const right = document.createElement("div");
        cols.appendChild(right);
        const ch = document.createElement("div"); ch.className = "sub-h"; ch.textContent = "Conditions"; right.appendChild(ch);
        Array.from(siteConditions).sort().forEach(function (c) { toggle(right, c, state.conds.has(c), setToggle(state.conds, c)); });
      }
    }
    // Junctions sit next to the mapped sites above them: both describe what happens
    // between neighbouring genes. Predictions come last, after the measurements.
    if (jxFeatures.length) {
      const jx = section(body, "Junction features (strip between genes)", "junction", true);
      const note = document.createElement("p"); note.className = "sub-note";
      note.textContent = "A summary of each junction between neighbors on the same strand, drawn in a band under the genes. Hover a checkbox for its definition and source.";
      jx.appendChild(note);
      const cols = document.createElement("div"); cols.className = "two"; jx.appendChild(cols);
      const left = document.createElement("div"), right = document.createElement("div");
      cols.appendChild(left); cols.appendChild(right);
      const JX_TOG = { start: ["TSS before the next gene (solid head = leaderless)", "jstart"], antisense: ["Antisense TSS in the gap", "jantisense"],
        terminator: ["Hairpin prediction (ViennaRNA)", "jterm"], readthrough: ["SEnd-seq readthrough (share of transcripts continuing)", "jrt"] };
      jxFeatures.forEach(function (f, n) { toggle(n < 2 ? left : right, JX_TOG[f][0], state.jx.has(f), setToggle(state.jx, f), JX_TOG[f][1], null, JX.sources[f] || ""); });
    }
    // A genome with regulators but no binding coordinates still deserves a word here.
    // Leaving the section out entirely reads as a bug or an empty toggle; saying why the
    // track is absent is both more honest and more useful than silence.
    if (REG && REG.tfs && !(REG.sites && REG.sites.length) && REG.no_sites_note) {
      const tf = section(body, SITES_LABEL || "Regulator binding sites", "tfsite", true);
      const n = document.createElement("p");
      n.className = "sub-note";
      n.innerHTML = REG.no_sites_note;
      tf.appendChild(n);
    }
    if (REG && REG.sites && REG.sites.length) {
      {
        const tf = section(body, SITES_LABEL, "tfsite", true);
        const n = document.createElement("p"); n.className = "sub-note";
        n.textContent = REG.sites_note || "";
        tf.appendChild(n);
        toggle(tf, "Regulator binding sites predicted from the motif", state.tfsites,
               function (v) { state.tfsites = v; }, "tfsite", null,
               "A diamond in each promoter where a regulator's motif matches. Darker marks are "
               + "regulators whose predictions the binding experiment confirmed more often; a "
               + "filled brown mark was itself confirmed. Hover for the match and the "
               + "regulator-to-target correlation, click for its scatter plot.");  // fmt: skip
        toggle(tf, "Include regulators whose predictions are rarely confirmed", state.tfsAll,
               function (v) { state.tfsAll = v; }, "check", null,
               "Off, only regulators with at least a fifth of their predicted sites confirmed "
               + "by the binding experiment are drawn, which is still about 17 times the rate "
               + "for a random promoter. On, every regulator with a matrix is drawn, which is "
               + "mostly noise.");  // fmt: skip
      }
    }
    const sc = section(body, "Scatter plots", "stars", true);
    toggle(sc, "Test whether a condition class differs from the rest (exploratory)", state.ctest, function (v) { state.ctest = v; }, "stars", null,
      "Genome-wide, no condition class changes coupling more than chance would, and the per-pair test has little power: a star is a lead, not a finding.");
    const act = document.createElement("div");
    act.className = "row-actions";
    const reset = document.createElement("button");
    reset.type = "button"; reset.className = "btn outline small"; reset.innerHTML = icon("reset", 14) + " Reset display options";
    reset.addEventListener("click", function () {
      const keep = { rep: state.rep, center: state.center };
      Object.assign(state, defaults(), keep);
      renderOptions(); render();
    });
    act.appendChild(reset); body.appendChild(act);
  }

  function renderAbout() {
    const body = document.getElementById("about-body");
    const list = function (items) { return "<ul>" + items.map(function (s) { return "<li>" + esc(s) + "</li>"; }).join("") + "</ul>"; };
    const kbd = function (k) { return "<kbd>" + esc(k) + "</kbd>"; };
    body.innerHTML =
      list(meta.summary || []) +
      "<h3>Reading the picture</h3><p>Each diamond is the Pearson correlation of the two genes at the ends of its diagonals. " +
      "Diamonds next to the gene row are neighbors; those higher up are further apart. Below, each related genome is " +
      "shown around the ortholog of the center gene: a tile in the same color as a reference gene is its ortholog, " +
      "and black means no ortholog among the genes in view.</p>" +
      "<h3>Keyboard</h3><ul><li>" + kbd("[") + " " + kbd("]") + " back or forward 1 gene; " + kbd("{") + " " + kbd("}") +
      " 10 genes</li><li>" + kbd("/") + " find a gene; " + kbd("c") + " go to the triangle</li>" +
      "<li>In the triangle: arrow keys move between diamonds, " + kbd("Enter") + " opens the scatter plot, " + kbd("Home") +
      " returns to the center gene</li><li>" + kbd("Esc") + " closes a dialog or panel</li></ul>" +
      "<h3>Correlation data</h3>" + list(D.correlations.datasets.map(function (d) { return d.name + ": " + (d.source || ""); })) +
      (D.operon_sets.length ? "<h3>Operon predictions</h3><ul>" + D.operon_sets.map(function (s) {
        return "<li>" + esc(s.name) + ": " + esc(s.source || "") + (s.url ? " <a href='" + esc(s.url) + "' target='_blank' rel='noopener'>PubMed</a>" : "") + "</li>";
      }).join("") + "</ul>" : "") +
      (D.site_sets.length ? "<h3>Transcript sites</h3>" + list(D.site_sets.map(function (s) { return s.name + ": " + (s.source || "") + " (coordinates on " + (s.genome_version || "?") + ")"; })) : "") +
      (JX ? "<h3>Junction features</h3>" + list(jxFeatures.map(function (f) { return JX_NAME[f] + ": " + (JX.sources[f] || ""); })) : "") +
      (geneTables.length ? "<h3>Gene tables</h3>" + list(geneTables.map(function (t) { return t.name + ": " + (t.source || ""); })) : "") +
      ((meta.citations || []).length ? "<h3>Citations</h3>" + list(meta.citations) : "") +
      "<details><summary>Build details and input files</summary><p>Built " + esc(meta.built) +
      " with Operon Correlation Browser " + esc(meta.tool_version) + ".</p>" + list(meta.inputs || []) + "</details>";
  }

  function popover(btnId, panelId) {
    const btn = document.getElementById(btnId), panel = document.getElementById(panelId);
    const set = function (open) { panel.hidden = !open; btn.setAttribute("aria-expanded", open ? "true" : "false"); };
    btn.addEventListener("click", function (e) { e.stopPropagation(); closePopovers(panelId); set(panel.hidden); });
    panel.addEventListener("click", function (e) { e.stopPropagation(); });
    return { close: function () { set(false); }, id: panelId, btn: btn, panel: panel };
  }
  const popovers = [popover("options-btn", "options"), popover("about-btn", "about")];
  function closePopovers(except) { popovers.forEach(function (p) { if (p.id !== except) p.close(); }); }
  document.addEventListener("click", function () { closePopovers(null); });

  // ---- Scatter plot of two genes across samples -------------------------------
  // Per-sample values are loaded on demand from expr/<dataset>/ (script files, so this
  // also works from file://): samples.js once, then one chunk file per 100 genes.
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


  // Category colors: gray is reserved for catch-all categories so it never stands for a real condition.
  // Every colour here has to read against both a light and a dark ground, so the pale olives
  // and mustards of the default matplotlib cycle are replaced with saturated hues.
  const CATEGORY_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b",
    "#e377c2", "#17becf", "#c400a0", "#3d5afe", "#ff3d00", "#00897b", "#ad1457", "#6b6ecf"];
  const GREY_CATEGORY = /^(other|uncategorized|all samples)/i;
  function categoryColors(names) {
    let j = 0;
    return names.map(function (n) { return GREY_CATEGORY.test(n) ? "#8a8a8a" : CATEGORY_COLORS[j++ % CATEGORY_COLORS.length]; });
  }
  function fisherCI(r, n) {
    if (r === null || n <= 3) return null;
    const z = Math.atanh(Math.max(-0.999999, Math.min(0.999999, r))), se = 1 / Math.sqrt(n - 3);
    return [Math.tanh(z - 1.96 * se), Math.tanh(z + 1.96 * se)];
  }

  const dlg = document.getElementById("scatter");
  let opener = null;
  let scatterSim;
  function openScatter(ga, gb, r, from, sim) {
    scatterSim = sim;
    const set = corrSet;
    if (!set.scatter) return;
    opener = from || document.activeElement;
    const body = document.getElementById("scatter-body");
    document.getElementById("scatter-title").innerHTML = "<b>" + esc(ga.id) + "</b>" + (ga.name ? " <i>" + esc(ga.name) + "</i>" : "") +
      " vs <b>" + esc(gb.id) + "</b>" + (gb.name ? " <i>" + esc(gb.name) + "</i>" : "") +
      " &nbsp; <span class='" + (missingIn(ga, gb).length ? "no-data-tag" : "dim") + "'>" +
      (missingIn(ga, gb).length ? "Missing data"
        : "Pearson r = " + (r === null ? "not computed" : r.toFixed(3)) + " across " + esc(set.name)) +
      "</span>";
    // A gene this data set never measured has nothing to plot: say so instead of drawing an
    // empty pair of axes.
    const unmeasured = missingIn(ga, gb);
    if (unmeasured.length) {
      const why = unmeasured.map(pseudoKind).filter(Boolean)
        .map(function (k) { return k.why; });  // fmt: skip
      body.innerHTML = "<p class='no-data-msg'>" +
        unmeasured.map(function (g) { return pseudoBadge(g); }).join("") +
        "Missing data</p><p class='no-data-why'>" +
        esc(missingText(ga, gb)) + ". There is nothing to plot for this pair.</p>" +
        (why.length ? "<p class='no-data-why'>" + esc(why.join(" ")) + "</p>" : "") +
        "<p class='dim'>" + esc(set.source || "") + "</p>";  // fmt: skip
      hideTip();
      dlg.appendChild(tip);
      if (!dlg.open) dlg.showModal();
      document.getElementById("scatter-close").focus();
      return;
    }
    body.innerHTML = "<p class='dim'>Loading expression values&hellip;</p>";
    hideTip();
    dlg.appendChild(tip); // the dialog sits in the top layer; the tooltip must live inside it
    if (!dlg.open) dlg.showModal();
    document.getElementById("scatter-close").focus();
    let x = null, y = null, pending = 3, failed = null;
    const step = function (err) { if (err) failed = err; if (--pending === 0) drawScatter(set, ga, gb, x, y, failed); };
    samplesMeta(set, step);
    geneValues(set, ga.id, function (v, err) { x = v; step(err); });
    geneValues(set, gb.id, function (v, err) { y = v; step(err); });
  }

  /**
   * Which condition classes drive a correlation?
   * Values are z-scored within each GEO series, so a series contributes to the overall r
   * only through its own within-series correlation. The unit of evidence is therefore a
   * block: the samples sharing one series and one class (at least 5 samples). Each block
   * gives one Fisher-z correlation and one vote. For each class, the statistic is the mean
   * block z in the class minus the mean in all other blocks; its null distribution comes
   * from permuting class labels among blocks. Two-sided p, Benjamini-Hochberg across
   * classes. Calibration on random gene pairs: about 0.5% of class tests reach q < 0.05.
   * Also reported: each class's share of the summed cross-products (covariance).
   */
  const BLOCK_MIN = 5, NPERM = 2000;
  function driverTest(x, y, ok, meta, seed) {
    const groups = new Map();
    let n = 0, mx = 0, my = 0;
    for (let i = 0; i < x.length; i++) if (ok(i)) { n++; mx += x[i]; my += y[i]; }
    if (n < 10) return null;
    mx /= n; my /= n;
    const share = new Map(); let total = 0;
    for (let i = 0; i < x.length; i++) {
      if (!ok(i)) continue;
      const k = meta.category[i], key = (meta.gse[i] || meta.ids[i]) + "|" + k;
      if (!groups.has(key)) groups.set(key, { k: k, idx: [] });
      groups.get(key).idx.push(i);
      const c = (x[i] - mx) * (y[i] - my); total += c; share.set(k, (share.get(k) || 0) + c);
    }
    const labels = [], zs = [];
    groups.forEach(function (g) {
      if (g.idx.length < BLOCK_MIN) return;
      const xs = g.idx.map(function (i) { return x[i]; }), ys = g.idx.map(function (i) { return y[i]; });
      const r = pearson(xs, ys, function () { return true; });
      if (r === null) return;
      labels.push(g.k); zs.push(Math.atanh(Math.max(-0.999, Math.min(0.999, r))));
    });
    const m = zs.length;
    if (m < 4) return null;
    const sumAll = zs.reduce(function (a, b) { return a + b; }, 0);
    const cats = Array.from(new Set(labels));
    const obs = new Map();
    cats.forEach(function (k) {
      let s = 0, c = 0;
      labels.forEach(function (l, j) { if (l === k) { s += zs[j]; c++; } });
      if (c >= 2 && m - c >= 2) obs.set(k, { c: c, d: s / c - (sumAll - s) / (m - c), zc: s / c, zr: (sumAll - s) / (m - c) });
    });
    // Seeded generator so the same pair always gives the same p-values.
    let st = seed >>> 0 || 1;
    const rand = function () { st ^= st << 13; st ^= st >>> 17; st ^= st << 5; return (st >>> 0) / 4294967296; };
    const exceed = new Map(); obs.forEach(function (_, k) { exceed.set(k, 0); });
    const perm = zs.slice();
    for (let p = 0; p < NPERM; p++) {
      for (let j = m - 1; j > 0; j--) { const t = Math.floor(rand() * (j + 1)), v = perm[j]; perm[j] = perm[t]; perm[t] = v; }
      // A random class of size c is the first c entries of the shuffled list.
      const prefix = [0]; for (let j = 0; j < m; j++) prefix.push(prefix[j] + perm[j]);
      obs.forEach(function (o, k) {
        const s = prefix[o.c], d = s / o.c - (sumAll - s) / (m - o.c);
        if (Math.abs(d) >= Math.abs(o.d) - 1e-12) exceed.set(k, exceed.get(k) + 1);
      });
    }
    const res = new Map();
    obs.forEach(function (o, k) {
      res.set(k, { p: (exceed.get(k) + 1) / (NPERM + 1), d: o.d, blocks: o.c, rBlocks: Math.tanh(o.zc), rRest: Math.tanh(o.zr),
        covShare: total ? share.get(k) / total : null });
    });
    const tested = Array.from(res.keys()).sort(function (a, b) { return res.get(a).p - res.get(b).p; });
    let prev = 1;
    for (let j = tested.length - 1; j >= 0; j--) {
      const r = res.get(tested[j]);
      prev = Math.min(prev, r.p * tested.length / (j + 1));
      r.q = prev;
    }
    return { classes: res, nBlocks: m, nPerm: NPERM };
  }
  function vsRest(t) {
    if (!t) return "<span class='num vs'>&ndash;</span>";
    const sig = stars(t.q);
    if (!sig) return "<span class='num vs'></span>";
    return "<span class='num vs " + (t.d > 0 ? "up" : "down") + "'>" + (t.d > 0 ? "\u25b2" : "\u25bc") + sig + "</span>";
  }
  function stars(q) { return q < 0.001 ? "***" : q < 0.01 ? "**" : q < 0.05 ? "*" : ""; }

  function drawScatter(set, ga, gb, x, y, err) {
    const body = document.getElementById("scatter-body");
    const meta = store(set.key).samples;
    if (err || !x || !y || !meta) {
      body.innerHTML = "<p>Per-sample values are not available for this gene pair" + (err ? " (" + esc(err.message) + ")" : "") + ".</p>";
      return;
    }
    body.innerHTML = "";
    const selected = new Set();
    const flagged = new Map((set.flagged || []).map(function (f) { return [f.series, f.reason]; }));
    const colors = categoryColors(meta.categories);
    const W = 460, H = 460, M = 50;
    const ok = function (i) { return !isNaN(x[i]) && !isNaN(y[i]); };
    let lo = Infinity, hi = -Infinity, nOk = 0;
    for (let i = 0; i < x.length; i++) if (ok(i)) { nOk++; lo = Math.min(lo, x[i], y[i]); hi = Math.max(hi, x[i], y[i]); }
    const pad = (hi - lo) * 0.04 || 1; lo -= pad; hi += pad;
    const sx = function (v) { return M + (v - lo) / (hi - lo) * (W - M - 10); };
    const sy = function (v) { return H - M - (v - lo) / (hi - lo) * (H - M - 10); };
    const wrap = document.createElement("div"); wrap.className = "scatter-wrap"; body.appendChild(wrap);
    const svg = el("svg", { width: W, height: H, class: "scatter-svg", role: "img" });
    wrap.appendChild(svg);
    const legend = document.createElement("div"); legend.className = "scatter-legend"; wrap.appendChild(legend);
    legend.style.minHeight = H + "px"; // the class list spans the full height of the plot
    const note = document.createElement("div"); note.className = "scatter-notes"; body.appendChild(note);
    const rAll = pearson(x, y, ok);
    svg.setAttribute("aria-label", "Scatter plot of " + ga.id + " against " + gb.id + " across " + nOk + " samples, r = " + (rAll === null ? "n/a" : rAll.toFixed(2)));

    // Rows: one per category, largest first; small categories are drawn last so they stay visible.
    const rows = meta.categories.map(function (name, k) {
      const inCat = function (i) { return ok(i) && meta.category[i] === k; };
      let n = 0; for (let i = 0; i < x.length; i++) if (inCat(i)) n++;
      const r = pearson(x, y, inCat);
      return { k: k, name: name, n: n, r: r, ci: fisherCI(r, n) };
    }).filter(function (row) { return row.n > 0; }).sort(function (a, b) { return b.n - a.n; });
    const drawOrder = rows.map(function (row) { return row.k; });
    let seed = 0;
    (ga.id + "|" + gb.id).split("").forEach(function (ch) { seed = (seed * 31 + ch.charCodeAt(0)) | 0; });
    const drv = state.ctest ? driverTest(x, y, ok, meta, seed) : null;
    rows.forEach(function (row) { row.t = drv ? drv.classes.get(row.k) : null; });

    function draw() {
      svg.innerHTML = "";
      const tick = Math.max(1, Math.round((hi - lo) / 7));
      for (let v = Math.ceil(lo / tick) * tick; v <= hi; v += tick) {
        el("line", { x1: sx(v), x2: sx(v), y1: 10, y2: H - M, stroke: v === 0 ? "#bbb" : "#eee" }, svg);
        el("line", { x1: M, x2: W - 10, y1: sy(v), y2: sy(v), stroke: v === 0 ? "#bbb" : "#eee" }, svg);
        el("text", { x: sx(v), y: H - M + 14, "text-anchor": "middle", "font-size": 10, fill: "#666" }, svg).textContent = v;
        el("text", { x: M - 6, y: sy(v) + 3, "text-anchor": "end", "font-size": 10, fill: "#666" }, svg).textContent = v;
      }
      el("line", { x1: M, y1: H - M, x2: W - 10, y2: H - M, stroke: "#999" }, svg);
      el("line", { x1: M, y1: 10, x2: M, y2: H - M, stroke: "#999" }, svg);
      el("line", { x1: sx(lo), y1: sy(lo), x2: sx(hi), y2: sy(hi), stroke: "#ccc", "stroke-dasharray": "4,3" }, svg);
      const xl = el("text", { x: (M + W) / 2, y: H - 12, "text-anchor": "middle", "font-size": 12 }, svg);
      xl.textContent = ga.id + (ga.name ? " " + ga.name : "") + " (z-score within GEO series)";
      const yl = el("text", { x: 14, y: (H - M) / 2, "text-anchor": "middle", "font-size": 12, transform: "rotate(-90 14 " + (H - M) / 2 + ")" }, svg);
      yl.textContent = gb.id + (gb.name ? " " + gb.name : "") + " (z-score within GEO series)";
      const pts = el("g", {}, svg);
      const focus = selected.size > 0;
      const dot = function (i, k, on) {
        const c = el("circle", { cx: sx(x[i]), cy: sy(y[i]), r: on ? (focus ? 2.8 : 2.1) : 1.8,
          fill: on ? colors[k] : "#c4c4c4", "fill-opacity": on ? (focus ? 0.9 : 0.6) : 0.45 }, pts);
        c.dataset.i = i;
      };
      // Background first (unselected, gray when something is selected), then each category in draw order.
      const byCat = new Map();
      for (let i = 0; i < x.length; i++) if (ok(i)) {
        const k = meta.category[i];
        if (!byCat.has(k)) byCat.set(k, []);
        byCat.get(k).push(i);
      }
      if (focus) drawOrder.forEach(function (k) { if (!selected.has(k)) (byCat.get(k) || []).forEach(function (i) { dot(i, k, false); }); });
      drawOrder.forEach(function (k) { if (!focus || selected.has(k)) (byCat.get(k) || []).forEach(function (i) { dot(i, k, true); }); });
      legend.querySelectorAll(".legend-row").forEach(function (b) { b.setAttribute("aria-pressed", selected.has(+b.dataset.k) ? "true" : "false"); });
    }
    svg.addEventListener("mousemove", function (e) {
      const t = e.target;
      if (t.tagName !== "circle") { hideTip(); return; }
      const i = +t.dataset.i;
      const fl = flagged.get(meta.gse[i]);
      showTip(e, "<b>" + esc(meta.ids[i]) + "</b> " + esc(meta.gse[i] || "") + "<br>" + esc(meta.title[i] || "") +
        (fl ? "<br><span class='warn'>Flagged series: " + esc(fl) + "</span>" : "") +
        "<br><span class='dim'>" + esc(meta.categories[meta.category[i]]) + "</span><br>" +
        esc(ga.id) + ": " + x[i].toFixed(2) + ", " + esc(gb.id) + ": " + y[i].toFixed(2));
    });
    svg.addEventListener("mouseleave", hideTip);

    // Legend as a small forest plot: r with its 95% interval per condition class.
    let fmin = 0;
    rows.forEach(function (row) { if (row.ci) fmin = Math.min(fmin, row.ci[0]); });
    fmin = Math.floor(fmin * 5) / 5;
    const FW = 170, fx = function (v) { return 12 + (v - fmin) / (1 - fmin) * (FW - 18); };
    const head = document.createElement("div"); head.className = "legend-head";
    const axis = el("svg", { width: FW, height: 14 });
    [fmin, 0, 0.5, 1].filter(function (v, i, a) { return a.indexOf(v) === i; }).forEach(function (v) {
      const t = el("text", { x: fx(v), y: 11, "text-anchor": "middle", "font-size": 9, fill: "#767676" }, axis);
      t.textContent = v;
    });
    head.innerHTML = "<span></span><span>Condition class</span><span class='num'>n</span><span class='num'>r</span>" +
      (drv ? "<span class='num' title='Class r compared with r in all other samples; block permutation test, BH-adjusted'>vs rest</span>" : "<span></span>");
    head.appendChild(axis);
    if (drv) {
      const sum = document.createElement("div"); sum.className = "drivers";
      const up = rows.filter(function (r) { return r.t && r.t.q < 0.05 && r.t.d > 0; })
        .sort(function (a, b) { return (b.t.covShare || 0) - (a.t.covShare || 0); });
      const down = rows.filter(function (r) { return r.t && r.t.q < 0.05 && r.t.d < 0; });
      const pct = function (v) { return Math.round(100 * v) + "%"; };
      const names = function (rs) { return rs.map(function (r) { return esc(r.name); }).join(", "); };
      const items = [];
      if (up.length) {
        const r0 = up[0];
        sum.innerHTML = "<b>Strongest in " + esc(r0.name) + "</b> <span class='dim'>(exploratory)</span>";
        items.push("Within-series r " + r0.t.rBlocks.toFixed(2) + " in its " + r0.t.blocks + " series vs " + r0.t.rRest.toFixed(2) +
          " elsewhere (q = " + r0.t.q.toPrecision(2) + ")");
        if (rAll !== null && rAll > 0.2 && r0.t.covShare > 0) items.push(pct(r0.t.covShare) + " of the covariance from " + pct(r0.n / nOk) + " of the samples");
        if (up.length > 1) items.push("Also stronger in: " + names(up.slice(1)));
        if (down.length) items.push("Weaker in: " + names(down));
      } else if (down.length) {
        sum.innerHTML = "<b>No class is stronger at q &lt; 0.05</b> <span class='dim'>(exploratory)</span>";
        items.push("Weaker in: " + names(down));
      } else {
        sum.innerHTML = "<b>No class passes q &lt; 0.05</b> <span class='dim'>(exploratory; not the same as no difference)</span>";
      }
      if (items.length) sum.innerHTML += "<ul>" + items.map(function (t) { return "<li>" + t + "</li>"; }).join("") + "</ul>";
      legend.appendChild(sum);
    }
    legend.appendChild(head);
    const rowBox = document.createElement("div"); rowBox.className = "legend-rows"; legend.appendChild(rowBox);
    rows.forEach(function (row) {
      const item = document.createElement("button");
      item.type = "button"; item.className = "legend-row" + (row.n < 20 ? " small-n" : "");
      item.dataset.k = row.k;
      item.setAttribute("aria-pressed", "false");
      item.title = row.ci ? "r = " + row.r.toFixed(2) + ", 95% interval " + row.ci[0].toFixed(2) + " to " + row.ci[1].toFixed(2) : "too few samples";
      item.innerHTML = "<span class='sw' style='background:" + colors[row.k] + "'></span>" +
        "<span class='nm'>" + esc(row.name) + "</span><span class='num'>" + row.n + "</span><span class='num'>" +
        (row.r === null ? "&ndash;" : row.r.toFixed(2)) + "</span>" + (drv ? vsRest(row.t) : "<span></span>");
      if (row.t) {
        item.title += "\nTypical within-series r: " + row.t.rBlocks.toFixed(2) + " in this class (" + row.t.blocks + " series) vs " + row.t.rRest.toFixed(2) +
          " in other series; permutation p = " + row.t.p.toPrecision(2) + ", BH q = " + row.t.q.toPrecision(2) +
          (row.t.covShare !== null ? "\n" + Math.round(100 * row.t.covShare) + "% of the covariance from " + Math.round(100 * row.n / nOk) + "% of the samples" : "");
      }
      const f = el("svg", { width: FW, height: 16, "aria-hidden": "true" });
      el("line", { x1: fx(0), x2: fx(0), y1: 0, y2: 16, stroke: "#ccc" }, f);
      if (rAll !== null) el("line", { x1: fx(rAll), x2: fx(rAll), y1: 0, y2: 16, stroke: "#999", "stroke-dasharray": "2,2" }, f);
      if (row.ci) {
        el("line", { x1: fx(row.ci[0]), x2: fx(row.ci[1]), y1: 8, y2: 8, stroke: "#444", "stroke-width": 1.5 }, f);
        el("circle", { cx: fx(row.r), cy: 8, r: 4, fill: colors[row.k], stroke: "#333", "stroke-width": 0.8 }, f);
      }
      item.appendChild(f);
      item.addEventListener("click", function () {
        if (selected.has(row.k)) selected.delete(row.k); else selected.add(row.k);
        draw();
      });
      rowBox.appendChild(item);
    });
    const acts = document.createElement("div"); acts.className = "legend-actions";
    const clear = document.createElement("button");
    clear.type = "button"; clear.className = "btn outline small"; clear.textContent = "Show all classes";
    clear.addEventListener("click", function () { selected.clear(); draw(); });
    acts.appendChild(clear);
    acts.appendChild(document.createTextNode("Click a class to highlight it"));
    legend.appendChild(acts);

    // Key to the figure: short bullets, with the test's method folded away.
    const li = function (t) { return "<li>" + t + "</li>"; };
    let keyHtml = "<ul class='key'>" +
      li("<b>" + nOk.toLocaleString() + "</b> of " + meta.ids.length.toLocaleString() + " samples have both genes; r = " + (rAll === null ? "n/a" : rAll.toFixed(3)) +
        " <span class='dim'>(from stored 8-bit values)</span>") +
      li("Each point is one sample, z-scored per gene within its GEO series") +
      li("Bars: 95% interval of r; dashed line: r over all samples") +
      li("Gray rows: fewer than 20 samples, so wide intervals") +
      (drv ? li("<b>\u25b2/\u25bc vs rest</b>: class r higher or lower than in the other samples") +
        li("<b>*</b> q &lt; 0.05, <b>**</b> &lt; 0.01, <b>***</b> &lt; 0.001; blank: not significant; &ndash;: too few samples to test") : "") +
      "</ul>";
    if (drv) {
      keyHtml += "<details class='method'><summary>How the vs-rest test works</summary><ul class='key'>" +
        li("One within-series r per block: \u2265 " + BLOCK_MIN + " samples sharing a GEO series and class (" + drv.nBlocks + " blocks here)") +
        li("Class labels permuted among blocks, " + drv.nPerm.toLocaleString() + " times; Benjamini-Hochberg across this pair's classes") +
        li("Exploratory: about 1 random gene pair in 20 gets a star, so a star is a lead to check, not a finding") +
        "</ul></details>";
    }
    const warn = [];
    if (scatterSim !== undefined) warn.push(similarText(scatterSim));
    if (flagged.size) {
      const inPlot = new Map();
      for (let i = 0; i < x.length; i++) if (ok(i) && flagged.has(meta.gse[i])) inPlot.set(meta.gse[i], (inPlot.get(meta.gse[i]) || 0) + 1);
      if (inPlot.size) warn.push("Flagged series: " + Array.from(inPlot.keys()).map(function (g) {
        return "<span title='" + esc(flagged.get(g)) + "'>" + esc(g) + " (" + inPlot.get(g) + " samples)</span>"; }).join(", ") +
        ". In these series, reads appear to be shared between overlapping genes, so values for genes that overlap a neighbor may be inflated.");
    }
    if (warn.length) keyHtml = "<ul class='key warn-list'>" + warn.map(li).join("") + "</ul>" + keyHtml;
    keyHtml += "<p class='source dim'>Source: " + esc(set.source || set.name) + "</p>";
    note.innerHTML = keyHtml;
    const ctl = document.createElement("label"); ctl.className = "tog ctest-tog";
    const cb = document.createElement("input"); cb.type = "checkbox"; cb.checked = state.ctest;
    cb.addEventListener("change", function () { state.ctest = cb.checked; writeHash(false); renderOptions(); updateOptionsCount(); drawScatter(set, ga, gb, x, y, err); });
    ctl.appendChild(cb);
    ctl.appendChild(document.createTextNode(" Test whether a condition class differs from the rest (exploratory; applies to all scatter plots)"));
    ctl.title = "Genome-wide, no condition class changes coupling more than chance would, and this per-pair test has little power; treat a star as a lead to check, not a finding.";
    note.insertBefore(ctl, note.firstChild);
    draw();
  }
  dlg.addEventListener("close", function () {
    hideTip();
    document.body.appendChild(tip);
    if (opener && document.contains(opener)) opener.focus();
  });
  document.getElementById("scatter-close").addEventListener("click", function () { dlg.close(); });
  dlg.addEventListener("click", function (e) {
    if (e.target !== dlg) return; // a click on the backdrop lands on the dialog element itself
    const b = dlg.getBoundingClientRect();
    if (e.clientX < b.left || e.clientX > b.right || e.clientY < b.top || e.clientY > b.bottom) dlg.close();
  });

  // ---- Gene panel: protein domains of a gene and of its orthologs --------------
  // Clues for poorly annotated genes: the same protein in a related genome may carry a
  // better name, and shared Pfam domains show what the proteins have in common.
  const geneDlg = document.getElementById("gene-dlg");
  const HYPO = /hypothetical|uncharacteri[sz]ed|unknown function|^putative uncharacterized|^protein$|^conserved protein$|DUF\d|UPF\d/i;
  const DOMAIN_COLORS = ["#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#b07aa1", "#76b7b2", "#edc948", "#9c755f", "#ff9da7", "#86bcb6", "#d37295", "#a0cbe8"];
  let geneOpener = null;
  function isDuf(acc) { const p = ANN && ANN.pfam[acc]; return !!p && /^(DUF|UPF)\d/.test(p[0]); }
  function cogCats(cogId) {
    if (!ANN || !cogId || !ANN.cog[cogId]) return [];
    return ANN.cog[cogId][1].split("").map(function (l) { return [l, (ANN.cog_categories || {})[l] || ""]; });
  }

  function openGenePanel(refGene, refIdx, from, only) {
    geneOpener = from || document.activeElement;
    const rows = [];
    if (refGene) {
      rows.push({ genome: ref.display_name, key: ref.key, gene: refGene, ref: true });
      D.comparisons.forEach(function (c) {
        const oid = c.orth[refGene.id];
        if (oid === undefined) { rows.push({ genome: c.display_name, key: c.key, gene: null }); return; }
        const hit = c.index.get(oid);
        rows.push({ genome: c.display_name, key: c.key, gene: hit ? c.replicons[hit.rep].genes[hit.idx] : { id: oid } });
      });
    } else {
      rows.push({ genome: only.comp.display_name, key: only.comp.key, gene: only.gene, ref: true });
    }
    const head = rows[0].gene;
    const title = document.getElementById("gene-title");
    title.innerHTML = "<b>" + esc(head.id) + "</b>" + (head.name ? " <i>" + esc(head.name) + "</i>" : "") +
      " &nbsp;<span class='prod'>" + esc(head.product || "") + "</span>" +
      (refGene ? "" : " <span class='dim'>(" + esc(only.comp.display_name) + "; no ortholog among the reference genes in view)</span>");
    const isReg = refGene && regulatorOf(refGene);
    title.innerHTML = pseudoBadge(refGene || head) +
      (isReg ? "<span class='reg-badge'>regulator</span> " : "") + title.innerHTML;  // fmt: skip
    const body = document.getElementById("gene-body");
    body.innerHTML = "";

    if (refGene) {
      const acts = document.createElement("div"); acts.className = "gene-actions";
      const isCenter = refIdx === state.center;
      const go = document.createElement("button");
      go.type = "button"; go.className = "btn"; go.textContent = isCenter ? "This is the center gene" : "Center the view on " + refGene.id;
      go.disabled = isCenter;
      go.addEventListener("click", function () { geneDlg.close(); state.center = refIdx; render(true); });
      acts.appendChild(go);
      const af = alphafoldOf(ref.key, refGene.id);
      if (af) {
        const a = document.createElement("span");
        a.innerHTML = alphafoldLink(af, "AlphaFold structure \u2197", "btn outline af-link");
        acts.appendChild(a.firstChild);
      }
      acts.appendChild(document.createTextNode(refGene.start.toLocaleString() + "–" + refGene.end.toLocaleString() +
        ", " + (refGene.strand === "+" ? "forward" : "reverse") + " strand"));
      body.appendChild(acts);
      body.appendChild(cluesBox(rows));
      geneTables.forEach(function (t) { const box = geneTableBox(t, refGene); if (box) body.appendChild(box); });
    }
    // A regulator gets a second tab; every other gene keeps the single-panel dialog.
    const regPanel = refGene ? regulationPanel(refGene) : null;
    const main = document.createElement("div");
    main.appendChild(architectures(rows));
    const note = document.createElement("p"); note.className = "gene-note";
    note.textContent = ANN
      ? "Proteins drawn to scale and shifted so the domain shared by most of them lines up. Domains: Pfam families above the gathering threshold; COG: best-matching cluster of orthologous groups. Orthologs as used for the rows below the picture." +
        (ANN.alphafold ? " 3D: AlphaFold DB predicted structure, matched through UniProt (absent when UniProt lists no prediction for that strain's protein)." : "")
      : "No protein-domain annotation in this build; products are as annotated in each genome.";
    main.appendChild(note);
    if (regPanel) {
      // Tabs lead the dialog, so they are not confused with the buttons below them.
      const tabs = document.createElement("div"); tabs.className = "dlg-tabs"; tabs.setAttribute("role", "tablist");
      const n = (regulatorOf(refGene).targets || []).length;
      const panes = [{ label: "Protein and orthologs", node: main, cls: "" },
                     { label: "Regulation \u00b7 " + n + " targets", node: regPanel, cls: " reg" }];  // fmt: skip
      const btns = panes.map(function (pane, i) {
        const b = document.createElement("button");
        b.type = "button"; b.className = "dlg-tab" + pane.cls + (i === 0 ? " on" : "");
        b.textContent = pane.label; b.setAttribute("role", "tab");
        b.setAttribute("aria-selected", i === 0 ? "true" : "false");
        pane.node.hidden = i !== 0;
        b.addEventListener("click", function () {
          panes.forEach(function (q, k) {
            q.node.hidden = k !== i;
            btns[k].classList.toggle("on", k === i);
            btns[k].setAttribute("aria-selected", k === i ? "true" : "false");
          });
        });
        tabs.appendChild(b);
        return b;
      });
      body.insertBefore(tabs, body.firstChild);
      panes.forEach(function (q) { body.appendChild(q.node); });
    } else {
      body.appendChild(main);
    }
    hideTip();
    geneDlg.appendChild(tip);
    if (!geneDlg.open) geneDlg.showModal();
    const first = body.querySelector("button:not([disabled])") || geneDlg.querySelector(".dlg-close");
    first.focus();
  }

  // ---- Regulation panel (only for genes that are regulators) --------------------
  const EFFECT = { IND: ["induced", "up"], REP: ["repressed", "down"], no: ["no change", "flat"],
                   NA: ["not measured", "flat"] };  // fmt: skip
  const EFFECT_ORDER_V = { IND: 0, REP: 1, no: 2, NA: 3 };
  function regulatorOf(g) { return REG && REG.tfs ? REG.tfs[g.id] || null : null; }

  /** Sequence logo: each position's letters stacked, height = information content in bits. */
  function logoSvg(pwm) {
    const W = 19, H = 58, pad = 14, bits = 2;
    const svg = el("svg", { width: pad + pwm.length * W + 6, height: H + 18, class: "logo",
                            role: "img" }, null, "http://www.w3.org/2000/svg");  // fmt: skip
    svg.setAttribute("aria-label", "Sequence logo, " + pwm.length + " positions");
    const COL = { A: "#2e7d32", C: "#1565c0", G: "#ef6c00", T: "#c62828" };
    el("line", { x1: pad - 3, y1: 0, x2: pad - 3, y2: H, stroke: "#999" }, svg);
    const t2 = el("text", { x: pad - 6, y: 9, "text-anchor": "end", "font-size": 8, fill: "#666" }, svg);
    t2.textContent = "2";
    const t0 = el("text", { x: pad - 6, y: H, "text-anchor": "end", "font-size": 8, fill: "#666" }, svg);
    t0.textContent = "0";
    pwm.forEach(function (col, i) {
      let ic = 2;
      col.forEach(function (v) { if (v > 0) ic += v * Math.log2(v); });
      ic = Math.max(0, Math.min(bits, ic));
      const letters = ["A", "C", "G", "T"].map(function (b, k) { return { b: b, p: col[k] }; })
        .filter(function (x) { return x.p > 0.001; }).sort(function (a, b) { return a.p - b.p; });
      let y = H;
      letters.forEach(function (x) {
        const h = (x.p * ic / bits) * H;
        if (h < 0.4) return;
        y -= h;
        const g = el("g", { transform: "translate(" + (pad + i * W) + "," + y + ") scale(" + (W / 13.5) + "," + (h / 10.5) + ")" }, svg);
        const tx = el("text", { x: 0, y: 10, "font-size": 14, "font-family": "monospace",
                                "font-weight": "700", fill: COL[x.b] }, g);  // fmt: skip
        tx.textContent = x.b;
      });
      const lab = el("text", { x: pad + i * W + W / 2, y: H + 12, "text-anchor": "middle",
                               "font-size": 8, fill: "#888" }, svg);  // fmt: skip
      lab.textContent = String(i + 1);
    });
    return svg;
  }

  function regulationPanel(g) {
    const rec = regulatorOf(g);
    if (!rec) return null;
    const box = document.createElement("div"); box.className = "regpanel";
    const dsKey = corrSet && corrSet.key ? corrSet.key : null;
    const m = rec.motif;
    let html = "";
    if (m) {
      html += "<div class='reg-h'>Binding motif</div>";
      if (!m.pwm && m.consensus) {
        html += "<p class='reg-cons'><code>" + esc(m.consensus) + "</code>" +
          "<span class='dim'> consensus only; capitals are the better-conserved positions</span></p>";
      }
      if (m.pwm && REG.motif_note) {
        html += "<p class='dim reg-meta reg-motif-note'>" + esc(REG.motif_note) + "</p>";
      }
      if (m.e_value !== undefined || m.n_sites !== undefined) {
        const bits = [];
        if (m.n_sites !== undefined) bits.push(m.n_sites.toLocaleString() + " sites");
        if (m.e_value !== undefined) bits.push("E = " + m.e_value.toExponential(1).replace("-", "−"));
        html += "<p class='dim reg-meta'>" + bits.join(" · ") + "</p>";
      }
    }
    box.innerHTML = html;
    if (m && m.pwm) box.insertBefore(logoSvg(m.pwm), box.querySelector(".reg-meta") || null);

    // Functional enrichment of the bound set, already corrected at build time.
    const enr = rec.enrichment || [];
    if (enr.length) {
      const eh = document.createElement("div"); eh.className = "reg-h";
      eh.textContent = "Functions over-represented among the bound genes";
      box.appendChild(eh);
      const et = document.createElement("table"); et.className = "reg-table enr-table";
      et.innerHTML = "<thead><tr><th>Category</th><th>Source</th><th class='num'>Genes</th>" +
        "<th class='num'>Fold</th><th class='num'>q</th><th>Test</th></tr></thead>";
      const eb = document.createElement("tbody");
      enr.forEach(function (e) {
        const gsea = e.method.indexOf("GSEA") === 0;
        const tr = document.createElement("tr");
        tr.innerHTML = "<td>" + esc(e.label) + "</td>" +
          "<td class='dim'>" + esc(e.ont) + "</td>" +
          "<td class='num'>" + (gsea ? e.n_set : e.n_hit + " / " + e.n_set) + "</td>" +
          "<td class='num'>" + (e.stat === null ? "" : (gsea ? e.stat.toFixed(2) : e.stat.toFixed(1) + "×")) + "</td>" +
          "<td class='num'>" + (e.q === null ? "" : (e.q < 0.001 ? e.q.toExponential(0) : e.q.toFixed(3))) + "</td>" +
          "<td class='dim'>" + esc(e.method) + "</td>";
        eb.appendChild(tr);
      });
      et.appendChild(eb);
      const ew = document.createElement("div"); ew.className = "reg-scroll enr-scroll";
      ew.appendChild(et);
      box.appendChild(ew);
      if (REG.enrichment_note) {
        const en = document.createElement("p"); en.className = "dim reg-meta";
        en.textContent = REG.enrichment_note;
        box.appendChild(en);
      }
    }

    const ts = rec.targets || [];
    const counts = { IND: 0, REP: 0, no: 0, NA: 0 };
    ts.forEach(function (t) { counts[t.e] = (counts[t.e] || 0) + 1; });
    const head = document.createElement("div"); head.className = "reg-h";
    head.textContent = "Genes bound near their start: " + ts.length;
    box.appendChild(head);
    const sum = document.createElement("p"); sum.className = "reg-sum";
    sum.innerHTML = "<span class='eff up'>▲ " + counts.IND + " induced</span>" +
      "<span class='eff down'>▼ " + counts.REP + " repressed</span>" +
      "<span class='eff flat'>" + (counts.no + counts.NA) + " no change</span>" +
      " <span class='dim'>" + esc(REG.effect_label) + "</span>";
    box.appendChild(sum);

    // One correlation column per expression data set, and every column sortable.
    const dsets = (REG.datasets || []).map(function (k) {
      const d = (D.correlations.datasets || []).filter(function (x) { return x.key === k; })[0];
      return { key: k, label: d ? (d.short_name || d.name) : k };
    });
    const tbl = document.createElement("table"); tbl.className = "reg-table";
    const cols = [{ k: "g", label: "Target" }, { k: "d", label: "Distance", num: true },
                  { k: "e", label: "Effect" }, { k: "lfc", label: "log2 FC", num: true }]
      .concat(dsets.map(function (d) { return { k: "r:" + d.key, label: "r " + d.label, num: true }; }));  // fmt: skip
    tbl.innerHTML = "<thead><tr>" + cols.map(function (c) {
      return "<th class='sortable" + (c.num ? " num" : "") + "' data-k='" + c.k + "'>" +
        esc(c.label) + "<span class='sort-ar'></span></th>";
    }).join("") + "</tr></thead>";
    const tb = document.createElement("tbody");
    tbl.appendChild(tb);
    const valOf = function (t, k) {
      if (k.indexOf("r:") === 0) { const v = t.r ? t.r[k.slice(2)] : undefined; return v === undefined ? null : v; }
      if (k === "g") return t.g;
      if (k === "e") return EFFECT_ORDER_V[t.e] === undefined ? 9 : EFFECT_ORDER_V[t.e];
      const v = t[k];
      return v === undefined ? null : v;
    };
    let sortKey = dsets.length ? "r:" + (dsKey || dsets[0].key) : "d";
    let sortDesc = true;
    function renderRows() {
      const rows = ts.slice().sort(function (a, b) {
        const x = valOf(a, sortKey), y = valOf(b, sortKey);
        const ax = x === null ? null : (sortKey.indexOf("r:") === 0 ? Math.abs(x) : x);
        const ay = y === null ? null : (sortKey.indexOf("r:") === 0 ? Math.abs(y) : y);
        if (ax === null && ay === null) return 0;
        if (ax === null) return 1;      // missing values always sink
        if (ay === null) return -1;
        if (ax === ay) return 0;
        return (ax > ay ? 1 : -1) * (sortDesc ? -1 : 1);
      });
      tb.innerHTML = "";
      rows.slice(0, 200).forEach(function (t) {
        const hit = findRefGene(t.g);
        const gene = hit ? hit.gene : null;
        const eff = EFFECT[t.e] || EFFECT.NA;
        const tr = document.createElement("tr");
        tr.innerHTML = "<td><button type='button' class='linkbtn' data-g='" + esc(t.g) + "'>" + esc(t.g) +
            "</button>" + (gene && gene.name ? " <i>" + esc(gene.name) + "</i>" : "") + "</td>" +
          "<td class='num dim'>" + (t.d === null || t.d === undefined ? "" : minus(t.d) + " nt") + "</td>" +
          "<td><span class='eff " + eff[1] + "'>" + esc(eff[0]) + "</span></td>" +
          "<td class='num'>" + (t.lfc === null || t.lfc === undefined ? "" : minus(t.lfc.toFixed(2))) + "</td>" +
          dsets.map(function (d) {
            const v = t.r ? t.r[d.key] : undefined;
            return "<td class='num" + (d.key === dsKey ? " on" : "") + "'>" +
              (v === undefined ? "<span class='dim'>\u2013</span>" : minus(v.toFixed(2))) + "</td>";
          }).join("");
        tb.appendChild(tr);
      });
      tbl.querySelectorAll("th.sortable").forEach(function (th) {
        const on = th.getAttribute("data-k") === sortKey;
        th.classList.toggle("on", on);
        th.querySelector(".sort-ar").textContent = on ? (sortDesc ? " \u25bc" : " \u25b2") : "";
        th.setAttribute("aria-sort", on ? (sortDesc ? "descending" : "ascending") : "none");
      });
    }
    tbl.querySelector("thead").addEventListener("click", function (e) {
      const th = e.target.closest ? e.target.closest("th.sortable") : null;
      if (!th) return;
      const k = th.getAttribute("data-k");
      if (k === sortKey) sortDesc = !sortDesc; else { sortKey = k; sortDesc = true; }
      renderRows();
    });
    renderRows();
    const wrap = document.createElement("div"); wrap.className = "reg-scroll"; wrap.appendChild(tbl);
    box.appendChild(wrap);
    if (ts.length > 200) {
      const more = document.createElement("p"); more.className = "dim";
      more.textContent = "Showing the 200 targets with the strongest correlation.";
      box.appendChild(more);
    }
    wrap.addEventListener("click", function (e) {
      const b = e.target.closest ? e.target.closest(".linkbtn") : null;
      if (!b) return;
      const hit = findRefGene(b.getAttribute("data-g"));
      if (hit) { geneDlg.close(); state.rep = hit.rep; state.center = hit.idx; render(true); }
    });
    const cav = document.createElement("p"); cav.className = "reg-caveat";
    cav.textContent = REG.caveat || "";
    if (REG.caveat) box.appendChild(cav);
    if (REG.source) {
      const src = document.createElement("p"); src.className = "gt-src dim";
      src.innerHTML = esc(REG.source) + (REG.url ? " <a href='" + esc(REG.url) + "' target='_blank' rel='noopener'>source</a>" : "");
      box.appendChild(src);
    }
    return box;
  }

  function cluesBox(rows) {
    const refRow = rows[0], g = refRow.gene;
    const box = document.createElement("div");
    const items = [];
    const others = rows.slice(1).filter(function (r) { return r.gene && r.gene.product && !HYPO.test(r.gene.product); });
    const hypo = !g.product || HYPO.test(g.product);
    if (hypo) {
      others.forEach(function (r) { items.push("<i>" + esc(r.genome) + "</i>: " + esc(r.gene.id) + " is annotated as <b>" + esc(r.gene.product) + "</b>"); });
      const an = annOf(refRow.key, g.id);
      if (an) {
        an[2].filter(function (d) { return !isDuf(d[0]); }).forEach(function (d) {
          const p = ANN.pfam[d[0]];
          items.push("Pfam domain " + pfamLink(d[0], "<b>" + esc(p[0]) + "</b>") + " (" + esc(p[1]) + "), residues " + d[1] + "–" + d[2]);
        });
        cogCats(an[1]).forEach(function (c) {
          if (c[0] !== "S" && c[0] !== "R") items.push("COG category <b>" + esc(c[0]) + "</b>: " + esc(c[1]) + " (" + esc(an[1]) + ", " + esc(ANN.cog[an[1]][0]) + ")");
        });
      }
    }
    if (!items.length) return document.createElement("span");
    box.className = "clues";
    box.innerHTML = "<b>" + esc(g.id) + " is annotated as “" + esc(g.product || "no product") + "”. Clues to its function:</b><ul><li>" + items.join("</li><li>") + "</li></ul>";
    return box;
  }

  /** A per-gene table from the build (e.g. essentiality calls), with its optional note. */
  function geneTableBox(t, g) {
    const row = t.rows[g.id];
    if (!row) return null;
    const box = document.createElement("div"); box.className = "gene-table";
    const cells = t.columns.map(function (c, k) { return row[k] ? "<span class='gt-k'>" + esc(c) + "</span><span class='gt-v'>" + esc(minus(row[k])) + "</span>" : ""; }).join("");
    const note = row.length > t.columns.length ? row[t.columns.length] : "";
    box.innerHTML = "<div class='gt-h'>" + esc(t.name) + (t.url ? " <a href='" + esc(t.url) + "' target='_blank' rel='noopener'>source</a>" : "") + "</div>" +
      "<div class='gt-grid'>" + cells + "</div>" + (note ? "<p class='gt-note'>" + esc(note) + "</p>" : "") +
      (t.source ? "<p class='gt-src dim'>" + esc(t.source) + "</p>" : "");
    return box;
  }

  // AlphaFold DB predicted structures, keyed by UniProt accession (linked at build time).
  function alphafoldOf(genomeKey, id) {
    return ANN && ANN.alphafold && ANN.alphafold[genomeKey] ? ANN.alphafold[genomeKey][id] || null : null;
  }
  function alphafoldLink(acc, text, cls) {
    return "<a class='" + (cls || "") + "' href='https://alphafold.ebi.ac.uk/entry/" + encodeURIComponent(acc) +
      "' target='_blank' rel='noopener' title='AlphaFold predicted structure (UniProt " + esc(acc) + ")'>" + text + "</a>";
  }

  // Pfam families now live in InterPro; one page per accession.
  function pfamUrl(acc) { return "https://www.ebi.ac.uk/interpro/entry/pfam/" + encodeURIComponent(acc.split(".")[0]) + "/"; }
  function pfamLink(acc, text) {
    return "<a href='" + pfamUrl(acc) + "' target='_blank' rel='noopener' title='Open " + esc(acc) + " in InterPro/Pfam'>" + text + "</a>";
  }
  function architectures(rows) {
    const wrap = document.createElement("div");
    const grid = document.createElement("div"); grid.className = "arch";
    ["Genome", "Gene", "Product", "COG", "Protein domains (to scale)"].forEach(function (h) {
      const d = document.createElement("div"); d.className = "hd"; d.textContent = h; grid.appendChild(d);
    });
    // Anchor: the Pfam family found in most rows (the reference's first domain breaks ties).
    const anns = rows.map(function (r) { return r.gene ? annOf(r.key, r.gene.id) : null; });
    const count = new Map();
    anns.forEach(function (a) {
      if (!a) return;
      new Set(a[2].map(function (d) { return d[0]; })).forEach(function (acc) { count.set(acc, (count.get(acc) || 0) + 1); });
    });
    let anchor = null, best = 0;
    const refFirst = anns[0] && anns[0][2].length ? anns[0][2][0][0] : null;
    count.forEach(function (n, acc) { if (n > best || (n === best && acc === refFirst)) { anchor = acc; best = n; } });
    const anchorStart = anns.map(function (a) {
      if (!a || !anchor) return null;
      const d = a[2].find(function (x) { return x[0] === anchor; });
      return d ? d[1] : null;
    });
    const maxStart = Math.max.apply(null, anchorStart.map(function (v) { return v || 0; }).concat([0]));
    const shift = anchorStart.map(function (v) { return v === null || best < 2 ? 0 : maxStart - v; });
    let span = 1;
    anns.forEach(function (a, k) { if (a && a[0]) span = Math.max(span, shift[k] + a[0]); });
    const SW = 440, scale = (SW - 10) / span;
    const domColor = new Map();
    const colorOf = function (acc) {
      if (isDuf(acc)) return "#c9c9c9";
      if (!domColor.has(acc)) domColor.set(acc, DOMAIN_COLORS[domColor.size % DOMAIN_COLORS.length]);
      return domColor.get(acc);
    };
    rows.forEach(function (r, k) {
      const cls = r.ref ? " ref" : "";
      const cell = function (html, c) { const d = document.createElement("div"); d.className = c + cls; d.innerHTML = html; grid.appendChild(d); return d; };
      cell(esc(r.genome), "gn");
      if (!r.gene) {
        cell("<span class='dim'>no ortholog</span>", "lt"); cell("", "pr"); cell("", "cg"); cell("", "dm");
        return;
      }
      const g = r.gene, a = anns[k];
      const af = alphafoldOf(r.key, g.id);
      cell("<b>" + esc(g.id) + "</b>" + (g.name && g.name !== g.id ? " " + esc(g.name) : "") +
        (af ? " " + alphafoldLink(af, "3D", "af-badge") : ""), "lt");
      const hypo = !g.product || HYPO.test(g.product);
      cell(esc(g.product || "–"), "pr " + (hypo ? "hypo" : (rows[0].gene && HYPO.test(rows[0].gene.product || "") && !r.ref ? "informative" : "")));
      const cc = a ? cogCats(a[1]) : [];
      const cg = cell(cc.length ? esc(cc.map(function (c) { return c[0]; }).join("")) + " <span class='dim'>" + esc((a[1] || "").replace(/^COG/, "")) + "</span>" : "<span class='dim'>–</span>", "cg");
      if (cc.length) cg.title = a[1] + ": " + ANN.cog[a[1]][0] + "\n" + cc.map(function (c) { return c[0] + " = " + c[1]; }).join("\n");
      const dm = cell("", "dm");
      const svg = el("svg", { width: SW, height: 30 });
      dm.appendChild(svg);
      if (!a || !a[0]) { el("text", { x: 4, y: 15, "font-size": 11, fill: "#767676" }, svg).textContent = ANN ? "no Pfam domain" : ""; return; }
      const x0 = 5 + shift[k] * scale;
      el("line", { x1: x0, x2: x0 + a[0] * scale, y1: 11, y2: 11, stroke: "#888", "stroke-width": 3 }, svg);
      el("text", { x: Math.min(SW - 2, x0 + a[0] * scale + 2), y: 29, "font-size": 8, fill: "#999", "text-anchor": "end" }, svg).textContent = a[0] + " aa";
      a[2].forEach(function (d) {
        const p = ANN.pfam[d[0]] || [d[0], ""];
        const x = x0 + (d[1] - 1) * scale, w = Math.max(2, (d[2] - d[1] + 1) * scale);
        const fill = colorOf(d[0]);
        const link = el("a", { href: pfamUrl(d[0]), target: "_blank", rel: "noopener", class: "domlink",
          "aria-label": p[0] + " (" + d[0] + "), residues " + d[1] + " to " + d[2] + ": open in InterPro/Pfam" }, svg);
        const box = el("rect", { x: x, y: 3, width: w, height: 16, rx: 4, fill: fill, stroke: "#0006" }, link);
        if (w > p[0].length * 5.6 + 4) {
          el("text", { x: x + w / 2, y: 14.5, "text-anchor": "middle", "font-size": 9, fill: isDark(fill) ? "#fff" : "#000" }, link).textContent = p[0];
        }
        hover(box, function () {
          return "<b>" + esc(p[0]) + "</b> " + esc(d[0]) + "<br>" + esc(p[1]) + (p[2] ? " <span class='dim'>(clan " + esc(p[2]) + ")</span>" : "") +
            "<br><span class='dim'>" + esc(g.id) + " residues " + d[1] + "–" + d[2] + "</span>" +
            "<br><span class='dim'>click to open the Pfam entry</span>";
        });
      });
    });
    wrap.appendChild(grid);
    if (domColor.size || count.size) {
      const key = document.createElement("div"); key.className = "domkey";
      count.forEach(function (n, acc) {
        const p = ANN.pfam[acc] || [acc, ""];
        const s = document.createElement("span");
        s.innerHTML = "<span class='sw' style='background:" + colorOf(acc) + "'></span>" + pfamLink(acc, "<b>" + esc(p[0]) + "</b>") + " " + esc(p[1]) + " <span class='dim'>(" + n + " of " + rows.filter(function (r) { return r.gene; }).length + ")</span>";
        key.appendChild(s);
      });
      wrap.appendChild(key);
    }
    return wrap;
  }
  geneDlg.querySelector(".dlg-close").addEventListener("click", function () { geneDlg.close(); });
  geneDlg.addEventListener("close", function () {
    hideTip();
    document.body.appendChild(tip);
    if (geneOpener && document.contains(geneOpener)) geneOpener.focus();
  });
  geneDlg.addEventListener("click", function (e) {
    if (e.target !== geneDlg) return;
    const b = geneDlg.getBoundingClientRect();
    if (e.clientX < b.left || e.clientX > b.right || e.clientY < b.top || e.clientY > b.bottom) geneDlg.close();
  });

  // ---- Navigation, search and keyboard shortcuts --------------------------------
  function move(step) {
    const rep = ref.replicons[state.rep], n = rep.genes.length;
    let c = state.center + step;
    c = rep.topology === "linear" ? Math.max(0, Math.min(n - 1, c)) : ((c % n) + n) % n;
    if (c === state.center) return;
    const d = c - state.center;
    if (Math.abs(step) <= HALFV && Math.abs(d) === Math.abs(step)) slideTo(c, HALFV + d);
    else { state.center = c; render(true); }
  }
  // Hovering or focusing a jump button makes the gene it would center on blink.
  function navTarget(b, on) {
    document.querySelectorAll(".gene.nav-target").forEach(function (n) { n.classList.remove("nav-target"); });
    if (!on || b.disabled) return;
    const n = geneNodes[HALFV + parseInt(b.dataset.step, 10)];
    if (n) n.classList.add("nav-target");
  }
  // A small mouse beside each pair of arrows, its wheel turning the way that scrolling moves the
  // view: up to go back, down to go forward. It is the only hint that the figure takes the wheel
  // at all, so it animates on its own and kicks when the wheel is actually used.
  function wheelHint(dir) {
    const g = document.createElementNS(SVGNS, "svg");
    g.setAttribute("class", "wheelhint " + (dir < 0 ? "up" : "down"));
    g.setAttribute("viewBox", "0 0 16 24");
    g.setAttribute("width", "15"); g.setAttribute("height", "22");
    g.setAttribute("aria-hidden", "true");
    g.innerHTML =
      '<rect class="wh-body" x="1.5" y="1.5" width="13" height="21" rx="6.5"></rect>' +
      '<line class="wh-track" x1="8" y1="5.5" x2="8" y2="11.5"></line>' +
      '<circle class="wh-dot" cx="8" cy="8.5" r="1.9"></circle>';
    g.title = dir < 0 ? "Scroll up over the figure to go back"
                      : "Scroll down over the figure to go forward";  // fmt: skip
    return g;
  }
  function kickWheelHints(n) {
    document.querySelectorAll("#nav .btn.navarrow").forEach(function (b) {
      const s = parseInt(b.dataset.step, 10);
      if (s > 0 === n > 0) {
        b.classList.add("lit");
        clearTimeout(b._litT);
        b._litT = setTimeout(function () { b.classList.remove("lit"); }, 380);
      }
    });
    const sel = n < 0 ? ".wheelhint.up" : ".wheelhint.down";
    document.querySelectorAll(sel).forEach(function (h) {
      h.classList.remove("kick");
      h.getBoundingClientRect();               // force a reflow so it restarts
      h.classList.add("kick");
      // Cleared on a timer, not on animationend: with reduced motion the animation never runs,
      // and the class would stick and misreport the last direction scrolled.
      clearTimeout(h._kickT);
      h._kickT = setTimeout(function () { h.classList.remove("kick"); }, 380);
    });
  }

  // Whole groups of marks, switched from the figure itself. Display options still holds the
  // detail; this is for turning a dense layer on, looking, and turning it off again.
  function quickGroups() {
    const g = [];
    if (D.operon_sets.length) {
      g.push({ key: "ops", label: "Operons",
               on: function () { return state.ops.size > 0; },
               set: function (v) { state.ops = new Set(v ? D.operon_sets.map(function (s) { return s.key; }) : []); } });  // fmt: skip
    }
    if (D.site_sets && D.site_sets.length) {
      g.push({ key: "sites", label: "Promoters and terminators",
               on: function () { return state.sites.size > 0; },
               set: function (v) { state.sites = new Set(v ? D.site_sets.map(function (s) { return s.key; }) : []); } });  // fmt: skip
    }
    if (jxFeatures.length) {
      g.push({ key: "jx", label: "Junctions",
               on: function () { return state.jx.size > 0; },
               set: function (v) { state.jx = new Set(v ? jxFeatures : []); } });  // fmt: skip
    }
    if (REG && REG.sites) {
      g.push({ key: "tfs", label: SITES_LABEL,
               on: function () { return state.tfsites; },
               set: function (v) { state.tfsites = v; } });  // fmt: skip
    }
    return g;
  }
  function drawQuick() {
    const box = document.getElementById("quick");
    if (!box) return;
    // A slide renders the figure wider than the window for the duration of the animation.
    // Measuring against that geometry would fling the chips to a different place and back, so
    // they are left exactly where they are until the slide has finished.
    if (sliding) return;
    const groups = quickGroups();
    if (!groups.length) { box.hidden = true; return; }
    box.hidden = false;
    box.innerHTML = "";
    const chip = function (label, on, title, fn, cls) {
      const b = document.createElement("button");
      b.type = "button";
      b.className = "chip" + (on ? " on" : "") + (cls ? " " + cls : "");
      if (on !== null) b.setAttribute("aria-pressed", on ? "true" : "false");
      b.textContent = label;
      b.title = title;
      b.addEventListener("click", fn);
      return b;
    };
    // The triangle's apex is at top centre and it widens downward, so the free space on each
    // side is a wedge that is widest at the top. Longest labels go highest, and the two columns
    // alternate, so the stacks taper the way the wedges do.
    const cols = [document.createElement("div"), document.createElement("div")];
    cols[0].className = "quick-col left";
    cols[1].className = "quick-col right";
    groups.slice().sort(function (a, b) { return b.label.length - a.label.length; })
      .forEach(function (q, i) {
        const on = q.on();
        cols[i % 2].appendChild(chip(q.label, on,
          (on ? "Hide" : "Show") + " " + q.label.toLowerCase() + ". Display options has the detail.",
          function () { q.set(!q.on()); renderOptions(); render(); }));
      });  // fmt: skip
    const doReset = function () {
      const d = defaults();
      Object.keys(d).forEach(function (k) {
        if (k !== "rep" && k !== "center" && k !== "dataset") state[k] = d[k];
      });
      renderOptions(); render();
    };
    const resetTitle = "Back to the quiet default: operon predictions only, every other layer off.";
    cols[0].appendChild(chip("Reset", null, resetTitle, doReset, "reset"));
    cols[1].appendChild(chip("Reset", null, resetTitle, doReset, "reset"));
    box.appendChild(cols[0]); box.appendChild(cols[1]);
    // Placed after the frame settles: the key and the data switch are drawn in the same pass,
    // so their boxes are not final yet when this runs.
    requestAnimationFrame(function () { placeQuick(box); });
    // Once more after layout has flushed: wrapping a capped label changes row heights, which
    // moves the rows below it.
    setTimeout(function () { placeQuick(box); }, 60);
  }
  /**
   * Line the two columns up with the figure's own margins and drop them below the key and the
   * data switch, measured rather than guessed so they cannot creep back over either.
   */
  let quickRO = null;
  function placeQuick(box) {
    if (sliding) return;                 // see drawQuick: the geometry is transient mid-slide
    const fig = document.getElementById("figure");
    if (!fig) return;
    if (!quickRO && window.ResizeObserver) {
      quickRO = new ResizeObserver(function () { placeQuick(box); });
      quickRO.observe(fig);
    }
    const f = fig.getBoundingClientRect();
    const caps = Array.prototype.slice.call(document.querySelectorAll("#main .keycap"));
    const ds = document.getElementById("ds-switch");
    const nav = document.getElementById("nav");
    let top = nav ? nav.getBoundingClientRect().bottom - f.top + 8 : 108;
    if (caps.length) {
      const left = Math.min.apply(null, caps.map(function (c) { return c.getBoundingClientRect().left; }));
      const bot = Math.max.apply(null, caps.map(function (c) { return c.getBoundingClientRect().bottom; }));
      box.style.left = Math.max(0, left - f.left) + "px";
      top = Math.max(top, bot - f.top + 12);   // clear the ramp, its ticks and the legend row
    }
    if (ds && !ds.hidden) {
      const r = ds.getBoundingClientRect();
      box.style.right = Math.max(0, f.right - r.right) + "px";
      top = Math.max(top, r.bottom - f.top + 10);
    }
    box.style.top = Math.round(top) + "px";
    // Each row is capped to the wedge actually free beside the triangle at its own height,
    // measured off the drawn diamonds, so a long label wraps instead of covering data. If a row
    // still will not fit, the whole block drops a little and is measured again: that always
    // converges, because the wedges widen as the block moves up and the triangle narrows.
    const dias = Array.prototype.slice.call(document.querySelectorAll("#main .diamond"))
      .map(function (d) { return d.getBoundingClientRect(); });  // fmt: skip
    if (!dias.length) return;
    const fit = function () {
      // Cap each row to the wedge free beside the triangle at its own height.
      box.querySelectorAll(".quick-col").forEach(function (col) {
        const right = col.classList.contains("right");
        Array.prototype.forEach.call(col.children, function (c) {
          c.style.maxWidth = "";
          const a = c.getBoundingClientRect();
          let edge = right ? -Infinity : Infinity;
          dias.forEach(function (r) {
            if (a.top < r.bottom && a.bottom > r.top) {
              edge = right ? Math.max(edge, r.right) : Math.min(edge, r.left);
            }
          });
          if (!isFinite(edge)) return;
          const room = (right ? a.right - edge : edge - a.left) - 10;
          if (room > 60) c.style.maxWidth = Math.round(room) + "px";
        });
      });
      // Capping wraps labels and so moves the rows below, which is why this verifies the
      // finished layout rather than trusting the measurement above.
      let clear = true;
      box.querySelectorAll(".chip").forEach(function (c) {
        const a = c.getBoundingClientRect();
        dias.forEach(function (r) {
          if (a.left < r.right - 0.5 && a.right > r.left + 0.5 &&
              a.top < r.bottom - 0.5 && a.bottom > r.top + 0.5) clear = false;  // fmt: skip
        });
      });
      return clear;
    };
    // The wedges narrow downward, so a row that will not fit cannot be rescued by moving the
    // block: on a narrow window the chips drop into normal flow above the figure instead.
    box.classList.remove("stacked");
    if (!fit()) {
      box.classList.add("stacked");
      box.style.left = box.style.right = box.style.top = "";
      box.querySelectorAll(".chip").forEach(function (c) { c.style.maxWidth = ""; });
    }
  }

  // Scrolling over the figure walks along the chromosome: down goes forward, up goes back.
  // Deltas accumulate and are spent once per frame, so a trackpad's stream of small events
  // moves a gene at a time instead of flinging the view.
  (function () {
    const fig = document.getElementById("figure");
    if (!fig) return;
    const WHEEL_PX = 50;          // scroll distance that counts as one gene
    let acc = 0, raf = 0;
    fig.addEventListener("wheel", function (e) {
      if (e.ctrlKey || e.metaKey) return;      // leave browser zoom alone
      const dy = e.deltaY * (e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? 400 : 1);
      if (!dy) return;
      e.preventDefault();
      acc += dy;
      if (raf) return;
      raf = requestAnimationFrame(function () {
        raf = 0;
        const n = Math.trunc(acc / WHEEL_PX);
        if (!n) return;
        acc -= n * WHEEL_PX;
        kickWheelHints(n);
        // A direct jump, not a chained slide: queued slides chase each other and read as jerky.
        const rep = ref.replicons[state.rep], len = rep.genes.length;
        let c = state.center + n;
        c = rep.topology === "linear" ? Math.max(0, Math.min(len - 1, c)) : ((c % len) + len) % len;
        if (c === state.center) return;
        state.center = c;
        render(true);
      });
    }, { passive: false });
  })();
  (function () {
    const back = document.querySelector("#nav .navgroup:not(.right)");
    const fwd = document.querySelector("#nav .navgroup.right");
    if (back) back.appendChild(wheelHint(-1));                 // inner end of the back group
    if (fwd) fwd.insertBefore(wheelHint(1), fwd.firstChild);   // inner end of the forward group
  })();
  document.querySelectorAll("#nav button").forEach(function (b) {
    b.addEventListener("click", function () { move(parseInt(b.dataset.step, 10)); });
    ["mouseenter", "focus"].forEach(function (ev) { b.addEventListener(ev, function () { navTarget(b, true); }); });
    ["mouseleave", "blur"].forEach(function (ev) { b.addEventListener(ev, function () { navTarget(b, false); }); });
  });
  const msg = document.getElementById("search-msg");
  function say(html, ok) { msg.innerHTML = html; msg.classList.toggle("ok", !!ok); }
  function goTo(hit) { state.rep = hit.rep; state.center = hit.idx; render(true); }
  // Search index over the reference genes: locus tag, gene name and aliases, and product words.
  const searchIndex = [];
  ref.replicons.forEach(function (rep, r) {
    rep.genes.forEach(function (g, i) {
      const names = [g.name].concat(g.aliases || []).filter(function (x) { return x && x !== g.id; });
      const product = g.product || "";
      searchIndex.push({ g: g, hit: { rep: r, idx: i }, id: g.id.toLowerCase(),
        names: names.map(function (x) { return x.toLowerCase(); }), product: product.toLowerCase(),
        words: product.toLowerCase().split(/[^a-z0-9]+/).filter(Boolean) });
    });
  });
  /**
   * Name a real gene of this genome in the search hint, instead of a hard-coded one.
   * The three examples (locus tag, gene name, product words) are all taken from the
   * same gene, so the hint reads as one worked example. A genome whose annotation
   * carries no named gene with a product keeps the plain hint from index.html.
   */
  (function searchHint() {
    const input = document.getElementById("search-box");
    if (!input) return;
    const pick = searchIndex.find(function (e) {
      const g = e.g;
      return g.name && g.name !== g.id && g.product &&
        g.name.length <= 6 && g.product.length <= 34 &&
        !/^(hypothetical|uncharacteri[sz]ed|putative|conserved)/i.test(g.product);
    });
    if (!pick) return;
    const g = pick.g;
    input.title = "Find a gene by locus tag, gene name or product words, e.g. " +
      g.id + ", " + g.name + ", " + g.product + " (shortcut: /)";
  })();
  /** Ranked matches: locus tag, then gene name, then every typed word starting a product word. */
  function suggestions(q, limit) {
    q = q.trim().toLowerCase();
    if (!q) return [];
    const qw = q.split(/[^a-z0-9]+/).filter(Boolean);
    const scored = [];
    searchIndex.forEach(function (e) {
      let s = null, why = null;
      if (e.id === q) s = 0;
      else if (e.names.indexOf(q) >= 0) { s = 1; why = "name"; }
      else if (e.id.indexOf(q) === 0) s = 2 + e.id.length / 100;
      else if (e.names.some(function (n) { return n.indexOf(q) === 0; })) { s = 3; why = "name"; }
      else if (qw.length && qw.every(function (w) { return e.words.some(function (x) { return x.indexOf(w) === 0; }); })) {
        s = 4 + e.product.indexOf(qw[0]) / 1000; why = "product";
      } else if (e.id.indexOf(q) > 0 || e.names.some(function (n) { return n.indexOf(q) > 0; })) s = 5;
      else if (q.length >= 3 && e.product.indexOf(q) >= 0) { s = 6; why = "product"; }
      if (s !== null) scored.push({ e: e, s: s, why: why });
    });
    scored.sort(function (a, b) { return a.s - b.s || a.e.hit.rep - b.e.hit.rep || a.e.hit.idx - b.e.hit.idx; });
    scored.total = scored.length;
    const out = scored.slice(0, limit || 12);
    out.total = scored.length;
    return out;
  }
  function highlight(text, q) {
    const words = q.toLowerCase().split(/[^a-z0-9]+/).filter(Boolean);
    let html = esc(text);
    words.forEach(function (w) {
      html = html.replace(new RegExp("(^|[^a-z0-9>])(" + w.replace(/[.*+?^${}()|[\]\\]/g, "\\$&") + ")", "i"), "$1<mark>$2</mark>");
    });
    return html;
  }
  const box = document.getElementById("search-box");
  const list = document.getElementById("search-list");
  let listItems = [], active = -1;
  function closeList() { list.hidden = true; box.setAttribute("aria-expanded", "false"); box.removeAttribute("aria-activedescendant"); active = -1; }
  function choose(m) {
    closeList();
    box.value = m.g.id;
    goTo(m.hit);
    say("Centered on " + esc(m.g.id) + (m.g.name ? " " + esc(m.g.name) : "") + (m.g.product ? ": " + esc(m.g.product) : ""), true);
  }
  function setActive(k) {
    active = k;
    Array.from(list.children).forEach(function (li, j) { li.setAttribute("aria-selected", j === k ? "true" : "false"); });
    if (k >= 0 && list.children[k]) { box.setAttribute("aria-activedescendant", list.children[k].id); list.children[k].scrollIntoView({ block: "nearest" }); }
  }
  function openList() {
    const q = box.value;
    const res = suggestions(q, 12);
    listItems = res.map(function (x) { return x.e; });
    listItems.total = res.total;
    list.innerHTML = "";
    if (!listItems.length) { closeList(); return; }
    listItems.forEach(function (m, k) {
      const li = document.createElement("li");
      li.id = "search-opt-" + k; li.setAttribute("role", "option");
      li.innerHTML = "<b>" + highlight(m.g.id, q) + "</b>" + (m.g.name && m.g.name !== m.g.id ? " <i>" + highlight(m.g.name, q) + "</i>" : "") +
        "<span class='prod'>" + highlight(m.g.product || "", q) + "</span>";
      li.addEventListener("mousedown", function (e) { e.preventDefault(); choose(m); });
      li.addEventListener("mousemove", function () { if (active !== k) setActive(k); });
      list.appendChild(li);
    });
    if (listItems.total > listItems.length) {
      const li = document.createElement("li");
      li.className = "more"; li.setAttribute("aria-hidden", "true");
      li.textContent = (listItems.total - listItems.length).toLocaleString() + " more: keep typing to narrow";
      list.appendChild(li);
    }
    list.hidden = false;
    box.setAttribute("aria-expanded", "true");
    setActive(-1);
  }
  box.addEventListener("input", openList);
  box.addEventListener("focus", function () { if (box.value.trim()) openList(); });
  box.addEventListener("blur", function () { setTimeout(closeList, 100); });
  box.addEventListener("keydown", function (e) {
    if (list.hidden) { if (e.key === "ArrowDown" && box.value.trim()) { openList(); e.preventDefault(); } return; }
    if (e.key === "ArrowDown") { e.preventDefault(); setActive(Math.min(listItems.length - 1, active + 1)); }
    else if (e.key === "ArrowUp") { e.preventDefault(); setActive(Math.max(-1, active - 1)); }
    else if (e.key === "Escape") { e.preventDefault(); e.stopPropagation(); closeList(); }
    else if (e.key === "Enter" && active >= 0) { e.preventDefault(); choose(listItems[active]); }
  });
  document.getElementById("search").addEventListener("submit", function (e) {
    e.preventDefault();
    const raw = box.value.trim(), q = raw.toLowerCase();
    if (!q) { say(""); return; }
    const exact = geneLookup.get(q);
    const ms = suggestions(raw, 6);
    // An exact locus tag or name wins; otherwise a single match, or the best of several.
    const pick = exact ? searchIndex.find(function (x) { return x.hit.rep === exact.rep && x.hit.idx === exact.idx; }) : (ms.length ? ms[0].e : null);
    if (pick) {
      choose({ g: pick.g, hit: pick.hit });
      if (!exact && ms.total > 1) say("Centered on " + esc(pick.g.id) + (pick.g.name ? " " + esc(pick.g.name) : "") + ", the best of " + ms.total + " matches for “" + esc(raw) + "”. Pick another from the list as you type.", true);
      box.select();
      return;
    }
    say("No gene matches “" + esc(raw) + "” in " + esc(ref.display_name) + " (searched locus tags, gene names and products).");
  });
  document.getElementById("copy-link").addEventListener("click", function () {
    const url = location.href;
    const done = function () { say("Link to this view copied.", true); };
    if (navigator.clipboard && window.isSecureContext) navigator.clipboard.writeText(url).then(done, function () { window.prompt("Copy this link:", url); });
    else window.prompt("Copy this link:", url);
  });
  document.addEventListener("keydown", function (e) {
    if (e.key === "Escape") { closePopovers(null); return; }
    const t = e.target;
    if (dlg.open || geneDlg.open || e.ctrlKey || e.metaKey || e.altKey || (t && /^(INPUT|SELECT|TEXTAREA)$/.test(t.tagName))) return;
    const steps = { "[": -1, "]": 1, "{": -10, "}": 10 };
    if (steps[e.key] !== undefined) { e.preventDefault(); move(steps[e.key]); }
    else if (e.key === "/") { e.preventDefault(); box.focus(); box.select(); }
    else if (e.key === "c") { const d = diamonds.get(focusKey) || diamonds.get(HALF + "," + (HALF + 1)); if (d) d.focus(); }
  });
  window.addEventListener("popstate", function () { readHash(); renderOptions(); render(); });
  window.addEventListener("hashchange", function () { readHash(); renderOptions(); render(); });

  // ---- Start ------------------------------------------------------------------
  readHash();
  renderOptions();
  renderAbout();
  render();
  if (hashMiss) say("Gene “" + esc(hashMiss) + "” from the link was not found; showing " + esc(ref.replicons[state.rep].genes[state.center].id) + ".");
  window.OCB_VIEWER = { state: state, render: render, move: move }; // for scripted checks
})();
