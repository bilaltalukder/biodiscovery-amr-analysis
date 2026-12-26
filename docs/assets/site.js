(function () {
  "use strict";

  const dataFiles = ["overview", "pairs", "baselines", "sensitivities", "prevalence", "cluster-weight"];
  const state = { overview: null, pairs: [], baselines: [], sensitivities: [], prevalence: [], sort: "pairIndex", descending: false, page: 0, pageSize: 20 };
  const NS = "http://www.w3.org/2000/svg";
  const fmt = new Intl.NumberFormat("en-US");
  const fixed = (value, digits) => value === null || value === undefined || !Number.isFinite(Number(value)) ? "—" : Number(value).toFixed(digits);
  const estimateText = value => value === null || value === undefined ? "UNAVAILABLE" : value === "INF" ? "+∞" : value === "-INF" ? "−∞" : fixed(value, 3);
  const endpointText = endpoint => !endpoint || endpoint.kind === "undefined" ? "UNAVAILABLE" : endpoint.kind === "positive-infinity" ? "+∞" : endpoint.kind === "negative-infinity" ? "−∞" : fixed(endpoint.value, 3);
  const svgEl = (name, attrs) => { const el = document.createElementNS(NS, name); Object.keys(attrs || {}).forEach(key => el.setAttribute(key, String(attrs[key]))); return el; };
  const appendText = (svg, text, x, y, cls, anchor) => { const node = svgEl("text", { x, y, "class": cls || "axis-label", "text-anchor": anchor || "middle" }); node.textContent = text; svg.appendChild(node); return node; };
  const setStatus = (container, message) => { const node = container.parentElement.querySelector(".chart-loading"); if (node) { node.textContent = message; node.hidden = false; node.setAttribute("role", "status"); } };
  const hideStatus = container => { const node = container.parentElement.querySelector(".chart-loading"); if (node) node.hidden = true; };

  async function load() {
    try {
      const loaded = await Promise.all(dataFiles.map(async name => {
        const response = await fetch("./data/" + name + ".json", { cache: "no-cache" });
        if (!response.ok) throw new Error(name + ".json returned HTTP " + response.status);
        return [name, await response.json()];
      }));
      const data = Object.fromEntries(loaded);
      state.overview = data.overview;
      state.pairs = data.pairs;
      state.baselines = data.baselines;
      state.sensitivities = data.sensitivities;
      state.prevalence = data.prevalence;
      validateData(data);
      renderOverview(); renderScatter(); renderDelta(); renderBaseline(); renderSensitivities(); renderExplorer(); renderPrevalence(); bindControls();
    } catch (error) {
      document.querySelectorAll(".chart-loading").forEach(node => { node.hidden = false; node.textContent = "Research data could not be loaded. Open this page through a local web server and check that docs/data files are present. Details: " + error.message; node.setAttribute("role", "alert"); });
      const body = document.getElementById("pair-table-body"); if (body) body.innerHTML = "<tr><td colspan=\"7\">Data unavailable. Check the local server and docs/data files.</td></tr>";
    }
  }

  function validateData(data) {
    if (data.pairs.length !== 1128 || data.pairs.filter(pair => pair.estimable5).length !== 1121) throw new Error("Pair data count does not match the fixed analysis set.");
    if (data.baselines.some(item => item.pairs.length !== 1121)) throw new Error("Baseline summary pair count is incomplete.");
    if (data.prevalence.length !== 144) throw new Error("Expected three prevalence strata for 48 genes.");
  }

  function renderOverview() {
    const o = state.overview;
    const values = { sampleCount: fmt.format(o.sampleCount), clusteredSamples: fmt.format(o.clusteredSamples), clusterCount: fmt.format(o.clusterCount), unclusteredSamples: fmt.format(o.unclusteredSamples), eligibleGenes: fmt.format(o.eligibleGenes), pairCount: fmt.format(o.pairCount), estimablePairs: fmt.format(o.estimablePairs), nonEstimablePairs: fmt.format(o.nonEstimablePairs), medianAbsDelta: fixed(o.medianAbsDelta, 6), strictSignFlips: fmt.format(o.strictSignFlips), spearmanE1E2: fixed(o.spearmanE1E2, 5), bootstrapReplicates: fmt.format(o.bootstrapReplicates), e1BootstrapIidWidthRatio: fixed(o.e1BootstrapIidWidthRatio, 2) + "×", e2E1BootstrapWidthRatio: fixed(o.e2E1BootstrapWidthRatio, 3), precisionBaselineUAtMost005: fmt.format(o.precisionBaselineUAtMost005) + "/" + fmt.format(o.baselineValidPairs), kishBaselineUAtMost005: fmt.format(o.kishBaselineUAtMost005) + "/" + fmt.format(o.baselineValidPairs), threshold10Pairs: fmt.format(o.threshold10Pairs), smallClusterWeightPercent: fixed(o.smallClusterWeightPercent, 2) + "%" };
    document.querySelectorAll("[data-stat]").forEach(node => { const value = values[node.dataset.stat]; if (value !== undefined) node.textContent = value; });
  }

  function renderScatter() {
    const container = document.getElementById("scatter-chart"); const width = Math.max(330, Math.floor(container.clientWidth || 600)); const height = Math.max(260, Math.min(390, width * .61));
    const m = { top: 13, right: 14, bottom: 40, left: 45 }, iw = width - m.left - m.right, ih = height - m.top - m.bottom;
    const vals = state.pairs.flatMap(p => [p.e1, p.e2]).filter(Number.isFinite); const max = Math.max(1, ...vals.map(Math.abs)); const bound = Math.ceil(max * 1.08 * 2) / 2;
    const x = v => m.left + (v + bound) / (2 * bound) * iw; const y = v => m.top + ih - (v + bound) / (2 * bound) * ih;
    const svg = svgEl("svg", { viewBox: "0 0 " + width + " " + height, role: "group", "aria-labelledby": "scatter-title scatter-desc" });
    const title = svgEl("title", { id: "scatter-title" }); title.textContent = "E1 versus E2 log odds ratio for all 1,128 fixed gene pairs"; svg.appendChild(title); const desc = svgEl("desc", { id: "scatter-desc" }); desc.textContent = "Each point is a gene pair. Teal points meet the primary E2 estimability threshold; amber points do not."; svg.appendChild(desc);
    for (let tick = -bound; tick <= bound + 1e-8; tick += bound / 2) { const xx = x(tick), yy = y(tick); svg.appendChild(svgEl("line", { x1: xx, y1: m.top, x2: xx, y2: m.top + ih, "class": "grid-line" })); svg.appendChild(svgEl("line", { x1: m.left, y1: yy, x2: m.left + iw, y2: yy, "class": "grid-line" })); appendText(svg, fixed(tick, 1), xx, height - 20, "axis-label"); appendText(svg, fixed(tick, 1), m.left - 9, yy + 3, "axis-label", "end"); }
    svg.appendChild(svgEl("line", { x1: x(-bound), y1: y(-bound), x2: x(bound), y2: y(bound), "class": "axis-line", "stroke-dasharray": "4 5", "stroke-opacity": ".8" }));
    svg.appendChild(svgEl("line", { x1: m.left, y1: m.top + ih, x2: m.left + iw, y2: m.top + ih, "class": "axis-line" })); svg.appendChild(svgEl("line", { x1: m.left, y1: m.top, x2: m.left, y2: m.top + ih, "class": "axis-line" }));
    appendText(svg, "E1 · record-weighted logOR", m.left + iw / 2, height - 3, "axis-title"); const yt = appendText(svg, "E2 · cluster-weighted logOR", 12, m.top + ih / 2, "axis-title"); yt.setAttribute("transform", "rotate(-90 12 " + (m.top + ih / 2) + ")");
    const plotted = state.pairs.filter(pair => Number.isFinite(pair.e1) && Number.isFinite(pair.e2));
    plotted.forEach((pair, pointIndex) => { const circle = svgEl("circle", { cx: x(pair.e1), cy: y(pair.e2), r: pair.estimable5 ? 2.4 : 3.4, "class": "chart-point" + (pair.estimable5 ? "" : " not-estimable"), tabindex: pointIndex === 0 ? "0" : "-1", role: "button", "aria-label": pair.geneA + " and " + pair.geneB + ", E1 " + estimateText(pair.e1) + ", E2 " + estimateText(pair.e2) + (pair.estimable5 ? ", estimable" : ", non-estimable") }); const tip = svgEl("title"); tip.textContent = pair.geneA + " × " + pair.geneB + " · E1 " + estimateText(pair.e1) + " · E2 " + estimateText(pair.e2); circle.appendChild(tip); circle.addEventListener("click", () => showPair(pair)); circle.addEventListener("keydown", event => { if (event.key === "Enter" || event.key === " ") { event.preventDefault(); showPair(pair); } else if (["ArrowRight", "ArrowDown", "ArrowLeft", "ArrowUp"].includes(event.key)) { event.preventDefault(); const nextIndex = (pointIndex + (["ArrowRight", "ArrowDown"].includes(event.key) ? 1 : -1) + plotted.length) % plotted.length; const points = svg.querySelectorAll(".chart-point"); points[pointIndex].setAttribute("tabindex", "-1"); points[nextIndex].setAttribute("tabindex", "0"); points[nextIndex].focus(); } }); svg.appendChild(circle); });
    container.replaceChildren(svg); hideStatus(container);
  }

  function renderHistogram(containerId, values, label, color, accessible) {
    const container = document.getElementById(containerId); const width = Math.max(300, Math.floor(container.clientWidth || 460)); const height = 270; const m = { top: 15, right: 10, bottom: 37, left: 38 }, iw = width - m.left - m.right, ih = height - m.top - m.bottom; const finiteValues = values.filter(Number.isFinite);
    if (!finiteValues.length) { setStatus(container, "No finite values are available for this chart."); return; }
    let lo = Math.min(...finiteValues), hi = Math.max(...finiteValues); if (lo === hi) { lo -= .5; hi += .5; } const bins = 24, counts = new Array(bins).fill(0); finiteValues.forEach(v => { const idx = Math.min(bins - 1, Math.max(0, Math.floor((v - lo) / (hi - lo) * bins))); counts[idx] += 1; }); const peak = Math.max(...counts, 1); const x = i => m.left + i / bins * iw, y = v => m.top + ih - v / peak * ih;
    const svg = svgEl("svg", { viewBox: "0 0 " + width + " " + height, role: "img", "aria-label": accessible }); const title = svgEl("title"); title.textContent = accessible; svg.appendChild(title);
    [0, .5, 1].forEach(f => { const yy = m.top + ih * (1 - f); svg.appendChild(svgEl("line", { x1: m.left, y1: yy, x2: m.left + iw, y2: yy, "class": "grid-line" })); });
    counts.forEach((count, i) => { const bar = svgEl("rect", { x: x(i) + 1, y: y(count), width: Math.max(1, iw / bins - 2), height: m.top + ih - y(count), fill: color, "fill-opacity": ".78" }); const tip = svgEl("title"); tip.textContent = fixed(lo + (hi - lo) * i / bins, 3) + " to " + fixed(lo + (hi - lo) * (i + 1) / bins, 3) + ": " + fmt.format(count) + " pairs"; bar.appendChild(tip); svg.appendChild(bar); });
    svg.appendChild(svgEl("line", { x1: m.left, y1: m.top + ih, x2: m.left + iw, y2: m.top + ih, "class": "axis-line" })); appendText(svg, fixed(lo, 2), m.left, height - 15, "axis-label", "start"); appendText(svg, fixed((lo + hi) / 2, 2), m.left + iw / 2, height - 15, "axis-label"); appendText(svg, fixed(hi, 2), m.left + iw, height - 15, "axis-label", "end"); appendText(svg, label, m.left + iw / 2, height - 1, "axis-title"); container.replaceChildren(svg); hideStatus(container);
  }
  function renderDelta() { renderHistogram("delta-chart", state.pairs.filter(pair => pair.estimable5 && Number.isFinite(pair.delta)).map(pair => pair.delta), "ΔlogOR · E2 − E1", "#53ded4", "Distribution of Delta log odds ratios for primary-estimable pairs"); }
  function renderBaseline() {
    const container = document.getElementById("baseline-chart"); const width = Math.max(300, Math.floor(container.clientWidth || 450)), height = 260; const m = { top: 14, right: 10, bottom: 34, left: 38 }, iw = width - m.left - m.right, ih = height - m.top - m.bottom; const bins = 20;
    const series = state.baselines.map((item, index) => { const counts = new Array(bins).fill(0); item.uValues.forEach(value => { counts[Math.min(bins - 1, Math.floor(Math.max(0, Math.min(.999999, value)) * bins))] += 1; }); return { item, counts, color: index === 0 ? "#53ded4" : "#f0b96b" }; }); const peak = Math.max(1, ...series.flatMap(s => s.counts)); const x = i => m.left + i / bins * iw, y = v => m.top + ih - v / peak * ih;
    const svg = svgEl("svg", { viewBox: "0 0 " + width + " " + height, role: "img", "aria-label": "Overlaid histograms of per-pair baseline u p values" }); const title = svgEl("title"); title.textContent = "Precision-matched and Kish-matched baseline u p distributions"; svg.appendChild(title);
    [0,.5,1].forEach(f => svg.appendChild(svgEl("line", { x1: m.left, y1: m.top + ih * (1-f), x2: m.left + iw, y2: m.top + ih * (1-f), "class": "grid-line" })));
    series.forEach(s => s.counts.forEach((n, i) => { const rect = svgEl("rect", { x: x(i) + 1, y: y(n), width: Math.max(1, iw / bins - 2), height: m.top + ih - y(n), fill: s.color, "fill-opacity": ".52" }); const tip = svgEl("title"); tip.textContent = s.item.label + " · uₚ " + (i / bins).toFixed(2) + "–" + ((i+1)/bins).toFixed(2) + " · " + fmt.format(n) + " pairs"; rect.appendChild(tip); svg.appendChild(rect); }));
    svg.appendChild(svgEl("line", { x1: m.left, y1: m.top + ih, x2: m.left + iw, y2: m.top + ih, "class": "axis-line" })); [0,.25,.5,.75,1].forEach(v => appendText(svg, v.toFixed(2), m.left + v * iw, height - 13, "axis-label")); appendText(svg, "descriptive uₚ", m.left + iw / 2, height - 1, "axis-title"); container.replaceChildren(svg); hideStatus(container);
  }

  function renderSensitivities() {
    const labels = { leave_top_1_clusters_out: "Leave largest cluster out", leave_top_5_clusters_out: "Leave 5 largest clusters out", leave_top_10_clusters_out: "Leave 10 largest clusters out", leave_top_20_clusters_out: "Leave 20 largest clusters out", exclude_overall_cluster_size_1_2: "Exclude clusters with overall size 1–2", overall_cluster_size_class_1_2: "Overall cluster size class 1–2", overall_cluster_size_class_3_9: "Overall cluster size class 3–9", overall_cluster_size_class_10_plus: "Overall cluster size class 10+", unclustered_descriptive: "Unclustered · descriptive only" };
    const body = document.getElementById("sensitivity-body"); body.replaceChildren(); state.sensitivities.forEach(row => { const tr = document.createElement("tr"); [labels[row.scenario] || row.scenario, fmt.format(row.finiteE1Pairs), fixed(row.medianAbsE1, 3), fmt.format(row.finiteE2Pairs), row.medianAbsE2 === null ? "—" : fixed(row.medianAbsE2, 3)].forEach((value, i) => { const td = document.createElement("td"); td.textContent = value; if (i === 0 && row.scenario === "unclustered_descriptive") td.setAttribute("title", "Descriptive only; not independent validation"); tr.appendChild(td); }); body.appendChild(tr); });
  }

  function renderExplorer() { updateExplorer(); }
  function updateExplorer() {
    const search = (document.getElementById("gene-search").value || "").trim().toLowerCase(); const est = document.getElementById("estimability-filter").value; const direction = document.getElementById("direction-filter").value;
    let rows = state.pairs.filter(pair => (!search || pair.geneA.toLowerCase().includes(search) || pair.geneB.toLowerCase().includes(search)) && (est === "all" || (est === "estimable" ? pair.estimable5 : !pair.estimable5)) && (direction === "all" || (direction === "flip" ? pair.e1 * pair.e2 < 0 : pair.e1 * pair.e2 > 0)));
    rows.sort((a,b) => { let av = a[state.sort], bv = b[state.sort]; if (typeof av === "string") { av = av.toLowerCase(); bv = bv.toLowerCase(); } if (av === null || av === undefined) return 1; if (bv === null || bv === undefined) return -1; const order = av < bv ? -1 : av > bv ? 1 : 0; return state.descending ? -order : order; });
    const pages = Math.max(1, Math.ceil(rows.length / state.pageSize)); state.page = Math.min(state.page, pages - 1); const start = state.page * state.pageSize; const subset = rows.slice(start, start + state.pageSize); const body = document.getElementById("pair-table-body"); body.replaceChildren();
    if (!subset.length) { const tr = document.createElement("tr"), td = document.createElement("td"); td.colSpan = 7; td.textContent = "No pairs match these filters."; tr.appendChild(td); body.appendChild(tr); }
    subset.forEach(pair => { const tr = document.createElement("tr"); tr.tabIndex = 0; tr.setAttribute("aria-label", pair.geneA + " with " + pair.geneB + "; select for details"); [pair.pairIndex, pair.geneA, pair.geneB, estimateText(pair.e1), estimateText(pair.e2), estimateText(pair.delta)].forEach((value, i) => { const td = document.createElement("td"); td.textContent = value; if (i === 1 || i === 2) td.className = "gene-id"; tr.appendChild(td); }); const status = document.createElement("td"), chip = document.createElement("span"); chip.className = "status-chip" + (pair.estimable5 ? "" : " non"); chip.textContent = pair.estimable5 ? "Estimable" : "Non-estimable"; status.appendChild(chip); tr.appendChild(status); tr.addEventListener("click", () => showPair(pair)); tr.addEventListener("keydown", event => { if (event.key === "Enter" || event.key === " ") { event.preventDefault(); showPair(pair); } }); body.appendChild(tr); });
    document.getElementById("pair-count-label").textContent = fmt.format(rows.length) + " matching the fixed 1,128-pair set"; document.getElementById("page-status").textContent = rows.length ? "Showing " + fmt.format(start + 1) + "–" + fmt.format(Math.min(start + subset.length, rows.length)) + " of " + fmt.format(rows.length) : "0 results"; document.getElementById("page-prev").disabled = state.page <= 0; document.getElementById("page-next").disabled = state.page >= pages - 1;
  }

  function showPair(pair) {
    const target = document.getElementById("pair-detail"); const boot = pair.bootstrap; const interval = item => item.status === "available" ? endpointText(item.lower) + " to " + endpointText(item.upper) + (item.unstable ? " · unstable" : "") : "UNAVAILABLE · " + item.status.replaceAll("_", " "); const values = [pair.geneA + " × " + pair.geneB, "E1 " + estimateText(pair.e1) + " · E2 " + estimateText(pair.e2) + " · Δ " + estimateText(pair.delta), "E1 cells [11, 10, 01, 00]: " + pair.e1Cells.join(", "), "E2 weighted cells [11, 10, 01, 00]: " + pair.e2Cells.map(value => fixed(value, 2)).join(", "), "E1 interval " + interval(boot.e1), "E2 interval " + interval(boot.e2), "Δ interval " + interval(boot.delta), pair.estimable5 ? "E2 estimable at threshold 5" : "Non-estimable at threshold 5 · failing cell(s): " + (pair.failingCells.join(", ") || "see report")];
    target.replaceChildren(); const grid = document.createElement("div"); grid.className = "detail-grid"; values.forEach((text, index) => { const span = document.createElement("span"); span.textContent = text; if (index >= 4 && index <= 6 && text.includes("UNAVAILABLE")) span.className = "detail-warning"; if (index === 7 && !pair.estimable5) span.className = "detail-warning"; grid.appendChild(span); }); target.appendChild(grid);
  }

  function renderPrevalence() {
    const stratum = document.getElementById("prevalence-stratum").value; const rows = state.prevalence.filter(row => row.stratum === stratum).sort((a,b) => (b.prevalence || 0) - (a.prevalence || 0)); const container = document.getElementById("prevalence-chart"); const width = Math.max(300, Math.floor(container.clientWidth || 500)); const rowHeight = 20, height = rows.length * rowHeight + 32, left = 90, right = 50, iw = width - left - right; const svg = svgEl("svg", { viewBox: "0 0 " + width + " " + height, role: "img", "aria-label": "COMPLETE-call prevalence for all 48 eligible genes in " + stratum + " records" }); const title = svgEl("title"); title.textContent = "COMPLETE-call prevalence for all 48 eligible genes, ranked from highest to lowest"; svg.appendChild(title);
    rows.forEach((row, i) => { const yy = 18 + i * rowHeight; const label = svgEl("text", { x: left - 8, y: yy + 9, "text-anchor": "end", "class": "bar-label" }); label.textContent = row.gene; svg.appendChild(label); svg.appendChild(svgEl("rect", { x: left, y: yy, width: iw, height: 10, "class": "bar-track" })); const ratio = row.evaluable ? row.positive / row.evaluable : 0; svg.appendChild(svgEl("rect", { x: left, y: yy, width: Math.max(0, iw * ratio), height: 10, "class": "bar-fill" })); const val = svgEl("text", { x: left + iw + 7, y: yy + 9, "class": "bar-value" }); val.textContent = (100 * ratio).toFixed(1) + "%"; svg.appendChild(val); const tip = svgEl("title"); tip.textContent = row.gene + ": " + fmt.format(row.positive) + " COMPLETE-positive / " + fmt.format(row.evaluable) + " evaluable BioSamples (" + (100 * ratio).toFixed(3) + "%). Unevaluable: " + fmt.format(row.unevaluable) + "."; svg.lastChild.appendChild(tip); });
    container.replaceChildren(svg); hideStatus(container); document.getElementById("prevalence-note").textContent = "All 48 genes, ranked by positive / evaluable BioSamples. Unevaluable calls are excluded from the denominator.";
  }

  function bindControls() {
    ["gene-search", "estimability-filter", "direction-filter"].forEach(id => document.getElementById(id).addEventListener(id === "gene-search" ? "input" : "change", () => { state.page = 0; updateExplorer(); }));
    document.querySelectorAll("th button[data-sort]").forEach(button => button.addEventListener("click", () => { const key = button.dataset.sort; if (state.sort === key) state.descending = !state.descending; else { state.sort = key; state.descending = false; } updateExplorer(); }));
    document.getElementById("page-prev").addEventListener("click", () => { state.page -= 1; updateExplorer(); }); document.getElementById("page-next").addEventListener("click", () => { state.page += 1; updateExplorer(); }); document.getElementById("prevalence-stratum").addEventListener("change", renderPrevalence);
    let resizeToken; window.addEventListener("resize", () => { window.clearTimeout(resizeToken); resizeToken = window.setTimeout(() => { renderScatter(); renderDelta(); renderBaseline(); renderPrevalence(); }, 140); });
  }
  load();
}());
