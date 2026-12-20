/* ifCNV report: draws the data embedded in #ifcnv-data. No external resource.
   Every text that comes from the run (sample, target and gene names) is
   inserted with textContent, never parsed as HTML. */
(function () {
  "use strict";

  const data = JSON.parse(document.getElementById("ifcnv-data").textContent);
  const root = document.getElementById("app");
  const meta = data.meta;
  const T = data.targets;
  const S = data.samples;
  const C = data.calls;
  const G = data.segments;
  const nT = T.name.length;
  const nS = S.name.length;
  const nC = C.sample.length;
  const L = data.lod || null;
  const nL = L && !L.omitted ? L.sample.length : 0;
  const germline = meta.profile === "germline";
  const filterNames = new Set(meta.filters);
  const FLANK = 3;
  const MAX_REGION = 400;
  const GAIN_LEVEL = Math.log2(1.5);
  const FONT = "11px system-ui, -apple-system, 'Segoe UI', sans-serif";
  const CLASS_LABEL = {
    deep_deletion: "Deep deletion",
    loss: "Loss",
    neutral: "Neutral",
    gain: "Gain",
    amplification: "Amplification",
  };

  const state = {
    sample: 0,
    call: null,
    gene: null,
    region: [],
    hoverProfile: null,
    hoverRegion: null,
  };

  // ------------------------------------------------------------ helpers
  function el(tag, attrs, children) {
    const node = document.createElement(tag);
    for (const [key, value] of Object.entries(attrs || {})) {
      if (value === undefined || value === null || value === false) continue;
      if (key === "text") node.textContent = String(value);
      else if (key === "class") node.className = value;
      else if (key.startsWith("on")) node.addEventListener(key.slice(2), value);
      else node.setAttribute(key, value === true ? "" : String(value));
    }
    append(node, children);
    return node;
  }
  function append(node, children) {
    for (const child of [].concat(children === undefined ? [] : children)) {
      if (child === null || child === undefined) continue;
      if (Array.isArray(child)) append(node, child);
      else node.append(child instanceof Node ? child : document.createTextNode(String(child)));
    }
  }
  function clear(node) {
    while (node.firstChild) node.removeChild(node.firstChild);
  }
  function isNum(x) {
    return typeof x === "number" && isFinite(x);
  }
  function num(x, digits) {
    if (!isNum(x)) return "\u2013";
    let text = x.toFixed(digits);
    if (Number(text) === 0) text = (0).toFixed(digits); // no "-0.00"
    return text.replace("-", "\u2212");
  }
  function dof(x) {
    // Degrees of freedom of a prior: "inf" from Python, or a number.
    if (x === "inf") return "infinite degrees of freedom";
    if (!isNum(x)) return null;
    return (x >= 10 ? integer(x) : num(x, 1)) + " degrees of freedom";
  }
  function signed(x, digits) {
    if (!isNum(x)) return "\u2013";
    const text = num(x, digits);
    return x > 0 && Number(x.toFixed(digits)) !== 0 ? "+" + text : text;
  }
  function integer(x) {
    return isNum(x) ? Math.round(x).toLocaleString("en-US") : "\u2013";
  }
  function pvalue(p) {
    if (!isNum(p)) return "\u2013";
    if (p === 0) return "< 1e\u2212300";
    if (p >= 0.001) return p.toPrecision(2);
    let exponent = Math.floor(Math.log10(p));
    let mantissa = (p / Math.pow(10, exponent)).toFixed(1);
    if (mantissa === "10.0") { mantissa = "1.0"; exponent += 1; } // 9.97e-7 is 1.0e-6, not 10.0e-7
    return mantissa + "e" + String(exponent).replace("-", "\u2212");
  }
  function locus(chrom, start, end) {
    return chrom + ":" + integer(start + 1) + "\u2013" + integer(end);
  }
  function css(name) {
    return getComputedStyle(root).getPropertyValue(name).trim();
  }
  function alpha(color, a) {
    // #rrggbb to rgba()
    const hex = color.replace("#", "");
    if (hex.length !== 6) return color;
    const r = parseInt(hex.slice(0, 2), 16);
    const g = parseInt(hex.slice(2, 4), 16);
    const b = parseInt(hex.slice(4, 6), 16);
    return "rgba(" + r + "," + g + "," + b + "," + a + ")";
  }
  function median(values) {
    const sorted = values.filter(isNum).sort((a, b) => a - b);
    if (!sorted.length) return null;
    const mid = sorted.length >> 1;
    return sorted.length % 2 ? sorted[mid] : (sorted[mid - 1] + sorted[mid]) / 2;
  }
  function plural(n, word, words) {
    return integer(n) + " " + (n === 1 ? word : words || word + "s");
  }

  // ------------------------------------------------------------ the run
  function baseline(s) {
    return isNum(S.baseline[s]) ? S.baseline[s] : 0;
  }
  function value(s, t) {
    const v = data.ratio[s][t];
    return isNum(v) ? v - baseline(s) : null;
  }
  function isLoss(i) {
    return C.type[i] === "DEL";
  }
  function passes(i) {
    return C.filter[i].length === 0;
  }
  function callColor(i) {
    return isLoss(i) ? css("--loss") : css("--gain");
  }
  function changeLabel(i) {
    return CLASS_LABEL[C.class[i]] || C.class[i] || (isLoss(i) ? "Loss" : "Gain");
  }
  // What a call covers: its arms for the test of an arm, its genes otherwise.
  function callGenes(i) {
    const genes = (C.genes[i] || "").split(",").filter(Boolean);
    if (C.source[i] === "arm" && C.arm[i]) {
      return C.arm[i].split(",").join(", ") + " (" + plural(genes.length, "gene") + ")";
    }
    return genes.join(", ");
  }
  function copies(x) {
    // Two decimals below 10 copies, fewer above: 2.79, 16.1, 211.
    return num(x, !isNum(x) || Math.abs(x) < 9.995 ? 2 : Math.abs(x) < 99.95 ? 1 : 0);
  }
  function copiesInterval(i) {
    return copies(C.copy_number[i]) + " (" + copies(C.copy_number_low[i]) + "\u2013" +
      copies(C.copy_number_high[i]) + ")";
  }
  function copiesText(i) {
    if (!germline || !isNum(C.copy_number[i])) return "";
    return copies(C.copy_number[i]) + " copies (" + copies(C.copy_number_low[i]) + "\u2013" +
      copies(C.copy_number_high[i]) + ")";
  }
  function filterText(i) {
    return passes(i) ? "PASS" : C.filter[i].join(", ");
  }

  const callsOf = Array.from({ length: nS }, () => []);
  for (let i = 0; i < nC; i++) callsOf[C.sample[i]].push(i);
  const lodOf = Array.from({ length: nS }, () => []);
  for (let k = 0; k < nL; k++) lodOf[L.sample[k]].push(k);
  const segmentsOf = Array.from({ length: nS }, () => []);
  for (let k = 0; k < G.sample.length; k++) segmentsOf[G.sample[k]].push(k);
  const members = [];
  for (let s = 0; s < nS; s++) if (S.in_pon[s]) members.push(s);

  const chroms = [];
  for (let t = 0; t < nT; t++) {
    const last = chroms[chroms.length - 1];
    if (!last || last.name !== T.chrom[t]) chroms.push({ name: T.chrom[t], first: t, last: t });
    else last.last = t;
  }
  const chromOf = new Int32Array(nT);
  chroms.forEach((c, k) => {
    for (let t = c.first; t <= c.last; t++) chromOf[t] = k;
  });
  const geneTargets = new Map();
  for (let t = 0; t < nT; t++) {
    if (!geneTargets.has(T.gene[t])) geneTargets.set(T.gene[t], []);
    geneTargets.get(T.gene[t]).push(t);
  }

  function callAt(s) {
    // the call shown at each target of sample s (a PASS call wins), or -1
    const map = new Int32Array(nT).fill(-1);
    for (const i of callsOf[s]) {
      for (let t = C.first[i]; t <= C.last[i]; t++) {
        if (map[t] < 0 || (passes(i) && !passes(map[t]))) map[t] = i;
      }
    }
    return map;
  }
  function segmentAt(s) {
    const map = new Int32Array(nT).fill(-1);
    for (const k of segmentsOf[s]) for (let t = G.first[k]; t <= G.last[k]; t++) map[t] = k;
    return map;
  }
  let cache = { sample: -1, call: null, segment: null };
  function maps() {
    if (cache.sample !== state.sample) {
      cache = { sample: state.sample, call: callAt(state.sample), segment: segmentAt(state.sample) };
    }
    return cache;
  }

  // ------------------------------------------------------------ tooltip
  const tooltip = document.getElementById("tooltip");
  function showTooltip(clientX, clientY, title, rows) {
    clear(tooltip);
    tooltip.append(el("div", { class: "tt-title", text: title }));
    for (const [valueText, label] of rows) {
      tooltip.append(el("div", { class: "tt-row" }, [
        el("span", { class: "tt-value", text: valueText }),
        el("span", { class: "tt-label", text: label }),
      ]));
    }
    tooltip.hidden = false;
    const box = tooltip.getBoundingClientRect();
    let left = clientX + 14;
    let top = clientY + 14;
    if (left + box.width > window.innerWidth - 8) left = clientX - box.width - 14;
    if (top + box.height > window.innerHeight - 8) top = clientY - box.height - 14;
    tooltip.style.left = Math.max(8, left) + "px";
    tooltip.style.top = Math.max(8, top) + "px";
  }
  function hideTooltip() {
    tooltip.hidden = true;
  }

  // ------------------------------------------------------------ tables
  function missing(v) {
    return v === null || v === undefined || v === "" || (typeof v === "number" && !isFinite(v));
  }
  function compare(a, b) {
    if (typeof a === "number" && typeof b === "number") return a - b;
    return String(a).localeCompare(String(b), "en", { numeric: true });
  }
  function sortableTable(table, columns, rows, options) {
    const opts = options || {};
    const sort = { key: opts.key || null, dir: 1 };
    let current = rows;
    function render() {
      clear(table);
      const head = el("tr");
      for (const col of columns) {
        const active = sort.key === col.key;
        head.append(el("th", {
          scope: "col",
          class: col.numeric ? "num" : null,
          "aria-sort": active ? (sort.dir > 0 ? "ascending" : "descending") : null,
        }, [el("button", {
          type: "button",
          onclick: () => {
            if (sort.key === col.key) sort.dir = -sort.dir;
            else { sort.key = col.key; sort.dir = 1; }
            render();
          },
        }, [col.label, active ? (sort.dir > 0 ? " \u25b2" : " \u25bc") : ""])]));
      }
      table.append(el("thead", {}, [head]));
      const ordered = current.slice();
      if (sort.key !== null) {
        const col = columns.find((c) => c.key === sort.key);
        const key = col.sort || col.value;
        ordered.sort((a, b) => {
          const va = key(a);
          const vb = key(b);
          if (missing(va) || missing(vb)) return missing(va) - missing(vb);
          return compare(va, vb) * sort.dir;
        });
      }
      const body = el("tbody");
      for (const row of ordered) {
        const cells = columns.map((col) =>
          el("td", { class: col.numeric ? "num" : col.wrap ? "wrap" : null }, [col.cell ? col.cell(row) : col.value(row)]));
        const attrs = {};
        if (opts.onSelect && (!opts.selectable || opts.selectable(row))) {
          attrs.class = "clickable";
          attrs.tabindex = "0";
          attrs["aria-selected"] = opts.isSelected && opts.isSelected(row) ? "true" : "false";
          attrs.onclick = () => opts.onSelect(row);
          attrs.onkeydown = (event) => {
            if (event.key === "Enter" || event.key === " ") {
              event.preventDefault();
              opts.onSelect(row);
            }
          };
        }
        body.append(el("tr", attrs, cells));
      }
      table.append(body);
    }
    render();
    return {
      render: render,
      setRows: (newRows) => { current = newRows; render(); },
    };
  }
  function keyLine(color) {
    return el("span", { class: "key key-line", style: "background:" + color });
  }

  // ------------------------------------------------------------ header and tiles
  function renderHeader() {
    document.getElementById("title").textContent = "ifCNV report: " + meta.run;
    const created = (meta.created || "").replace("T", " ").replace(/\.\d+/, "");
    const parts = ["ifCNV " + meta.version, (meta.profile || "") + " profile",
      "alpha " + meta.alpha, created].filter(Boolean);
    document.getElementById("subtitle").textContent = parts.join(" \u00b7 ");
    const passing = C.filter.filter((f) => f.length === 0).length;
    const withCalls = callsOf.filter((list) => list.length > 0).length;
    const tiles = document.getElementById("tiles");
    const tile = (label, valueText, sub) => el("div", { class: "tile" }, [
      el("div", { class: "tile-label", text: label }),
      el("div", { class: "tile-value", text: valueText }),
      sub ? el("div", { class: "tile-sub", text: sub }) : null,
    ]);
    tiles.append(
      tile("Samples analysed", integer(nS), "of " + integer(meta.samples_total) + " in the matrix"),
      tile("Targets analysed", integer(nT), "of " + integer(meta.targets_total) + " in the matrix"),
      tile("Panel of normals", integer(members.length), "samples"),
      tile("Calls", integer(nC), integer(passing) + " PASS"),
      tile("Samples with a call", integer(withCalls), "of " + integer(nS)),
    );
    if (nL || (L && L.omitted)) {
      const rows = L.omitted ? L.omitted : nL;
      const share = (kind) => (L.omitted
        ? L.counts[kind].negative.reduce((a, b) => a + b, 0)
        : L["status_" + kind].filter((x) => x === "negative").length) / rows;
      tiles.append(tile("Exons negative for a deletion", num(100 * share("del"), 0) + " %",
        "duplication: " + num(100 * share("dup"), 0) + " % (sample \u00d7 exon)"));
    }
    document.getElementById("footer").textContent = "Generated by ifCNV " + meta.version +
      (created ? " on " + created : "") +
      ". The method, its settings and their references are described in docs/design.md of ifCNV 2.";
  }

  // ------------------------------------------------------------ calls table
  let callsTable = null;
  function renderCalls() {
    const table = document.getElementById("calls-table");
    if (nC === 0) {
      document.getElementById("calls-empty").hidden = false;
      document.getElementById("call-filters").hidden = true;
      document.getElementById("call-hint").hidden = true;
      table.closest(".table-wrap").hidden = true;
      return;
    }
    const hasExons = C.exons.some((x) => x);
    const list = (text) => (text || "").split(",").join(", ");
    // What is needed to read a call comes first, so that it stays in view on a narrow screen.
    const columns = [
      { key: "sample", label: "Sample", value: (i) => S.name[C.sample[i]] },
      { key: "genes", label: "Genes", wrap: true, value: (i) => callGenes(i) },
      hasExons ? { key: "exons", label: "Exons", wrap: true, value: (i) => list(C.exons[i]) } : null,
      { key: "change", label: "Change", value: (i) => changeLabel(i),
        cell: (i) => [keyLine(callColor(i)), changeLabel(i)] },
      germline ? { key: "cn", label: "Copies (95 % CI)", numeric: true,
        value: (i) => C.copy_number[i],
        cell: (i) => copiesInterval(i) } : null,
      { key: "log2", label: "log2 ratio", numeric: true, value: (i) => C.log2[i],
        cell: (i) => signed(C.log2[i], 2) },
      { key: "filter", label: "Filter", wrap: true, value: (i) => filterText(i) },
      { key: "p", label: "Adjusted p", numeric: true, value: (i) => C.p[i], cell: (i) => pvalue(C.p[i]) },
      { key: "targets", label: "Targets", numeric: true, value: (i) => C.targets[i],
        cell: (i) => integer(C.targets[i]) },
      { key: "locus", label: "Location", value: (i) => locus(C.chrom[i], C.start[i], C.end[i]),
        sort: (i) => C.first[i] },
      { key: "source", label: "Test", value: (i) => C.source[i] },
      { key: "flags", label: "Other flags", wrap: true,
        value: (i) => C.flags[i].filter((f) => !filterNames.has(f)).join(", ") },
    ].filter(Boolean);
    const sampleSelect = document.getElementById("call-sample");
    sampleSelect.append(el("option", { value: "", text: "All samples" }));
    for (let s = 0; s < nS; s++) {
      if (callsOf[s].length) sampleSelect.append(el("option", { value: String(s), text: S.name[s] }));
    }
    const all = Array.from({ length: nC }, (_, i) => i);
    callsTable = sortableTable(table, columns, all, {
      onSelect: (i) => selectCall(i, true),
      isSelected: (i) => state.call === i,
    });
    const passOnly = document.getElementById("call-pass");
    const search = document.getElementById("call-search");
    const apply = () => {
      const s = sampleSelect.value === "" ? null : Number(sampleSelect.value);
      const query = search.value.trim().toLowerCase();
      const rows = all.filter((i) => {
        if (s !== null && C.sample[i] !== s) return false;
        if (passOnly.checked && !passes(i)) return false;
        if (!query) return true;
        const text = [S.name[C.sample[i]], C.genes[i], C.exons[i], C.annotation[i], changeLabel(i),
          C.flags[i].join(" "), filterText(i)].join(" ").toLowerCase();
        return text.includes(query);
      });
      callsTable.setRows(rows);
      document.getElementById("call-count").textContent =
        integer(rows.length) + " of " + plural(nC, "call");
    };
    sampleSelect.addEventListener("change", apply);
    passOnly.addEventListener("change", apply);
    search.addEventListener("input", apply);
    apply();
  }

  // ------------------------------------------------------------ sample selection
  function sampleLabel(s) {
    const n = callsOf[s].length;
    return S.name[s] + " \u00b7 " + (S.in_pon[s] ? "panel of normals" : "outside the panel") +
      (n ? " \u00b7 " + plural(n, "call") : "");
  }
  function renderSampleSelect() {
    const select = document.getElementById("sample-select");
    for (let s = 0; s < nS; s++) select.append(el("option", { value: String(s), text: sampleLabel(s) }));
    select.addEventListener("change", () => selectSample(Number(select.value)));
    document.getElementById("sample-prev").addEventListener("click",
      () => selectSample((state.sample + nS - 1) % nS));
    document.getElementById("sample-next").addEventListener("click",
      () => selectSample((state.sample + 1) % nS));
  }
  function firstCall(s) {
    const list = callsOf[s];
    if (!list.length) return null;
    const passing = list.filter(passes);
    return passing.length ? passing[0] : list[0];
  }
  function selectSample(s) {
    state.sample = s;
    state.call = firstCall(s);
    state.gene = null;
    state.hoverProfile = null;
    state.hoverRegion = null;
    refresh();
  }
  function selectCall(i, scroll) {
    state.sample = C.sample[i];
    state.call = i;
    state.gene = null;
    state.hoverProfile = null;
    state.hoverRegion = null;
    refresh();
    if (scroll) document.getElementById("sample-section").scrollIntoView({ behavior: "smooth", block: "start" });
  }
  function refresh() {
    document.getElementById("sample-select").value = String(state.sample);
    renderSampleInfo();
    renderSegmentsTable();
    state.region = regionTargets();
    renderRegionText();
    renderRegionTable();
    drawProfile();
    drawRegion();
    renderLod();
    if (callsTable) callsTable.render();
  }
  function renderSampleInfo() {
    const s = state.sample;
    const parts = [];
    parts.push(S.in_pon[s] ? "In the panel of normals"
      : "Left out of the panel of normals (anomaly score " + num(S.anomaly_score[s], 2) + ")");
    parts.push("noise factor " + num(S.noise_factor[s], 2));
    parts.push("baseline " + signed(S.baseline[s], 3) + " (SE " + num(S.baseline_se[s], 3) + ")");
    if (isNum(S.purity[s])) parts.push("purity " + num(S.purity[s], 2));
    parts.push(plural(S.breakpoints[s] || 0, "breakpoint"));
    parts.push(plural(callsOf[s].length, "call"));
    if (S.flags[s].length) parts.push("flags: " + S.flags[s].join(", "));
    document.getElementById("sample-info").textContent = parts.join(" \u00b7 ");
    document.getElementById("profile-title").textContent = "Profile of " + S.name[s];
  }
  function renderSegmentsTable() {
    const table = document.getElementById("segments-table");
    const columns = [
      { key: "chrom", label: "Chromosome", value: (k) => T.chrom[G.first[k]], sort: (k) => G.first[k] },
      { key: "first", label: "First target", value: (k) => T.name[G.first[k]] },
      { key: "last", label: "Last target", value: (k) => T.name[G.last[k]] },
      { key: "targets", label: "Targets", numeric: true, value: (k) => G.last[k] - G.first[k] + 1 },
      { key: "level", label: "log2 ratio", numeric: true, value: (k) => G.level[k],
        cell: (k) => signed(G.level[k], 3) },
      { key: "se", label: "SE", numeric: true, value: (k) => G.se[k], cell: (k) => num(G.se[k], 3) },
      { key: "p", label: "Adjusted p", numeric: true, value: (k) => G.p[k], cell: (k) => pvalue(G.p[k]) },
      { key: "significant", label: "Significant", value: (k) => (G.significant[k] ? "yes" : "no") },
    ];
    sortableTable(table, columns, segmentsOf[state.sample]);
  }

  // ------------------------------------------------------------ canvas basics
  function setup(canvas) {
    const ratio = window.devicePixelRatio || 1;
    const width = canvas.clientWidth;
    const height = canvas.clientHeight;
    const w = Math.max(1, Math.round(width * ratio));
    const h = Math.max(1, Math.round(height * ratio));
    if (canvas.width !== w || canvas.height !== h) {
      canvas.width = w;
      canvas.height = h;
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    ctx.clearRect(0, 0, width, height);
    ctx.font = FONT;
    return { ctx, width, height };
  }
  function hline(ctx, x0, x1, y, color, width, dash) {
    ctx.save();
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.setLineDash(dash || []);
    ctx.beginPath();
    ctx.moveTo(x0, y);
    ctx.lineTo(x1, y);
    ctx.stroke();
    ctx.restore();
  }
  function dot(ctx, x, y, r, fill, ring) {
    ctx.beginPath();
    ctx.arc(x, y, r, 0, 2 * Math.PI);
    if (ring) {
      ctx.lineWidth = 2;
      ctx.strokeStyle = ring;
      ctx.stroke();
    }
    ctx.fillStyle = fill;
    ctx.fill();
  }
  function hollow(ctx, x, y, r, color) {
    ctx.beginPath();
    ctx.arc(x, y, r, 0, 2 * Math.PI);
    ctx.lineWidth = 1.2;
    ctx.strokeStyle = color;
    ctx.stroke();
  }
  function edge(ctx, x, y, up, color) {
    // a small triangle at the edge of the plot, for a value beyond the axis
    ctx.beginPath();
    ctx.moveTo(x, y + (up ? -4 : 4));
    ctx.lineTo(x - 3.5, y + (up ? 2 : -2));
    ctx.lineTo(x + 3.5, y + (up ? 2 : -2));
    ctx.closePath();
    ctx.fillStyle = color;
    ctx.fill();
  }
  function tick(v) {
    return String(Math.round(v * 100) / 100).replace("-", "\u2212");
  }
  function yTicks(lo, hi) {
    const span = hi - lo;
    const step = span > 4 ? 1 : span > 2 ? 0.5 : 0.25;
    const ticks = [];
    for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) ticks.push(Math.round(v * 100) / 100);
    return ticks;
  }
  function drawGrid(ctx, m, pw, y, lo, hi, colors) {
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    for (const v of yTicks(lo, hi)) {
      hline(ctx, m.left, m.left + pw, y(v), v === 0 ? colors.axis : colors.grid, 1);
      ctx.fillStyle = colors.secondary;
      ctx.fillText(tick(v), m.left - 6, y(v));
    }
  }
  function drawReferences(ctx, m, pw, y, lo, hi, colors) {
    if (!germline) return;
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    for (const [v, name] of [[-1, "1 copy"], [GAIN_LEVEL, "3 copies"]]) {
      if (v < lo || v > hi) continue;
      hline(ctx, m.left, m.left + pw, y(v), colors.secondary, 1.5, [6, 4]);
      ctx.fillStyle = colors.secondary;
      ctx.fillText(name, m.left + pw + 6, y(v));
    }
  }
  function palette() {
    return {
      surface: css("--surface-1"),
      primary: css("--text-primary"),
      secondary: css("--text-secondary"),
      grid: css("--grid"),
      axis: css("--axis"),
      band: css("--band"),
      loss: css("--loss"),
      gain: css("--gain"),
    };
  }

  // ------------------------------------------------------------ profile chart
  // The same scale for every sample, widened to show the level of its calls
  // (an amplification or a deletion of both copies), up to a limit.
  const PROFILE_RANGE = germline ? [-2, 1.5] : [-2.5, 2.5];
  const PROFILE_LIMIT = [-4, 3];
  function profileRange(s) {
    let [lo, hi] = PROFILE_RANGE;
    for (const i of callsOf[s]) {
      if (!isNum(C.log2[i])) continue;
      lo = Math.min(lo, Math.max(PROFILE_LIMIT[0], Math.floor((C.log2[i] - 0.25) * 2) / 2));
      hi = Math.max(hi, Math.min(PROFILE_LIMIT[1], Math.ceil((C.log2[i] + 0.25) * 2) / 2));
    }
    return [lo, hi];
  }
  let profileGeometry = null;
  function drawProfile() {
    const canvas = document.getElementById("profile");
    const { ctx, width, height } = setup(canvas);
    const colors = palette();
    const m = { left: 40, right: 64, top: 22, bottom: 24 };
    const pw = Math.max(10, width - m.left - m.right);
    const ph = Math.max(10, height - m.top - m.bottom);
    const step = pw / Math.max(1, nT);
    const s = state.sample;
    const [lo, hi] = profileRange(s);
    const x = (t) => m.left + (t + 0.5) * step;
    const y = (v) => m.top + ((hi - Math.max(lo, Math.min(hi, v))) / (hi - lo)) * ph;
    profileGeometry = { m, pw, ph, step, x, y, lo, hi };
    const { call: callMap } = maps();

    chroms.forEach((c, k) => {
      if (k % 2 === 1) {
        ctx.fillStyle = colors.band;
        ctx.fillRect(m.left + c.first * step, m.top, (c.last - c.first + 1) * step, ph);
      }
    });
    drawGrid(ctx, m, pw, y, lo, hi, colors);

    for (const i of callsOf[s]) {
      const color = callColor(i);
      const xa = m.left + C.first[i] * step;
      const w = Math.max(2, (C.last[i] - C.first[i] + 1) * step);
      ctx.fillStyle = alpha(color, passes(i) ? 0.12 : 0.06);
      ctx.fillRect(xa, m.top, w, ph);
      ctx.fillStyle = passes(i) ? color : alpha(color, 0.45);
      const bar = state.call === i ? 5 : 3;
      ctx.fillRect(xa, m.top - bar - 2, w, bar);
      const label = (C.genes[i] ? callGenes(i) + " " : "") + changeLabel(i).toLowerCase();
      ctx.font = FONT;
      if (ctx.measureText(label).width + 4 < Math.max(w, 0)) {
        ctx.fillStyle = colors.secondary;
        ctx.textAlign = "left";
        ctx.textBaseline = "bottom";
        ctx.fillText(label, xa + 2, m.top - bar - 4);
      }
    }
    drawReferences(ctx, m, pw, y, lo, hi, colors);

    ctx.lineCap = "round";
    for (const k of segmentsOf[s]) {
      const level = G.level[k];
      if (!isNum(level) || level < lo || level > hi) continue;
      hline(ctx, m.left + G.first[k] * step, m.left + (G.last[k] + 1) * step, y(level), colors.primary, 2);
    }

    const r = nT > 3000 ? 1.2 : nT > 800 ? 1.8 : 2.4;
    for (let t = 0; t < nT; t++) {
      const v = value(s, t);
      if (v === null) continue;
      const i = callMap[t];
      const color = i >= 0 ? callColor(i) : colors.secondary;
      if (v < lo || v > hi) edge(ctx, x(t), y(v), v > hi, color);
      else if (i >= 0 && !passes(i)) hollow(ctx, x(t), y(v), r + 0.6, color);
      else dot(ctx, x(t), y(v), r, color);
    }

    ctx.fillStyle = colors.secondary;
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    for (const c of chroms) {
      const label = c.name.replace(/^chr/i, "");
      const w = (c.last - c.first + 1) * step;
      if (ctx.measureText(label).width + 4 < w) ctx.fillText(label, m.left + (c.first + c.last + 1) / 2 * step, m.top + ph + 6);
    }

    const h = state.hoverProfile;
    if (h !== null) {
      ctx.save();
      ctx.strokeStyle = colors.secondary;
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(x(h), m.top);
      ctx.lineTo(x(h), m.top + ph);
      ctx.stroke();
      ctx.restore();
      const v = value(s, h);
      if (v !== null) {
        const i = callMap[h];
        dot(ctx, x(h), y(v), 4, i >= 0 ? callColor(i) : colors.primary, colors.surface);
      }
    }
    canvas.setAttribute("role", "img");
    canvas.setAttribute("aria-label", "Profile of " + S.name[s] + ": " + plural(nT, "target") + ", " +
      plural(segmentsOf[s].length, "segment") + ", " + plural(callsOf[s].length, "call") +
      ". The segments are listed in the table below.");
    renderProfileLegend(colors);
  }
  function renderProfileLegend(colors) {
    const legend = document.getElementById("profile-legend");
    clear(legend);
    const item = (key, label) => el("span", {}, [key, label]);
    append(legend, [
      item(el("span", { class: "key key-dot", style: "background:" + colors.secondary }), "target"),
      item(el("span", { class: "key key-line", style: "background:" + colors.primary }), "segment"),
      item(el("span", { class: "key key-wash", style: "background:" + alpha(colors.loss, 0.35) }), "loss"),
      item(el("span", { class: "key key-wash", style: "background:" + alpha(colors.gain, 0.35) }), "gain"),
      item(el("span", { class: "key key-ring", style: "border-color:" + colors.secondary }), "in a filtered call"),
      germline ? item(el("span", { class: "key key-dash" }), "1 and 3 copies") : null,
    ]); // append() skips null; Element.append(null) would write "null"
  }
  function profileTooltip(t, clientX, clientY) {
    const s = state.sample;
    const { call: callMap, segment: segmentMap } = maps();
    const rows = [];
    const v = value(s, t);
    rows.push([signed(v, 2), "log2 ratio"]);
    const z = data.z[s][t];
    if (isNum(z)) rows.push([num(z, 1), "z-score"]);
    const exon = T.exon[t] ? " \u00b7 exon " + T.exon[t] : "";
    rows.push([T.gene[t] + exon, locus(T.chrom[t], T.start[t], T.end[t])]);
    const k = segmentMap[t];
    if (k >= 0) rows.push([signed(G.level[k], 2) + " \u00b1 " + num(G.se[k], 2), "segment level"]);
    const i = callMap[t];
    if (i >= 0) {
      rows.push([changeLabel(i) + (germline && isNum(C.copy_number[i]) ? ", " + copies(C.copy_number[i]) + " copies" : ""),
        filterText(i)]);
    }
    if (T.hypervariable[t]) rows.push(["hypervariable", "target"]);
    showTooltip(clientX, clientY, T.name[t], rows);
  }

  // ------------------------------------------------------------ region chart
  function regionTargets() {
    let lo;
    let hi;
    let focus = null;
    if (state.call !== null) {
      const i = state.call;
      lo = C.first[i];
      hi = C.last[i];
      focus = [lo, hi];
      for (const gene of C.genes[i].split(",").filter(Boolean)) {
        for (const t of geneTargets.get(gene) || []) {
          if (T.chrom[t] === C.chrom[i]) {
            lo = Math.min(lo, t);
            hi = Math.max(hi, t);
          }
        }
      }
    } else {
      const gene = state.gene !== null && geneTargets.has(state.gene) ? state.gene : T.gene[0];
      const targets = geneTargets.get(gene) || [0];
      lo = targets[0];
      hi = targets[0];
      for (const t of targets) {
        if (T.chrom[t] === T.chrom[targets[0]]) hi = Math.max(hi, t);
      }
      focus = [lo, hi];
    }
    const chrom = chroms[chromOf[lo]];
    lo = Math.max(chrom.first, lo - FLANK);
    hi = Math.min(chrom.last, hi + FLANK);
    if (hi - lo + 1 > MAX_REGION) {
      const centre = Math.round((focus[0] + Math.min(focus[1], focus[0] + MAX_REGION - 1)) / 2);
      lo = Math.max(chrom.first, centre - (MAX_REGION >> 1));
      hi = Math.min(chrom.last, lo + MAX_REGION - 1);
    }
    const out = [];
    for (let t = lo; t <= hi; t++) out.push(t);
    return out;
  }
  function regionTitle() {
    const s = state.sample;
    if (state.call !== null) {
      const i = state.call;
      const exons = C.exons[i] ? " exons " + C.exons[i] : "";
      const copyText = germline && isNum(C.copy_number[i]) ? ", " + copies(C.copy_number[i]) + " copies" : "";
      return (C.genes[i] ? callGenes(i) : locus(C.chrom[i], C.start[i], C.end[i])) + exons + ": " +
        changeLabel(i).toLowerCase() + copyText + " in " + S.name[s] + " (" + filterText(i) + ")";
    }
    const gene = state.gene !== null ? state.gene : T.gene[state.region[0]];
    return gene + " in " + S.name[s] + ": no call";
  }
  function renderRegionText() {
    document.getElementById("region-title").textContent = regionTitle();
    const n = state.region.length;
    const first = state.region[0];
    const last = state.region[n - 1];
    document.getElementById("region-note").textContent =
      "log2 ratio against the baseline of each sample, for " + plural(n, "target") + " (" +
      locus(T.chrom[first], T.start[first], T.end[last]) + "). The thick line is " + S.name[state.sample] +
      "; each thin grey line is another sample of the run. Hover or use the arrow keys for values.";
  }
  function regionStats(t) {
    const s = state.sample;
    const pon = [];
    const others = [];
    for (let u = 0; u < nS; u++) {
      if (u === s) continue;
      const v = value(u, t);
      if (v === null) continue;
      others.push(v);
      if (S.in_pon[u]) pon.push(v);
    }
    return {
      pon: median(pon),
      min: others.length ? Math.min(...others) : null,
      max: others.length ? Math.max(...others) : null,
    };
  }
  function renderRegionTable() {
    const table = document.getElementById("region-table");
    const s = state.sample;
    const stats = new Map(state.region.map((t) => [t, regionStats(t)]));
    const columns = [
      { key: "target", label: "Target", value: (t) => T.name[t], sort: (t) => t },
      { key: "gene", label: "Gene", value: (t) => T.gene[t] },
      T.exon.some((x) => x) ? { key: "exon", label: "Exon", value: (t) => T.exon[t] || "" } : null,
      { key: "value", label: S.name[s], numeric: true, value: (t) => value(s, t), cell: (t) => signed(value(s, t), 3) },
      { key: "z", label: "z-score", numeric: true, value: (t) => data.z[s][t], cell: (t) => num(data.z[s][t], 1) },
      { key: "pon", label: "Median of the panel", numeric: true, value: (t) => stats.get(t).pon,
        cell: (t) => signed(stats.get(t).pon, 3) },
      { key: "min", label: "Lowest other", numeric: true, value: (t) => stats.get(t).min,
        cell: (t) => signed(stats.get(t).min, 3) },
      { key: "max", label: "Highest other", numeric: true, value: (t) => stats.get(t).max,
        cell: (t) => signed(stats.get(t).max, 3) },
    ].filter(Boolean);
    sortableTable(table, columns, state.region);
  }
  let regionGeometry = null;
  function drawRegion() {
    const canvas = document.getElementById("region");
    const { ctx, width, height } = setup(canvas);
    const colors = palette();
    const ts = state.region;
    const n = ts.length;
    const s = state.sample;
    const labels = ts.map((t) => (T.exon[t] ? T.exon[t] : T.name[t]));
    ctx.font = FONT;
    const labelWidth = Math.min(140, Math.max(...labels.map((l) => ctx.measureText(l).width)));
    const m = { left: 40, right: 64, top: 26, bottom: Math.max(28, Math.round(labelWidth * 0.72) + 18) };
    const pw = Math.max(10, width - m.left - m.right);
    const ph = Math.max(10, height - m.top - m.bottom);
    const step = pw / Math.max(1, n);
    const x = (k) => m.left + (k + 0.5) * step;

    let lo = germline ? -1.25 : -1;
    let hi = germline ? 0.85 : 1;
    for (let u = 0; u < nS; u++) {
      for (const t of ts) {
        const v = value(u, t);
        if (v === null) continue;
        lo = Math.min(lo, v);
        hi = Math.max(hi, v);
      }
    }
    lo = Math.max(-3, lo) - 0.1;
    hi = Math.min(3, hi) + 0.1;
    const y = (v) => m.top + ((hi - Math.max(lo, Math.min(hi, v))) / (hi - lo)) * ph;
    regionGeometry = { m, pw, ph, step, x, y };

    // genes: alternate bands and names above the plot
    let start = 0;
    let band = 0;
    for (let k = 1; k <= n; k++) {
      if (k === n || T.gene[ts[k]] !== T.gene[ts[start]]) {
        if (band % 2 === 1) {
          ctx.fillStyle = colors.band;
          ctx.fillRect(m.left + start * step, m.top, (k - start) * step, ph);
        }
        const name = T.gene[ts[start]];
        ctx.fillStyle = colors.secondary;
        ctx.textAlign = "center";
        ctx.textBaseline = "bottom";
        if (ctx.measureText(name).width + 4 < (k - start) * step) ctx.fillText(name, m.left + (start + k) / 2 * step, m.top - 6);
        band += 1;
        start = k;
      }
    }
    drawGrid(ctx, m, pw, y, lo, hi, colors);

    const i = state.call;
    let callFirst = -1;
    let callLast = -1;
    if (i !== null) {
      callFirst = ts.indexOf(Math.max(C.first[i], ts[0]));
      callLast = ts.indexOf(Math.min(C.last[i], ts[n - 1]));
      if (callFirst >= 0 && callLast >= 0) {
        ctx.fillStyle = alpha(callColor(i), passes(i) ? 0.12 : 0.06);
        ctx.fillRect(m.left + callFirst * step, m.top, (callLast - callFirst + 1) * step, ph);
      }
    }
    drawReferences(ctx, m, pw, y, lo, hi, colors);

    // the other samples, recessive
    ctx.lineWidth = 1;
    ctx.lineJoin = "round";
    ctx.strokeStyle = colors.axis;
    for (let u = 0; u < nS; u++) {
      if (u === s) continue;
      ctx.beginPath();
      let open = false;
      ts.forEach((t, k) => {
        const v = value(u, t);
        if (v === null) { open = false; return; }
        if (open) ctx.lineTo(x(k), y(v));
        else { ctx.moveTo(x(k), y(v)); open = true; }
      });
      ctx.stroke();
    }

    if (i !== null && callFirst >= 0 && isNum(C.log2[i])) {
      hline(ctx, m.left + callFirst * step, m.left + (callLast + 1) * step, y(C.log2[i]), callColor(i), 2);
    }

    // the sample
    ctx.lineWidth = 2;
    ctx.lineCap = "round";
    ctx.strokeStyle = colors.primary;
    ctx.beginPath();
    let open = false;
    ts.forEach((t, k) => {
      const v = value(s, t);
      if (v === null) { open = false; return; }
      if (open) ctx.lineTo(x(k), y(v));
      else { ctx.moveTo(x(k), y(v)); open = true; }
    });
    ctx.stroke();
    const { call: callMap } = maps();
    const r = n > 120 ? 2.5 : 4;
    ts.forEach((t, k) => {
      const v = value(s, t);
      if (v === null) return;
      const c = callMap[t];
      const color = c >= 0 ? callColor(c) : colors.primary;
      if (v < lo || v > hi) edge(ctx, x(k), y(v), v > hi, color);
      else if (c >= 0 && !passes(c)) hollow(ctx, x(k), y(v), r + 0.6, color);
      else dot(ctx, x(k), y(v), r, color, colors.surface);
    });

    // labels, rotated: one per exon (at its first target) or per target, skipped when too close
    ctx.fillStyle = colors.secondary;
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    let lastLabel = -Infinity;
    labels.forEach((label, k) => {
      const t = ts[k];
      const previous = k > 0 ? ts[k - 1] : -1;
      if (k > 0 && labels[k - 1] === label && T.gene[previous] === T.gene[t]) return; // same exon
      if (x(k) - lastLabel < 14) return;
      lastLabel = x(k);
      ctx.save();
      ctx.translate(x(k), m.top + ph + 8);
      ctx.rotate(-Math.PI / 4);
      let text = label;
      while (text.length > 3 && ctx.measureText(text).width > 140) text = text.slice(0, -2);
      ctx.fillText(text === label ? text : text + "\u2026", 0, 0);
      ctx.restore();
    });

    const h = state.hoverRegion;
    if (h !== null && h < n) {
      ctx.save();
      ctx.strokeStyle = colors.secondary;
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(x(h), m.top);
      ctx.lineTo(x(h), m.top + ph);
      ctx.stroke();
      ctx.restore();
      const v = value(s, ts[h]);
      if (v !== null) {
        const c = callMap[ts[h]];
        dot(ctx, x(h), y(v), 5, c >= 0 ? callColor(c) : colors.primary, colors.surface);
      }
    }
    canvas.setAttribute("role", "img");
    canvas.setAttribute("aria-label", regionTitle() + ". The values are in the table below.");
    renderRegionLegend(colors);
  }
  function renderRegionLegend(colors) {
    const legend = document.getElementById("region-legend");
    clear(legend);
    const item = (key, label) => el("span", {}, [key, label]);
    append(legend, [
      item(el("span", { class: "key key-line", style: "background:" + colors.primary }), S.name[state.sample]),
      item(el("span", { class: "key key-line", style: "background:" + colors.axis }), "other samples"),
      state.call !== null
        ? item(el("span", { class: "key key-line", style: "background:" + callColor(state.call) }), "level of the call")
        : null,
      germline ? item(el("span", { class: "key key-dash" }), "1 and 3 copies") : null,
    ]);
  }
  function regionTooltip(k, clientX, clientY) {
    const t = state.region[k];
    const s = state.sample;
    const stats = regionStats(t);
    const rows = [[signed(value(s, t), 2), S.name[s]]];
    if (isNum(data.z[s][t])) rows.push([num(data.z[s][t], 1), "z-score"]);
    rows.push([signed(stats.pon, 2), "median of the panel of normals"]);
    rows.push([signed(stats.min, 2) + " to " + signed(stats.max, 2), "other samples"]);
    const exon = T.exon[t] ? " \u00b7 exon " + T.exon[t] : "";
    rows.push([T.gene[t] + exon, locus(T.chrom[t], T.start[t], T.end[t])]);
    showTooltip(clientX, clientY, T.name[t], rows);
  }

  // ------------------------------------------------------------ interaction
  const frames = {};
  function schedule(name, draw) {
    if (frames[name]) return;
    frames[name] = requestAnimationFrame(() => {
      frames[name] = 0;
      draw();
    });
  }
  function attach(canvas, kind) {
    const isProfile = kind === "profile";
    const count = () => (isProfile ? nT : state.region.length);
    const geometry = () => (isProfile ? profileGeometry : regionGeometry);
    const getHover = () => (isProfile ? state.hoverProfile : state.hoverRegion);
    const setHover = (v) => {
      if (isProfile) state.hoverProfile = v;
      else state.hoverRegion = v;
    };
    const draw = isProfile ? drawProfile : drawRegion;
    const indexAt = (clientX) => {
      const g = geometry();
      if (!g) return null;
      const rect = canvas.getBoundingClientRect();
      const px = clientX - rect.left;
      if (px < g.m.left - 4 || px > g.m.left + g.pw + 4) return null;
      return Math.max(0, Math.min(count() - 1, Math.floor((px - g.m.left) / g.step)));
    };
    const tip = (k, clientX, clientY) => {
      if (isProfile) profileTooltip(k, clientX, clientY);
      else regionTooltip(k, clientX, clientY);
    };
    const pointAt = (k) => {
      const g = geometry();
      const rect = canvas.getBoundingClientRect();
      const t = isProfile ? k : state.region[k];
      const v = value(state.sample, t);
      return [rect.left + g.x(k), rect.top + (v === null ? g.m.top : g.y(v))];
    };
    canvas.addEventListener("pointermove", (event) => {
      const k = indexAt(event.clientX);
      if (k === null) {
        if (getHover() !== null) { setHover(null); hideTooltip(); schedule(kind, draw); }
        return;
      }
      if (k !== getHover()) { setHover(k); schedule(kind, draw); }
      tip(k, event.clientX, event.clientY);
    });
    canvas.addEventListener("pointerleave", () => {
      setHover(null);
      hideTooltip();
      schedule(kind, draw);
    });
    canvas.addEventListener("click", (event) => {
      if (!isProfile) return;
      const t = indexAt(event.clientX);
      if (t !== null) showTarget(t);
    });
    canvas.addEventListener("keydown", (event) => {
      const n = count();
      if (!n) return;
      let k = getHover();
      if (event.key === "ArrowRight") k = k === null ? 0 : Math.min(n - 1, k + (event.shiftKey ? 10 : 1));
      else if (event.key === "ArrowLeft") k = k === null ? n - 1 : Math.max(0, k - (event.shiftKey ? 10 : 1));
      else if (event.key === "Home") k = 0;
      else if (event.key === "End") k = n - 1;
      else if (event.key === "Enter" && isProfile && k !== null) { showTarget(k); event.preventDefault(); return; }
      else if (event.key === "Escape") { setHover(null); hideTooltip(); schedule(kind, draw); return; }
      else return;
      event.preventDefault();
      setHover(k);
      draw();
      const [px, py] = pointAt(k);
      tip(k, px, py);
    });
    canvas.addEventListener("blur", () => {
      setHover(null);
      hideTooltip();
      schedule(kind, draw);
    });
  }
  function showTarget(t) {
    const { call: callMap } = maps();
    const i = callMap[t];
    state.call = i >= 0 ? i : null;
    state.gene = T.gene[t];
    state.hoverRegion = null;
    state.region = regionTargets();
    renderRegionText();
    renderRegionTable();
    drawRegion();
    drawProfile();
    if (callsTable) callsTable.render();
  }

  // ------------------------------------------------------------ limits of detection
  const STATUS_LABEL = {
    negative: "negative",
    low_power: "low power",
    ambiguous: "ambiguous",
    suggestive: "suggestive",
    call: "in a call",
  };
  const LIMIT_LABEL = { target: "single target", breakpoint: "breakpoints", level: "level test", none: "none" };
  function percent(p) {
    if (!isNum(p)) return "\u2013";
    if (p < 0.005) return "< 1 %";
    if (p > 0.995) return "> 99 %";
    return Math.round(100 * p) + " %";
  }
  function lodCopies(x) {
    return isNum(x) ? copies(x) : "not reached";
  }
  function statusCell(text) {
    const label = STATUS_LABEL[text] || text || "\u2013";
    return text === "suggestive" ? el("strong", { text: label }) : label;
  }
  function needsAttention(k) {
    const keep = (x) => x === "low_power" || x === "ambiguous" || x === "suggestive";
    return keep(L.status_del[k]) || keep(L.status_dup[k]);
  }
  let lodTable = null;
  function renderLod() {
    const block = document.getElementById("lod-block");
    if (!nL && !(L && L.omitted)) {
      block.hidden = true;
      return;
    }
    block.hidden = false;
    const s = state.sample;
    const level = isNum(meta.lod_level) ? Math.round(100 * meta.lod_level) : 95;
    document.getElementById("lod-note").textContent =
      "For each exon: the probability that a deletion or a duplication of one copy of the exon alone " +
      "would be called, the copy number called with a probability of " + level + " % (limit of " +
      "detection), and the likelihood ratio of the observed level against the baseline (log10; " +
      "positive values favour the normal copy number). Negative: called with a probability of at least " +
      level + " % and a normal copy number favoured at least 10 to 1." +
      (nL ? " Click an exon to show its gene above." : "");
    const rows = nL ? lodOf[s] : [];
    const count = L.omitted
      ? (kind, value) => L.counts[kind][value][s]
      : (kind, value) => rows.filter((k) => L["status_" + kind][k] === value).length;
    const summary = (kind, change) => change + ": " + integer(count(kind, "negative")) + " negative, " +
      integer(count(kind, "low_power")) + " low power, " + integer(count(kind, "ambiguous")) +
      " ambiguous, " + integer(count(kind, "suggestive")) + " suggestive";
    const exons = L.omitted ? L.counts.exons[s] : rows.length;
    document.getElementById("lod-info").textContent = plural(exons, "exon") + ". " +
      summary("del", "Deletions") + ". " + summary("dup", "Duplications") + "." +
      (L.omitted ? " The table of the run has " + integer(L.omitted) + " rows, too many for this " +
        "report: it is in lod.tsv." : "");
    document.getElementById("lod-filters").hidden = !nL;
    if (!nL) {
      document.getElementById("lod-empty").hidden = true;
      document.getElementById("lod-table").closest(".table-wrap").hidden = true;
      return;
    }
    const all = document.getElementById("lod-all").checked;
    const shown = all ? rows : rows.filter(needsAttention);
    document.getElementById("lod-count").textContent = all
      ? plural(rows.length, "exon")
      : integer(shown.length) + " exons not negative, outside calls";
    document.getElementById("lod-empty").hidden = shown.length > 0;
    document.getElementById("lod-table").closest(".table-wrap").hidden = shown.length === 0;
    const hasExons = rows.some((k) => L.exon[k]);
    const columns = [
      { key: "gene", label: "Gene", value: (k) => L.gene[k], sort: (k) => L.first[k] },
      hasExons ? { key: "exon", label: "Exon", value: (k) => L.exon[k], sort: (k) => L.first[k] } : null,
      { key: "targets", label: "Targets", numeric: true, value: (k) => L.targets[k] },
      { key: "pdel", label: "Deletion: power", numeric: true, value: (k) => L.power_del[k],
        cell: (k) => percent(L.power_del[k]) },
      { key: "ldel", label: "LoD (copies)", numeric: true, value: (k) => L.lod_del[k],
        cell: (k) => lodCopies(L.lod_del[k]) },
      { key: "rdel", label: "log10 LR", numeric: true, value: (k) => L.lr_del[k],
        cell: (k) => signed(L.lr_del[k], 1) },
      { key: "sdel", label: "Status", value: (k) => L.status_del[k], cell: (k) => statusCell(L.status_del[k]) },
      { key: "pdup", label: "Duplication: power", numeric: true, value: (k) => L.power_dup[k],
        cell: (k) => percent(L.power_dup[k]) },
      { key: "ldup", label: "LoD (copies)", numeric: true, value: (k) => L.lod_dup[k],
        cell: (k) => lodCopies(L.lod_dup[k]) },
      { key: "rdup", label: "log10 LR", numeric: true, value: (k) => L.lr_dup[k],
        cell: (k) => signed(L.lr_dup[k], 1) },
      { key: "sdup", label: "Status", value: (k) => L.status_dup[k], cell: (k) => statusCell(L.status_dup[k]) },
      { key: "log2", label: "log2 ratio (SE)", numeric: true, value: (k) => L.log2[k],
        cell: (k) => signed(L.log2[k], 2) + " (" + num(L.se[k], 2) + ")" },
      { key: "limit", label: "Limited by", value: (k) => (LIMIT_LABEL[L.limit_del[k]] || L.limit_del[k]) +
        " / " + (LIMIT_LABEL[L.limit_dup[k]] || L.limit_dup[k]) },
      { key: "flags", label: "Flags", wrap: true, value: (k) => L.flags[k].join(", ") },
    ].filter(Boolean);
    const options = {
      onSelect: (k) => {
        showTarget(L.first[k]);
        document.getElementById("region").scrollIntoView({ behavior: "smooth", block: "center" });
      },
      isSelected: () => false,
    };
    if (lodTable && lodTable.sample === s && lodTable.all === all) return;
    lodTable = sortableTable(document.getElementById("lod-table"), columns, shown, options);
    lodTable.sample = s;
    lodTable.all = all;
  }

  // ------------------------------------------------------------ quality control and run
  function renderQC() {
    const Q = data.qc.samples;
    const index = new Map(S.name.map((name, s) => [name, s]));
    const rows = Q.name.map((_, k) => k);
    const analysed = (k) => index.get(Q.name[k]);
    const columns = [
      { key: "name", label: "Sample", value: (k) => Q.name[k] },
      { key: "status", label: "Quality control", value: (k) => Q.status[k] },
      { key: "median", label: "Median count", numeric: true, value: (k) => Q.median_count[k], cell: (k) => integer(Q.median_count[k]) },
      { key: "total", label: "Total count", numeric: true, value: (k) => Q.total_count[k], cell: (k) => integer(Q.total_count[k]) },
      { key: "pon", label: "Panel of normals", value: (k) => (analysed(k) === undefined ? "" : S.in_pon[analysed(k)] ? "member" : "left out") },
      { key: "score", label: "Anomaly score", numeric: true, value: (k) => (analysed(k) === undefined ? null : S.anomaly_score[analysed(k)]),
        cell: (k) => (analysed(k) === undefined ? "\u2013" : num(S.anomaly_score[analysed(k)], 2)) },
      { key: "noise", label: "Noise factor", numeric: true, value: (k) => (analysed(k) === undefined ? null : S.noise_factor[analysed(k)]),
        cell: (k) => (analysed(k) === undefined ? "\u2013" : num(S.noise_factor[analysed(k)], 2)) },
      { key: "breakpoints", label: "Breakpoints", numeric: true, value: (k) => (analysed(k) === undefined ? null : S.breakpoints[analysed(k)]),
        cell: (k) => (analysed(k) === undefined ? "\u2013" : integer(S.breakpoints[analysed(k)])) },
      { key: "calls", label: "Calls", numeric: true, value: (k) => (analysed(k) === undefined ? null : callsOf[analysed(k)].length),
        cell: (k) => (analysed(k) === undefined ? "\u2013" : integer(callsOf[analysed(k)].length)) },
      { key: "flags", label: "Flags", value: (k) => (analysed(k) === undefined ? "" : S.flags[analysed(k)].join(", ")) },
    ];
    sortableTable(document.getElementById("qc-samples"), columns, rows, {
      onSelect: (k) => {
        selectSample(analysed(k));
        document.getElementById("sample-section").scrollIntoView({ behavior: "smooth", block: "start" });
      },
      selectable: (k) => analysed(k) !== undefined,
      isSelected: () => false,
    });

    const L = data.qc.targets_left_out;
    document.getElementById("qc-targets-summary").textContent =
      "Targets left out: " + integer(L.name.length) + " of " + integer(meta.targets_total);
    sortableTable(document.getElementById("qc-targets"), [
      { key: "name", label: "Target", value: (k) => L.name[k] },
      { key: "locus", label: "Location", value: (k) => locus(L.chrom[k], L.start[k], L.end[k]), sort: (k) => k },
      { key: "status", label: "Reason", value: (k) => L.status[k] },
      { key: "median", label: "Median count", numeric: true, value: (k) => L.median_count[k], cell: (k) => num(L.median_count[k], 0) },
    ], L.name.map((_, k) => k));

    const hyper = T.name.filter((_, t) => T.hypervariable[t]);
    document.getElementById("hypervariable-summary").textContent = "Hypervariable targets: " + integer(hyper.length);
    document.getElementById("hypervariable").textContent = hyper.length ? hyper.join(", ") : "None.";
  }
  function quote(arg) {
    return /^[\w@%+=:,./-]+$/.test(arg) ? arg : "'" + arg.replace(/'/g, "'\\''") + "'";
  }
  function renderRun() {
    const record = data.record || {};
    const results = record.results || {};
    const details = document.getElementById("run-details");
    const add = (term, description) => {
      if (description === null || description === undefined || description === "") return;
      details.append(el("dt", { text: term }), el("dd", {}, [description]));
    };
    add("Version", "ifCNV " + (record.version || meta.version));
    add("Created", record.created);
    add("Command", el("code", { text: "ifcnv " + (meta.argv || []).map(quote).join(" ") }));
    for (const [name, file] of Object.entries(record.inputs || {})) {
      if (!file) continue;
      const checksum = file.sha256 ? " (SHA-256 " + file.sha256.slice(0, 16) + "\u2026)" : "";
      add("Input: " + name, file.path + checksum);
    }
    add("Panel of normals", isNum(results.pon_members) ? plural(results.pon_members, "member") +
      (isNum(results.pon_passes) ? " after " + plural(results.pon_passes, "pass", "passes") : "") : null);
    add("Noise prior", dof(results.noise_prior_df));
    add("Gene offsets", isNum(results.offset_prior_sd)
      ? "prior standard deviation " + num(results.offset_prior_sd, 3) +
        (dof(results.offset_prior_df) ? ", " + dof(results.offset_prior_df) : "") +
        "; factor outside the panel " + num(results.offset_factor_outside_pon, 2) : null);
    add("Breakpoint penalty", isNum(results.breakpoint_penalty) ? num(results.breakpoint_penalty, 2) : null);
    add("Calls", isNum(results.calls) ? plural(results.calls, "call") + " in " +
      plural(results.samples_with_calls, "sample") + "; panel members with a call: " +
      integer(results.pon_members_with_calls) : null);
    document.getElementById("run-settings").textContent = JSON.stringify(record.parameters || {}, null, 2);
    document.getElementById("run-dependencies").textContent = JSON.stringify(
      Object.assign({ python: record.python, platform: record.platform }, record.dependencies || {}), null, 2);
  }

  // ------------------------------------------------------------ start
  renderHeader();
  renderCalls();
  renderSampleSelect();
  document.getElementById("lod-all").addEventListener("change", () => renderLod());
  renderQC();
  renderRun();
  attach(document.getElementById("profile"), "profile");
  attach(document.getElementById("region"), "region");
  if (nS > 0) {
    const first = C.filter.findIndex((f) => f.length === 0);
    if (first >= 0) state.sample = C.sample[first];
    state.call = firstCall(state.sample);
    refresh();
  }
  const redraw = () => {
    schedule("profile", drawProfile);
    schedule("region", drawRegion);
  };
  if (window.ResizeObserver) {
    const observer = new ResizeObserver(redraw);
    observer.observe(document.getElementById("profile"));
    observer.observe(document.getElementById("region"));
  } else {
    window.addEventListener("resize", redraw);
  }
  if (window.matchMedia) {
    const query = window.matchMedia("(prefers-color-scheme: dark)");
    if (query.addEventListener) query.addEventListener("change", redraw);
  }
  new MutationObserver(redraw).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
})();
