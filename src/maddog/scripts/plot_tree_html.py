#plot_tree_html.py

from __future__ import annotations

import argparse
import html
import json
from pathlib import Path

try:
    from maddog.scripts.deep_recursion import run_with_deep_recursion
    from maddog.scripts.plot_tree import (
        BACKGROUND, GROUP_FILL, OTHER, PALETTE, SURFACE, TEXT_MUTED, TEXT_PRIMARY,
        TEXT_SECONDARY, UNASSIGNED, TreePlotter, read_table,
    )
except ImportError:  # run directly as a script path
    from deep_recursion import run_with_deep_recursion
    from plot_tree import (
        BACKGROUND, GROUP_FILL, OTHER, PALETTE, SURFACE, TEXT_MUTED, TEXT_PRIMARY,
        TEXT_SECONDARY, UNASSIGNED, TreePlotter, read_table,
    )


ID_COLUMNS = ["ID", "sequence_id", "primary_accession", "accession"]


def read_metadata(paths, columns):
 
    found = []
    values = {}

    for path in paths:
        df = read_table(path)
        id_column = next((c for c in ID_COLUMNS if c in df.columns), None)
        if id_column is None:
            raise ValueError(
                f"{path} has no ID column ({', '.join(ID_COLUMNS)}). "
                f"Available columns: {list(df.columns)}"
            )

        by_lower = {c.lower(): c for c in df.columns}
        for column in columns:
            # Exact name first, else a prefixed one (year -> collection_year).
            source = by_lower.get(column.lower()) or next(
                (c for c in df.columns if c.lower().endswith("_" + column.lower())), None
            )
            if source is None:
                continue
            if column not in found:
                found.append(column)
            column_values = values.setdefault(column, {})
            for seq_id, value in zip(df[id_column], df[source].str.strip()):
                if value and not column_values.get(seq_id):
                    column_values[seq_id] = value

    found = [c for c in columns if c in found]   # keep the requested order
    missing = [c for c in columns if c not in found]
    if missing:
        print(f"Warning: metadata column(s) not found in {list(paths)}: {missing}")

    return found, {column: values[column] for column in found}


def tree_data(plotter, meta_columns=(), meta_values=None):

    nodes = []
    index = {}
    stack = [(plotter.tree.root, -1, "")]

    while stack:
        clade, parent, inherited = stack.pop()
        lineage = plotter.lineage_at.get(clade, inherited)
        tips = plotter.tips_of[clade]
        i = len(nodes)
        index[clade] = i

        node = {
            "c": [],
            "b": clade.branch_length or 0.0,
            # Colour of the branch into this node and of its vertical line.
            "k": plotter.lineage_color(lineage),
            "nt": len(tips),
            "nq": len(tips & plotter.queries),
        }

        if clade.is_terminal():
            tip_lineage = plotter.tip_lineage.get(clade.name, UNASSIGNED)
            node["n"] = clade.name
            node["t"] = plotter.display(tip_lineage)
            if clade.name in plotter.queries:
                node["q"] = 1
                node["d"] = plotter.lineage_color(tip_lineage)
            if meta_columns:
                node["m"] = [meta_values[column].get(clade.name, "") for column in meta_columns]
        else:
            support = clade.confidence if clade.confidence is not None else clade.name
            node["s"] = "" if support is None else str(support)
            node["il"] = plotter.display(lineage)
            if clade in plotter.lineage_at:
                node["l"] = plotter.display(plotter.lineage_at[clade])

        nodes.append(node)
        if parent >= 0:
            nodes[parent]["c"].append(i)

        for child in reversed(clade.clades):
            stack.append((child, i, lineage))

    query_tips = [tip for tip in plotter.tree.get_terminals() if tip.name in plotter.queries]
    mrca = index[plotter.tree.common_ancestor(query_tips)] if query_tips else -1

    return nodes, mrca


def legend_items(plotter):
    """Same entries as the PDF legend."""
    noun = getattr(plotter.args, "highlight_plural", "queries")
    items = [
        {"label": f"{plotter.display(lineage)} ({plotter.query_lineage_counts[lineage]})",
         "color": color, "kind": "line"}
        for lineage, color in plotter.colors.items()
    ]
    folded = len(plotter.query_lineage_counts) - len(plotter.colors)
    if folded > 0:
        items.append({"label": f"Other lineages ({folded})", "color": OTHER, "kind": "line"})
    items.append({"label": f"Branches without {noun}", "color": BACKGROUND, "kind": "plain"})
    items.append({"label": "Collapsed group (click to expand)", "color": GROUP_FILL, "kind": "patch"})
    return items


def write_html(plotter, output, meta_columns=(), meta_values=None):
    nodes, mrca = tree_data(plotter, meta_columns, meta_values)
    data = {
        "title": plotter.args.title,
        "mrca": mrca,
        "legend": legend_items(plotter),
        "meta": list(meta_columns),
        "palette": PALETTE,
        "other": OTHER,
        # Only set when the caller asked for it, so existing query renders,
        # which always pass --clade, keep their original group labels.
        "clade": (getattr(plotter.args, "clade", "") or ""
                  if getattr(plotter.args, "group_label_clade", False) else ""),
        "noun": getattr(plotter.args, "highlight_plural", "queries"),
        "nodes": nodes,
    }
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")

    page = (
        HTML_TEMPLATE
        .replace("__TITLE__", html.escape(plotter.args.title))
        .replace("__SURFACE__", SURFACE)
        .replace("__TEXT_PRIMARY__", TEXT_PRIMARY)
        .replace("__TEXT_SECONDARY__", TEXT_SECONDARY)
        .replace("__TEXT_MUTED__", TEXT_MUTED)
        .replace("__BACKGROUND__", BACKGROUND)
        .replace("__GROUP_FILL__", GROUP_FILL)
        .replace("__DATA__", payload)
    )

    output = Path(output)
    if output.suffix.lower() != ".html":
        output = output.with_suffix(".html")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(page, encoding="utf-8")
    return output


HTML_TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
  :root {
    --surface: __SURFACE__;
    --text: __TEXT_PRIMARY__;
    --text-2: __TEXT_SECONDARY__;
    --muted: __TEXT_MUTED__;
    --bg-branch: __BACKGROUND__;
    --group: __GROUP_FILL__;
    --border: #e4e3df;
    --match: #ffe9a8;
  }
  * { box-sizing: border-box; }
  html, body { margin: 0; height: 100%; }
  body {
    background: var(--surface);
    color: var(--text);
    font-family: "DejaVu Sans", Verdana, "Segoe UI", sans-serif;
    font-size: 13px;
    display: flex;
    flex-direction: column;
  }
  header { flex: none; padding: 12px 16px 8px; border-bottom: 1px solid var(--border); }
  h1 { font-size: 17px; font-weight: 600; margin: 0 0 2px; }
  .stats { color: var(--text-2); font-size: 12px; margin-bottom: 8px; }
  .controls { display: flex; flex-wrap: wrap; gap: 6px 14px; align-items: center; }
  #meta-cols { display: inline-flex; flex-wrap: wrap; gap: 4px 10px; }
  .controls label { display: inline-flex; align-items: center; gap: 5px; color: var(--text-2); font-size: 12px; }
  .search { display: inline-flex; align-items: center; gap: 6px; }
  input[type=search] {
    font: inherit; padding: 4px 8px; width: 210px; max-width: 60vw;
    border: 1px solid #cfcec9; border-radius: 5px; background: #fff; color: var(--text);
  }
  #match-count { color: var(--muted); font-size: 12px; min-width: 52px; }
  button {
    font: inherit; font-size: 12px; padding: 4px 9px; cursor: pointer;
    border: 1px solid #cfcec9; border-radius: 5px; background: #fff; color: var(--text);
  }
  button:hover { background: #f1f0ed; }
  input[type=range] { width: 90px; }
  select {
    font: inherit; font-size: 12px; padding: 3px 4px;
    border: 1px solid #cfcec9; border-radius: 5px; background: #fff; color: var(--text);
  }
  details.legend { margin-top: 8px; }
  details.legend summary { cursor: pointer; font-size: 12px; font-weight: 600; color: var(--text); }
  .legend-items { display: flex; flex-wrap: wrap; gap: 4px 16px; margin-top: 6px; }
  .legend-item { display: inline-flex; align-items: center; gap: 6px; font-size: 12px; }
  .hint { color: var(--muted); font-size: 11px; margin-top: 6px; }
  #wrap { flex: 1; overflow: auto; position: relative; }
  svg { display: block; font-family: inherit; }
  .hit, .grp { cursor: pointer; }
  .grp:hover polygon { fill: #d6d5d0; }
  .hit { fill: transparent; }
  .hit:hover { fill: rgba(0, 0, 0, 0.12); }
  #tip {
    position: fixed; pointer-events: none; z-index: 10; display: none;
    background: #fff; border: 1px solid var(--border); border-radius: 6px;
    box-shadow: 0 2px 10px rgba(0,0,0,.12); padding: 6px 9px; font-size: 12px; line-height: 1.45;
    max-width: 320px;
  }
  #tip b { font-weight: 600; }
  #tip .m { color: var(--muted); }
  @media (max-width: 560px) {
    header { padding: 10px 16px 6px; }
    h1 { font-size: 15px; }
    input[type=search] { width: 150px; }
  }
</style>
</head>
<body>
<header>
  <h1 id="title"></h1>
  <div class="stats" id="stats"></div>
  <div class="controls">
    <span class="search">
      <input type="search" id="search" placeholder="Search sequence or lineage" autocomplete="off">
      <span id="match-count"></span>
    </span>
    <button id="expand-all" type="button">Expand all</button>
    <button id="reset" type="button">Collapse reference groups</button>
    <label><input type="checkbox" id="truncate" checked> Truncate root branch</label>
    <label><input type="checkbox" id="all-lineages"> Label all lineages</label>
    <label class="meta-ctl">Colour tips by <select id="color-by"><option value="-1">Lineage</option></select></label>
    <span class="meta-ctl" id="meta-cols"></span>
    <label>Width <input type="range" id="zoom" min="1" max="8" step="0.25" value="1"></label>
    <label>Rows <input type="range" id="row" min="8" max="26" step="1" value="14"></label>
    <button id="download" type="button">Download SVG</button>
  </div>
  <details class="legend" open>
    <summary id="legend-title">Lineage</summary>
    <div class="legend-items" id="legend"></div>
  </details>
  <div class="hint">Click a grey triangle to expand it; click a branch point to collapse it. Enter in the search box jumps to the next match.</div>
</header>
<div id="wrap"></div>
<div id="tip"></div>

<script type="application/json" id="tree-data">__DATA__</script>
<script>
(function () {
  "use strict";

  const D = JSON.parse(document.getElementById("tree-data").textContent);
  const N = D.nodes;
  const COLORS = {
    surface: "__SURFACE__", text: "__TEXT_PRIMARY__", text2: "__TEXT_SECONDARY__",
    muted: "__TEXT_MUTED__", background: "__BACKGROUND__", group: "__GROUP_FILL__",
  };
  const FONT = '"DejaVu Sans", Verdana, "Segoe UI", sans-serif';

  // ---------------------------------------------------------------
  // Static tree properties (nodes are in preorder: parent < child)
  // ---------------------------------------------------------------
  const parent = new Int32Array(N.length).fill(-1);
  const X = new Float64Array(N.length);       // root distance
  const depth = new Float64Array(N.length);   // furthest tip below the node
  for (let i = 0; i < N.length; i++) {
    for (const c of N[i].c) { parent[c] = i; X[c] = X[i] + N[c].b; }
  }
  for (let i = N.length - 1; i >= 0; i--) {
    for (const c of N[i].c) depth[i] = Math.max(depth[i], N[c].b + depth[c]);
  }

  // Reference-only subtrees hanging off query branches start collapsed, as in the PDF.
  function defaultCollapsed() {
    const set = new Set();
    if (!N.length || !N[0].nq) return set;
    for (let i = 1; i < N.length; i++) {
      if (N[i].c.length && !N[i].nq && N[parent[i]].nq) set.add(i);
    }
    return set;
  }
  let collapsed = defaultCollapsed();

  const tipCache = new Map();
  function tipsUnder(i) {
    if (tipCache.has(i)) return tipCache.get(i);
    const tips = [], stack = [i];
    while (stack.length) {
      const j = stack.pop();
      if (!N[j].c.length) tips.push(j);
      else for (let k = N[j].c.length - 1; k >= 0; k--) stack.push(N[j].c[k]);
    }
    tipCache.set(i, tips);
    return tips;
  }

  function groupLabel(i) {
    const counts = new Map();
    for (const t of tipsUnder(i)) {
      const lineage = N[t].t || "Unassigned";
      counts.set(lineage, (counts.get(lineage) || 0) + 1);
    }
    const names = [...counts.entries()].sort((a, b) => b[1] - a[1]).map(e => e[0]);
    const shown = names.slice(0, 3).join(", ") + (names.length > 3 ? ` +${names.length - 3}` : "");
    // Collapsed groups carry the sub-clade name when the render is scoped to one,
    // so a closed triangle still says where in the tree you are.
    const prefix = D.clade ? `${D.clade}  ·  ` : "";
    return `${prefix}${shown}  ·  ${N[i].nt} seqs`;
  }

  const esc = s => String(s).replace(/[&<>"]/g, ch => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[ch]));
  const f1 = v => Math.round(v * 10) / 10;

  // ---------------------------------------------------------------
  // Header
  // ---------------------------------------------------------------
  document.getElementById("title").textContent = D.title;
  const nTips = N.length ? N[0].nt : 0, nQueries = N.length ? N[0].nq : 0;
  const queryLineages = new Set(N.filter(n => n.q).map(n => n.t));
  const NOUN = D.noun || "queries";
  document.getElementById("stats").textContent =
    `${nTips} sequences · ${nQueries} ${NOUN} · ${queryLineages.size} lineages`;

  function legendHtml(items) {
    return items.map(item => {
      let mark;
      if (item.kind === "patch") {
        mark = `<svg width="18" height="12"><rect x="1" y="1" width="16" height="10" fill="${item.color}" stroke="${COLORS.background}" stroke-width="0.8"/></svg>`;
      } else if (item.kind === "dot") {
        mark = `<svg width="12" height="12"><circle cx="6" cy="6" r="4.5" fill="${item.color}"/></svg>`;
      } else {
        const dot = item.kind === "line" ? `<circle cx="11" cy="6" r="3.5" fill="${item.color}"/>` : "";
        mark = `<svg width="22" height="12"><line x1="1" y1="6" x2="21" y2="6" stroke="${item.color}" stroke-width="2"/>${dot}</svg>`;
      }
      return `<span class="legend-item">${mark}${esc(item.label)}</span>`;
    }).join("");
  }

  // ---------------------------------------------------------------
  // Metadata (country, host, year, ...): one value list per tip, in D.meta order
  // ---------------------------------------------------------------
  const META = D.meta || [];
  const metaValue = (i, f) => (N[i].m && N[i].m[f]) || "";

  // Colour scheme per metadata field: numeric fields (e.g. year) get a
  // sequential ramp, others the lineage palette by frequency, rest folded to OTHER.
  const schemes = META.map((name, f) => {
    const counts = new Map();
    for (const n of N) {
      const v = n.m && n.m[f];
      if (!n.c.length && v) counts.set(v, (counts.get(v) || 0) + 1);
    }
    const values = [...counts.keys()];
    const numeric = values.length > 8 && values.every(v => /^-?\d+(\.\d+)?$/.test(v));
    if (numeric) {
      const nums = values.map(Number);
      const lo = Math.min(...nums), hi = Math.max(...nums);
      const ramp = t => {
        const a = [214, 230, 247], b = [8, 48, 107];   // light -> dark blue
        return `rgb(${a.map((c, j) => Math.round(c + (b[j] - c) * t)).join(",")})`;
      };
      const color = v => ramp(hi > lo ? (Number(v) - lo) / (hi - lo) : 1);
      const steps = 5;
      const legend = Array.from({ length: steps }, (_, s) => {
        const v = Math.round(lo + (hi - lo) * s / (steps - 1));
        return { label: String(v), color: color(v), kind: "dot" };
      });
      return { name, color, legend, counts };
    }
    const ranked = values.sort((a, b) => counts.get(b) - counts.get(a) || a.localeCompare(b));
    const slot = new Map(ranked.slice(0, D.palette.length).map((v, j) => [v, D.palette[j]]));
    const color = v => slot.get(v) || D.other;
    const legend = ranked.slice(0, D.palette.length).map(v => ({ label: `${v} (${counts.get(v)})`, color: slot.get(v), kind: "dot" }));
    if (ranked.length > D.palette.length) legend.push({ label: `Other (${ranked.length - D.palette.length})`, color: D.other, kind: "dot" });
    return { name, color, legend, counts };
  });

  function topValues(i, f, limit) {
    const counts = new Map();
    for (const t of tipsUnder(i)) {
      const v = metaValue(t, f);
      if (v) counts.set(v, (counts.get(v) || 0) + 1);
    }
    const ranked = [...counts.entries()].sort((a, b) => b[1] - a[1]);
    const shown = ranked.slice(0, limit).map(([v, c]) => `${esc(v)} (${c})`).join(", ");
    return shown + (ranked.length > limit ? ` +${ranked.length - limit}` : "");
  }

  const legendEl = document.getElementById("legend");
  const legendTitle = document.getElementById("legend-title");
  function updateLegend() {
    const f = +ui.colorBy.value;
    if (f < 0) {
      legendTitle.textContent = "Lineage (n sequences)";
      legendEl.innerHTML = legendHtml(D.legend);
    } else {
      legendTitle.textContent = `Tips coloured by ${META[f]} (n sequences)`;
      legendEl.innerHTML = legendHtml(schemes[f].legend.concat(
        [{ label: "No value", color: COLORS.background, kind: "dot" }]));
    }
  }

  // ---------------------------------------------------------------
  // Layout and drawing
  // ---------------------------------------------------------------
  const wrap = document.getElementById("wrap");
  const ui = {
    search: document.getElementById("search"),
    count: document.getElementById("match-count"),
    truncate: document.getElementById("truncate"),
    allLineages: document.getElementById("all-lineages"),
    zoom: document.getElementById("zoom"),
    row: document.getElementById("row"),
    colorBy: document.getElementById("color-by"),
    metaCols: document.getElementById("meta-cols"),
  };
  if (D.mrca < 0) { ui.truncate.checked = false; ui.truncate.disabled = true; }
  const title = name => name[0].toUpperCase() + name.slice(1);
  if (META.length) {
    ui.colorBy.innerHTML += META.map((name, f) => `<option value="${f}">${esc(name)}</option>`).join("");
    // One show/hide checkbox per metadata column.
    ui.metaCols.innerHTML = META.map((name, f) =>
      `<label><input type="checkbox" data-f="${f}" checked> ${esc(title(name))}</label>`).join("");
  } else {
    document.querySelectorAll(".meta-ctl").forEach(el => { el.style.display = "none"; });
  }
  updateLegend();

  let matches = [], matchSet = new Set(), current = -1;
  let Y = new Float64Array(N.length), geom = null;

  function layout() {
    const visible = [], leaves = [];
    let row = 0;
    const stack = [[0, false]];
    while (stack.length) {
      const [i, done] = stack.pop();
      const c = N[i].c;
      if (done) { Y[i] = (Y[c[0]] + Y[c[c.length - 1]]) / 2; continue; }
      visible.push(i);
      if (!c.length || collapsed.has(i)) {
        const h = c.length ? 1.6 : 1.0;
        Y[i] = row + h / 2;
        row += h;
        leaves.push(i);
        continue;
      }
      stack.push([i, true]);
      for (let k = c.length - 1; k >= 0; k--) stack.push([c[k], false]);
    }
    return { visible, leaves, rows: row };
  }

  function render() {
    if (!N.length) return;
    const L = layout();
    const W = wrap.clientWidth;
    const rowH = +ui.row.value;
    const zoom = +ui.zoom.value;
    const lineageW = W >= 560 ? 150 : 110;
    // Ticked metadata columns, in order; shown[k] is the field drawn in slot k.
    const shown = [...ui.metaCols.querySelectorAll("input:checked")].map(el => +el.dataset.f);
    const metaW = W >= 560 ? 120 : 95;
    const colW = lineageW + shown.length * metaW;
    const colorBy = +ui.colorBy.value;
    const labelRoom = Math.min(280, Math.max(150, W * 0.28));
    const fsQuery = Math.max(9, Math.min(12, rowH * 0.8));
    const fsRef = fsQuery - 1;

    // Horizontal window: from just before the query MRCA to the furthest
    // visible tip, so long root branches do not squeeze the query clades.
    const start = ui.truncate.checked ? X[D.mrca] : 0;
    let end = start;
    for (const i of L.leaves) end = Math.max(end, X[i]);
    const span = Math.max(end - start, 1e-9);
    const xStart = start - span * 0.04;
    const triangleMax = span * 0.12;
    const treePx = Math.max(160, W - colW - labelRoom - 16) * zoom;
    const k = treePx / (end + triangleMax - xStart);
    const left = 8;
    const svgW = Math.max(W, left + treePx + labelRoom + colW);
    const colX = svgW - colW + 6;
    const top = 30;
    const svgH = top + L.rows * rowH + 56;
    const px = x => left + (x - xStart) * k;
    const py = y => top + y * rowH;
    const x0 = px(xStart);

    const bands = [], lines = [], shapes = [], texts = [], hits = [];

    for (const i of L.visible) {
      const n = N[i];
      const isLeaf = !n.c.length || collapsed.has(i);
      // Tips and groups branching off before the window are pinned to its edge.
      const x = isLeaf ? px(Math.max(X[i], xStart)) : px(X[i]);
      const y = py(Y[i]);

      if (!n.c.length) {
        if (matchSet.has(i)) {
          const cur = matches[current] === i;
          bands.push(`<rect x="0" y="${f1(y - rowH / 2)}" width="${svgW}" height="${rowH}" fill="${cur ? "#ffd666" : "var(--match)"}"/>`);
        }
        // Coloured by metadata: every tip with a value gets a dot of its colour.
        const mv = colorBy >= 0 ? metaValue(i, colorBy) : "";
        if (n.q) {
          const fill = colorBy < 0 ? n.d : (mv ? schemes[colorBy].color(mv) : COLORS.background);
          shapes.push(`<circle data-i="${i}" cx="${f1(x)}" cy="${f1(y)}" r="3.6" fill="${fill}" stroke="${COLORS.surface}" stroke-width="1"/>`);
          texts.push(`<text data-i="${i}" x="${f1(x + 6)}" y="${f1(y)}" font-size="${fsQuery}" fill="${COLORS.text}" dominant-baseline="central">${esc(n.n)}</text>`);
          texts.push(`<text data-i="${i}" x="${f1(colX)}" y="${f1(y)}" font-size="${fsQuery}" fill="${COLORS.text2}" dominant-baseline="central">${esc(n.t)}</text>`);
        } else {
          const dot = mv
            ? `r="3" fill="${schemes[colorBy].color(mv)}" stroke="${COLORS.surface}" stroke-width="0.8"`
            : `r="2" fill="${COLORS.background}"`;
          shapes.push(`<circle data-i="${i}" cx="${f1(x)}" cy="${f1(y)}" ${dot}/>`);
          texts.push(`<text data-i="${i}" x="${f1(x + 5)}" y="${f1(y)}" font-size="${fsRef}" fill="${COLORS.muted}" dominant-baseline="central">${esc(n.n)}  ·  ${esc(n.t)}</text>`);
        }
        shown.forEach((f, slot) => {
          const v = metaValue(i, f);
          if (v) texts.push(`<text data-i="${i}" x="${f1(colX + lineageW + slot * metaW)}" y="${f1(y)}" font-size="${n.q ? fsQuery : fsRef}" fill="${n.q ? COLORS.text2 : COLORS.muted}" dominant-baseline="central">${esc(v)}</text>`);
        });
        continue;
      }

      if (collapsed.has(i)) {
        const d = Math.min(Math.max(depth[i], span * 0.02), triangleMax) * k;
        const h = 0.55 * rowH;
        shapes.push(`<g class="grp" data-i="${i}" data-act="expand"><polygon points="${f1(x)},${f1(y)} ${f1(x + d)},${f1(y - h)} ${f1(x + d)},${f1(y + h)}" fill="${COLORS.group}" stroke="${COLORS.background}" stroke-width="0.6"/>` +
          `<text x="${f1(x + d + 5)}" y="${f1(y)}" font-size="${fsRef}" fill="${COLORS.muted}" dominant-baseline="central">${esc(groupLabel(i))}</text></g>`);
        continue;
      }

      const ys = n.c.map(c => py(Y[c]));
      lines.push(`<line x1="${f1(x)}" y1="${f1(Math.min(...ys))}" x2="${f1(x)}" y2="${f1(Math.max(...ys))}" stroke="${n.k}" stroke-width="1"/>`);
      for (const c of n.c) {
        const yc = py(Y[c]);
        lines.push(`<line x1="${f1(x)}" y1="${f1(yc)}" x2="${f1(px(X[c]))}" y2="${f1(yc)}" stroke="${N[c].k}" stroke-width="${N[c].nq ? 1.8 : 1}"/>`);

        // Lineage nodes with queries are named, as in the PDF; optionally all of them.
        if (N[c].l && N[c].c.length && (N[c].nq || ui.allLineages.checked)) {
          const xc = collapsed.has(c) ? px(Math.max(X[c], xStart)) : px(X[c]);
          const strong = N[c].nq > 0;
          shapes.push(`<circle data-i="${c}" cx="${f1(xc)}" cy="${f1(yc)}" r="${strong ? 4.5 : 3.5}" fill="${N[c].k}" stroke="${COLORS.surface}" stroke-width="1"/>`);
          texts.push(`<text data-i="${c}" x="${f1(xc - 3)}" y="${f1(yc + rowH * 0.45)}" font-size="${strong ? fsQuery : fsRef}" font-weight="${strong ? 700 : 400}" fill="${strong ? COLORS.text : COLORS.muted}" text-anchor="end" dominant-baseline="hanging">${esc(N[c].l)}</text>`);
        }
      }
      if (i !== 0) hits.push(`<circle class="hit" data-i="${i}" data-act="collapse" cx="${f1(x)}" cy="${f1(y)}" r="6"/>`);
    }

    // Scale bar
    const length = Math.pow(10, Math.floor(Math.log10(span * 0.2)));
    const sbX = px(xStart + span * 0.02), sbY = svgH - 22;
    const scale = `<line x1="${f1(sbX)}" y1="${sbY}" x2="${f1(sbX + length * k)}" y2="${sbY}" stroke="${COLORS.text2}" stroke-width="1.2"/>` +
      `<text x="${f1(sbX + length * k / 2)}" y="${sbY - 5}" font-size="11" fill="${COLORS.text2}" text-anchor="middle">${length} subs/site</text>`;

    const headerTexts =
      (ui.truncate.checked ? `<text x="${left}" y="14" font-size="11" fill="${COLORS.muted}" dominant-baseline="central">Root branch truncated at the query MRCA</text>` : "") +
      `<text x="${f1(colX)}" y="14" font-size="12" font-weight="700" fill="${COLORS.text}" dominant-baseline="central">Lineage</text>` +
      shown.map((f, slot) =>
        `<text x="${f1(colX + lineageW + slot * metaW)}" y="14" font-size="12" font-weight="700" fill="${COLORS.text}" dominant-baseline="central">${esc(title(META[f]))}</text>`
      ).join("");

    wrap.innerHTML =
      `<svg id="tree" xmlns="http://www.w3.org/2000/svg" width="${f1(svgW)}" height="${f1(svgH)}" font-family='${FONT}'>` +
      `<rect width="100%" height="100%" fill="${COLORS.surface}"/>` +
      `<defs><clipPath id="win"><rect x="${f1(x0)}" y="0" width="${f1(svgW - x0)}" height="${f1(svgH)}"/></clipPath></defs>` +
      bands.join("") +
      `<g clip-path="url(#win)" stroke-linecap="round">${lines.join("")}${shapes.join("")}${texts.join("")}${hits.join("")}</g>` +
      headerTexts + scale + `</svg>`;

    geom = { py };
  }

  // ---------------------------------------------------------------
  // Interaction
  // ---------------------------------------------------------------
  function scrollToNode(i) {
    if (!geom) return;
    const y = geom.py(Y[i]);
    wrap.scrollTo({ top: Math.max(0, y - wrap.clientHeight / 2), behavior: "smooth" });
  }

  function reveal(i) {
    for (let j = parent[i]; j >= 0; j = parent[j]) collapsed.delete(j);
  }

  wrap.addEventListener("click", ev => {
    const el = ev.target.closest("[data-act]");
    if (!el) return;
    const i = +el.dataset.i;
    if (el.dataset.act === "expand") collapsed.delete(i);
    else collapsed.add(i);
    render();
  });

  const tip = document.getElementById("tip");
  wrap.addEventListener("mousemove", ev => {
    const el = ev.target.closest("[data-i]");
    if (!el) { tip.style.display = "none"; return; }
    const i = +el.dataset.i, n = N[i];
    let body;
    if (!n.c.length) {
      body = `<b>${esc(n.n)}</b><br>${n.q ? "Query" : "Reference"} · ${esc(n.t)}` +
        META.map((name, f) => `<br><span class="m">${esc(name)}</span> ${esc(metaValue(i, f) || "—")}`).join("");
    } else {
      const name = n.l ? `<b>${esc(n.l)}</b>` : `<span class="m">within</span> <b>${esc(n.il || "—")}</b>`;
      const action = collapsed.has(i) ? "Click to expand" : "Click to collapse";
      body = `${name}<br>${n.nt} seqs · ${n.nq} ${NOUN}` +
        (n.s ? `<br><span class="m">support</span> ${esc(n.s)}` : "") +
        META.map((label, f) => {
          const top = topValues(i, f, 3);
          return top ? `<br><span class="m">${esc(label)}</span> ${top}` : "";
        }).join("") +
        (el.dataset.act || collapsed.has(i) ? `<br><span class="m">${action}</span>` : "");
    }
    tip.innerHTML = body;
    tip.style.display = "block";
    const tx = Math.min(ev.clientX + 14, window.innerWidth - tip.offsetWidth - 8);
    const ty = Math.min(ev.clientY + 14, window.innerHeight - tip.offsetHeight - 8);
    tip.style.left = tx + "px";
    tip.style.top = ty + "px";
  });
  wrap.addEventListener("mouseleave", () => { tip.style.display = "none"; });

  function runSearch() {
    const term = ui.search.value.trim().toLowerCase();
    matches = [];
    if (term.length >= 2) {
      for (let i = 0; i < N.length; i++) {
        const n = N[i];
        if (!n.c.length && (n.n.toLowerCase().includes(term) || (n.t || "").toLowerCase().includes(term) ||
            (n.m || []).some(v => v.toLowerCase().includes(term)))) {
          matches.push(i);
        }
      }
    }
    matchSet = new Set(matches);
    matches.forEach(reveal);
    current = matches.length ? 0 : -1;
    ui.count.textContent = term.length < 2 ? "" : (matches.length ? `1 / ${matches.length}` : "0 found");
    render();
    if (current >= 0) scrollToNode(matches[current]);
  }

  let searchTimer = null;
  ui.search.addEventListener("input", () => {
    clearTimeout(searchTimer);
    searchTimer = setTimeout(runSearch, 200);
  });
  ui.search.addEventListener("keydown", ev => {
    if (ev.key !== "Enter" || !matches.length) return;
    ev.preventDefault();
    current = (current + (ev.shiftKey ? matches.length - 1 : 1)) % matches.length;
    ui.count.textContent = `${current + 1} / ${matches.length}`;
    render();
    scrollToNode(matches[current]);
  });

  document.getElementById("expand-all").addEventListener("click", () => { collapsed = new Set(); render(); });
  document.getElementById("reset").addEventListener("click", () => {
    collapsed = defaultCollapsed();
    matches.forEach(reveal);
    render();
  });
  for (const el of [ui.truncate, ui.allLineages, ui.zoom, ui.row, ui.metaCols]) el.addEventListener("input", render);
  ui.colorBy.addEventListener("change", () => { updateLegend(); render(); });

  document.getElementById("download").addEventListener("click", () => {
    const svg = document.getElementById("tree");
    if (!svg) return;
    const blob = new Blob([new XMLSerializer().serializeToString(svg)], { type: "image/svg+xml" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = "lineage_tree.svg";
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  });

  let lastWidth = 0;
  new ResizeObserver(() => {
    if (wrap.clientWidth !== lastWidth) { lastWidth = wrap.clientWidth; render(); }
  }).observe(wrap);
})();
</script>
</body>
</html>
"""


def _main():
    parser = argparse.ArgumentParser(
        description=(
            "Write an interactive HTML lineage tree with every sequence: query "
            "tips highlighted, reference-only subtrees collapsed and expandable."
        )
    )
    parser.add_argument("--tree", required=True, help="Rooted tree used for lineage assignment.")
    parser.add_argument("--assignments", required=True,
                        help="*.tip_lineage_assignments.tsv from maddog-lineage-assignment.")
    parser.add_argument("--node_assignment", required=True,
                        help="NodesAssigned.tsv from maddog-assign-nodes.")
    parser.add_argument("--queries", required=True,
                        help="clade_annotation.tsv (sequence_id column) or the query FASTA.")
    parser.add_argument("--output", required=True,
                        help="Output .html path (the suffix is added if missing).")
    parser.add_argument("--clade", default="",
                        help="Sub-clade name, e.g. SEA4. Prefixes lineage labels (SEA4_A1.1).")
    parser.add_argument("--group_label_clade", action="store_true",
                        help="Prefix each collapsed group's label with --clade, so a closed "
                             "triangle still names the sub-clade it sits in.")
    parser.add_argument("--highlight_plural", default="queries",
                        help="Plural noun for the highlighted sequence set, used in the "
                             "header, legend and tooltips (e.g. 'designated sequences').")
    parser.add_argument("--title", default="Query lineage assignments",
                        help="Page title.")
    parser.add_argument("--metadata", nargs="*", default=[],
                        help=(
                            "Metadata tables (TSV/CSV) with an ID column (ID, sequence_id, "
                            "primary_accession or accession). Values are shown per tip and "
                            "can colour the tips. The first file wins on duplicate IDs."
                        ))
    parser.add_argument("--metadata_columns", nargs="+", default=["country", "host", "year"],
                        help="Metadata columns to load, if present. Default: country host year")

    args = parser.parse_args()

    meta_columns, meta_values = [], {}
    if args.metadata:
        meta_columns, meta_values = read_metadata(args.metadata, args.metadata_columns)

    path = write_html(TreePlotter(args), args.output, meta_columns, meta_values)
    print(f"Wrote {path}")

    return 0


def main():
    return run_with_deep_recursion(_main)


if __name__ == "__main__":
    raise SystemExit(main())
