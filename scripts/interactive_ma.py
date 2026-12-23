"""Write an interactive copy of CK001's MA plot, for each way of pairing the runs.

The static figure 07 is the publication object; this is for looking things up and
for comparing the three possible run pairings side by side, because which two
injections belong to one condition decides every fold change on the plot.

Four tagged runs can be split into two pairs in exactly three ways. All three are
computed here with the project's own functions, so each matches what the notebook
would produce with that `CONDITIONS` setting:

    001+002 vs 003+004      the notebook's current CONDITIONS (DMSO vs RAPA)
    001+003 vs 002+004      the pairing the notebook used until 2026-12-04
    001+004 vs 002+003      the remaining possibility

The pair containing run 001 is the reference, so the fold change reads
treatment minus reference, as the notebook's does. Axis limits are shared across
the three, so switching compares like with like.

Output is one self-contained HTML file: plain SVG plus a little JavaScript, no
server, no internet, no dependency beyond what the notebooks already use.

    python scripts/interactive_ma.py

It goes to output/CK001/interactive/ rather than to figures/, which holds the
nine the notebook writes. This is a stand-alone tool, not part of `src/coip`;
no notebook runs it and nothing imports it.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT / "src"))

import pandas as pd

from coip import data, figures, processing

WORKBOOK = PROJECT / "input/CK001/list_of_identified_proteins.xlsx"
OUT = PROJECT / "output/CK001/interactive/07_differential_recovery.html"

RUNS = ["001", "002", "003", "004", "005", "006"]
TAGGED = ["001", "002", "003", "004"]
BACKGROUND = ["005", "006"]
BAIT = "Q8IIK5"
MIN_OBSERVATIONS = 2
CUTOFF = 1.0

# Every way of splitting the four tagged runs into two pairs. The pair holding
# run 001 is the reference; the note says where that pairing is already in use.
PAIRINGS = [
    (["001", "002"], ["003", "004"], "the notebook: DMSO vs RAPA"),
    (["001", "003"], ["002", "004"], "the notebook until 4 December 2026"),
    (["001", "004"], ["002", "003"], "not used anywhere"),
]

FOCUS = {"Q8IIK5": "RON4", "Q8IKV6": "RON2", "Q8I4R5": "RON3",
         "C0H4V4": "RON5", "Q7KQK5": "AMA1"}

BOX = dict(w=900, h=520, left=72, right=26, top=22, bottom=58)
X0, X1 = BOX["left"], BOX["w"] - BOX["right"]
Y0, Y1 = BOX["h"] - BOX["bottom"], BOX["top"]


def ticks(lo, hi, count=6):
    step = (hi - lo) / count
    magnitude = 10 ** math.floor(math.log10(step))
    step = min(s for s in (1, 2, 2.5, 5, 10) if s * magnitude >= step) * magnitude
    first = math.ceil(lo / step) * step
    out, i = [], 0
    while first + i * step <= hi + 1e-9:
        out.append(round(first + i * step, 10))
        i += 1
    return out


def minus(text):
    return str(text).replace("-", "−")


def build():
    workbook = data.load_workbook(WORKBOOK, RUNS)
    log2 = processing.log2_intensities(workbook.intensity)
    annotation = workbook.annotation
    bait_row = workbook.row_of(BAIT)

    tables = []
    for reference, treatment, note in PAIRINGS:
        conditions = {"reference": reference, "treatment": treatment,
                      "background": BACKGROUND}
        # The notebook normalises over the two compared conditions only.
        normalised, offsets = processing.median_equalise(log2, reference + treatment)
        recovery = processing.descriptive_comparison(
            normalised, conditions, "treatment", "reference", MIN_OBSERVATIONS)
        raw = processing.descriptive_comparison(
            log2, conditions, "treatment", "reference", MIN_OBSERVATIONS)
        tables.append({"reference": reference, "treatment": treatment, "note": note,
                       "recovery": recovery, "raw": raw,
                       "offsets": [round(float(offsets[s]), 3)
                                   for s in reference + treatment]})

    # Eligibility is "quantified in both runs of both pairs", which for any
    # pairing of these four runs is the same set: all four runs quantified.
    eligible = tables[0]["recovery"]["quantified_in_both"]
    for t in tables[1:]:
        assert t["recovery"]["quantified_in_both"].equals(eligible), \
            "the pairings do not share one eligible set"
    rows = list(eligible.index[eligible])

    # Shared axis limits, so the switch compares like with like.
    xs = [v for t in tables for v in t["recovery"].loc[rows, "avg_log2"]]
    ys = [v for t in tables for v in t["recovery"].loc[rows, "log2FC"]]
    xlim = (min(xs) - 0.03 * (max(xs) - min(xs)),
            max(xs) + 0.05 * (max(xs) - min(xs)))
    pad = 0.07 * (max(ys) - min(ys))
    ylim = (min(ys) - pad, max(ys) + pad)

    symbol = (annotation["GENE_NAMES"].fillna("").astype(str)
              .str.split(";").str[0].str.strip())
    description = annotation["PROTEIN_DESCRIPTIONS"].astype(str).str.split(";").str[0]

    points = []
    for row in rows:
        accession = str(annotation.at[row, "UNIPROT_AC"])
        first = accession.split(";")[0]
        label = FOCUS.get(first) or symbol.at[row] or first
        points.append({
            "a": accession,
            "l": label,
            "d": description.at[row],
            "k": 2 if row == bait_row else (1 if first in FOCUS else 0),
            "p": [[round(float(t["recovery"].at[row, "avg_log2"]), 4),
                   round(float(t["recovery"].at[row, "log2FC"]), 4),
                   (round(float(t["raw"].at[row, "log2FC"]), 4)
                    if pd.notna(t["raw"].at[row, "log2FC"]) else None)]
                  for t in tables],
        })

    summaries = []
    for t in tables:
        fc = t["recovery"].loc[rows, "log2FC"]
        summaries.append({
            "ref": t["reference"], "trt": t["treatment"], "note": t["note"],
            "median": round(float(fc.median()), 3),
            "up": int((fc >= CUTOFF).sum()),
            "down": int((fc <= -CUTOFF).sum()),
            "offsets": t["offsets"],
        })

    meta = {"n": len(rows), "total": len(log2), "cutoff": CUTOFF,
            "sha256": workbook.sha256,
            "colours": {"background": figures.BACKGROUND_GREY,
                        "zero": figures.ZERO_LINE_GREY,
                        "guide": figures.BACKGROUND_RAMP[2],
                        "bait": figures.BAIT_COLOUR,
                        "black": figures.OKABE_ITO["black"]}}
    return meta, summaries, points, xlim, ylim


def render(meta, summaries, points, xlim, ylim):
    C = meta["colours"]

    def to_x(v):
        return X0 + (v - xlim[0]) * (X1 - X0) / (xlim[1] - xlim[0])

    def to_y(v):
        return Y0 + (v - ylim[0]) * (Y1 - Y0) / (ylim[1] - ylim[0])

    axis = [f'<line class="ax" x1="{X0}" y1="{Y0}" x2="{X1}" y2="{Y0}"/>',
            f'<line class="ax" x1="{X0}" y1="{Y0}" x2="{X0}" y2="{Y1}"/>']
    for value in ticks(*xlim):
        px = to_x(value)
        if X0 - 0.5 <= px <= X1 + 0.5:
            axis.append(f'<line class="ax" x1="{px:.1f}" y1="{Y0}" x2="{px:.1f}" y2="{Y0 + 4}"/>')
            axis.append(f'<text class="tick" x="{px:.1f}" y="{Y0 + 16}" '
                        f'text-anchor="middle">{minus(f"{value:g}")}</text>')
    for value in ticks(*ylim):
        py = to_y(value)
        if Y1 - 0.5 <= py <= Y0 + 0.5:
            axis.append(f'<line class="ax" x1="{X0 - 4}" y1="{py:.1f}" x2="{X0}" y2="{py:.1f}"/>')
            axis.append(f'<text class="tick" x="{X0 - 8}" y="{py + 3.5:.1f}" '
                        f'text-anchor="end">{minus(f"{value:g}")}</text>')

    guides = []
    for value, cls in ((0.0, "zero"), (meta["cutoff"], "guide"), (-meta["cutoff"], "guide")):
        py = to_y(value)
        guides.append(f'<line class="{cls}" x1="{X0}" y1="{py:.1f}" x2="{X1}" y2="{py:.1f}"/>')

    # The first pairing is written into the SVG, so the figure stands without
    # JavaScript; switching moves these same circles.
    cloud = "".join(
        f'<circle class="pt" cx="{to_x(p["p"][0][0]):.1f}" '
        f'cy="{to_y(p["p"][0][1]):.1f}" r="2.1"/>' for p in points)
    marked = "".join(
        f'<circle class="{"baitdot" if p["k"] == 2 else "ring"}" '
        f'cx="{to_x(p["p"][0][0]):.1f}" cy="{to_y(p["p"][0][1]):.1f}" '
        f'r="{3.1 if p["k"] == 2 else 4.6}"/>' for p in points if p["k"])

    buttons = "".join(
        f'<button type="button" role="radio" data-i="{i}" '
        f'aria-checked="{"true" if i == 0 else "false"}">'
        f'{"+".join(s["ref"])} <span>vs</span> {"+".join(s["trt"])}</button>'
        for i, s in enumerate(summaries))

    jump = "".join(
        f'<button type="button" class="focus" data-a="{p["a"]}">{p["l"]}</button>'
        for p in sorted((p for p in points if p["k"]),
                        key=lambda p: (-p["k"], p["l"])))

    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="claude:viewport-fit-sides" content="cover">
<title>CK001 run pairings</title>
<style>
/* Layout: switch above, plot below, lookup on hover. Marks, colours and axis
   limits follow src/coip/figures.py; limits are shared across the pairings. */
:root {{
  color-scheme: light;
  --ink: #1a1d21; --ink-soft: #5b6472; --ink-faint: #8a929f;
  --page: #ffffff; --chrome: #f5f7f9; --rule: #dfe4ea;
  --accent: #E69F00;
  --font: Arial, Helvetica, "Liberation Sans", "Nimbus Sans", sans-serif;
}}
@media (prefers-color-scheme: dark) {{
  :root:not([data-theme="light"]) {{
    color-scheme: dark;
    --ink: #e9edf2; --ink-soft: #aab3c0; --ink-faint: #828c9a;
    --page: #15181d; --chrome: #1c2026; --rule: #2b323b;
  }}
}}
:root[data-theme="dark"] {{
  color-scheme: dark;
  --ink: #e9edf2; --ink-soft: #aab3c0; --ink-faint: #828c9a;
  --page: #15181d; --chrome: #1c2026; --rule: #2b323b;
}}
* {{ box-sizing: border-box; }}
body {{
  margin: 0; background: var(--page); color: var(--ink);
  font-family: var(--font); font-size: 13px; line-height: 1.5;
  padding-left: max(16px, env(safe-area-inset-left, 0px));
  padding-right: max(16px, env(safe-area-inset-right, 0px));
  padding-block: 1.25rem 1.5rem;
}}
main {{ max-width: 980px; margin: 0 auto; display: flex; flex-direction: column; gap: 0.85rem; }}
h1 {{ font-size: 0.9375rem; font-weight: 700; margin: 0; }}
h1 span {{ font-weight: 400; color: var(--ink-soft); }}

.switch {{ display: flex; flex-wrap: wrap; gap: 0.4rem; }}
.switch button {{
  font: inherit; font-size: 12.5px; cursor: pointer;
  color: var(--ink-soft); background: var(--chrome);
  border: 1px solid var(--rule); border-radius: 3px; padding: 0.35rem 0.7rem;
  font-variant-numeric: tabular-nums;
}}
.switch button span {{ color: var(--ink-faint); }}
.switch button:hover {{ color: var(--ink); border-color: var(--ink-faint); }}
.switch button[aria-checked="true"] {{
  color: var(--ink); border-color: var(--accent); box-shadow: inset 0 -2px 0 var(--accent);
}}
.switch button:focus-visible {{ outline: 2px solid var(--accent); outline-offset: 1px; }}

.state {{ color: var(--ink-soft); display: flex; flex-wrap: wrap; gap: 0.2rem 1rem; }}
.state b {{ color: var(--ink); font-weight: 700; font-variant-numeric: tabular-nums; }}

.bar {{ display: flex; flex-wrap: wrap; gap: 0.6rem 1rem; align-items: center; }}
input[type="search"] {{
  flex: 1 1 14rem; min-width: 0; font: inherit; color: var(--ink);
  background: var(--chrome); border: 1px solid var(--rule);
  border-radius: 3px; padding: 0.4rem 0.6rem;
}}
input[type="search"]:focus-visible {{ outline: 2px solid var(--accent); outline-offset: 1px; }}
#found {{ color: var(--ink-soft); white-space: nowrap; font-variant-numeric: tabular-nums; }}
.jump {{ display: flex; flex-wrap: wrap; gap: 0.35rem; }}
.focus {{
  font: inherit; font-size: 12px; cursor: pointer; color: var(--ink-soft);
  background: var(--chrome); border: 1px solid var(--rule);
  border-radius: 3px; padding: 0.2rem 0.5rem;
}}
.focus:hover {{ color: var(--ink); border-color: var(--ink-faint); }}
.focus[aria-pressed="true"] {{ color: var(--ink); border-color: var(--accent); background: transparent; }}
.focus:focus-visible {{ outline: 2px solid var(--accent); outline-offset: 1px; }}

.plate {{ position: relative; background: #ffffff; border: 1px solid var(--rule);
          border-radius: 2px; padding: 6px; }}
svg {{ display: block; width: 100%; height: auto; }}
.ax {{ stroke: #000000; stroke-width: 0.75; fill: none; }}
.tick {{ font-size: 10px; fill: #000000; }}
.alab {{ font-size: 11px; fill: #000000; }}
.zero {{ stroke: {C['zero']}; stroke-width: 0.75; }}
.guide {{ stroke: {C['guide']}; stroke-width: 0.7; stroke-dasharray: 4 3; }}
.pt {{ fill: {C['background']}; }}
.ring {{ fill: none; stroke: {C['black']}; stroke-width: 1.1; }}
.baitdot {{ fill: {C['bait']}; stroke: #ffffff; stroke-width: 0.5; }}
.hit {{ fill: var(--accent); stroke: #ffffff; stroke-width: 0.4; }}
.cursor {{ fill: none; stroke: {C['black']}; stroke-width: 1.2; }}

#tip {{
  position: absolute; pointer-events: none; opacity: 0;
  transform: translate(-50%, -100%); background: #ffffff; color: #1a1d21;
  border: 1px solid #b9c0ca; border-radius: 3px; padding: 6px 8px;
  font-size: 12px; line-height: 1.45; max-width: 17rem;
  box-shadow: 0 2px 6px rgba(0,0,0,0.12); transition: opacity 90ms linear;
}}
#tip.on {{ opacity: 1; }}
#tip .acc {{ color: #5b6472; font-size: 11px; }}
#tip dl {{ margin: 4px 0 0; display: grid; grid-template-columns: auto auto; gap: 1px 10px; }}
#tip dt {{ color: #5b6472; }}
#tip dd {{ margin: 0; text-align: right; font-variant-numeric: tabular-nums; }}

.legend {{ display: flex; flex-wrap: wrap; gap: 0.4rem 1.1rem; color: var(--ink-soft); font-size: 12px; }}
.legend span {{ display: inline-flex; align-items: center; gap: 0.4rem; }}
.legend i {{ width: 16px; height: 10px; flex: none; position: relative; }}
.legend i.dot::after, .legend i.ringed::after, .legend i.grey::after {{
  content: ""; position: absolute; inset: 50% auto auto 50%; border-radius: 50%;
  transform: translate(-50%, -50%);
}}
.legend i.dot::after {{ width: 8px; height: 8px; background: {C['bait']}; }}
.legend i.ringed::after {{ width: 8px; height: 8px; border: 1.2px solid {C['black']}; }}
.legend i.grey::after {{ width: 6px; height: 6px; background: {C['background']}; }}
.legend i.dash {{ border-top: 1.4px dashed {C['guide']}; height: 0; align-self: center; }}

footer {{ color: var(--ink-faint); font-size: 11.5px; display: flex; flex-direction: column; gap: 0.25rem; }}
footer code {{ font-size: 11px; word-break: break-all; }}
@media (prefers-reduced-motion: reduce) {{ #tip {{ transition: none; }} }}
</style>
</head>
<body>
<main>

  <h1>CK001 figure 7 &middot; which runs are paired
    <span>&mdash; the same {meta['n']:,} protein groups under each pairing</span></h1>

  <div class="switch" role="radiogroup" aria-label="Run pairing" id="switch">{buttons}</div>
  <p class="state" id="state"></p>

  <div class="bar">
    <input type="search" id="q" placeholder="Find a gene, accession or description"
           autocomplete="off" spellcheck="false" aria-label="Find a protein">
    <span id="found"></span>
    <span class="jump" id="jump">{jump}</span>
  </div>

  <div class="plate" id="plate">
    <svg id="plot" viewBox="0 0 {BOX['w']} {BOX['h']}" role="img"
         aria-label="MA plot: mean log2 intensity against log2 fold change for {meta['n']:,} protein groups, under the selected run pairing.">
      {''.join(guides)}
      <g id="pts">{cloud}</g>
      <g id="hits"></g>
      <g id="marks">{marked}</g>
      {''.join(axis)}
      <text class="alab" x="{(X0 + X1) / 2:.1f}" y="{BOX['h'] - 14}" text-anchor="middle">Mean log&#8322; intensity</text>
      <text class="alab" x="18" y="{(Y0 + Y1) / 2:.1f}" text-anchor="middle"
            transform="rotate(-90 18 {(Y0 + Y1) / 2:.1f})" id="ylab">log&#8322; fold change</text>
    </svg>
    <div id="tip" role="status" aria-live="polite"></div>
  </div>

  <p class="legend">
    <span><i class="grey"></i>protein group</span>
    <span><i class="dot"></i>RON4, the bait</span>
    <span><i class="ringed"></i>invasion-associated</span>
    <span><i class="dash"></i>twofold change</span>
  </p>

  <footer>
    <span>{meta['n']:,} of {meta['total']:,} protein groups were quantified in all four tagged runs; only those receive a fold change, and the set is the same under every pairing. Runs 005 and 006 are the untagged NF54 control and are not in this plot.</span>
    <span>Fold changes use median-equalised intensities, normalised over the four tagged runs. The dashed guides are a magnitude, not a test: each condition is one preparation measured twice.</span>
    <span>Interactive copy of <code>07_differential_recovery</code>, section 04.2 of <code>notebooks/CK001_RON4.ipynb</code>. Rebuild with <code>python scripts/interactive_ma.py</code>. Workbook SHA-256 <code>{meta['sha256']}</code>.</span>
  </footer>

</main>

<script>
"use strict";
var POINTS = {json.dumps(points, separators=(",", ":"))};
var SUM = {json.dumps(summaries, separators=(",", ":"))};
var XLIM = [{xlim[0]:.6f}, {xlim[1]:.6f}], YLIM = [{ylim[0]:.6f}, {ylim[1]:.6f}];
var BOXL = {X0}, BOXR = {X1}, BOXB = {Y0}, BOXT = {Y1}, VW = {BOX['w']}, VH = {BOX['h']};

function toX(v) {{ return BOXL + (v - XLIM[0]) * (BOXR - BOXL) / (XLIM[1] - XLIM[0]); }}
function toY(v) {{ return BOXB + (v - YLIM[0]) * (BOXT - BOXB) / (YLIM[1] - YLIM[0]); }}
function minus(v) {{ return String(v).replace("-", "\\u2212"); }}

var plot = document.getElementById("plot");
var cloud = document.getElementById("pts").children;
var marks = document.getElementById("marks");
var hitsG = document.getElementById("hits");
var tip = document.getElementById("tip");
var state = document.getElementById("state");
var ylab = document.getElementById("ylab");
var found = document.getElementById("found");

var MARKED = POINTS.filter(function (p) {{ return p.k; }});
var current = 0, pinned = null;

var cursor = document.createElementNS("http://www.w3.org/2000/svg", "circle");
cursor.setAttribute("class", "cursor");
cursor.setAttribute("r", "5.2");
cursor.setAttribute("visibility", "hidden");
marks.appendChild(cursor);

function place(i) {{
  current = i;
  for (var n = 0; n < POINTS.length; n += 1) {{
    var v = POINTS[n].p[i];
    POINTS[n].cx = toX(v[0]);
    POINTS[n].cy = toY(v[1]);
    cloud[n].setAttribute("cx", POINTS[n].cx.toFixed(1));
    cloud[n].setAttribute("cy", POINTS[n].cy.toFixed(1));
  }}
  var k = 0;
  for (var m = 0; m < marks.children.length; m += 1) {{
    var el = marks.children[m];
    if (el === cursor) {{ continue; }}
    el.setAttribute("cx", MARKED[k].cx.toFixed(1));
    el.setAttribute("cy", MARKED[k].cy.toFixed(1));
    k += 1;
  }}
  var s = SUM[i];
  ylab.textContent = "log\\u2082 fold change (" + s.trt.join("+") + " / " + s.ref.join("+") + ")";
  state.innerHTML =
    "<span>fold change = <b>" + s.trt.join("+") + "</b> minus <b>" + s.ref.join("+") + "</b></span>" +
    "<span>median <b>" + minus(s.median.toFixed(3)) + "</b></span>" +
    "<span><b>" + s.up + "</b> at least twofold up</span>" +
    "<span><b>" + s.down + "</b> at least twofold down</span>" +
    "<span>" + s.note + "</span>";
  search(document.getElementById("q").value);
  if (pinned) {{ show(pinned); }} else {{ hide(); }}
}}

function show(p) {{
  cursor.setAttribute("cx", p.cx.toFixed(1));
  cursor.setAttribute("cy", p.cy.toFixed(1));
  cursor.setAttribute("visibility", "visible");
  var rect = plot.getBoundingClientRect();
  var v = p.p[current];
  tip.innerHTML = "<b>" + p.l + "</b> <span class='acc'>" + p.a + "</span>" +
    "<div class='acc'>" + p.d + "</div>" +
    "<dl><dt>log\\u2082 fold change</dt><dd>" + minus(v[1].toFixed(3)) + "</dd>" +
    (v[2] === null ? "" : "<dt>unnormalised</dt><dd>" + minus(v[2].toFixed(3)) + "</dd>") +
    "<dt>mean log\\u2082 intensity</dt><dd>" + v[0].toFixed(2) + "</dd></dl>";
  tip.style.left = (6 + p.cx * rect.width / VW) + "px";
  tip.style.top = (6 + p.cy * rect.height / VH - 10) + "px";
  tip.classList.add("on");
}}

function hide() {{
  if (pinned) {{ show(pinned); return; }}
  cursor.setAttribute("visibility", "hidden");
  tip.classList.remove("on");
}}

function search(term) {{
  while (hitsG.firstChild) {{ hitsG.removeChild(hitsG.firstChild); }}
  term = (term || "").trim().toLowerCase();
  if (!term) {{ found.textContent = ""; return; }}
  var n = 0;
  POINTS.forEach(function (p) {{
    if ((p.l + " " + p.a + " " + p.d).toLowerCase().indexOf(term) === -1) {{ return; }}
    n += 1;
    var c = document.createElementNS("http://www.w3.org/2000/svg", "circle");
    c.setAttribute("class", "hit");
    c.setAttribute("cx", p.cx.toFixed(1));
    c.setAttribute("cy", p.cy.toFixed(1));
    c.setAttribute("r", "3.4");
    hitsG.appendChild(c);
  }});
  found.textContent = n === 1 ? "1 match" : n.toLocaleString() + " matches";
}}

function nearest(event) {{
  var rect = plot.getBoundingClientRect();
  var x = (event.clientX - rect.left) * VW / rect.width;
  var y = (event.clientY - rect.top) * VH / rect.height;
  var best = null, bestd = 144;
  for (var i = 0; i < POINTS.length; i += 1) {{
    var dx = POINTS[i].cx - x, dy = POINTS[i].cy - y, d = dx * dx + dy * dy;
    if (d < bestd) {{ bestd = d; best = POINTS[i]; }}
  }}
  return best;
}}

plot.addEventListener("mousemove", function (e) {{
  var p = nearest(e);
  if (p) {{ show(p); }} else {{ hide(); }}
}});
plot.addEventListener("mouseleave", hide);
plot.addEventListener("click", function (e) {{
  var p = nearest(e);
  pinned = (p && pinned !== p) ? p : null;
  if (pinned) {{ show(pinned); }} else {{ hide(); }}
  pressed();
}});
document.addEventListener("keydown", function (e) {{
  if (e.key === "Escape") {{ pinned = null; hide(); pressed(); }}
}});

document.getElementById("q").addEventListener("input", function (e) {{ search(e.target.value); }});

var sw = document.getElementById("switch");
sw.addEventListener("click", function (e) {{
  var b = e.target.closest("button");
  if (!b) {{ return; }}
  Array.prototype.forEach.call(sw.children, function (c) {{
    c.setAttribute("aria-checked", c === b ? "true" : "false");
  }});
  place(parseInt(b.dataset.i, 10));
}});

var jumpButtons = Array.prototype.slice.call(document.querySelectorAll(".focus"));
jumpButtons.forEach(function (b) {{
  b.setAttribute("aria-pressed", "false");
  b.addEventListener("click", function () {{
    var p = POINTS.filter(function (q) {{ return q.a === b.dataset.a; }})[0];
    pinned = pinned === p ? null : p;
    if (pinned) {{ show(pinned); }} else {{ hide(); }}
    pressed();
  }});
}});

function pressed() {{
  jumpButtons.forEach(function (b) {{
    b.setAttribute("aria-pressed", pinned && pinned.a === b.dataset.a ? "true" : "false");
  }});
}}

place(0);
</script>
</body>
</html>
"""


def main():
    meta, summaries, points, xlim, ylim = build()
    html = render(meta, summaries, points, xlim, ylim)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(html)
    print(f"wrote {OUT.relative_to(PROJECT)}  ({OUT.stat().st_size:,} bytes)")
    print(f"  {meta['n']:,} of {meta['total']:,} protein groups, "
          f"{sum(1 for p in points if p['k'])} marked")
    print(f"  shared limits: x {xlim[0]:.3f}..{xlim[1]:.3f}  y {ylim[0]:.3f}..{ylim[1]:.3f}")
    for s in summaries:
        print(f"  {'+'.join(s['ref'])} vs {'+'.join(s['trt'])}: "
              f"median {s['median']:+.3f}, up {s['up']}, down {s['down']}  "
              f"({s['note']})")
    return meta, summaries, points


if __name__ == "__main__":
    main()
