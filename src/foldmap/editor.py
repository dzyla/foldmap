# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Dawid Zyla. Additional terms (AGPL-3.0 section 7(b)): see NOTICE.
"""Drag-and-drop editing of a drawn figure (the interactive page, the app). An element dragged and dropped moves
alone (layout file: `move_element`); dragged with Shift, its whole block moves (a sheet, a helix bundle, a βα row:
`move`); dropped on another element, the two exchange places, or their blocks do if they are in different
blocks (`swap`). foldmap applies these edits when it draws
the figure again (layout._adjust): overlaps between blocks are cleared and the loops rerouted.

The browser previews the edits (elements shifted, loops dimmed until the figure is redrawn) and keeps them as the
layout document the figure was drawn from plus the new edits, ready to download as a layout file or, in the app, to
redraw at once. edit_meta gives what the editor needs beside the figure's SVG; EDITOR_JS is the editor (pure helpers,
unit-tested under node, and attach(), the DOM part)."""

from __future__ import annotations

import json

from .layoutfile import MOVE_MAX, document
from .model import res_ref
from .render import page_map


def blocks_of(layout, ids) -> list[list[str]]:
    """The elements (of `ids`) that move together, in blocks of two or more: those of one layout item (Layout.units:
    the same item centre, one pair of numbers copied to each member), else each sheet."""
    by: dict[tuple[float, float], list[str]] = {}
    for sid, (cx, cy, _, _) in (getattr(layout, "units", None) or {}).items():
        if sid in ids:
            by.setdefault((cx, cy), []).append(sid)
    blocks = list(by.values()) if by else [[k for k in sheet if k in ids] for sheet in layout.sheets]
    return [b for b in blocks if len(b) > 1]


def edit_meta(
    fig, layout, sses, structure, look, options: dict, edits: dict | None = None, theme: str = "publication", names=()
):
    """What the editor needs beside the figure's SVG (save_svg of `fig`, already drawn): the page-to-SVG map, each
    drawn element's residue reference, the blocks that move together, the largest move a layout file takes, and the
    layout document of the figure as drawn (layoutfile.document), which the new edits join."""
    edits = edits or {}
    placed = [s for s in sses if s.id in layout.placed and not layout.placed[s.id].ghost]
    refs = {s.id: res_ref(s.chain, s.first, s.last) for s in placed}
    doc = document(
        structure,
        theme,
        look,
        options,
        {k: edits.get(k) or ({} if k == "rename" else []) for k in ("rename", "swap", "move", "move_element")},
        layout,
        sses,
        names or options.get("names") or (),
        lenient=True,  # the figure as drawn: a label it renamed is kept as written, read back as before
    )
    doc = json.loads(json.dumps(doc, default=str))  # paths and tuples as the page's JSON carries them
    return {"map": page_map(fig), "refs": refs, "units": blocks_of(layout, refs), "moveMax": MOVE_MAX, "doc": doc}


EDITOR_JS = r"""
globalThis.FoldmapEdit = (function () {
  const ID = /^(strand|helix|helix-back|eta|label|ghost|ghostlabel|resnum):(.+?)(:[NC])?$/;
  const r3 = v => Math.round(v * 1000) / 1000;
  const copy = o => JSON.parse(JSON.stringify(o));
  const KINDS = { move: 'move', element: 'move_element' };  // the editor's maps -> the layout file's edits

  // ---- pure helpers (node-tested)
  function unitOf(meta, id) {  // the elements that move with `id` as a block: its sheet, bundle or row, else itself
    for (const u of meta.units) if (u.includes(id)) return u.slice();
    return [id];
  }
  function base(meta, kind) { return (meta.doc.edits && meta.doc.edits[KINDS[kind]]) || {}; }
  function start(meta) {  // the editor's state: the figure's own moves (already drawn), no new swaps
    return { move: copy(base(meta, 'move')), element: copy(base(meta, 'element')), swap: [] };
  }
  function moveKey(meta, edits, unit) {  // the reference a block's move is kept under: one moving, else its first
    for (const id of unit) { const r = meta.refs[id]; if (r && edits.move[r]) return r; }
    return meta.refs[unit[0]];
  }
  function add(meta, map, k, dx, dy) {  // dx, dy in page units, added to the move kept under k
    const old = map[k] || [0, 0], lim = meta.moveMax, clamp = v => Math.max(-lim, Math.min(lim, v));
    const v = [r3(clamp(old[0] + dx)), r3(clamp(old[1] + dy))];
    if (v[0] === 0 && v[1] === 0) delete map[k]; else map[k] = v;
  }
  function addMove(meta, edits, unit, dx, dy) {  // the block moves
    const out = copy(edits);
    add(meta, out.move, moveKey(meta, out, unit), dx, dy);
    return out;
  }
  function addElementMove(meta, edits, id, dx, dy) {  // the element alone moves
    const out = copy(edits);
    add(meta, out.element, meta.refs[id], dx, dy);
    return out;
  }
  function addSwap(meta, edits, a, b) {
    const out = copy(edits);
    out.swap.push([meta.refs[a], meta.refs[b]]);
    return out;
  }
  function toPage(map, dxs, dys) { return [dxs / map[0], dys / map[2]]; }  // SVG units -> page units
  function documentWith(meta, edits) {  // the layout document to save: the figure's, with the edits made here
    const d = copy(meta.doc);
    d.edits = d.edits || {};
    d.edits.rename = d.edits.rename || {};
    d.edits.swap = (d.edits.swap || []).concat(edits.swap);
    d.edits.move = copy(edits.move);
    if (Object.keys(edits.element).length) d.edits.move_element = copy(edits.element);
    else delete d.edits.move_element;
    return d;
  }
  function count(meta, edits) {  // edits made here: moves that differ from the figure's own, and swaps
    let n = edits.swap.length;
    for (const kind of ['move', 'element']) {
      const was = base(meta, kind), now = edits[kind];
      new Set(Object.keys(was).concat(Object.keys(now))).forEach(k => {
        const a = was[k] || [0, 0], b = now[k] || [0, 0];
        if (a[0] !== b[0] || a[1] !== b[1]) n++;
      });
    }
    return n;
  }
  function shift(meta, edits, kind, ref) {  // a move's preview offset (page units): the new part of it
    const was = base(meta, kind)[ref] || [0, 0], now = edits[kind][ref] || [0, 0];
    return [now[0] - was[0], now[1] - was[1]];
  }
  function scalar(v) {
    if (v === null || v === undefined) return 'null';
    if (typeof v === 'number') { const t = String(v); return /e/i.test(t) ? v.toFixed(12).replace(/0+$/, '') : t; }
    if (typeof v === 'boolean') return String(v);
    return JSON.stringify(String(v));  // a double-quoted YAML string
  }
  const key = k => /^[A-Za-z_][A-Za-z0-9_]*$/.test(k) ? k : JSON.stringify(k);
  const atom = x => x === null || typeof x !== 'object';
  const flat = v => atom(v) || (Array.isArray(v) && v.every(atom));
  function flow(v) { return Array.isArray(v) ? '[' + v.map(scalar).join(', ') + ']' : scalar(v); }
  function yaml(v, ind) {  // a layout document as YAML (block mappings; lists of scalars in flow style)
    ind = ind || '';
    let out = '';
    for (const [k, x] of Object.entries(v)) {
      if (flat(x)) out += ind + key(k) + ': ' + flow(x) + '\n';
      else if (Array.isArray(x)) {
        out += ind + key(k) + ':\n';
        x.forEach(e => { out += ind + '  - ' + (flat(e) ? flow(e) : JSON.stringify(e)) + '\n'; });
      }
      else if (!Object.keys(x).length) out += ind + key(k) + ': {}\n';
      else out += ind + key(k) + ':\n' + yaml(x, ind + '  ');
    }
    return out;
  }

  // ---- the DOM part: drag on the figure's SVG
  // opts: active() -> bool, toSvg(ev) -> {x, y} in SVG user units, changed(edits) after each edit
  function attach(svg, meta, opts) {
    const parts = {};
    svg.querySelectorAll('[id]').forEach(node => {
      const m = node.id.match(ID);
      if (m && meta.refs[m[2]]) (parts[m[2]] = parts[m[2]] || []).push(node);
    });
    Object.values(parts).flat().forEach(n => { n.dataset.fmTransform = n.getAttribute('transform') || ''; });
    const idOf = refId => Object.keys(meta.refs).find(k => meta.refs[k] === refId);
    let edits = start(meta), history = [], drag = null, swallow = false;
    function elementAt(node) {
      for (let n = node; n && n !== svg; n = n.parentNode) {
        const m = n.id && n.id.match(ID);
        if (m && meta.refs[m[2]]) return m[2];
      }
      return null;
    }
    function place(nodes, dxs, dys) {
      nodes.forEach(n => {
        const t = (dxs || dys ? 'translate(' + dxs + ' ' + dys + ') ' : '') + n.dataset.fmTransform;
        if (t.trim()) n.setAttribute('transform', t.trim()); else n.removeAttribute('transform');
      });
    }
    const centre = {};  // each element's centre as drawn (getBBox leaves its own transform out), SVG units
    Object.entries(parts).forEach(([k, ns]) => {
      const bs = ns.map(n => n.getBBox()).filter(b => b.width || b.height);
      if (!bs.length) return;
      const x0 = Math.min(...bs.map(b => b.x)), x1 = Math.max(...bs.map(b => b.x + b.width));
      const y0 = Math.min(...bs.map(b => b.y)), y1 = Math.max(...bs.map(b => b.y + b.height));
      centre[k] = [(x0 + x1) / 2, (y0 + y1) / 2];
    });
    function preview() {  // in the order foldmap applies them (layout._adjust): swaps, block moves, element moves
      const at = {}, by = (k, dx, dy) => { if (at[k]) { at[k][0] += dx * meta.map[0]; at[k][1] += dy * meta.map[2]; } };
      Object.keys(parts).forEach(k => { at[k] = (centre[k] || [0, 0]).slice(); });
      edits.swap.forEach(([ra, rb]) => {  // as layout._adjust: two of one block exchange places, else the blocks do
        const a = idOf(ra), b = idOf(rb);
        if (!(a && b && at[a] && at[b])) return;
        const ua = unitOf(meta, a), ub = unitOf(meta, b);
        if (ua.includes(b)) { [at[a], at[b]] = [at[b], at[a]]; return; }
        const mid = u => { const ps = u.filter(k => at[k]).map(k => at[k]);
          return [0, 1].map(i => (Math.min(...ps.map(p => p[i])) + Math.max(...ps.map(p => p[i]))) / 2); };
        const ma = mid(ua), mb = mid(ub);
        ua.forEach(k => { if (at[k]) { at[k][0] += mb[0] - ma[0]; at[k][1] += mb[1] - ma[1]; } });
        ub.forEach(k => { if (at[k]) { at[k][0] += ma[0] - mb[0]; at[k][1] += ma[1] - mb[1]; } });
      });
      new Set(Object.keys(edits.move).concat(Object.keys(base(meta, 'move')))).forEach(ref => {
        const id = idOf(ref);
        if (id) { const [dx, dy] = shift(meta, edits, 'move', ref); unitOf(meta, id).forEach(k => by(k, dx, dy)); }
      });
      new Set(Object.keys(edits.element).concat(Object.keys(base(meta, 'element')))).forEach(ref => {
        const id = idOf(ref);
        if (id) { const [dx, dy] = shift(meta, edits, 'element', ref); by(id, dx, dy); }
      });
      Object.entries(parts).forEach(([k, ns]) => {
        const c = centre[k] || [0, 0];
        place(ns, at[k][0] - c[0], at[k][1] - c[1]);
      });
      svg.querySelectorAll('.fm-swapped').forEach(n => n.classList.remove('fm-swapped'));
      edits.swap.forEach(p => p.forEach(ref => (parts[idOf(ref)] || []).forEach(n => n.classList.add('fm-swapped'))));
    }
    function commit(next) { history.push(edits); edits = next; preview(); opts.changed(edits); }
    svg.addEventListener('pointerdown', ev => {
      if (!opts.active() || ev.button !== 0) return;
      const id = elementAt(ev.target);
      if (!id) return;
      ev.stopPropagation(); ev.preventDefault();
      const block = ev.shiftKey, unit = block ? unitOf(meta, id) : [id];
      const nodes = unit.flatMap(k => parts[k] || []);
      const from = opts.toSvg(ev), was = nodes.map(n => n.getAttribute('transform') || '');
      nodes.forEach(n => { n.style.pointerEvents = 'none'; });
      drag = { id, unit, block, nodes, from, was, dx: 0, dy: 0 };
    });
    function onMove(ev) {
      if (!drag) return;
      const p = opts.toSvg(ev);
      drag.dx = p.x - drag.from.x; drag.dy = p.y - drag.from.y;
      const t = 'translate(' + drag.dx + ' ' + drag.dy + ') ';
      drag.nodes.forEach((n, i) => n.setAttribute('transform', (t + drag.was[i]).trim()));
    }
    function onUp(ev) {
      if (!drag) return;
      const d = drag; drag = null;
      const root = svg.getRootNode(), scope = root.elementFromPoint ? root : document;  // a shadow root has its own
      // read while the dragged nodes still ignore the pointer, so the element under them is found, not they
      const over = elementAt(scope.elementFromPoint(ev.clientX, ev.clientY));
      d.nodes.forEach(n => { n.style.pointerEvents = ''; });
      swallow = Math.abs(d.dx) + Math.abs(d.dy) > 2;
      const [px, py] = toPage(meta.map, d.dx, d.dy);
      if (over && !d.block && over !== d.id) commit(addSwap(meta, edits, d.id, over));  // one element on another
      else if (swallow && d.block) commit(addMove(meta, edits, d.unit, px, py));
      else if (swallow) commit(addElementMove(meta, edits, d.id, px, py));
      else preview();
    }
    window.addEventListener('pointermove', onMove);
    window.addEventListener('pointerup', onUp);
    svg.addEventListener('click', ev => { if (swallow) { ev.stopImmediatePropagation(); swallow = false; } }, true);
    return {
      edits: () => edits,
      document: () => documentWith(meta, edits),
      count: () => count(meta, edits),
      undo() { if (history.length) { edits = history.pop(); preview(); opts.changed(edits); } },
      reset() { if (count(meta, edits)) { history.push(edits); edits = start(meta); preview(); opts.changed(edits); } },
      destroy() { window.removeEventListener('pointermove', onMove); window.removeEventListener('pointerup', onUp); },
    };
  }
  return { unitOf, start, addMove, addElementMove, addSwap, toPage, documentWith, count, shift, yaml, attach };
})();
"""
