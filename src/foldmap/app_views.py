# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Dawid Zyla. Additional terms (AGPL-3.0 section 7(b)): see NOTICE.
"""The app's workspace views (Figure, Sequence, 3D) and its Download popover: what one run of the workspace draws
and offers, given the Workspace that app.main builds. The figure card and the message helper (said) live here too.

Streamlit comes in through Workspace.st (app.main imports it); app is imported inside the functions that need it."""

from __future__ import annotations

import functools
import html
import json
import logging
import re
from collections.abc import Callable, MutableMapping
from dataclasses import dataclass
from functools import partial
from typing import Any, NamedTuple

from foldmap import app_edits, app_jobs
from foldmap.app_controls import capped
from foldmap.app_edits import shown

_LOG = logging.getLogger("foldmap.app")  # the app's logger: one name for every app message on the server


def figure_card(svg: str, background: str, name: str, kind: str = "Topology diagram", natural: bool = False) -> str:
    """The figure as HTML for the canvas: a card on the figure's own background, the SVG named for screen readers
    ("{kind} of {name}"). A figure more than three times as wide as tall keeps its height and scrolls inside the
    card; natural: the figure keeps its own size (the sequence figure, so its letters stay readable) and scrolls
    inside the card when wider."""
    root = re.search(r"<svg\b[^>]*>", svg)
    tag = root.group() if root else ""
    attrs = {  # CSS px; matplotlib writes pt (4/3 px)
        k: float(v) * (4 / 3 if unit == "pt" else 1)
        for k, v, unit in re.findall(r'\s(width|height)="([\d.]+)(pt|px)?"', tag)
    }
    extra = f' role="img" aria-label="{html.escape(kind, quote=True)} of {html.escape(name, quote=True)}"'
    if natural and attrs.get("height") and attrs.get("width"):
        extra += f' style="width:{attrs["width"]:.0f}px;max-width:none;height:{attrs["height"]:.0f}px;max-height:none"'
    elif attrs.get("height") and attrs.get("width", 0) / attrs["height"] > 3:
        extra += f' style="width:auto;max-width:none;height:min(60vh,{attrs["height"]:.0f}px)"'
    if root:
        svg = svg[: root.start()] + "<svg" + extra + tag[4:] + svg[root.end() :]
    return f'<div class="fm-card" style="background:{html.escape(background, quote=True)}">{svg}</div>'


def said(message: str, **kw) -> str:
    """shown(message, **kw), but a bug message's closing request to report it keeps its link (outside the escaped,
    shortened text, so a long exception text never cuts it away)."""
    from foldmap.app_jobs import REPORT, REPORT_SENTENCE

    if not message.endswith(REPORT_SENTENCE):
        return shown(message, **kw)
    link = REPORT.removeprefix("https://")
    return shown(message[: -len(REPORT_SENTENCE)], **kw) + f" Please report it at [{link}]({REPORT})."


# ---------------------------------------------------------------------------------------------- views
@dataclass
class Workspace:
    """What the views of one workspace run share: Streamlit, the session, the structure, the settings JSON (the
    cache key), the job limits, the app's caches (render, sequence_svg, page, contacts) and where the spinner
    shows."""

    st: Any
    ss: MutableMapping
    path: str
    name: str
    blob: str
    lim: app_jobs.Limits
    render: Callable[[str, str], dict]
    sequence_svg: Callable[[str, str, str], bytes]
    page: Callable[[str, str], str]
    contacts: Callable[[str, str, str], dict | None]  # (path, app_jobs.contacts_key, blob)
    status: Any


def problem(ws: Workspace, err: Exception, settings: dict | None = None) -> str:
    """The callout for a failed job (app_jobs.explain), naming the control to check; a limit's message names its
    own. `settings`: the figure's, whose reference (Draw like…) makes a limit's message name the command line that
    draws it (app.like_command) and both structures."""
    from foldmap.app import like_command, like_of, local_files

    like = like_of(settings or {})
    name = ws.name
    if like is not None:
        name = f"{ws.name} with {like.get('id') or like.get('name')}"
    command = like_command(settings or {}, ws.name)
    message, control = app_jobs.explain(err, name, ws.lim, ws.ss.get("last_changed"), command)
    for key in ("names_uploaded", "like_uploaded"):  # an uploaded names file's or reference's errors name it as
        kept, as_uploaded = ws.ss.get(key) or ("", "")  # uploaded, not by the copy kept on the server
        if kept:
            message = message.replace(kept, as_uploaded)
    hint = f" Check {control}." if control and not isinstance(err, app_jobs.JobLimit) else ""
    if hint and not message.rstrip().endswith((".", "!", "?")):  # the hint is a sentence of its own
        message = message.rstrip() + "."
    return said(message, path=ws.path, name=ws.name, paths=not local_files()) + hint


def guarded(ws: Workspace, job: str, blob: str, make: Callable, view_json: str = ""):
    """make() for a job ('figure', 'sequence', 'page' or 'contacts'), unless the same request went over a limit
    before: then that JobLimit at once. A JobLimit is remembered for this job (and sequence view) only; a bug is
    logged."""
    settings = json.loads(blob)
    failed = app_jobs.known_failure(ws.path, settings, job, view_json)
    if failed is not None:
        raise failed
    try:
        return make()
    except app_jobs.JobLimit as err:
        app_jobs.remember_failure(ws.path, settings, err, job, view_json)
        raise
    except (ValueError, OSError, RuntimeError):
        raise
    except Exception:  # a pipeline bug: a message for the visitor, the traceback for the server
        _LOG.exception("drawing %s failed", ws.name)
        raise


def figure_view(ws: Workspace) -> None:
    """The figure in its card; on a failure the error above the last good figure (`figure_failed` names the
    settings that failed, for the Download popover)."""
    from foldmap.app import local_files

    st, ss = ws.st, ws.ss
    target = ws.blob if ss["auto_redraw"] else ss.get("drawn_blob", ws.blob)
    result = None
    try:
        with ws.status, st.spinner("Drawing…"):
            result = guarded(ws, "figure", target, lambda: ws.render(ws.path, target))
    except Exception as err:  # the canvas keeps the last good figure
        ss["figure_failed"] = target
        st.error(problem(ws, err, json.loads(target)))
    if result is not None:
        ss.pop("figure_failed", None)
        ss.update(
            drawn_blob=target,
            last_good={
                "path": ws.path,
                "blob": target,
                "svg": result["svg"],
                "edit": result.get("edit"),  # the drag editor's data (drag_editor)
                "files": tuple(sorted(result["files"].items())) or None,
                "scope": result.get("scope"),
                "png_dpi": result.get("png_dpi"),  # the download button's label
                "took_subunit": result.get("took_subunit"),  # the layout file's subunit (layout_yaml)
            },
            elements=result["elements"],
            protein_chains=result["chains"],
            na_chains=result["na_chains"],
            two_fold_assembly=result.get("two_fold_assembly", False),
            cyclic_assembly=result.get("cyclic_assembly", False),
            lent_across_cut=result.get("lent_across_cut", False),
            bent_duplex=result.get("bent_duplex", False),
        )
        ss["info"] = drawn_summary(ss, json.loads(target), result)
        slow = result["seconds"]  # the drawing itself, as at load (not the job's start-up or a cache hit)
        if slow > ws.lim.slow and ss.get("slow_noted") != ws.path:  # the toggle is created later in this run
            ss.update(auto_redraw=False, slow_noted=ws.path, slow_seconds=slow)
    good = ss.get("last_good") or {}
    if good.get("path") != ws.path:
        return
    scope_bar(ws, good.get("scope"), good["blob"])
    with st.container(key="canvas"):
        background = json.loads(good["blob"]).get("background", "#ffffff")
        card = figure_card(good["svg"], background, ws.name)
        if good.get("edit") and ss.get("drag_edit"):  # the switch is under Edit layout (app_controls)
            drag_editor(ws, good, card)
        else:
            st.markdown(card, unsafe_allow_html=True)
        made = app_edits.provenance_caption(result.get("provenance", []), heading=False) if result else ""
        if result and result.get("like_note"):  # drawn like a reference: how it matched, or why not (Draw like…)
            st.caption(shown(result["like_note"], limit=2000, paths=not local_files()))
        if made:  # how it was made: folded away, opened on demand (the author: not needed under every figure)
            from foldmap.provenance import HEADING

            with st.expander(HEADING.rstrip(":"), expanded=False):
                st.caption(made)
        if result and result.get("floor_note"):  # below the readability floor (floor.py), as the command line warns
            note = result["floor_note"]
            st.warning(shown(f"{note[0].upper()}{note[1:]}."))
        if result and result.get("splits_note"):  # inferred domain splits' confidence (domain_confidence.py)
            note = result["splits_note"]
            st.caption(shown(f"{note[0].upper()}{note[1:]}.", limit=2000))
        if result and result.get("domains_note"):  # as the command line warns
            note = result["domains_note"]
            st.warning(shown(f"{note[0].upper()}{note[1:]}. {DOMAINS_EDIT}"))
        if result and result.get("data_problems"):  # your data: rows not used, crosslinks longer than their span
            st.warning(data_problems_text(ss, result["data_problems"]))
        missing_files(ws)
        if ss.get("check_contacts") and ss.get("na_chains"):
            contacts_check(ws, good["blob"])


_DRAG_CSS = """
.fm-drag-bar {display:flex;flex-wrap:wrap;align-items:center;gap:6px;margin:0 0 6px;font-size:0.85rem}
.fm-drag-bar .fm-drag-count {margin-right:auto;opacity:.75}
.fm-drag-bar button {font:inherit;border:1px solid rgba(128,128,128,.45);background:transparent;color:inherit;
  border-radius:6px;padding:2px 10px;cursor:pointer}
.fm-drag-bar button.fm-apply {background:#1D5FA8;border-color:#1D5FA8;color:#fff}
.fm-drag-bar button:disabled {opacity:.4;cursor:default}
.fm-drag svg {display:block;width:100%;height:auto;max-height:80vh;touch-action:none;user-select:none}
.fm-drag svg [id^="strand:"], .fm-drag svg [id^="helix:"], .fm-drag svg [id^="eta:"],
.fm-drag svg [id^="label:"] {cursor:move}
.fm-drag svg.edited [id^="loop:"], .fm-drag svg.edited [id^="loop-arrow:"], .fm-drag svg.edited [id^="loopcase:"],
.fm-drag svg.edited [id^="loop-seg:"] {opacity:.3}
.fm-drag svg .fm-swapped {filter:drop-shadow(0 0 2px #1D5FA8)}
"""
_DRAG_JS = """
export default function (component) {
  const { data, parentElement, setTriggerValue } = component;
  if (!data || !data.meta) return;
  let host = parentElement.querySelector('.fm-drag');
  if (!host) { host = document.createElement('div'); host.className = 'fm-drag'; parentElement.appendChild(host); }
  if (host.fmSig === data.sig) return;  // the same figure: the edits in progress stay
  if (host.fmEditor) host.fmEditor.destroy();
  host.fmSig = data.sig;
  host.innerHTML = '<div class="fm-drag-bar"><span class="fm-drag-count"></span><button class="fm-undo">Undo</button>'
    + '<button class="fm-reset">Reset</button><button class="fm-apply">Apply and redraw</button></div>' + data.card;
  const svg = host.querySelector('svg'), q = s => host.querySelector(s);
  const ed = FoldmapEdit.attach(svg, data.meta, {
    active: () => true,
    toSvg(ev) {
      const pt = svg.createSVGPoint(); pt.x = ev.clientX; pt.y = ev.clientY;
      return pt.matrixTransform(svg.getScreenCTM().inverse());
    },
    changed: show,
  });
  host.fmEditor = ed;
  function show() {
    const n = ed.count();
    const idle = 'Drag an element to move it alone (Shift: its whole block), or drop it on another to swap the two.';
    q('.fm-drag-count').textContent = n ? n + (n === 1 ? ' edit' : ' edits') + ' not yet applied' : idle;
    q('.fm-undo').disabled = !n; q('.fm-reset').disabled = !n; q('.fm-apply').disabled = !n;
    svg.classList.toggle('edited', n > 0);
  }
  q('.fm-undo').onclick = () => ed.undo();
  q('.fm-reset').onclick = () => ed.reset();
  q('.fm-apply').onclick = () => {
    const e = ed.edits();
    setTriggerValue('edits', { move: e.move, move_element: e.element, swap: e.swap });
  };
  show();
}
"""


@functools.cache
def _drag_component():
    """The drag editor (editor.EDITOR_JS) as a Streamlit component: the figure, its edits sent back on Apply."""
    import streamlit as st

    from foldmap.editor import EDITOR_JS

    return st.components.v2.component("foldmap_drag", css=_DRAG_CSS, js=EDITOR_JS + _DRAG_JS, isolate_styles=False)


def drag_editor(ws: Workspace, good: dict, card: str) -> None:
    """The figure with drag-and-drop editing (editor): Apply writes the moves and swaps to the Move and Swap
    settings (app_edits.apply_drag) and redraws, automatic redrawing on or off."""
    from foldmap.app import current_blob

    ss = ws.ss

    def applied() -> None:
        edits = (ss.get("drag_editor") or {}).get("edits")
        if app_edits.apply_drag(ss, edits):
            ss["drawn_blob"] = current_blob(ss)

    _drag_component()(
        data={"meta": good["edit"], "card": card, "sig": good["blob"]}, key="drag_editor", on_edits_change=applied
    )


DOMAINS_EDIT = "Edit Domains to remove them; an edit there checks every range."  # the layout file's domains are
# read leniently only while unchanged (app.layout_options)


def data_problems_text(ss, problems: list[str]) -> str:
    """What the figure's notes say of the researcher's tables (Layout.data_problems), one line each (at most
    userdata.SAID_ROWS, then how many more), each table named as uploaded, never by its kept path."""
    from foldmap.app import local_files
    from foldmap.userdata import SAID_ROWS

    names = uploads_of(ss)

    def own(text: str) -> str:
        for kept, name in names.items():
            text = text.replace(kept, name)
        return shown(text, paths=not local_files())

    lines = [own(t) for t in problems[:SAID_ROWS]]
    if len(problems) > SAID_ROWS:
        lines.append(f"… and {len(problems) - SAID_ROWS} more")
    return "Your data:  \n" + "  \n".join(lines)


def missing_files(ws: Workspace) -> None:
    """Under the figure: a layout file's names files that are not on this machine (hosted: never read), to upload, and
    a reference (Draw like…) that a layout file or a share link named but could not be used."""
    from foldmap.app import local_files

    for p in ws.ss.get("names_missing") or []:
        name = shown(p, paths=not local_files())
        ws.st.warning(f"The layout file's names file {name} is not on this machine; upload it under Edit layout.")
    for what in ws.ss.get("like_missing") or []:  # a layout file's reference (Draw like…)
        ws.st.warning(shown(f"The layout file's {what}.", paths=not local_files()))
    if ws.ss.get("like_link_error"):  # a share link's reference that could not be used (app.like_from_link)
        ws.st.warning(shown(ws.ss["like_link_error"], paths=not local_files()))


# ---------------------------------------------------------------------------------------------- scope bar
def scope_text(scope: dict, offer: bool = True) -> str:
    """The bar's line: what an automatic choice drew, how many of the chains (when not all of them), then what of
    the nucleic acid (scope.scope_what; only with an `offer` to draw all of it); then what no setting draws, in the
    command line's words (scope.not_drawn: chains with nothing to draw, metal ions held by the nucleic acid alone,
    G-tetrads; final review C-I2). '' when there is nothing to say."""
    from foldmap.scope import not_drawn, scope_what

    what = scope_what(scope, " — {drawn} of {total} chains") if offer else ""
    unsaid = not_drawn(scope, how="app")
    return " ".join([*([f"Drawn: {what}."] if what else []), *([f"Not drawn: {'; '.join(unsaid)}."] if unsaid else [])])


def scope_flags(scope: dict) -> str:
    """The command-line flags that draw every chain."""
    return " ".join(f"--{k} {v}" for k, v in scope["all_options"].items())


def too_large_text(scope: dict, name: str) -> str:
    return (
        f"All {scope['file_chains']} chains: too large for this app — draw with foldmap plot {name} "
        f"{scope_flags(scope)}"
    )


def too_large(ws: Workspace, scope: dict, blob: str) -> bool:
    """Would drawing every chain go over this app's residue cap, or did it go over a limit before?"""
    if ws.lim.max_residues and scope.get("residues", 0) > ws.lim.max_residues:
        return True
    every = {**json.loads(blob), **scope["all_options"]}
    return app_jobs.known_failure(ws.path, every) is not None


def show_all_chains(ss: MutableMapping, options: dict) -> None:
    """The bar's "Show all chains": the settings that draw every chain, drawn at once (auto-redraw off too)."""
    from foldmap.app import current_blob

    for key, value in options.items():
        if key == "set":  # a style key, as --set takes it: key=value
            key, value = value.split("=", 1)
        ss[key] = value
        ss["last_changed"] = key  # a failure names the control that changed
    if not ss.get("auto_redraw", True):
        ss["drawn_blob"] = current_blob(ss)


def keep_scope(ss: MutableMapping) -> None:
    """The bar's "Keep this": no bar for this structure again (app.reset_structure forgets it)."""
    ss["scope_kept"] = True


def scope_bar(ws: Workspace, scope: dict | None, blob: str) -> None:
    """Above the figure, when an automatic choice drew part of the file (scope.drawn_scope): what was drawn, a
    button that draws every chain (or why this app cannot) and one that keeps the figure as it is; and what no
    setting draws, said even when there is nothing to offer or the visitor kept the figure (final review C-I2: the
    command line and MCP say it)."""
    st, ss = ws.st, ws.ss
    if not scope:
        return
    offer = bool(scope.get("all_options")) and not ss.get("scope_kept")  # chains asked for: nothing to offer
    text = scope_text(scope, offer)
    if not text:
        return
    with st.container(key="scope_bar", horizontal=True, vertical_alignment="center", gap="small"):
        st.markdown(shown(text), width="stretch")
        if not offer:
            return
        if too_large(ws, scope, blob):
            st.caption(shown(too_large_text(scope, ws.name)), width="stretch")
        else:
            st.button("Show all chains", key="scope_all", on_click=show_all_chains, args=(ss, scope["all_options"]))
        st.button("Keep this", key="scope_keep", type="tertiary", on_click=keep_scope, args=(ss,))


def drawn_summary(ss: MutableMapping, settings: dict, result: dict) -> str:
    """The top bar's line for the figure drawn, counting protein and nucleic-acid chains as the scope bar does. A
    figure of every chain counts the chains of its assembly (`chains_total`); one of some chains says "2 of
    6 chains" when that count is of the same assembly; one that an automatic choice drew part of
    (scope.drawn_scope) says how many chains of the file it drew."""
    assembly = settings.get("assembly") or "auto"
    if not settings.get("chains"):
        ss["chains_total"] = {"assembly": assembly, "count": result["chain_count"]}
        scope = result.get("scope") or {}
        if scope.get("reason") and scope["drawn_chains"] < scope["file_chains"]:
            return app_jobs.scoped_summary(result["summary"], scope["drawn_chains"], scope["file_chains"])
        return result["summary"]
    total = ss.get("chains_total") or {}
    if total.get("assembly") != assembly:  # not counted in this assembly yet
        return result["summary"]
    return app_jobs.restricted_summary(result["summary"], total["count"])


def contacts_check(ws: Workspace, blob: str) -> None:
    """The figure drawn (`blob`) checked against the coordinates, as captions under the card (only on request: a
    second pass over the structure)."""
    from foldmap.app import local_files
    from foldmap.app_controls import contact_lines

    st = ws.st
    try:
        with ws.status, st.spinner("Checking contacts…"):
            key = app_jobs.contacts_key(json.loads(blob))  # a colour or theme change does not check again
            report = guarded(ws, "contacts", blob, lambda: ws.contacts(ws.path, key, blob))
    except Exception as err:
        message = app_jobs.explain(err, ws.name, ws.lim)[0]
        st.warning("Contacts check: " + said(message, path=ws.path, name=ws.name, paths=not local_files()))
        return
    first, *problems = contact_lines(report)
    st.caption(first)
    for line in problems:  # they name the file's residues
        st.caption(shown(line))


def sequence_options(ss: MutableMapping) -> dict:
    """The Sequence view's options: its widgets' values (their defaults before it was first shown) and the chain
    picked, else the first protein chain."""
    chains = ss.get("protein_chains") or []
    chain = ss.get("seq_chain")
    return {
        "columns": int(ss.get("seq_columns", 60)),
        "ss_colour": ss.get("seq_ss_colour") or "figure",
        "full_sequence": bool(ss.get("seq_full", False)),
        "chain": chain if chain in chains else (chains[0] if chains else None),
    }


def sequence_json(ss: MutableMapping) -> str:
    """sequence_options as JSON: the key of the sequence caches and of its failures."""
    return json.dumps(sequence_options(ss), sort_keys=True)


def sequence_view(ws: Workspace) -> None:
    """The sequence figure, its options in one row above it (a chain picker when there are several chains)."""
    st, ss = ws.st, ws.ss
    chains = ss.get("protein_chains") or []
    if ss.get("seq_chain") not in chains:  # the chain of another structure, or of other chain settings
        ss.pop("seq_chain", None)
    with st.container(horizontal=True, vertical_alignment="top", key="seq_options"):
        st.slider("Columns per row", 20, 150, 60, step=5, key="seq_columns", width=300, persist_state="session")
        st.segmented_control(
            "Element colours",
            ["figure", "black"],
            default="figure",
            required=True,
            key="seq_ss_colour",
            persist_state="session",
        )
        st.toggle("Unmodelled ends", key="seq_full", persist_state="session")
        if len(chains) > 1:
            st.selectbox("Chain", chains, key="seq_chain", format_func=capped, width=160, persist_state="session")
    view_json = sequence_json(ss)
    try:
        with ws.status, st.spinner("Drawing…"):
            svg = guarded(ws, "sequence", ws.blob, lambda: ws.sequence_svg(ws.path, ws.blob, view_json), view_json)
    except Exception as err:
        st.error(problem(ws, err))
        return
    ss["seq_drawn"] = (ws.blob, view_json)  # what the Download popover offers
    with st.container(key="canvas"):
        background = json.loads(ws.blob).get("background", "#ffffff")
        st.markdown(
            figure_card(svg.decode(), background, ws.name, kind="Sequence", natural=True), unsafe_allow_html=True
        )


PDB_ID = re.compile(r"[0-9][A-Za-z0-9]{3}")


def explorer_view(ws: Workspace) -> None:
    """The interactive page (figure beside the 3D structure), embedded unless larger than PAGE_EMBED_MAX."""
    st, ss = ws.st, ws.ss
    try:
        with ws.status, st.spinner("Building the 3D page…"):
            page = guarded(ws, "page", ws.blob, lambda: ws.page(ws.path, ws.blob))
    except Exception as err:
        st.error(problem(ws, err))
        return
    ss["page_drawn"] = ws.blob  # what the Download popover offers (from the same cache)
    size = len(page.encode("utf-8"))
    with st.container(key="explorer"):
        if size > app_jobs.PAGE_EMBED_MAX:
            share_id = ss.get("share_id") or ""
            rcsb = (
                f" or open {shown(share_id)} at https://www.rcsb.org/3d-view/{share_id}"
                if PDB_ID.fullmatch(share_id)
                else ""
            )
            st.info(
                f"The 3D page is {size / 1e6:.0f} MB, too large to show here. Download it (Download ▸ 3D page){rcsb}."
            )
        else:
            st.iframe(page, height=1100)  # foldmap's own page


# ---------------------------------------------------------------------------------------------- downloads
class Download(NamedTuple):
    """One button of the Download popover; data is called only when the button is clicked."""

    key: str
    label: str
    data: Callable[[], bytes]
    file_name: str
    mime: str


FORMATS = (
    ("svg", "SVG · editable", "image/svg+xml"),
    ("png", "PNG · 300 dpi", "image/png"),
    ("pdf", "PDF", "application/pdf"),
)


def png_label(dpi: int | None) -> str:
    """The PNG button's label: the dpi the figure's PNG is written at (300 when not known)."""
    return f"PNG · {dpi or 300} dpi"


FORMATS_NOTE = (
    "SVG: edit in Illustrator or Inkscape · PNG: slides and web · PDF: print · Layout file: re-render this figure "
    "later with `foldmap plot --layout-file` · Data: what the figure says (elements, sheets, contacts, interfaces, "
    "base pairs) as JSON or CSV tables, as `foldmap data` writes them; the zip adds a nucleic acid's dot-bracket, "
    "BPSEQ and CT"
)


UPLOADS_NOTE = (
    "# Files uploaded to the app, named here as uploaded: {files}.\n"
    "# To draw this layout again, put them beside it (or write their paths); in the app, upload them again.\n"
)


def uploads_of(ss: MutableMapping) -> dict[str, str]:
    """Kept path -> uploaded name of this structure's uploads that a layout file names (names file, alignment, data and
    crosslinks tables, the reference under Draw like…)."""
    kept = ("names_uploaded", "msa_uploaded", "data_uploaded", "crosslinks_uploaded", "like_uploaded")
    return dict(v for v in (ss.get(k) for k in kept) if v)


def layout_yaml(path, blob: str, uploads: dict[str, str] | None = None, took_subunit: bool | None = None) -> bytes:
    """The layout file of these settings (YAML). Hosted, uploads are named as uploaded (app.layout_document), and
    a comment above asks for them. `took_subunit`: the figure's (the draw job's), so the file is laid out as the
    figure is, with nothing drawn here."""
    import yaml

    from foldmap.app import layout_document, local_files, uploaded_files

    doc = layout_document(path, json.loads(blob), uploads, took_subunit)
    text = yaml.safe_dump(doc, sort_keys=False, allow_unicode=True)
    files = [] if local_files() else uploaded_files(doc)
    from foldmap.app_edits import upload_name

    note = UPLOADS_NOTE.format(files=", ".join(upload_name(f) for f in files)) if files else ""
    return (note + text).encode()


def share_url(base: str | None, share_id: str, theme: str, like: dict[str, str] | None = None) -> str:
    """The link that opens this structure in this theme: the app's address (its query string dropped) with ?id and
    ?theme, then a PDB-id reference's (app.like_link: like, like_chain, like_page) when drawn like one; each value
    URL-encoded."""
    from urllib.parse import urlencode

    query = urlencode({"id": share_id, "theme": theme, **(like or {})})
    return (base or "").split("?", 1)[0] + f"?{query}"


def figure_downloads(
    path: str,
    blob: str,
    stem: str,
    lim: app_jobs.Limits,
    eager: tuple | None = None,
    uploads: dict[str, str] | None = None,
    png_dpi: int | None = None,
    took_subunit: bool | None = None,
) -> list[Download]:
    """The figure's files (eager: the render's files as sorted (ext, bytes) items) and its layout file (uploads:
    uploads_of the session; took_subunit: the figure's, layout_yaml). png_dpi: what the figure's PNG is written at
    (render.png_dpi: 300, less on a page past 50 megapixels), which its button says."""
    out = [
        Download(
            f"dl_{ext}",
            png_label(png_dpi) if ext == "png" else label,
            partial(app_jobs.figure_file, path, blob, ext, lim, eager),
            f"{stem}.{ext}",
            mime,
        )
        for ext, label, mime in FORMATS
    ]
    out.append(
        Download(
            "dl_layout",
            "Layout file",
            partial(layout_yaml, path, blob, uploads, took_subunit),
            f"{stem}-layout.yaml",
            "application/x-yaml",
        )
    )
    return out


PAIR_DATA_NOTE = (  # the Data downloads with a Compare or Diff page on the canvas
    "{page} · JSON: the page's, as foldmap {command} --json writes it. The CSV tables, and the 3D view's page, are "
    "this structure's figure drawn like the reference."
)


def data_downloads(
    path: str, blob: str, stem: str, lim: app_jobs.Limits, uploaded: str | None = None, pair: str | None = None
) -> list[Download]:
    """The figure's data (app_jobs.data_file): the JSON `foldmap data` writes, and its CSV tables in a zip.
    `uploaded`: an uploaded structure's name as uploaded, which the data name it by (not the copy kept). `pair`
    (app.pair_kind: "compare" or "diff"): the JSON is that page's, as `foldmap compare` / `foldmap diff` --json
    write it."""
    return [
        Download(
            "dl_data_json",
            f"{pair.capitalize()} · JSON" if pair else "Data · JSON",
            partial(app_jobs.data_file, path, blob, "json", lim, uploaded),
            f"{stem}-{pair or 'data'}.json",
            "application/json",
        ),
        Download(
            "dl_data_zip",
            "Data · CSV tables (zip)",
            partial(app_jobs.data_file, path, blob, "zip", lim, uploaded),
            f"{stem}-data.zip",
            "application/zip",
        ),
    ]


def sequence_downloads(path: str, blob: str, view_json: str, stem: str, lim: app_jobs.Limits) -> list[Download]:
    """The sequence figure's files, with the Sequence view's options."""
    return [
        Download(
            f"dl_seq_{ext}",
            label,
            partial(app_jobs.sequence_file, path, blob, view_json, ext, lim),
            f"{stem}-sequence.{ext}",
            mime,
        )
        for ext, label, mime in FORMATS
    ]


def page_bytes(page: Callable[[str, str], str], path: str, blob: str) -> bytes:
    """The interactive page as a file, from `page` (the app's cache, which holds the one the 3D view showed)."""
    return page(path, blob).encode("utf-8")


def page_downloads(path: str, blob: str, stem: str, page: Callable[[str, str], str]) -> list[Download]:
    """The interactive page the 3D view built (page: the app's page cache)."""
    data = partial(page_bytes, page, path, blob)
    return [Download("dl_html", "Interactive page", data, f"{stem}-explorer.html", "text/html")]


PREVIOUS_NOTE = "These are the previous figure's files: the current settings do not draw."
LAST_DRAWN_NOTE = "These are the files of the figure as last drawn; open the Figure view to draw your changes."


def figure_offered(ss: MutableMapping, path: str, blob: str) -> tuple[str, tuple | None, str] | None:
    """The figure the Download popover offers: always the last one drawn of this structure (last_good), as
    (settings JSON, eager files, a note when it is not the figure of the current settings), else None."""
    good = ss.get("last_good") or {}
    if good.get("path") != path:
        return None
    target = blob if ss.get("auto_redraw", True) else ss.get("drawn_blob", blob)
    if ss.get("figure_failed") == target:
        note = PREVIOUS_NOTE
    else:
        note = LAST_DRAWN_NOTE if good["blob"] != target else ""
    return good["blob"], good.get("files"), note


def download_menu(ws: Workspace) -> None:
    """The Download popover's body: the files of what each view drew (each made when clicked; a view not opened yet
    offers none), what the formats are for, and the share link."""
    st, ss = ws.st, ws.ss

    def buttons(files: list[Download]) -> None:
        with st.container(horizontal=True):
            for d in files:
                st.download_button(d.label, d.data, d.file_name, d.mime, key=d.key, on_click="ignore")

    st.markdown("**Figure**")
    offered = figure_offered(ss, ws.path, ws.blob)
    if offered is None:
        st.caption("Nothing to download until the figure draws.")
    else:
        blob, eager, note = offered
        if note:
            st.caption(note)
        good = ss.get("last_good") or {}
        took = good.get("took_subunit")
        buttons(
            figure_downloads(
                ws.path, blob, ws.name, ws.lim, eager, uploads_of(ss), png_dpi=good.get("png_dpi"), took_subunit=took
            )
        )
    st.markdown("**Data**")
    if offered is None:
        st.caption("Nothing to download until the figure draws.")
    else:  # the figure's data: the figure offered above (its settings), laid out again when clicked
        from foldmap.app import pair_kind

        pair = pair_kind(json.loads(offered[0]))
        if pair:
            st.caption(PAIR_DATA_NOTE.format(page=pair.capitalize(), command=pair))
        buttons(data_downloads(ws.path, offered[0], ws.name, ws.lim, ss.get("structure_uploaded") or None, pair))
    st.markdown("**Sequence**")
    if ss.get("seq_drawn"):
        blob, view_json = ss["seq_drawn"]
        buttons(sequence_downloads(ws.path, blob, view_json, ws.name, ws.lim))
    else:
        st.caption("Open the Sequence view to make this file.")
    st.markdown("**3D**")
    if ss.get("page_drawn"):
        buttons(page_downloads(ws.path, ss["page_drawn"], ws.name, ws.page))
    else:
        st.caption("Open the 3D view to make this file.")
    st.caption(FORMATS_NOTE)
    if ss.get("share_id"):
        st.caption("Link to this figure")
        from foldmap.app import like_link

        st.code(share_url(st.context.url, ss["share_id"], ss["theme"], like_link(ss)), language=None)
