"""Drag-and-drop editing (editor): the page's editor data, the page-to-SVG map, the editor's pure helpers (under
node) and the layout file they write, read back by foldmap; the app's writing of the edits (app_edits.apply_drag)."""

import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
import yaml

from foldmap import layoutfile
from foldmap.app_edits import apply_drag
from foldmap.editor import EDITOR_JS
from foldmap.interactive import build_page

DATA = Path(__file__).parent / "data"
node = shutil.which("node")


def _data(page: str) -> dict:
    blob = re.search(r'<script type="application/json" id="topo-data">(.*?)</script>', page, re.S).group(1)
    return json.loads(blob)


@pytest.fixture(scope="module")
def page():
    return build_page(DATA / "1UBQ.cif")


def test_page_carries_the_editor(page):
    meta = _data(page)["edit"]
    assert 'id="edit"' in page and 'id="topo-editor"' in page and 'id="topo-edit"' in page
    ids = {m for m in re.findall(r'id="(?:strand|helix|eta):([^"]+)"', page)}
    assert set(meta["refs"]) <= ids and len(meta["refs"]) >= 7  # 1UBQ: five strands, a helix, 3-10 helices
    assert all(re.fullmatch(r"res:A:-?\d+-?\d+", r) for r in meta["refs"].values())
    assert any(len(u) == 5 for u in meta["units"])  # the five-stranded sheet moves as one
    assert meta["doc"]["foldmap"] == layoutfile.VERSION and meta["doc"]["structure"] == "1UBQ.cif"
    assert layoutfile.edits_of(meta["doc"]) == {"rename": {}, "swap": [], "move": [], "move_element": []}


def test_page_map_puts_each_element_on_its_ink(page):
    """Each element's centre in page units, mapped to SVG units, lies inside the bounding box of the element's
    drawn path."""
    from foldmap.cli import make_layout

    meta = _data(page)["edit"]
    sx, x0, sy, y0 = meta["map"]
    assert sx > 0 > sy
    layout, sses, _ = make_layout(DATA / "1UBQ.cif", "projected")
    checked = 0
    for sid, p in layout.placed.items():
        if sid not in meta["refs"] or p.ghost:
            continue
        group = re.search(rf'<g id="(?:strand|helix|eta):{re.escape(sid)}">\s*<path d="([^"]*)"', page)
        if group is None:
            continue
        xy = np.array([float(v) for v in re.findall(r"-?\d+(?:\.\d+)?", group.group(1))]).reshape(-1, 2)
        x, y = x0 + sx * p.cx, y0 + sy * p.cy
        assert xy[:, 0].min() - 1 <= x <= xy[:, 0].max() + 1, sid
        assert xy[:, 1].min() - 1 <= y <= xy[:, 1].max() + 1, sid
        checked += 1
    assert checked >= 5


@pytest.mark.skipif(node is None, reason="node not installed")
def test_editor_helpers_in_node(page, tmp_path):
    meta = _data(page)["edit"]
    sheet = next(u for u in meta["units"] if len(u) == 5)
    helix = next(k for k in meta["refs"] if not any(k in u for u in meta["units"]))
    (tmp_path / "meta.json").write_text(json.dumps(meta))
    probe = tmp_path / "probe.js"
    probe.write_text(
        EDITOR_JS
        + f"""
const E = globalThis.FoldmapEdit, meta = JSON.parse(require('fs').readFileSync(process.argv[2], 'utf8'));
const sheet = {json.dumps(sheet)}, helix = {json.dumps(helix)};
let e = E.start(meta);
const out = {{ start: E.count(meta, e) }};
out.unit = E.unitOf(meta, sheet[2]);
e = E.addMove(meta, e, E.unitOf(meta, sheet[2]), 1.25, -0.5);
e = E.addMove(meta, e, E.unitOf(meta, sheet[0]), 0.25, 0.5);  // the same sheet: one move, added up
out.sheetMove = e.move;
e = E.addMove(meta, e, [helix], 500, 0);  // past MOVE_MAX: held there
out.helixMove = e.move[meta.refs[helix]];
const back = E.addMove(meta, e, [helix], -meta.moveMax, 0);  // back to zero: the move is gone
out.helixGone = !(meta.refs[helix] in back.move);
e = E.addElementMove(meta, e, sheet[1], 0, 1.5);  // one strand alone
e = E.addElementMove(meta, e, sheet[1], 0, 0.5);
out.elementMove = e.element;
e = E.addSwap(meta, e, sheet[0], helix);
out.count = E.count(meta, e);
out.page = E.toPage(meta.map, meta.map[0] * 2, meta.map[2] * 3);
out.yaml = E.yaml(E.documentWith(meta, e));
console.log(JSON.stringify(out));
"""
    )
    run = subprocess.run([node, str(probe), str(tmp_path / "meta.json")], capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    out = json.loads(run.stdout)
    refs = meta["refs"]
    assert out["start"] == 0 and sorted(out["unit"]) == sorted(sheet)
    assert len(out["sheetMove"]) == 1 and list(out["sheetMove"].values())[0] == [1.5, 0]
    assert out["helixMove"] == [meta["moveMax"], 0] and out["helixGone"]
    assert out["elementMove"] == {refs[sheet[1]]: [0, 2]}
    assert out["count"] == 4 and out["page"] == pytest.approx([2, 3])
    doc = yaml.safe_load(out["yaml"])  # the layout file foldmap reads back
    edits = layoutfile.edits_of(doc)
    assert edits["swap"] == [(refs[sheet[0]], refs[helix])]
    assert dict(edits["move"])[list(out["sheetMove"])[0]] == (1.5, 0.0)
    assert edits["move_element"] == [(refs[sheet[1]], (0.0, 2.0))]
    assert doc["theme"] == "publication" and doc["layout"]["mode"] == "projected"
    path = tmp_path / "1UBQ.layout.yaml"
    path.write_text(out["yaml"])
    assert layoutfile.load(path)["edits"]["swap"] == [[refs[sheet[0]], refs[helix]]]


def test_apply_drag_writes_move_and_swap():
    ss = {"move": "α1=1,0", "swap": "A,B", "move__ver": 2}
    assert apply_drag(ss, {"move": {"res:A:23-34": [1.5, -0.25]}, "swap": [["res:A:2-7", "res:A:12-16"]]})
    assert ss["move"] == "res:A:23-34=1.5,-0.25"  # the editor's moves stand for every move, the figure's own too
    assert ss["swap"] == "A,B; res:A:2-7,res:A:12-16"
    assert ss["move__ver"] == 3 and ss["swap__ver"] == 1 and ss["last_changed"] == "move"
    assert not apply_drag(ss, {"move": {"res:A:23-34": [1.5, -0.25]}, "swap": []})  # nothing new
    assert not apply_drag(ss, None) and not apply_drag(ss, {"move": [1, 2]})
    assert apply_drag(ss, {"move": {}, "swap": []}) and ss["move"] == ""  # every move undone
    assert apply_drag(ss, {"move": {}, "move_element": {"res:A:2-7": [0, 1]}, "swap": []})
    assert ss["move_element"] == "res:A:2-7=0,1" and ss["move"] == ""


def _centres(**edits):
    from foldmap.cli import make_layout

    layout, _, _ = make_layout(DATA / "1UBQ.cif", "projected", **edits)
    return {p.label: np.array([p.cx, p.cy]) for p in layout.placed.values()}


def test_move_element_moves_one_strand_and_move_its_sheet():
    """move_element: strand A alone, within its sheet; move: strand A's whole sheet, its strands as they stood."""
    plain = _centres()
    alone = _centres(move_element=[("A", (0.0, 2.0))])
    block = _centres(move=[("A", (0.0, 2.0))])
    for other in "BCDE":
        assert (alone["A"] - alone[other])[1] - (plain["A"] - plain[other])[1] == pytest.approx(2.0, abs=0.05)
        assert block["A"] - block[other] == pytest.approx(plain["A"] - plain[other], abs=1e-6)


def test_move_element_in_the_layout_file_and_on_the_command_line(tmp_path):
    from foldmap.cli import adjustments, build_parser

    doc = {"foldmap": 1, "edits": {"move_element": {"res:A:2-7": [0, 1.5]}}}
    assert layoutfile.edits_of(doc)["move_element"] == [("res:A:2-7", (0.0, 1.5))]
    assert layoutfile.edits_of({"edits": {"move": {}}})["move_element"] == []
    with pytest.raises(ValueError, match="move_element"):
        layoutfile.edits_of({"edits": {"move_element": {"res:A:2-7": [1]}}})
    path = tmp_path / "x.yaml"
    path.write_text(yaml.safe_dump(doc))
    assert layoutfile.load(path)["edits"]["move_element"] == {"res:A:2-7": [0, 1.5]}
    args = build_parser().parse_args(["plot", "x.cif", "-o", "x.svg", "--move-element", "A=0,1.5", "--move", "α1=1,0"])
    got = adjustments(args)
    assert got["move_element"] == [("A", (0.0, 1.5))] and got["move"] == [("α1", (1.0, 0.0))]


def test_editor_document_keeps_a_renamed_label_as_written():
    """The figure as drawn has α1 renamed Gd: the editor's document keeps the rename's reference as written (read
    back against the layout without its edits, where it resolves) instead of failing; the move of Gd resolves."""
    from foldmap.cli import make_layout
    from foldmap.editor import edit_meta
    from foldmap.render import draw, save_svg
    from foldmap.route import route_loops
    from foldmap.style import Style

    layout, sses, bb = make_layout(DATA / "1UBQ.cif", "projected", rename={"α1": "Gd"}, move=[("Gd", (1.0, 0.0))])
    fig = draw(layout, route_loops(layout, sses, bb), sses)
    save_svg(fig)
    meta = edit_meta(
        fig,
        layout,
        sses,
        "1UBQ.cif",
        Style(),
        {"mode": "projected"},
        {"rename": {"α1": "Gd"}, "move": [("Gd", (1.0, 0.0))]},
    )
    assert meta["doc"]["edits"]["rename"] == {"α1": "Gd"} and meta["doc"]["edits"]["move"] == {
        "res:A:23-34": [1.0, 0.0]
    }
    with pytest.raises(ValueError):
        layoutfile.canonical(layout, sses, "α1")


@pytest.mark.parametrize("dx", [-0.6, 0.6])
def test_move_element_onto_a_neighbour_in_its_sheet_is_taken_off_it(dx):
    """A strand moved part of the way onto the next strand of its sheet does not stay on it: _separate clears
    blocks of each other, _clear_member the members of one block."""
    from foldmap import figcheck
    from foldmap.cli import make_layout

    for name in "ABCDE":
        layout, _, _ = make_layout(DATA / "1UBQ.cif", "projected", move_element=[(name, (dx, 0.0))])
        assert not figcheck.element_overlaps(layout), name


def test_editor_document_adds_up_moves_of_one_element():
    """Two moves of one element are drawn one after the other (layout._adjust adds them); the layout file keeps
    their sum, so it redraws the same figure."""
    from foldmap.cli import make_layout
    from foldmap.editor import edit_meta
    from foldmap.render import draw, save_svg
    from foldmap.route import route_loops
    from foldmap.style import Style

    moves = [("α1", (1.0, 0.0)), ("α1", (0.0, 2.0))]
    layout, sses, bb = make_layout(DATA / "1UBQ.cif", "projected", move=moves)
    fig = draw(layout, route_loops(layout, sses, bb), sses)
    save_svg(fig)
    meta = edit_meta(fig, layout, sses, "1UBQ.cif", Style(), {"mode": "projected"}, {"move": moves})
    assert meta["doc"]["edits"]["move"] == {"res:A:23-34": [1.0, 2.0]}
