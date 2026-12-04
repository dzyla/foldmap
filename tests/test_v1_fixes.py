"""Regression tests for v1.0 core quality fixes, PDB v2 RNA support, NA contact maps, and bases/beads styles."""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from types import SimpleNamespace

import gemmi
import networkx as nx
import numpy as np
import pytest

from foldmap import app_controls, app_edits, figcheck
from foldmap.interactive import build_page
from foldmap.io import load_backbone, load_nucleic
from foldmap.layout import (
    _EM_TUNED,
    _NAME_PAD,
    HELIX_W,
    Layout,
    Placed,
    _Item,
    _text_width,
    _to_face,
    crosses_band,
    helix_label_pos,
)
from foldmap.na_ends import _trace_clear, off_unheld
from foldmap.sheets import _other_rings
from foldmap.spec import draw_spec, figure_spec
from helpers import fake_sse

DATA = Path(__file__).parent / "data"


def test_long_helix_label_clears_vertical_bar():
    """8RRX / 5LDW mechanism: 4-5 char labels (α153″, αAG3) on vertical helices sit clear of their own bar."""
    for label in ("α153″", "αAG3", "αAM2"):
        p = Placed(fake_sse("H", 1, 14), 0.0, 0.0, 5.0, math.pi / 2, HELIX_W, label)
        x, y = helix_label_pos(p, 1.0)
        hw = _text_width(label, bold=False) * _EM_TUNED / 2
        assert y == pytest.approx(0.0)
        assert abs(x) - hw >= HELIX_W / 2 + _NAME_PAD - 1e-9


def test_straddling_trace_segment_shifts_both_endpoints_clear():
    """13FZ domains mechanism: a trace segment straddling an element tip shifts both endpoints together."""
    h = Placed(fake_sse("H", 1, 12), -2.0, 1.5, 4.0, 0.0, HELIX_W, "α1")  # x in [-4, 0], y in [1, 2]
    lay = Layout({h.sse.id: h}, (-5.0, -1.0, 5.0, 4.0))
    lay.nucleic = SimpleNamespace(contacts={}, strands=[])
    trace = np.array([[-0.5, 3.2], [-0.5, 2.2], [-0.25, 0.8], [-0.25, -0.2]])
    assert not _trace_clear(lay, 0, trace)
    moved = off_unheld(lay, 0, trace)
    assert _trace_clear(lay, 0, moved)


def test_to_face_finds_narrow_feasible_window_smaller_than_past():
    """7ZDM mechanism: a bundle whose feasible shift window (0.034 units) is narrower than _PAST (0.1) still clears."""
    band = (6.367, 13.267)
    # Two helices mimicking 7ZDM's A:56-72 (inside) and m:16-34 (near mid), plus N:26-40 (at top face)
    a = Placed(fake_sse("H", 56, 72), 0.0, 9.5276, 5.52, math.pi / 2, HELIX_W, "α1")
    m = Placed(fake_sse("H", 16, 34), 2.0, 11.9090, 6.21, math.pi / 2, HELIX_W, "α2")
    n = Placed(fake_sse("H", 26, 40), 4.0, 10.8520, 4.83, math.pi / 2, HELIX_W, "α3")
    y0 = 10.0
    it = _Item([a, m, n], [(0.0, a.cy - y0), (2.0, m.cy - y0), (4.0, n.cy - y0)], 0.0, y0, (0.0, 0.0, 0.0, 0.0), 0, "A")
    level = {a.sse.id, m.sse.id, n.sse.id}
    shift = _to_face(it, level, band, y0)
    assert all(crosses_band((p.rect[1] + shift, p.rect[3] + shift), band) for p in (a, m, n))


def test_other_rings_keeps_biconnected_ring_whole():
    """8WLE mechanism: a part biconnected to the main ring is the rest of that same ring, not a separate barrel."""
    g = nx.Graph()
    # Two 6-cycles sharing 2 cross-edges (biconnected: one continuous ladder-ring)
    for u, v in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]:
        g.add_edge(u, v, weight=10)
    for u, v in [(6, 7), (7, 8), (8, 9), (9, 10), (10, 11), (11, 6)]:
        g.add_edge(u, v, weight=10)
    g.add_edge(0, 6, weight=10)
    g.add_edge(3, 9, weight=10)
    assert _other_rings(g, set(range(12)), list(range(6))) == []
    # Remove one cross-edge -> single bridge (1EYG): now two distinct barrels
    g.remove_edge(3, 9)
    assert _other_rings(g, set(range(12)), list(range(6))) == [list(range(6, 12))]


def test_pdb_v2_star_sugar_atoms_load_for_rna_only_pdb(tmp_path):
    """Older PDB v2 RNA files using C1*/O3*/O1P instead of C1'/O3'/OP1 load and pair identically."""
    st = gemmi.read_structure(str(DATA / "na" / "1EHZ.cif.gz"))
    plain = gemmi.Structure()
    plain.add_model(st[0])
    v3 = tmp_path / "rna_v3.pdb"
    v2 = tmp_path / "rna_v2.pdb"
    plain.write_pdb(str(v3))
    v2.write_text(v3.read_text().replace("'", "*").replace("OP1", "O1P").replace("OP2", "O2P"))
    bb3 = load_backbone(v3)
    na3 = load_nucleic(v3, bb3)
    bb2 = load_backbone(v2)
    na2 = load_nucleic(v2, bb2)
    assert len(bb2.labels) == 0 and len(na2.strands) == len(na3.strands) == 1
    assert len(na2.base_pairs) == len(na3.base_pairs) > 15


def test_interactive_contact_map_supports_dna_and_rna():
    """DNA/RNA-only pages show a C1'-C1' contact map; protein-DNA pages include both CA and C1'."""
    rna_page = build_page(DATA / "na" / "1EHZ.cif.gz")
    rna_data = json.loads(re.search(r'id="topo-data">(.*?)</script>', rna_page, re.S).group(1))
    assert "C1′–C1′" in rna_page
    assert len(rna_data["ca"]) == len(rna_data["residues"]) == 76
    assert all(r.get("na") == 1 for r in rna_data["residues"])
    assert any(x.get("nts") for x in rna_data["links"]["nucleics"])

    dna_page = build_page(DATA / "1LMB.cif")
    dna_data = json.loads(re.search(r'id="topo-data">(.*?)</script>', dna_page, re.S).group(1))
    assert "CA / C1′" in dna_page
    assert any(not r.get("na") for r in dna_data["residues"]) and any(r.get("na") == 1 for r in dna_data["residues"])


@pytest.mark.parametrize("na_style", ["bases", "beads"])
@pytest.mark.parametrize("fixture", ["na/1EHZ.cif.gz", "1LMB.cif", "na/1KX5.cif.gz"])
def test_bases_and_beads_styles_draw_without_text_collisions(na_style, fixture):
    """New bases (Option A) and beads (Option B) styles draw cleanly with per-chain colours and 0 collisions."""
    d = draw_spec(figure_spec(DATA / fixture, style=[f"na_style={na_style}", "na_backbone=chain"]))
    assert figcheck.text_collisions(d) == []


def test_app_focus_supports_protomer():
    """The app's Large assemblies control exposes 'one subunit' (protomer)."""
    assert app_controls.FOCUS["protomer"] == "one subunit"
    assert app_edits._focus_parts("protomer") == ("protomer", [])
    assert app_edits._focus_text("protomer", []) == "protomer"


@pytest.mark.parametrize("color_by", ["sequence", "bfactor", "plddt", "sstype", "shade"])
@pytest.mark.parametrize("na_style", ["ladder", "bases", "beads"])
def test_na_color_by_sequence_and_features_colours_nucleotides(color_by, na_style):
    """color_by (sequence, bfactor, plddt, sstype, shade) colours nucleic-acid stems, loops, and beads."""
    from matplotlib.colors import to_hex

    d = draw_spec(figure_spec(DATA / "na/1EHZ.cif.gz", style=[f"color_by={color_by}", f"na_style={na_style}"]))
    ax = d.figure.axes[0]
    if na_style == "beads":
        cols = {to_hex(p.get_facecolor()) for p in ax.patches if (p.get_gid() or "").startswith("na:bead:")}
    else:
        cols = {
            to_hex(c)
            for col in ax.collections
            if (col.get_gid() or "").startswith(("na:stem:", "na:run:"))
            for c in col.get_colors()
        }
    assert len(cols) >= 2, (color_by, na_style, cols)
    assert figcheck.text_collisions(d) == []
    if color_by == "sequence":
        assert any("5′ → 3′" in t.get_text() for t in ax.texts)


def test_parent_base_handles_modified_pyrimidine_with_sidechain_n9():
    """A C5-modified thymidine with an N9 atom on its sidechain (>1.7 Å from C1') still resolves to 'T'."""
    import gemmi

    from foldmap.nucleic import parent_base

    res = gemmi.Residue()
    res.name = "UNK"
    for name, xyz in (
        ("C1'", (0.0, 0.0, 0.0)),
        ("N1", (1.48, 0.0, 0.0)),
        ("N3", (3.5, 1.0, 0.0)),
        ("O4", (4.5, 2.0, 0.0)),
        ("C7", (4.0, -1.0, 0.0)),
        ("N9", (9.9, 0.0, 0.0)),  # far sidechain atom, not glycosidic
    ):
        a = gemmi.Atom()
        a.name = name
        a.pos = gemmi.Position(*xyz)
        res.add_atom(a)
    assert parent_base(res) == "T"


def test_parallel_helix_crossover_keeps_four_helix_bundle_side_by_side():
    """Ferritin's parallel α2→α3 crossover loop (~42 Å in 3D) keeps the 4-helix bundle side-by-side instead of
    pulling α3–α4 end-to-end below α1–α2 (7A4M / 29XX)."""
    spec = figure_spec(DATA / "assemblies" / "7A4M.cif")
    d = draw_spec(spec)
    bundle = [p for p in d.layout.placed.values() if p.sse.kind == "H" and len(p.sse) >= 20]
    assert len(bundle) == 4
    ys = [p.cy for p in bundle]
    mean_len = sum(p.length for p in bundle) / len(bundle)
    assert max(ys) - min(ys) < 0.5 * mean_len, (ys, mean_len)
    assert figcheck.element_overlaps(d.layout) == []
    assert figcheck.text_collisions(d) == []


def test_face_rows_keeps_symmetry_orbits_at_the_same_height():
    """Symmetry copies in membrane face rows keep the same cy and kept flag so tied _push_apart never jams (12XG)."""
    from types import SimpleNamespace

    import numpy as np

    from foldmap.layout import _face_rows

    def _item(cx, cy, chain):
        m = SimpleNamespace(sse=SimpleNamespace(chain=chain, id=f"{chain}:1"), length=4.0)
        return SimpleNamespace(
            cx=cx, cy=cy, home=(cx, cy), mid=(0.0, 0.0), half=(2.0, 0.7), members=[m], offsets=[(0.0, 0.0)]
        )

    # Item 0 (chain A) and item 1 (chain B) are tied; only item 0 is in faced -> released so heights match.
    items = [_item(-5.0, 1.0, "A"), _item(5.0, -1.0, "B")]
    faced = {0: (-5.0, 1.0, 1)}
    kept = np.array([True, False])
    _face_rows(items, faced, kept, (-4.0, 0.0), set(), None, ties={1: (0, 1)})
    assert not kept[0] and not kept[1]


def test_shared_item_at_membrane_limit_yields_sideways():
    """A shared item pinned at its membrane y-limit yields sideways off a tied orbit instead of jamming (12XG)."""
    import numpy as np

    from foldmap.layout import _push_apart

    xy = np.array([[-5.0, 10.5], [5.0, 10.5], [-4.8, 9.2]], float)
    halves = np.array([[1.4, 0.8], [1.4, 0.8], [1.1, 0.8]], float)
    mids = np.zeros_like(xy)
    home = xy.copy()
    limits = (np.array([3.0, 3.0, 9.2]), np.array([np.inf, np.inf, np.inf]))
    ok = _push_apart(xy, halves, mids, home, {1: (0, 1)}, 200, None, None, 0.0, None, {2}, limits)
    assert ok
    assert xy[2, 1] >= 9.2 - 1e-9


def test_dense_prep_energy_is_bit_identical_to_unprepped():
    """Precomputed _DENSE_PREP buffers give 0-ULP identical energy and gradient to unprepped _energy_dense."""
    import numpy as np

    from foldmap import layout as flay

    rng = np.random.default_rng(7)
    n = 12
    flat = rng.normal(0, 5, (n, 2)).ravel()
    home = rng.normal(0, 5, (n, 2))
    anchor_w = rng.uniform(0.02, 0.2, (n, 1))
    h = rng.uniform(0.5, 2.0, (n, 2))
    want = h[:, None, :] + h[None, :, :] + flay.MARGIN
    W = np.triu(np.where(rng.random((n, n)) < 0.2, 0.5, 0.0), 1)
    W = W + W.T
    loops = (
        np.arange(n - 1),
        np.zeros((n - 1, 2)),
        np.arange(1, n),
        np.zeros((n - 1, 2)),
        np.ones(n - 1),
        np.full(n - 1, 1.5),
    )
    E0, g0 = flay._energy_dense(flat, home, anchor_w, want, W, loops, 10.0)
    tok = flay._DENSE_PREP.set(flay._dense_prep(want, W))
    try:
        E1, g1 = flay._energy_dense(flat, home, anchor_w, want, W, loops, 10.0)
    finally:
        flay._DENSE_PREP.reset(tok)
    assert E0 == E1 and np.array_equal(g0, g1)


def test_letters_off_lines_moves_base_letter_struck_by_tie_tick():
    """A single-stranded base letter crossed by a tie tick is re-placed clear of the tick (9QU0)."""
    from foldmap.na_labels import _letters_off_lines
    from foldmap.spec import draw_spec, figure_spec

    d = draw_spec(figure_spec(DATA / "na" / "1EHZ.cif.gz"))
    lay = d.layout
    assert lay.na_letters
    key, (x, y) = next(iter(sorted(lay.na_letters.items())))
    tick = [[(x - 0.5, y), (x + 0.5, y)]]
    moved = _letters_off_lines(lay, tick, lay.na_paths)
    assert key in moved
    assert lay.na_letters[key] != (x, y)


def test_symmetry_ties_rejects_partial_take_that_overlaps_unmatched_strand():
    """A partial symmetry take whose mean step lands an unmatched strand on a shared strand is undone (6BFT)."""
    from types import SimpleNamespace

    import numpy as np

    from foldmap.layout import PITCH, Placed, _body_overlaps, _Item, _symmetry_ties

    def _sse(chain: str, lo: int, hi: int, kind: str = "E"):
        return SimpleNamespace(
            id=f"{chain}:{lo}-{hi}",
            chain=chain,
            kind=kind,
            first=SimpleNamespace(seq=lo),
            last=SimpleNamespace(seq=hi),
        )

    # Mate (protomer 0, chain G): 3 strands side-by-side at x = -1.1, 0.0, +1.1.
    mate = _Item(
        members=[
            Placed(_sse("G", 88, 106), 0.0, 0.0, 12.0, -np.pi / 2, PITCH),
            Placed(_sse("G", 66, 84), 0.0, 0.0, 12.0, np.pi / 2, PITCH),
            Placed(_sse("G", 46, 48), 0.0, 0.0, 1.0, -np.pi / 2, PITCH),
        ],
        offsets=[(-PITCH, 0.0), (0.0, 0.0), (PITCH, 0.0)],
        cx=0.0,
        cy=0.0,
        home=(0.0, 0.0),
        order=0,
        chain="G",
    )
    # Copy (protomer 1, chains C & H): C:46-48 stacked at (-0.55, 8.9), unmatched H:102-103 beside C:88-106.
    copy = _Item(
        members=[
            Placed(_sse("H", 102, 103), 0.0, 0.0, 1.0, -np.pi / 2, PITCH),
            Placed(_sse("C", 88, 106), 0.0, 0.0, 12.0, -np.pi / 2, PITCH),
            Placed(_sse("C", 66, 84), 0.0, 0.0, 12.0, np.pi / 2, PITCH),
            Placed(_sse("C", 46, 48), 0.0, 0.0, 1.0, -np.pi / 2, PITCH),
        ],
        offsets=[(-1.5 * PITCH, 0.0), (-0.5 * PITCH, 0.0), (0.5 * PITCH, 0.0), (-0.5 * PITCH, 8.9)],
        cx=10.0,
        cy=0.0,
        home=(10.0, 0.0),
        order=1,
        chain="C",
    )
    frame = SimpleNamespace(
        sector={"G": 0, "A": 0, "C": 1, "H": 1},
        classes={"G": "G", "C": "G", "A": "A", "H": "A"},
        mirror_x=None,
        rise=0.0,
    )
    own: set[int] = set()
    ties = _symmetry_ties([mate, copy], frame, mirror=False, own=own)
    assert ties == {1: (0, 1)}
    assert id(copy) in own
    assert _body_overlaps(copy) == set()


def test_symmetry_ties_rejects_partial_take_that_rotates_helix_onto_strand():
    """A partial take from a lone horizontal mate helix must not rotate a βα-row helix across its strand (5H7X)."""
    from types import SimpleNamespace

    import numpy as np

    from foldmap.layout import _GLYPH_K, PITCH, Placed, _body_overlaps, _Item, _symmetry_ties

    def _sse(chain: str, lo: int, hi: int, kind: str):
        return SimpleNamespace(
            id=f"{chain}:{lo}-{hi}",
            chain=chain,
            kind=kind,
            first=SimpleNamespace(seq=lo),
            last=SimpleNamespace(seq=hi),
        )

    mate = _Item(
        members=[Placed(_sse("A", 94, 110, "H"), 0.0, 0.0, 5.5, -np.pi, 1.0)],
        offsets=[(0.0, 0.0)],
        cx=0.0,
        cy=0.0,
        home=(0.0, 0.0),
        order=0,
        chain="A",
    )
    copy = _Item(
        members=[
            Placed(_sse("B", 86, 90, "E"), 0.0, 0.0, 2.5, np.pi / 2, PITCH),
            Placed(_sse("B", 94, 110, "H"), 0.0, 0.0, 5.5, 3 * np.pi / 2, 1.0),
            Placed(_sse("B", 116, 119, "E"), 0.0, 0.0, 2.3, np.pi / 2, PITCH),
        ],
        offsets=[(2.2, 0.0), (0.0, 0.0), (-1.35, 0.0)],
        cx=10.0,
        cy=0.0,
        home=(10.0, 0.0),
        order=1,
        chain="B",
    )
    frame = SimpleNamespace(
        sector={"A": 0, "B": 1},
        classes={"A": "A", "B": "A"},
        mirror_x=None,
        rise=0.0,
    )
    own: set[int] = set()
    tok = _GLYPH_K.set(1.8)
    try:
        ties = _symmetry_ties([mate, copy], frame, mirror=False, own=own)
    finally:
        _GLYPH_K.reset(tok)
    assert ties == {1: (0, 1)}
    assert id(copy) in own
    assert _body_overlaps(copy) == set()
    assert abs(np.sin(copy.members[1].angle)) > 0.9  # helix stays upright in its βα row
