# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Dawid Zyla. Additional terms (AGPL-3.0 section 7(b)): see NOTICE.
"""Build the foldmap website (GitHub Pages) into a folder: the page in site/ plus every figure, rendered by
foldmap itself so the site always shows what the current code draws.

    python scripts/build_site.py --out _site          # full site
    python scripts/build_site.py --out _site --quick  # a small subset, for tests
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")

from foldmap import __version__  # noqa: E402
from foldmap.cli import make_figure  # noqa: E402
from foldmap.interactive import write_page  # noqa: E402
from foldmap.layout import SCALE  # noqa: E402
from foldmap.render import save  # noqa: E402
from foldmap.seqplot import draw_sequence  # noqa: E402
from foldmap.sequence import read_alignment  # noqa: E402
from foldmap.style import THEMES, resolve_style  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DATA, SITE, EXAMPLES = ROOT / "tests" / "data", ROOT / "site", ROOT / "docs" / "examples"
REPO = "https://github.com/dzyla/foldmap"

THEME_NOTES = {
    "publication": "The default: bold fills, coiled-ribbon helices with depth shading, orthogonal loops.",
    "journal": "Muted palette, thinner lines and smaller text, sized for a journal column.",
    "print": "Greyscale with pale fills: reads well in black-and-white print.",
    "minimal": "Outlines only, no shading.",
    "presentation": "Glossy helices, curved loops and large text for slides.",
    "cartoon": "Bright palette, glossy helices and curved loops.",
    "richardson": "Coloured by element type, after Jane Richardson's ribbon drawings.",
    "rainbow": "Each element coloured by its place in the chain, N (blue) to C (red).",
    "shaded": "Each chain in its own hue, elements darkening from N to C.",
    "trace": "N→C shading with coloured loops and direction arrows: easy to follow the chain.",
    "flexibility": "Mean B-factor per element: rigid (blue) to flexible (red).",
    "hydropathy": "Kyte–Doolittle hydropathy: hydrophilic to hydrophobic.",
    "goodsell": "Pale, illustrative colours in the spirit of David Goodsell.",
    "alphafold": "AlphaFold pLDDT confidence bands, loops coloured residue by residue.",
    "conservation": "Conservation from a multiple sequence alignment (weighted entropy) in ConSurf's colour scale.",
    "blueprint": "A dark navy page with pale outlined elements.",
}

STRUCTURES = [  # theme playground
    ("1UBQ", "Ubiquitin", "β-grasp fold, one chain"),
    ("5NKT", "FimA pilin", "Ig-like donor-strand fold"),
    ("1LMB", "λ repressor on DNA", "helix-turn-helix dimer bound to its operator"),
    ("1TIM", "Triosephosphate isomerase", "(βα)₈ TIM barrel dimer"),
]
MSA = EXAMPLES / "ubiquitin_family.fasta"

# modes: (key, title, text, structure file, [(caption, theme, overrides, options, command)])
MODES = [
    (
        "symmetry",
        "Symmetric assemblies",
        "Cyclic, dihedral, cubic and helical symmetry is detected automatically; every protomer is drawn alike, side "
        "by side. Highlight the asymmetric unit or one protomer and the copies turn grey.",
        "8UTF.cif",
        [
            (
                "Measles F trimer, one protomer highlighted",
                "publication",
                ["highlight=asu", "loop_color=chain"],
                {},
                "foldmap plot 8UTF --set highlight=asu --set loop_color=chain",
            )
        ],
    ),
    (
        "filaments",
        "Filaments and large assemblies",
        "Filaments, cages and large complexes are drawn one subunit at a time, together with the neighbours' strands "
        "and helices that complete its fold (grey, primed). --focus none draws everything.",
        "6Y7S.cif",
        [
            ("Type 1 pilus rod: one FimA subunit and its neighbours", "publication", [], {}, "foldmap plot 6Y7S"),
            (
                "The same rod, every subunit drawn",
                "publication",
                [],
                {"focus": "none"},
                "foldmap plot 6Y7S --focus none",
            ),
        ],
    ),
    (
        "membrane",
        "Membrane proteins",
        "The lipid bilayer is found from the structure (or from OPM dummy atoms) and drawn as a band, the page turned "
        "so the membrane lies flat; in and out follow the positive-inside rule.",
        "1C3W.cif",
        [
            (
                "Bacteriorhodopsin trimer with its retinal",
                "publication",
                [],
                {"membrane": "auto"},
                "foldmap plot 1C3W --membrane auto",
            )
        ],
    ),
    (
        "dna",
        "Protein–DNA complexes",
        "Duplexes are drawn as double helices with base letters and contact beads, unrolled around the DNA axis so "
        "binding helices sit under the bases they read.",
        "1ZAA.cif",
        [("Zif268 zinc fingers on DNA (blueprint theme)", "blueprint", [], {}, "foldmap plot 1ZAA --theme blueprint")],
    ),
    (
        "alphafold",
        "AlphaFold models",
        "Give a UniProt accession and foldmap downloads the AlphaFold model; the alphafold theme colours elements, "
        "loops and tails by pLDDT confidence.",
        "AF-P04637.cif",
        [
            (
                "p53 (AF-P04637): ordered core, disordered tails",
                "alphafold",
                [],
                {},
                "foldmap plot P04637 --theme alphafold",
            )
        ],
    ),
    (
        "conservation",
        "Conservation from an alignment",
        "Colour the structure by how conserved each position is in a multiple sequence alignment (FASTA, Clustal or "
        "Stockholm): weighted Shannon entropy, graded 1–9 relative to the protein in ConSurf's colours.",
        "1UBQ.cif",
        [
            (
                "Ubiquitin coloured by the ubiquitin-like family",
                "conservation",
                [],
                {"msa": MSA},
                "foldmap plot 1UBQ --theme conservation --msa family.fasta",
            )
        ],
    ),
    (
        "domains",
        "Domains and edits",
        "Name domains (or find them automatically) and they are drawn on their own panels; swap, move or rename any "
        "element, and save it all to a layout file that re-creates the figure.",
        "2LZM.cif",
        [
            (
                "T4 lysozyme with its two lobes",
                "journal",
                [],
                {
                    "assembly": "asu",
                    "domains": [("N-lobe", ["res:A:13-59"]), ("C-lobe", ["res:A:1-12", "res:A:60-164"])],
                },
                "foldmap plot 2LZM --domain N-lobe=res:A:13-59 --domain C-lobe=res:A:1-12,res:A:60-164",
            )
        ],
    ),
    (
        "ligands",
        "Ligands, metals, glycans, disulfides",
        "Bound ligands and metal ions are tethered to the residues that hold them; glycans are drawn with SNFG "
        "symbols; disulfide partners are pulled close in the layout.",
        "2HHB.cif",
        [("Haemoglobin and its four hemes", "publication", [], {"assembly": "asu"}, "foldmap plot 2HHB")],
    ),
]
MODES.append(
    (
        "uniprot",
        "UniProt annotation",
        "Each chain is matched to its UniProt entry (SIFTS, or the AlphaFold accession) and its features mapped onto "
        "the structure: domains become panels, active and binding sites are marked. foldmap uniprot lists every "
        "structure of the protein and its AlphaFold model.",
        "2HHB.cif",
        [
            (
                "Haemoglobin: UniProt Globin domains and heme-binding histidines",
                "publication",
                [],
                {"assembly": "asu", "uniprot": "auto", "domains": "uniprot"},
                "foldmap plot 2HHB --uniprot auto --domains uniprot",
            )
        ],
    )
)

SEQUENCES = [  # (key, caption, alignment or None, columns, command)
    ("sequence", "Ubiquitin: sequence with secondary structure", None, 40, "foldmap sequence 1UBQ --columns 40"),
    (
        "alignment",
        "The ubiquitin-like family with 1UBQ's structure on top",
        MSA,
        41,
        "foldmap sequence 1UBQ --msa family.fasta",
    ),
]
EXPLORERS = [("1LMB", "λ repressor on DNA"), ("8UTF", "Measles F trimer"), ("5NKT", "FimA pilin")]

# hero: from the 3D projection to the figure, (key, title, structure file, figure_spec options)
MORPHS = [
    ("2LZM", "T4 lysozyme", "2LZM.cif", {}),
    ("2HHB", "Haemoglobin β chain", "2HHB.cif", {"chains": ["B"]}),
    ("1UBQ", "Ubiquitin", "1UBQ.cif", {}),
    ("5NKT", "FimA pilin", "5NKT.cif", {}),
]

# whole assemblies, as in the preprint: (key, caption, structure file, theme, style overrides, options, command)
SHOWCASE = [
    (
        "1KX5",
        "Nucleosome core particle: eight histones and 146 base pairs of DNA in 22 straight pieces, wrapped as in "
        "the structure.",
        "na/1KX5.cif.gz",
        "publication",
        [],
        {},
        "foldmap plot 1KX5",
    ),
    (
        "1LMB",
        "λ repressor dimer bound to its operator, with protein–DNA hydrogen bonds.",
        "1LMB.cif",
        "publication",
        ["hbonds=na", "hbond_max=16"],
        {},
        "foldmap plot 1LMB --set hbonds=na",
    ),
    (
        "1C3W",
        "Bacteriorhodopsin trimer with the membrane boundaries estimated from the structure.",
        "1C3W.cif",
        "publication",
        [],
        {"membrane": "auto"},
        "foldmap plot 1C3W --membrane auto",
    ),
    (
        "7A4M",
        "One of the 24 subunits of apoferritin, with the helices of neighbouring subunits that pack against it.",
        "assemblies/7A4M.cif",
        "publication",
        [],
        {},
        "foldmap plot 7A4M",
    ),
    (
        "1EHZ",
        "tRNA-Phe, nucleotides as beads coloured 5′ to 3′; the layout follows the L-shaped tertiary structure.",
        "na/1EHZ.cif.gz",
        "publication",
        ["na_style=beads", "color_by=sequence"],
        {},
        "foldmap plot 1EHZ --set na_style=beads --set color_by=sequence",
    ),
    (
        "6ZS5",
        "Human uromodulin filament core: ZP-N and ZP-C domains of two subunits, with disulfides and N-glycans "
        "(SNFG symbols).",
        "6ZS5.cif",
        "publication",
        [],
        {},
        "foldmap plot 6ZS5",
    ),
]
VALIDATION = ROOT / "docs" / "validation" / "unseen20k"


def _svg(fig, path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    save(fig, path)
    return path.as_posix()


def _morph(key: str, title: str, structure: str, options: dict, out: Path) -> dict:
    """The hero's data: every element where the 3D projection puts it and where the figure draws it, in the
    coordinates of the figure's own SVG (written beside it), plus the projected Cα trace. The projection is fitted
    to the figure by one scale and one shift (least squares on element centres), never rotated or mirrored."""
    from foldmap.spec import draw_spec, figure_spec

    d = draw_spec(figure_spec(DATA / structure, **options))
    lay, fig = d.layout, d.figure
    svg = out / "assets" / "morph" / f"{key}.svg"
    _svg(fig, svg)
    ax = fig.axes[0]
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    w_pt, h_pt = (v * 72 for v in fig.get_size_inches())
    pos = ax.get_position()

    def to_svg(pts: np.ndarray) -> list[list[float]]:
        pts = np.atleast_2d(pts)
        x = (pos.x0 + (pts[:, 0] - x0) / (x1 - x0) * pos.width) * w_pt
        y = (1 - pos.y0 - (pts[:, 1] - y0) / (y1 - y0) * pos.height) * h_pt
        return np.round(np.stack([x, y], axis=1), 2).tolist()

    rise = {"H": 1.5, "G": 2.0, "I": 1.15, "E": 3.3}
    placed = [s for s in d.sses if s.id in lay.placed]
    proj, final = [], []
    for s in placed:
        p = lay.placed[s.id]
        half = 0.5 * rise.get(s.kind, 1.5) * len(s)
        proj.append(lay.frame.project(np.array([s.centroid - s.axis * half, s.centroid + s.axis * half])))
        u = np.array([np.cos(p.angle), np.sin(p.angle)]) * p.length / 2
        final.append(np.array([[p.cx, p.cy] - u, [p.cx, p.cy] + u]))
    pc = np.array([q.mean(axis=0) for q in proj])
    fc = np.array([q.mean(axis=0) for q in final])
    a, b = pc - pc.mean(axis=0), fc - fc.mean(axis=0)
    k = float((a * b).sum() / max((a * a).sum(), 1e-9))
    k = k if k > 0 else SCALE
    shift = fc.mean(axis=0) - k * pc.mean(axis=0)
    elements = []
    for s, q, f in zip(placed, proj, final):
        p = lay.placed[s.id]
        elements.append(
            {
                "id": s.id,
                "chain": s.chain,
                "kind": "E" if s.kind == "E" else "H",
                "label": p.label,
                "from": to_svg(k * q + shift),
                "to": to_svg(f),
                "width": round(p.width / (x1 - x0) * pos.width * w_pt, 2),
            }
        )
    chains = {s.chain for s in placed}
    ca, trace, start = d.bb.xyz[:, 1], [], 0
    keep = [getattr(lb, "chain", None) in chains for lb in d.bb.labels]
    for i in range(1, len(ca) + 1):  # one polyline per peptide-bonded run
        if i == len(ca) or not d.bb.prev[i]:
            run = [j for j in range(start, i) if keep[j]]
            if len(run) > 1:
                trace.append(to_svg(k * lay.frame.project(ca[run]) + shift))
            start = i
    return {
        "id": key,
        "title": title,
        "src": svg.relative_to(out).as_posix(),
        "viewBox": [0, 0, round(w_pt, 2), round(h_pt, 2)],
        "elements": elements,
        "trace": trace,
    }


def _validation() -> dict:
    """The numbers of the unseen validation (docs/validation/unseen20k), computed from its per-entry results."""
    import gzip

    rows, metas = [], []
    for sample in sorted(VALIDATION.glob("sample*")):
        with gzip.open(sample / "results.jsonl.gz", "rt") as fh:
            rows.append([json.loads(line) for line in fh if line.strip()])
        metas.append(json.loads((sample / "meta.json").read_text(encoding="utf-8")))
    if not rows:
        return {}
    allr = [r for rs in rows for r in rs]
    ok = [r for r in allr if r["status"] == "ok"]
    held = [r for r in rows[-1] if r["status"] == "ok"]
    attempted = [r for r in allr if r["status"] != "skipped_expected"]
    trio = [r for r in ok if None not in (r.get("rho3"), r.get("rho3_proj"), r.get("rho3_seq"))]
    prot = [r["dssp_agree"] for r in ok if r.get("dssp_agree") is not None]
    na = [r["na_f1"] for r in ok if r.get("na_f1") is not None]

    def pct(k: int, n: int) -> str:
        return "100" if k == n else f"{100 * k / n:.1f}"

    return {
        "version": metas[-1]["foldmap_version"],
        "commit": metas[-1]["commit"][:7],
        "entries": f"{len(allr):,}",
        "attempted": f"{len(attempted):,}",
        "drawn": pct(len(ok), len(attempted)),
        "errors": sum(r["status"] in ("error", "download_error") for r in allr),
        "no_overlap": pct(sum(r["eo"] == 0 for r in held), len(held)),
        "no_text_collision": pct(sum(r["tc"] == 0 for r in held), len(held)),
        "median_s": f"{np.median([r['t'] for r in ok]):.2f}",
        "rho_figure": f"{np.median([r['rho3'] for r in trio]):.2f}",
        "rho_projection": f"{np.median([r['rho3_proj'] for r in trio]):.2f}",
        "rho_sequence": f"{np.median([r['rho3_seq'] for r in trio]):.2f}",
        "dssp_mean": f"{100 * np.mean(prot):.2f}",
        "na_f1": f"{np.median(na):.2f}",
        "na_n": f"{len(na):,}",
        "trio": f"{len(trio):,}",
    }


def _offline_uniprot(folder: Path) -> None:
    """Point UniProt lookups at the saved test fixtures, so the site builds without reaching UniProt or PDBe."""
    import foldmap.uniprot as uniprot

    cache = folder / "uniprot"
    cache.mkdir(parents=True, exist_ok=True)
    for f in (DATA / "uniprot").iterdir():
        shutil.copy(f, cache / f.name)
    uniprot.CACHE = folder


def build(out: Path, quick: bool = False) -> dict:
    out = Path(out)
    import tempfile

    _offline_uniprot(Path(tempfile.mkdtemp(prefix="foldmap-site-")))
    if out.exists():
        shutil.rmtree(out)
    shutil.copytree(SITE, out)
    assets = out / "assets"
    themes = list(THEMES)[:2] if quick else list(THEMES)
    structures = STRUCTURES[:1] if quick else STRUCTURES
    modes = MODES[:1] if quick else MODES
    explorers = EXPLORERS[:1] if quick else EXPLORERS

    data: dict = {
        "version": __version__,
        "repo": REPO,
        "themes": [],
        "structures": [],
        "modes": [],
        "sequences": [],
        "explorers": [],
        "morphs": [],
        "showcase": [],
        "validation": _validation(),
    }
    for key, title, structure, options in MORPHS[:1] if quick else MORPHS:
        data["morphs"].append(_morph(key, title, structure, options, out))
        print(f"morph: {key}", flush=True)
    if not quick:
        for key, caption, structure, theme, overrides, options, command in SHOWCASE:
            fig = make_figure(DATA / structure, look=resolve_style(theme, None, overrides), **options)
            _svg(fig, assets / "showcase" / f"{key}.svg")
            data["showcase"].append(
                {"id": key, "caption": caption, "src": f"assets/showcase/{key}.svg", "command": command}
            )
            print(f"showcase: {key}", flush=True)
    for name in themes:
        data["themes"].append({"name": name, "note": THEME_NOTES.get(name, ""), "dark": name == "blueprint"})
    for pdb, title, note in structures:
        figs = {}
        for name in themes:
            extra = {"msa": MSA} if name == "conservation" else {}
            if name == "conservation" and pdb != "1UBQ":
                continue  # the example alignment is of ubiquitin-like proteins
            fig = make_figure(DATA / f"{pdb}.cif", title=None, look=THEMES[name], assembly="asu", **extra)
            _svg(fig, assets / "themes" / pdb / f"{name}.svg")
            figs[name] = f"assets/themes/{pdb}/{name}.svg"
        data["structures"].append({"id": pdb, "title": title, "note": note, "figures": figs})
        print(f"themes: {pdb} ({len(figs)})", flush=True)
    for key, title, text, structure, panels in modes:
        rendered = []
        for k, (caption, theme, overrides, options, command) in enumerate(panels):
            fig = make_figure(DATA / structure, look=resolve_style(theme, None, overrides), **options)
            _svg(fig, assets / "modes" / f"{key}-{k}.svg")
            rendered.append(
                {
                    "caption": caption,
                    "src": f"assets/modes/{key}-{k}.svg",
                    "command": command,
                    "dark": theme == "blueprint",
                }
            )
        data["modes"].append({"key": key, "title": title, "text": text, "panels": rendered})
        print(f"mode: {key}", flush=True)
    if not quick:
        for key, caption, msa, columns, command in SEQUENCES:
            fig = draw_sequence(DATA / "1UBQ.cif", alignment=read_alignment(msa) if msa else None, columns=columns)
            _svg(fig, assets / "sequence" / f"{key}.svg")
            data["sequences"].append({"caption": caption, "src": f"assets/sequence/{key}.svg", "command": command})
    for pdb, title in explorers:
        page = assets / "explorers" / f"{pdb}.html"
        page.parent.mkdir(parents=True, exist_ok=True)
        write_page(DATA / f"{pdb}.cif", page, title=f"{title} ({pdb})")
        data["explorers"].append({"id": pdb, "title": title, "src": f"assets/explorers/{pdb}.html"})
        print(f"explorer: {pdb}", flush=True)

    index = out / "index.html"
    blob = json.dumps(data, ensure_ascii=False).replace("</", "<\\/")
    page = index.read_text(encoding="utf-8").replace("{{SITE_DATA}}", blob).replace("{{VERSION}}", __version__)
    index.write_text(page, encoding="utf-8")
    (out / ".nojekyll").write_text("", encoding="utf-8")
    return data


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="_site")
    ap.add_argument("--quick", action="store_true", help="a small subset (tests)")
    args = ap.parse_args()
    data = build(Path(args.out), args.quick)
    n = sum(len(s["figures"]) for s in data["structures"]) + sum(len(m["panels"]) for m in data["modes"])
    print(f"wrote {args.out}: {n} figures, {len(data['explorers'])} explorers")


if __name__ == "__main__":
    main()
