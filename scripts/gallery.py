# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Dawid Zyla. Additional terms (AGPL-3.0 section 7(b)): see NOTICE.
"""Render the README gallery into docs/images from the structures in tests/data.

python scripts/gallery.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from foldmap.cli import make_figure  # noqa: E402
from foldmap.render import save  # noqa: E402
from foldmap.style import resolve_style  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / "tests" / "data", ROOT / "docs" / "images"

EXAMPLES = ROOT / "docs" / "examples"
NAMES = ROOT / "docs" / "names"

# (output name, structure, title, theme, style overrides, layout options)
FIGURES = [
    ("lambda-repressor-dna", "1LMB.cif", "λ repressor on DNA (1LMB)", "publication", [], {"assembly": "asu"}),
    (
        "lambda-hbonds",
        "1LMB.cif",
        "λ repressor on DNA (1LMB) · protein–DNA hydrogen bonds",
        "publication",
        ["hbonds=na", "hbond_max=16"],
        {},
    ),
    ("ncrna-30qm", "na/30QM.cif.gz", "DRT10 RT–ncRNA (30QM) · stems P1–P6", "publication", [], {}),
    (
        "trna-1ehz",
        "na/1EHZ.cif.gz",
        "tRNA-Phe (1EHZ) · arms named from docs/names",
        "publication",
        [],
        {"names": [str(NAMES / "1EHZ-trna.yaml")]},
    ),
    ("nucleosome-1kx5", "na/1KX5.cif.gz", "Nucleosome core particle (1KX5)", "journal", [], {}),
    (
        "t4-lysozyme-domains",
        "2LZM.cif",
        "T4 lysozyme (2LZM) · domains",
        "journal",
        [],
        {"assembly": "asu", "domains": [("N-lobe", ["res:A:13-59"]), ("C-lobe", ["res:A:1-12", "res:A:60-164"])]},
    ),
    ("fima-richardson", "5NKT.cif", "FimA (5NKT) · richardson", "richardson", [], {"assembly": "asu"}),
    (
        "p53-alphafold",
        "AF-P04637.cif",
        "p53 AlphaFold model (AF-P04637) · pLDDT",
        "alphafold",
        [],
        {"move": [("α1", (4.0, -5.0)), ("α3", (0.0, 1.0))]},  # the N-terminal helix clear of the core's loops
    ),
    (
        "fima-pilus-rod",
        "6Y7S.cif",
        "Type 1 pilus rod (6Y7S) · one FimA subunit and its neighbours",
        "publication",
        [],
        {},
    ),
    ("ferritin-cage", "assemblies/7A4M.cif", "Apoferritin (7A4M) · 1 of 24 subunits", "journal", [], {}),
    (
        "kcsa-c4",
        "1BL8.cif",
        "KcsA K⁺ channel (1BL8) · C4, one protomer highlighted",
        "publication",
        ["highlight=asu"],
        {},
    ),
    (
        "measles-f-trimer",
        "8UTF.cif",
        "Measles F trimer (8UTF) · C3, one protomer highlighted",
        "publication",
        ["highlight=asu"],
        {},
    ),
    (
        "tim-barrel-rainbow",
        "1TIM.cif",
        "Triosephosphate isomerase (1TIM, chain A) · βα row, strands β1–β8",
        "rainbow",
        [],
        {"assembly": "asu", "chains": ["A"], "names": ["beta"]},
    ),
    (
        "myoglobin-names",
        "fidelity/1MBN.cif.gz",
        "Myoglobin (1MBN) · helices A–H from the file",
        "publication",
        [],
        {"names": ["deposited"]},
    ),
    ("gfp-chromophore", "1EMA.cif", "GFP (1EMA) · chromophore in the chain", "publication", [], {}),
    (
        "bacteriorhodopsin-membrane",
        "1C3W.cif",
        "Bacteriorhodopsin (1C3W) · membrane, retinal",
        "publication",
        [],
        {"membrane": "auto"},
    ),
    ("zinc-fingers-blueprint", "1ZAA.cif", "Zif268 zinc fingers on DNA (1ZAA) · blueprint", "blueprint", [], {}),
    ("haemoglobin-hemes", "2HHB.cif", "Haemoglobin (2HHB) · hemes", "journal", [], {"assembly": "asu"}),
    (
        "ubiquitin-conservation",
        "1UBQ.cif",
        "Ubiquitin (1UBQ) · conservation in the ubiquitin-like family",
        "conservation",
        [],
        {"msa": EXAMPLES / "ubiquitin_family.fasta"},
    ),
    (
        "trna-beads",
        "na/1EHZ.cif.gz",
        "tRNA-Phe (1EHZ) · nucleotide beads, 5′ to 3′",
        "publication",
        ["na_style=beads", "color_by=sequence"],
        {},
    ),
    (
        "uromodulin-6zs5",
        "6ZS5.cif",
        "Uromodulin filament core (6ZS5) · ZP-N and ZP-C, disulfides, N-glycans",
        "publication",
        [],
        {},
    ),
]

# Large figures whose letters would be unreadable at the default 110 dpi
DPI = {"ncrna-30qm": 160, "nucleosome-1kx5": 140, "trna-1ehz": 140}

# (output name, structure, title, alignment or None, columns, theme)
SEQUENCES = [
    ("ubiquitin-sequence", "1UBQ.cif", "Ubiquitin (1UBQ)", None, 40, "publication"),
    (
        "ubiquitin-family-alignment",
        "1UBQ.cif",
        "Ubiquitin-like family · structure of 1UBQ on top",
        EXAMPLES / "ubiquitin_family.fasta",
        41,
        "publication",
    ),
]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, structure, title, theme, overrides, options in FIGURES:
        fig = make_figure(DATA / structure, title=title, look=resolve_style(theme, None, overrides), **options)
        path = OUT / f"{name}.png"
        save(fig, path, dpi=DPI.get(name, 110))
        print(f"wrote {path.relative_to(ROOT)} ({path.stat().st_size // 1024} KB)")
    from foldmap.seqplot import draw_sequence
    from foldmap.sequence import read_alignment
    from foldmap.style import THEMES

    for name, structure, title, msa, columns, theme in SEQUENCES:
        fig = draw_sequence(
            DATA / structure,
            alignment=read_alignment(msa) if msa else None,
            columns=columns,
            look=THEMES[theme],
            title=title,
        )
        path = OUT / f"{name}.png"
        save(fig, path, dpi=130)
        print(f"wrote {path.relative_to(ROOT)} ({path.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
