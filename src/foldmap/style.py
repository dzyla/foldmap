# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Dawid Zyla. Additional terms (AGPL-3.0 section 7(b)): see NOTICE.
"""Everything about how a figure looks, in one place: named themes, a YAML style file, key=value overrides.

Theme keys change only how things are drawn; layout keys (LAYOUT_KEYS) change where they go. Themes set
theme keys only, so switching theme never moves an element."""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, fields, replace
from pathlib import Path
from typing import NamedTuple

from .hbonds import Selection, parse_selection
from .interactions import KINDS as INTERACTION_KINDS
from .palette import PALETTES
from .yamlfile import read_yaml

CHOICES = {
    "palette": tuple(PALETTES),
    "fill": ("bold", "pale", "outline"),  # solid colour / pale fills / white fills with coloured edges
    "na_extent": ("auto", "contacts", "all"),
    "na_style": ("ladder", "bases", "beads", "ribbon", "block", "letters"),
    "color_by": (
        "chain",
        "sequence",
        "shade",
        "sstype",
        "bfactor",
        "hydropathy",
        "plddt",
        "conservation",
        "domain",
        "data",
    ),  # chain / N->C ramp / chain hue
    # light N -> dark C / helix vs strand (Richardson) / mean B-factor, rigid -> flexible / Kyte-Doolittle /
    # pLDDT bands / conservation grades / each named domain's tone (--domain, --domains; by chain without domains) /
    # the researcher's own values (--data; plan 13d)
    "data_style": ("stripes", "mean"),  # color_by=data numbers: a stripe per residue along each element / one colour
    # per element, the mean of its residues' values
    "loop_color": (
        "black",
        "chain",
        "element",
        "residue",
    ),  # loops in black / their chain's colour / the element they leave / each residue's colour
    "sequence_map": ("turbo", "viridis", "plasma", "cividis"),
    "loops": ("orthogonal", "curved"),
    "helix_shading": ("depth", "none", "gloss"),  # back face darker / no shading / darker back + glint
    "helix_angle": ("snap", "upright", "tilted"),  # nearest of vertical/horizontal / always vertical / as in 3D
    "fold_template": ("auto", "off"),  # all-parallel α/β sheets as one βα row (TIM, Rossmann) / as projected
    "helix_on_sheet": ("off", "auto"),  # a helix packed on a sheet face beside it, as projected / drawn over the sheet
    "two_fold": ("auto", "mirror", "unrolled"),  # a two-fold assembly as one copy and its mirror image where each
    # protomer is one protein chain, else side by side / always the mirror image / always side by side
    "cyclic": ("unrolled", "rosette"),  # a cyclic assembly unrolled side by side / a C4 or C7 seen down its axis,
    # each copy protomer 0's drawing turned (plan 21; opt-in; other orders and a D2 stay unrolled, with a note)
    "copy_ghosts": ("on", "off"),  # a strand lent across a ring's cut: with dashed copies where it pairs / none
    "crosslink_layer": ("under", "over"),  # crosslink lines under the elements / over them
    "na_bend": ("pieces", "curved"),  # a bent duplex as straight pieces joined by routed joints / one curve (plan 25)
    "domain_bar": ("auto", "on", "off"),  # the linear domain bar: with 2+ named domains drawn / with any / never
}
_ALIASES = {"fill": {"classic": "bold", "flat": "pale"}}
_KEY_ALIASES = {"dna_extent": "na_extent"}  # earlier names of style keys
LAYOUT_KEYS = (
    "helix_angle",
    "helix_scale",
    "strand_scale",
    "dna_scale",
    "helices_310",
    "na_extent",
    "fold_template",
    "helix_on_sheet",
    "two_fold",
    "cyclic",
    "copy_ghosts",
    "na_line",
    "element_widths",
    "na_bend",
)  # these move elements
NA_BACKBONES = ("chain", "modality", "ink")
MODALITIES = ("protein", "dna", "rna")


def backbone_overrides(text: str) -> dict[str, str]:
    """`backbone_colors` as {key: colour}: keys are chain ids or protein / dna / rna; ValueError names the key."""
    from matplotlib.colors import is_color_like

    out: dict[str, str] = {}
    for entry in filter(None, (e.strip() for e in text.split(","))):
        key, eq, colour = (part.strip() for part in entry.partition("="))
        if not eq or not re.fullmatch(r"[A-Za-z0-9]+", key):
            raise ValueError(
                f"backbone_colors entries are KEY=COLOUR, KEY a chain id or protein/dna/rna; got {entry!r}"
            )
        if not is_color_like(colour):
            raise ValueError(f"backbone_colors: {key} has {colour!r}, which is not a colour (use a name or #rrggbb)")
        out[key.lower() if key.lower() in MODALITIES else key] = colour
    return out


INTERACTIONS_ALL = ("hbond", "salt", "stack", "cation-pi")  # `interactions=all`: every kind but hydrophobic
INTERACTION_FORMS = "off, all or kinds like hbond,salt (" + ", ".join(INTERACTION_KINDS) + "; all,hydrophobic adds it)"
BETWEEN_FORMS = "auto, na, interchain or chains:A+B,C+D"


def yaml_off(key: str, value):
    """A style value as YAML may have read it: an unquoted `off` is False, which for `interactions` (a text) means
    the text off. The one coercion _coerce, parse_interactions and the app's layout file reader share."""
    return "off" if key == "interactions" and value is False else value


def parse_interactions(text) -> tuple[str, ...]:
    """The kinds an `interactions` value names, in interactions.KINDS order, each once: off -> (), all -> every kind
    but hydrophobic (drawn only on request: it can crowd a figure), or a comma list (all may be one of its items).
    Keywords in any case. ValueError names the accepted forms."""
    value = str(yaml_off("interactions", text)).strip()
    items = [item.strip() for item in value.lower().split(",")]
    if items == ["off"]:
        return ()
    bad = [item for item in items if item not in (*INTERACTION_KINDS, "all")]
    if bad:
        raise ValueError(f"interactions must be {INTERACTION_FORMS}; got {value!r}")
    asked = set(items) | (set(INTERACTIONS_ALL) if "all" in items else set())
    return tuple(kind for kind in INTERACTION_KINDS if kind in asked)


def parse_between(text) -> Selection | None:
    """The partners an `interactions_between` value names: None for auto (cf. interactions_of), else the selection
    (hbonds.parse_selection's forms but off, which interactions=off says). ValueError names the accepted forms."""
    value = str(text).strip()
    if value.lower() == "auto":
        return None
    try:
        selection = parse_selection(value)
    except ValueError:
        selection = None
    if selection is None or selection.kind == "off":
        raise ValueError(f"interactions_between must be {BETWEEN_FORMS} (two different chains a pair); got {value!r}")
    return selection


class Interactions(NamedTuple):
    """The interaction lines a look asks for: their kinds (interactions.KINDS order) and between which partners."""

    kinds: tuple[str, ...]
    between: Selection


def interactions_of(look: Style, nucleic: bool) -> Interactions:
    """The interactions a look draws. `interactions` (when not off) wins, between `interactions_between`'s partners
    (auto: na when the figure holds nucleic acid, `nucleic`, else interchain); else the older key `hbonds`, which means
    interactions=hbond with interactions_between=<its value> (hbonds=na draws what it drew before plan 13); else
    none (kinds (), between off)."""
    kinds = parse_interactions(look.interactions)
    if kinds:
        between = parse_between(look.interactions_between) or Selection("na" if nucleic else "interchain")
        return Interactions(kinds, between)
    selection = parse_selection(look.hbonds)
    return Interactions(("hbond",) if selection.kind != "off" else (), selection)


def hbonds_superseded(hbonds, interactions) -> str:
    """The warning when both `hbonds` and `interactions` are given ('' otherwise): interactions wins."""
    if parse_selection(hbonds).kind == "off" or not parse_interactions(interactions):
        return ""
    return (
        f"interactions={interactions} is given too and wins, so hbonds={hbonds} is not used (it means "
        f"interactions=hbond with interactions_between={hbonds}: add hbond to interactions to keep those lines)"
    )


SCALES = ("helix_scale", "strand_scale", "dna_scale", "loop_width", "font_scale", "na_line")


@dataclass(frozen=True)
class Style:
    palette: str = "okabe-ito"
    fill: str = "bold"
    loops: str = "orthogonal"
    helix_shading: str = "depth"
    helix_angle: str = "snap"
    fold_template: str = "auto"  # auto: an all-parallel α/β sheet (TIM barrel, Rossmann fold) is drawn as one row,
    # each crossover helix between the two strands it joins; off: helices where the projection puts them
    helix_on_sheet: str = "off"  # off: a helix packed on a sheet face stays beside the sheet, where the projection
    # puts it; auto (opt-in): drawn over the sheet, as it lies on it (ubiquitin's α1, Burroughs 2007)
    two_fold: str = "auto"  # mirror: a two-fold (C2) assembly seen from the side of its dyad, one copy the other's
    # mirror image (plan 18, unrolled where that draws better); unrolled: the copies side by side, as any assembly;
    # auto: mirror where every protomer is one protein chain (TrmD, 1UAM), else unrolled (haemoglobin, 2HHB: with
    # two or more chains a protomer, interfaces between different chains cross the dyad, which no mirror line keeps)
    cyclic: str = "unrolled"  # unrolled: a cyclic assembly's copies side by side, each seen from outside the ring;
    # rosette (opt-in, plan 21): a C4 or C7 assembly drawn whole seen down its axis, copy k drawn as protomer 0's
    # drawing turned k * 360 / n degrees about the axis and pushed out just enough to clear its neighbours. Only these
    # two orders: in plan 21's look test C3, C5, C6 and C8 rosettes, and a D2 drawn as two mirrored rings, read worse
    # than unrolled on most entries, so they stay unrolled with a note (cli.ROSETTE_ORDERS)
    copy_ghosts: str = "on"  # on: a strand lent across the cut of an unrolled ring (layout._unwrap) is drawn again,
    # dashed, in the sheet of the copy it pairs with, and dashed copies of its partners stand beside it past the row's
    # end; off: no such dashed copy of another copy's strand (a barrel's closing ghost stays)
    crosslink_layer: str = "under"  # under: crosslink lines (--crosslinks) at the interaction lines' depth, below the
    # elements; over: above the elements, each with a thin casing in the background colour so it reads on a ribbon
    na_bend: str = "pieces"  # pieces: a bent duplex (cut where its axis turns, nucleic.segment_stem) as straight pieces
    # joined by routed joints; curved (opt-in, plan 25): one ladder along a curve through the pieces in order, each
    # keeping its own rung spacing, gyres that would cross drawn one inside the other (na_curve); in projected mode
    # the layout sets the pieces end to end on that curve and lays the protein out round it (na_curve.lay_out)
    helix_scale: float = 1.0  # helix ribbon diameter
    strand_scale: float = 1.0  # arrow width and the spacing of strands in a sheet
    dna_scale: float = 1.0  # duplex diameter
    loop_width: float = 1.0  # line weight of loops
    font_scale: float = 1.0
    na_line: float = 1.0  # line weight of DNA/RNA backbones (runs, ladder rails, ribbon tubes, block edges); a layout
    # key: texts keep off a thicker run (layout.line_band)
    labels: bool = True  # strand letters, helix names
    legend: bool = True
    color_by: str = "chain"
    sequence_map: str = "turbo"  # blue (N) -> red (C), like PyMOL's spectrum
    data_style: str = "stripes"  # color_by=data, a column of numbers: each residue's stripe along its element
    # (stripes) or one colour per element, the mean of its residues' values (mean); categories are residue marks
    nucleotide_labels: bool = True  # base letters on DNA/RNA
    na_extent: str = "auto"  # DNA/RNA drawn: auto (all up to 300 nt, else the stems the protein touches),
    # contacts (the stretch the protein touches, +6 nt) or all
    na_style: str = "ladder"  # stems as ladder, bases (half-rungs), beads (VARNA-style), ribbon, block or letters
    helices_310: bool = True  # short 3-10 helices as small boxes (η1, η2...)
    sheet_panels: bool = True  # a light panel behind each β-sheet, so sandwiches read as two sheets
    loop_color: str = "black"
    loop_arrows: bool = False  # a small chevron on each loop pointing N -> C
    residue_numbers: bool = False  # first and last residue number at each element's ends
    highlight: str = "none"  # none / asu (as deposited) / protomer (the first) / chains "A,B": the rest in grey
    disulfides: bool = True  # yellow bars between bridged cysteines
    glycans: bool = True  # SNFG symbols on glycosylated residues
    background: str = "#ffffff"  # page colour
    ink: str = "#000000"  # text and plain loops
    uniprot_sites: str = "auto"  # with --uniprot: auto (active + binding sites), all, none, or types "active,modified"
    ligands: str = "auto"  # bound ligands/metal ions: auto (skip buffer additives), all, none, or codes "HEM,ZN"
    na_backbone: str = "chain"  # DNA/RNA backbones: chain (one colour per chain), modality (dna_color / rna_color),
    # ink (as loops) or one colour (#rrggbb or a name) for all nucleic acid
    dna_color: str = "#8c564b"  # DNA backbone with na_backbone=modality
    rna_color: str = "#6a3d9a"  # RNA backbone with na_backbone=modality
    backbone_colors: str = ""  # overrides, "A=#1f77b4,dna=#555555,I=crimson": a chain id or protein / dna / rna
    hbonds: str = (
        "off"  # dashed lines for hydrogen bonds: off, na (protein with nucleic acid), interchain or chains:A+B,C+D
    )
    hbond_color: str = "#d020f8"  # the dashed lines (a violet-magenta clear of every theme palette; see THEMES)
    hbond_max: int = 200  # at most this many lines, the shortest kept
    interactions: str = "off"  # lines for the interactions between residues (plan 13c): off, all (every kind but
    # hydrophobic) or kinds "hbond,salt,stack,cation-pi,hydrophobic"; given (not off), it wins over hbonds
    interactions_between: str = "auto"  # their partners: auto (na when the figure holds nucleic acid, else
    # interchain), na, interchain or chains:A+B,C+D
    interaction_max: int = 200  # at most this many lines of each kind but H-bonds (hbond_max caps those)
    mark: str = ""  # elements in a colour of their own: "G", "A:G=#2ca02c", "#3", "res:150-159=red", comma-separated
    element_colors: str = ""  # colours set by hand (elstyle, plan 23), winning over color_by and marks: REF=COLOUR,
    # comma-separated; REF an element (α1, A:G, res:A:1-60), loop:REF, na:CHAIN or lig:CODE (--color REF=COLOUR)
    element_widths: str = ""  # each one's drawn width times a factor (0.25-4): REF=FACTOR, the same references
    # (--width REF=FACTOR); a layout key: a wider element keeps its neighbours, labels and loops off
    domain_bar: str = "auto"  # a linear bar of the named domains under the figure, one per chain, N to C (Nishimasu
    # 2014 Fig 1A): auto (2 or more domains drawn), on (any), off
    domain_colours: bool = True  # with named domains and color_by=chain, colour elements by domain (the print and
    # blueprint themes keep their own palettes: off unless set)

    def validate(self) -> Style:
        for key, allowed in CHOICES.items():
            if getattr(self, key) not in allowed:
                raise ValueError(f"{key} must be one of {', '.join(allowed)}; got {getattr(self, key)!r}")
        from matplotlib.colors import is_color_like

        for key in ("background", "ink"):
            if not is_color_like(getattr(self, key)):
                raise ValueError(f"{key} must be a colour such as #0d2a4a or white; got {getattr(self, key)!r}")
        for key in ("dna_color", "rna_color"):
            if not is_color_like(getattr(self, key)):
                raise ValueError(f"{key} must be a colour such as #8c564b or brown; got {getattr(self, key)!r}")
        if self.na_backbone not in NA_BACKBONES and not is_color_like(self.na_backbone):
            raise ValueError(
                f"na_backbone must be {', '.join(NA_BACKBONES)} or a colour such as #8c564b; got {self.na_backbone!r}"
            )
        backbone_overrides(self.backbone_colors)
        if self.element_colors or self.element_widths:
            from .elstyle import colours, widths

            colours(self.element_colors)
            widths(self.element_widths)
        parse_selection(self.hbonds)
        if not is_color_like(self.hbond_color):
            raise ValueError(f"hbond_color must be a colour such as #d020f8 or teal; got {self.hbond_color!r}")
        parse_interactions(self.interactions)
        parse_between(self.interactions_between)
        for key in ("hbond_max", "interaction_max"):
            value = getattr(self, key)
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise ValueError(f"{key} must be a whole number of 1 or more; got {value!r}")
        if not re.fullmatch(r"auto|all|none|[a-z-]+(,[a-z-]+)*", self.uniprot_sites):
            raise ValueError(
                f"uniprot_sites must be auto, all, none or types like active,binding; got {self.uniprot_sites!r}"
            )
        if not re.fullmatch(r"auto|all|none|[A-Za-z0-9]{1,5}(,[A-Za-z0-9]{1,5})*", self.ligands):
            raise ValueError(f"ligands must be auto, all, none or residue codes like HEM,ZN; got {self.ligands!r}")
        if not re.fullmatch(r"none|asu|protomer|[A-Za-z0-9]+(,[A-Za-z0-9]+)*", self.highlight):
            raise ValueError(f"highlight must be none, asu, protomer or chains like A,B; got {self.highlight!r}")
        for key in SCALES:
            if not getattr(self, key) > 0:
                raise ValueError(f"{key} must be a positive number; got {getattr(self, key)!r}")
        return self


THEMES = {
    "publication": Style(),
    "minimal": Style(fill="outline", helix_shading="none", loop_width=0.8, na_style="block"),
    "print": Style(
        palette="greys",
        fill="pale",
        helix_shading="none",
        na_style="block",
        na_backbone="modality",
        dna_color="#4d4d4d",
        rna_color="#808080",
        hbond_color="#b3b3b3",
        domain_colours=False,  # greys stay greys; domain_colours=true asks for the domain tones
    ),
    "presentation": Style(loop_width=1.6, font_scale=1.4, helix_shading="gloss", loops="curved", na_style="ribbon"),
    "cartoon": Style(loops="curved", helix_shading="gloss", palette="tol-bright", na_style="ribbon"),
    "rainbow": Style(color_by="sequence", helix_shading="gloss"),
    "shaded": Style(color_by="shade"),
    "richardson": Style(color_by="sstype", helix_shading="depth", loops="curved"),
    "flexibility": Style(color_by="bfactor"),
    "hydropathy": Style(color_by="hydropathy"),
    "blueprint": Style(
        background="#0d2a4a",
        ink="#e8f1ff",
        palette="blueprint",
        fill="outline",
        helix_shading="none",
        loop_width=0.9,
        dna_color="#e8743b",
        rna_color="#a06cd5",
        hbond_color="#989890",
        domain_colours=False,  # its pale palette for the dark page; domain_colours=true asks for the domain tones
    ),
    "conservation": Style(color_by="conservation", loop_color="residue"),
    "alphafold": Style(color_by="plddt", loop_color="residue", loop_width=1.3),
    "goodsell": Style(palette="tol-bright", fill="pale", helix_shading="none", loop_width=1.3, sheet_panels=False),
    "journal": Style(palette="tol-muted", loop_width=0.8, font_scale=0.9, rna_color="#0070a0"),
    "trace": Style(color_by="shade", loop_color="element", loop_arrows=True),
}
PRESETS = THEMES  # earlier name
_TYPES = {f.name: f.type for f in fields(Style)}
THEME_KEYS = tuple(k for k in _TYPES if k not in LAYOUT_KEYS)


def _coerce(key: str, value):
    key = _KEY_ALIASES.get(key, key)
    if key not in _TYPES:
        raise ValueError(f"unknown style key {key!r}; valid keys: {', '.join(_TYPES)}")
    kind = _TYPES[key]
    value = _ALIASES.get(key, {}).get(value, value)
    if yaml_off(key, value) is not value:  # unquoted `off` in a YAML file
        return yaml_off(key, value)
    if kind == "bool":
        if isinstance(value, bool):
            return value
        text = str(value).strip().lower()
        if text in ("true", "yes", "on", "1"):
            return True
        if text in ("false", "no", "off", "0"):
            return False
        raise ValueError(f"{key} must be true or false; got {value!r}")
    if kind == "int":
        try:
            number = float(value)
            if number != int(number):
                raise ValueError
        except (TypeError, ValueError, OverflowError):
            raise ValueError(f"{key} must be a whole number; got {value!r}") from None
        return int(number)
    if kind == "float":
        try:
            return float(value)
        except (TypeError, ValueError):
            raise ValueError(f"{key} must be a number; got {value!r}") from None
    return str(value)


def resolve_style(
    theme: str | None = None, style_file: str | Path | None = None, overrides: list[str] | tuple[str, ...] = ()
) -> Style:
    """Theme (or the file's `theme:`), then the file's keys, then key=value overrides; validated."""
    settings: dict = {}
    if style_file is not None:
        loaded = read_yaml(Path(style_file).read_text(encoding="utf-8"), "style", str(style_file)) or {}
        if not isinstance(loaded, dict):
            raise ValueError(f"{style_file}: a style file is a mapping of key: value")
        named = loaded.pop("theme", None) or loaded.pop("preset", None)
        loaded.pop("preset", None)
        theme = theme or named
        settings.update({_KEY_ALIASES.get(k, k): _coerce(k, v) for k, v in loaded.items()})
    name = theme or "publication"
    if name not in THEMES:
        raise ValueError(f"unknown theme {name!r}; choose from {', '.join(THEMES)}")
    for item in overrides:
        if "=" not in item:
            raise ValueError(f"style override {item!r} must be key=value")
        key, value = item.split("=", 1)
        settings[_KEY_ALIASES.get(key.strip(), key.strip())] = _coerce(key.strip(), value.strip())
    return replace(THEMES[name], **settings).validate()


def describe(style: Style) -> str:
    return "\n".join(f"{k}: {v}" for k, v in asdict(style).items())
