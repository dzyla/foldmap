# Changelog

All notable changes to foldmap. Versions follow [semantic versioning](https://semver.org); each release is archived
on Zenodo with its own DOI.

## 1.0.2 (2026-12-09)

Adds editing by dragging. Default figures are unchanged from 1.0.1.

- **Editing by dragging** (app, `foldmap interactive`): drag an element to move it alone, Shift-drag to move its block
  (a sheet, a helix bundle, a row), drop it on another element to swap the two (or, in different blocks, their
  blocks). New `--move-element REF=DX,DY` and the layout file's `move_element` edit.
- **Fixes to editing**: a drop is read under the pointer before the dragged element takes events again, so swaps work
  in both directions; the preview swaps blocks as the redraw does; an element moved onto a neighbour of its own sheet
  or block is taken off it; repeated moves of one element add up in the saved layout file, as when drawn.
- **Validation runner**: `--repo`, `--mkdssp` and `--rnapolis` no longer default to the author's paths (`$MKDSSP`,
  `$NA_RNAPOLIS_PYTHON`), and a missing reference program is reported; local paths removed from the records.
- **Documentation**: README and website rewritten. The website shows the layout as an animation from the projected
  element positions to the final figure, the complexes from the preprint, and the validation results, computed at build
  time from the sample lists and per-entry results now in `docs/validation/unseen20k` (runner:
  `scripts/unseen_validation.py`). README gallery re-rendered with 1.0.1.
- **Website**: the animation advances only while the page is visible, loops, and with reduced motion starts at the
  projection and plays on request.
- **Metadata**: the package, citation and archive title no longer call the figures publication-grade
  ("foldmap: topology diagrams of proteins and nucleic acids from 3D structures").

## 1.0.1 (2026-12-06)

The release the foldmap preprint describes. Its validation (two disjoint samples of 10,000 unseen PDB entries) was
run at this tag.

- **Symmetry**: a partial symmetry take that would make two elements of one copy overlap is undone, so the copy keeps
  its overlap-free shape (6BFT, 5H7X).
- **Nucleic acids**: letters in crowded ribozyme junctions search an inner ring and clear forced tertiary ties
  (9XRD, 9QU0); RNA-only entries no longer lock the contacts view; the modified-base N9 check and a tie-end text collision are fixed.
- **Membranes**: two-fold membrane dimers no longer jam when their face rows are made symmetric (12XG).
- **Helix bundles**: parallel helices joined by a crossover loop keep their 3D end-to-end distance as slack, so
  four-helix bundles such as ferritin stay side by side (29XX, 7A4M). A symmetry copy's loop takes its root copy's
  slack, so copies whose geometry differs by a fraction of an ångström are drawn alike (6JLN).
- **Colour**: DNA and RNA chains get distinct per-chain colours by default; every `color_by` mode applies to them.
- **Speed**: the dense layout energy reuses its sparse-gradient buffers (about 2× on 250+ element complexes, results
  identical to the last bit).
- **Packaging**: first release on PyPI (`pip install foldmap`); changelog added, and each GitHub release (and so its
  Zenodo record) carries its section of it.

Known issue: in the 8VWQ ribosome, one stem's first-pair numbers (block style) meet a single-strand run, a text
collision that came with 1.0.0 (`test_block_numbers_keep_off_the_strands_leaving_their_stems_ends`, marked xfail).

## 1.0.0 (2026-12-04)

- Older PDB v2 RNA naming (`C1*`, `O3*`, `O1P`) is read.
- Nucleic-acid contact maps (`C1′–C1′`, `CA–C1′`) in the interactive viewer.
- New stem styles: `bases` (base-coloured half-rungs) and `beads` (circular nucleotide badges).
- Stability classifier set to Production/Stable; documentation updated.

## 0.2.0 (2026-10-28)

The frozen release of the first validation campaign: random PDB samples, the nucleic-acid campaign, homologue maps,
the constant inventory and the sensitivity analysis, all recorded under `docs/validation/`.

## 0.1.0 (2026-10-12)

First public release.
