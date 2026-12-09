# Unseen validation: 20,000 random PDB entries (foldmap 1.0.1)

The validation reported in the README, on the website and in the preprint. Two disjoint random samples of 10,000 PDB
entries were drawn from the RCSB list of the day, excluding 1,711 entries identified as used in development (PDB
identifiers in the file names and reports of foldmap's tests and validation folders and in the local structure cache) (sample 1: seed 20261204; sample 2: seed 20261205, which also excludes sample 1).
Sample 1 revealed one defect (symmetry copies reconciled into overlapping elements, 6BFT and 5H7X), fixed before
sample 2 was drawn; sample 2 was held out from all work on the code. Both samples were then run once, with the released
version 1.0.1 (commit 9124231) and default settings, 90 s per entry, 64 entries in parallel on one core each. This
folder and the runner were added after the release (they are in the repository from 1.0.2 on, not in the 1.0.1 archive).

| File | What it holds |
| --- | --- |
| `sample1/`, `sample2/` | One folder per sample |
| `*/sample_ids.json` | The 10,000 PDB IDs, the seed, and how many IDs were excluded before sampling |
| `*/meta.json` | foldmap version and commit, host, Python, start time, workers, time limit |
| `*/results.jsonl.gz` | One JSON line per entry (fields below) |
| `*/summary.json` | Aggregates written by the runner |
| `timeout_chains.json` | Polymer chain count (RCSB Data API) of each entry over the time limit |

The runner is [`scripts/unseen_validation.py`](../../../scripts/unseen_validation.py):

```bash
# with the version measured importable: pip install foldmap==1.0.1, or a checkout of tag v1.0.1
python scripts/unseen_validation.py --ids-file docs/validation/unseen20k/sample2/sample_ids.json \
    --out OUT --commit "$(git rev-parse HEAD)" --workers 64 --timeout 90 \
    --mkdssp /path/to/mkdssp --rnapolis /path/to/python-with-rnapolis
```

The two reference comparisons need mkdssp 3.1.2 and the RNApolis annotator 0.16.17 (`--mkdssp`, `--rnapolis`, or
`$MKDSSP`, `$NA_RNAPOLIS_PYTHON`); without them `dssp_agree` and `na_f1` stay empty, with a warning.

## Per-entry fields

- `status`: `ok` (drawn), `skipped_expected` (declined: Cα-only or no complete backbone), `timeout`, `error`,
  `download_error`.
- `t`: seconds to read, lay out and draw (download, writing files and the checks excluded; the 90 s limit includes
  the checks). `n_sse`, `n_stems`, `n_chains`: elements, stems and chains drawn.
- `eo`: overlapping element pairs. `tc`: colliding text pairs; `tc_sample`: the first three.
- `sci_fails`: failed structural consistency checks (S1–S4, S6; S5, domains against CATH, is not run here) with
  examples. `fallbacks`: routing fallbacks taken.
- `dssp_agree`: fraction of residues with the same secondary structure as mkdssp 3.1.2 (empty when the comparison
  failed or reached the time limit; the entry is kept).
- `na_f1`: F1 of canonical base pairs against the RNApolis annotator.
- `rho3`: Spearman ρ between 3D and figure distances of all element pairs (centroids); `rho3_proj`: the same with the
  elements projected through the figure's frame before layout; `rho3_seq`: the same with the elements on a line in
  sequence order (chains in file order).
- `frame`: the projection frame used.
