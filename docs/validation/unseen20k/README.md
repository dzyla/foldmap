# Unseen validation: 20,000 random PDB entries (foldmap 1.0.1)

The validation reported in the README, on the website and in the preprint. Two disjoint random samples of 10,000 PDB
entries were drawn from the RCSB list of the day, excluding the 1,711 entries used anywhere in foldmap's tests,
documentation or earlier validation (sample 1: seed 20261204; sample 2: seed 20261205, which also excludes sample 1).
Sample 1 revealed one defect (symmetry copies reconciled into overlapping elements, 6BFT and 5H7X), fixed before
sample 2 was drawn; sample 2 was held out from all work on the code. Both samples were then run once, with the released
version 1.0.1 (commit 9124231) and default settings, 90 s per entry, 64 entries in parallel on one core each.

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
python scripts/unseen_validation.py --ids-file docs/validation/unseen20k/sample2/sample_ids.json \
    --out OUT --commit "$(git rev-parse HEAD)" --workers 64 --timeout 90
```

## Per-entry fields

- `status`: `ok` (drawn), `skipped_expected` (declined: Cα-only or no complete backbone), `timeout`, `error`,
  `download_error`.
- `t`: seconds to draw and check (download excluded). `n_sse`, `n_stems`, `n_chains`: elements, stems and chains drawn.
- `eo`: overlapping element pairs. `tc`: colliding text pairs; `tc_sample`: the first three.
- `sci_fails`: failed science checks (S1–S6) with examples. `fallbacks`: routing fallbacks taken.
- `dssp_agree`: fraction of residues with the same secondary structure as mkdssp 3.1.2.
- `na_f1`: F1 of canonical base pairs against the RNApolis annotator.
- `rho3`: Spearman ρ between 3D and figure distances of all element pairs (centroids); `rho3_proj`: the same with the
  elements projected through the figure's frame before layout; `rho3_seq`: the same with the elements on a line in
  sequence order (chains in file order).
- `frame`: the projection frame used.
