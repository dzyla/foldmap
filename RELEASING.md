# Releasing foldmap

## One-time setup (done once per repository)

- **PyPI**: on pypi.org, *Your account → Publishing → Add a new pending publisher*: project `foldmap`, owner
  `dzyla`, repository `foldmap`, workflow `release.yml`, environment `pypi`. Then set the repository variable:
  `gh variable set PUBLISH_PYPI --body true`.
- **Zenodo**: on zenodo.org, log in with GitHub, *Settings → GitHub*, switch `dzyla/foldmap` on. Zenodo reads
  `.zenodo.json` and mints a DOI for every GitHub release created after that.

## Each release

A release is made by pushing a version tag. Do not publish a release from the GitHub web UI: the workflow creates
the GitHub release itself, last, after every gate has passed (`.github/workflows/release.yml`).

1. Set `foldmap.__version__` (`src/foldmap/__init__.py`), `CITATION.cff` and `.zenodo.json` to the new version, add
   its entry to `CHANGELOG.md`, commit, and push to `main`. Wait for
   that commit's tests and determinism runs to pass.
2. Tag that commit and push the tag:

       git tag vX.Y.Z
       git push origin vX.Y.Z

3. The release workflow then runs, in this order. Any failure stops everything after it:
   1. **check-tag**: the tag names the package's version (`scripts/check_release.py`);
   2. **tests** (`tests.yml`) and **determinism** (`determinism.yml`: every committed test structure drawn on Linux,
      macOS and Windows, and the figures compared), both on the tagged commit;
   3. **build**: the sdist and the wheel;
   4. **publish** to PyPI by trusted publishing, when the repository variable `PUBLISH_PYPI` is `true`;
   5. **github-release**: the GitHub release, with the built files attached. Zenodo archives the release and mints
      its DOI only now, so a release that failed a gate is never archived.

If a gate fails, fix the problem on `main`, delete the tag (`git push --delete origin vX.Y.Z`, `git tag -d vX.Y.Z`),
and tag the fixed commit with a new version. No release exists yet at that point, so nothing has to be withdrawn.

## The paper's release

The preprint describes release 1.0.1 (tag v1.0.1, commit 9124231). Its validation, two disjoint random samples of
10,000 PDB entries run once at that tag, is in `docs/validation/unseen20k` (runner `scripts/unseen_validation.py`);
the scripts that produce the paper's numbers, tables and figures from those records are in the preprint's
Supplementary Data. A later release changes neither: the paper keeps citing 1.0.1 by its version DOI. Release
1.0.2 adds editing by dragging; its default figures are the same as 1.0.1's (the SVGs of the 218 structures in the
development cache were compared byte for byte, without the version string).
