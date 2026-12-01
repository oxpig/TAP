# Contributing to TAP

Thank you for helping.  This guide covers setting up a development environment,
the conventions the code follows, and how changes are reviewed and released.

## Setting up

You need Conda (or Mamba/Micromamba) and Git.  TAP depends on ANARCI and HMMER,
which come from [Bioconda](https://bioconda.github.io/), so the development
environment is a Conda environment, not a virtual environment:

```console
git clone https://github.com/oxpig/TAP.git
cd TAP
conda env create -f environment.yml
conda activate tap
pip install --no-deps --editable .
```

`environment.yml` pins every package's version.  Dependabot proposes updates
weekly.  Don't install the `anarci` package from PyPI, which is not an official
release.

### pre-commit hooks

```console
uvx pre-commit install
```

This runs Ruff and some basic checks before each commit.  Pull requests are also
checked by [pre-commit.ci](https://pre-commit.ci/), which pushes any automatic
fixes to the branch.

Git cannot install hooks for you when you clone a repository.  To have
pre-commit hooks installed automatically in every repository you clone or
initialise from now on, install pre-commit as a tool and configure a Git
template directory, once per machine:

```console
uv tool install pre-commit
git config --global init.templateDir ~/.git-template
pre-commit init-templatedir ~/.git-template
```

Repositories without a `.pre-commit-config.yaml` are unaffected.  Existing
clones still need `pre-commit install`.

## Running the tests

```console
pytest
```

ABodyBuilder2 isn't deterministic, so the regression tests run on three fixed,
hydrogen-free ABodyBuilder2 models in `tests/data/models/`, not on fresh models.
The slow end-to-end test, which models an antibody with ABodyBuilder2 as the
SAbPred web application does, only runs with:

```console
pytest --runslow
```

ABodyBuilder2 downloads its trained weights from Zenodo the first time it runs.

CI runs the fast tests on every pull request: on the pinned environment, and on
the oldest and newest supported Python versions (3.11 and 3.14) with the latest
packages that Conda can solve for.  It runs the slow test on pushes to `master`
and before every release.  Python 3.15 will be added once FreeSASA and gemmi
have conda-forge builds for it.

`scripts/compare_sasa.py` compares the surface metrics for a directory of models
with those of another version of TAP, such as one from before `psa` was replaced
with FreeSASA.

## Conventions

- **Python:** 3.11 or later.
- **Style:** Ruff checks for syntax errors and undefined names only, for now;
  see `[tool.ruff]` in `pyproject.toml`.  Tidy legacy code as you touch it,
  and broaden the rule set as the code allows.
- **Interface:** the SAbPred web application runs `TAP` and reads its outputs
  from fixed paths, so don't change the command's options or the output layout
  without a matching change to SAbPred.
- **Thresholds:** the flag thresholds in `thresholds.py` are calibrated on the
  variable regions of clinical-stage therapeutics.  Change them only with that
  calibration, and say where the new values come from.
- **Behaviour changes:** a change that alters any metric or flag needs a test
  that pins the new value, and an explanation, with examples, in the pull
  request.

## Proposing a change

Make your change on a branch from `master`, with tests, and open a pull request.
Describe the change itself in the pull request, relative to `master`.

`master` is protected: changes reach it through pull requests, which need one
approving review and are squash merged.  A pull request can be merged once the
**All checks** job and pre-commit.ci pass.

Record each user-facing change under "Unreleased" in `CHANGELOG.md`, in the
pull request that makes it.

## Releasing

Maintainers release from an up-to-date `master`:

```console
uvx bump-my-version bump patch   # or minor, or major
git push --follow-tags
```

bump-my-version updates the version in `pyproject.toml` and `CITATION.cff`,
turns "Unreleased" in `CHANGELOG.md` into a heading for the new version,
commits, and creates a signed `v*` tag.  Pushing the tag runs the release
workflow:

1. It runs all the tests, including the slow one.
2. It builds the distributions and publishes them to PyPI.
3. It creates a GitHub release, with Sigstore signatures and the changelog entry
   as its notes.

Zenodo then archives the release and mints its DOI, and the Bioconda bot opens
a pull request to update the `tap-developability` recipe.

To try a release without publishing it, run the release workflow by hand from
the repository's **Actions** tab, which publishes to TestPyPI instead.
