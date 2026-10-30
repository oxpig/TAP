```text
#######################################################################################

                      __/\\\\\\\\\\\\\\___/\\\\\\\\____/\\\\\\\\\\____
                       _\///////\\/////__/\\\\\\\\\\\__\//////////\\___
                        _______\/\\______/\\/////////\\_\/\\_____\/\\___
                         _______\/\\_____\/\\_______\/\\_\/\\\\\\\\\/____
                          _______\/\\_____\/\\\\\\\\\\/\\_\/////////______
                           _______\/\\_____\/\\/////////\\_\/\\____________
                            _______\/\\_____\/\\_______\/\\_\/\\____________
                             _______\/\\_____\/\\_______\/\\_\/\\____________
                              _______\///_____\///_______\///_\///____________


                                     THE THERAPEUTIC ANTIBODY PROFILER

#######################################################################################
```

<div align="center">

# The Therapeutic Antibody Profiler

</div>

## About

The Therapeutic Antibody Profiler (TAP) flags antibody variable domains whose
properties are unusual among clinical-stage therapeutics.  It models a paired
heavy and light chain with [ABodyBuilder2](https://github.com/oxpig/ImmuneBuilder),
and compares five metrics with their distributions across the variable regions
of post-Phase-I clinical-stage therapeutics:

| Metric | Abbreviation | From |
| --- | --- | --- |
| Total IMGT CDR length | L | The sequence |
| Patches of surface hydrophobicity | PSH | The model |
| Patches of positive charge | PPC | The model |
| Patches of negative charge | PNC | The model |
| Structural Fv charge symmetry parameter | SFvCSP | The model |

Each metric is flagged green, amber (in the extremes of the clinical-stage
distribution) or red (beyond it).  The thresholds are defined in
[`thresholds.py`](src/tap_developability/thresholds.py).  TAP also reports the
CDR sequences and the model's sequence liabilities.

TAP was developed in the _Oxford Protein Informatics Group_
([OPIG](https://opig.stats.ox.ac.uk/)), Department of Statistics, University of
Oxford.

**Authors**

* Matthew I. J. Raybould (University of Oxford)
* Claire Marks (University of Oxford)
* Konrad Krawczyk (University of Oxford)
* Bruck Taddese (AstraZeneca)
* Jaroslaw Nowak (University of Oxford)
* Alan P. Lewis (GSK)
* Alexander Bujotzek (Roche)
* Jiye Shi (UCB)
* Charlotte M. Deane (University of Oxford)

## Citing this work

If you use TAP, please cite
[the paper](https://doi.org/10.1073/pnas.1810576116):

```tex
@article{raybould2019,
  title={Five computational developability guidelines for therapeutic antibody profiling},
  author={Raybould, Matthew I. J. and Marks, Claire and Krawczyk, Konrad and Taddese, Bruck and Nowak, Jaroslaw and Lewis, Alan P. and Bujotzek, Alexander and Shi, Jiye and Deane, Charlotte M.},
  journal={Proceedings of the National Academy of Sciences},
  volume={116},
  number={10},
  pages={4025--4030},
  year={2019},
  doi={10.1073/pnas.1810576116}
}
```

## Web tool

TAP is also available as a web application, as part of
[SAbPred](https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/sabpred/tap).

## Installation

TAP is distributed through [Bioconda](https://bioconda.github.io/):

```bash
conda install -c conda-forge -c bioconda tap-developability
```

TAP depends on [ANARCI](https://github.com/oxpig/ANARCI) and HMMER from
Bioconda, and on [ABodyBuilder2](https://github.com/oxpig/ImmuneBuilder),
[antibody-utils](https://github.com/oxpig/antibody-utils) (which numbers
sequences with [ANARCII](https://github.com/oxpig/ANARCII)), DSSP and FreeSASA.
Do not install the `anarci` package from PyPI, which is not an official release.

ABodyBuilder2 downloads its trained weights on first use.  Conda installs a
CUDA-enabled PyTorch where it detects a GPU, and a CPU-only one otherwise.

## Usage

For a single antibody, with its heavy and light chains separated by `/`:

```bash
TAP --name my_antibody --output my_antibody_output --seq [heavy chain]/[light chain]
```

For multiple antibodies in a FASTA file, with each record's heavy and light
chains separated by `/`:

```bash
TAP --output /path/to/output/directory --file /path/to/sequences.fasta --ncores 4
```

TAP models each antibody with ABodyBuilder2, then writes its results to the
output directory: a log for each antibody, a JSON summary of the metrics and
their flags (`TAP_Results_SingleSeqEntry_[name].json` or
`TAP_Results_Multientry.json`), and the models, their modelling details and
their sequence liabilities in `Final_Models/`.  With `--web`, it also writes the
data for the plots shown by the web application.

To profile antibody models that you already have:

```bash
TAP --output /path/to/output/directory --models /path/to/models
```

The models must be numbered in IMGT, with the heavy chain as chain H and the
light chain as chain L, as ABodyBuilder2 writes them, and without hydrogen
atoms.  TAP writes the metrics for every model to `TAP_Results_Multientry.json`,
and writes annotated copies of the models, and `Final_Models/` and `tmp/`
directories, into the models' directory.

The thresholds were calibrated with the Kyte & Doolittle hydrophobicity scale,
which is the default (`--hscale 0`).  For more options and information, run
`TAP --help`.

## Development

To set up a development environment with Conda (or Mamba/Micromamba), in the
repository:

```bash
conda env create -f environment.yml
conda activate tap
pip install --no-deps --editable .
```

Run the tests with `pytest`.  The slow end-to-end test, which models an
antibody with ABodyBuilder2, is skipped unless you run `pytest --runslow`.  Lint
with `ruff check`, and install the pre-commit hooks with
`uvx pre-commit install`.

`scripts/compare_sasa.py` compares the surface metrics for a directory of models
with those of another version of TAP, such as one from before `psa` was replaced
with FreeSASA.

### Releasing

Bump the version, which commits the change and makes a signed tag, then push
it:

```bash
uvx bump-my-version bump patch  # Or minor, or major.
git push --follow-tags
```

For each version tag, GitHub Actions runs the tests and makes a GitHub release
with a signed source distribution.  The Bioconda bot then updates the recipe.
