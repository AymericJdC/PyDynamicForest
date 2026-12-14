# PyDynamicForest

PyDynamicForest simulates the dynamics of a forest stand described by a tree
density structured by height and diameter at breast height (DBH), with a
non-local size hierarchy (the growth of a tree depends on its status in the
stand). The equation is solved by a semi-implicit finite-difference scheme.

It is the code of the article

> A. Jacob de Cordemoy, J. Sainte-Marie and T. Takahashi,
> *A well-posed height–diameter population model of forest stand dynamics
> with a non-local size hierarchy*, submitted to the Journal of Mathematical
> Biology.

All numerical results of this article (completion of missing heights,
calibration, simulation of the Écouves A5 stand from 1985 to 2020,
sensitivity analyses, Figures 1–3 and the tables of Online Resource 1) are
produced by the pipeline `studies/ecouves_a5`.

## Installation

Python 3.11 or later. From the repository root:

    python -m pip install -e ".[dev]"

or, with conda:

    conda env create -f environment.yml
    conda activate pydynamicforest
    python -m pip install -e ".[dev]"

## Reproducing the results of the article

    python -m studies.ecouves_a5.run_all --config CONFIG.toml --data-dir DATA --output-dir OUT --with-sensitivity

`DATA` contains the two tables of the Écouves A5 dataset (tree inventories of
plot A5 and measured circumference–height pairs). `CONFIG.toml` only needs the
values that differ from `studies/ecouves_a5/config.toml`, usually the names of
the input files. The main trajectory on the 313×313 grid takes about 1 min,
the bootstrap about 4 min and the grid and sensitivity studies about 20 min.
`OUT/manifest.json` records the configuration, the code version, the library
versions and the SHA-256 checksums of the inputs and of every output.

The steps, options and outputs are described in
[`studies/ecouves_a5/README.md`](studies/ecouves_a5/README.md).

## Using the model

The general simulation API is

```python
from pydynamicforest.solver import simulate

results = simulate(x0, p, c)
```

where `x0` is an `InitialCondition` (initial density on the grid), `p` a
`Parameters` object (coefficient laws, grid, time step), `c` a
`SimulationContext` (stand ages, outputs) and `results` a `SimulationResults`
object. The solver is chosen from the numerical parameters and can be
overridden (`solver_name="dense"`, `"sparse"`, `"vectorised"` or
`"vectorised_cg"`).

`simulations/baseline/` is a complete example: a configuration (`config.py`)
and the builders of `x0`, `p` and `c`. It can be run from the command line:

    pydf-run-baseline --preset short-debug --output-dir outputs/short_debug
    pydf-run-baseline --preset baseline --full --progress --output-dir outputs/baseline
    pydf-plot-observations --input-dir outputs/baseline
    pydf-plot-diagnostics --input-file outputs/baseline/time_series.csv

`pydf-run-baseline --help` lists the options (grid, time step, observation
ages, solver).

## Repository structure

    pydynamicforest/       model, solvers, observation operators, diagnostics
    studies/ecouves_a5/    reproducible pipeline of the article
    simulations/baseline/  example scenario
    scripts/               command-line tools (baseline run and plots)
    tests/                 test suite
    legacy/                original script of the model, kept unchanged

The development versions, notes and audits that led to this version are kept
in the git history (tag `v1.0.0-jomb-submission`).

## Tests

    python -m pytest tests                        # fast tests (run in CI)
    python -m pytest tests -m "slow or not slow"  # all tests

The regression tests check that the package reproduces the original script on
small reference cases, and the pipeline tests run `studies/ecouves_a5` on
synthetic data.

## Data

The individual-tree records of the Écouves A5 trial come from the GIS
Coopérative de données sur la croissance des peuplements forestiers (GIS
Coop). No empirical data is stored in this repository.

## Citation

See [`CITATION.cff`](CITATION.cff), also available through the "Cite this
repository" button of GitHub.

## Authors

- **Aymeric Jacob de Cordemoy**: original implementation of the model.
- **Julien Sainte-Marie**: modular reimplementation and pipeline of the article.

Scientific supervision: Julien Sainte-Marie, Takeo Takahashi and
Jean-Daniel Bontemps.

## Acknowledgements

This work was supported by the interdisciplinary programme ARTEMIS of Lorraine
Université d'Excellence (ANR-15-IDEX-04-LUE).

## License

GNU Lesser General Public License v3.0 or later (`LGPL-3.0-or-later`), see
[`LICENSE`](LICENSE).
