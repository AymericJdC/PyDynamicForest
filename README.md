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

## The model

The state is the density $u(t, h, d)$ of trees of height $h$ and DBH $d$
(both normalised to $[0, 1]$ by physical scales, e.g. 50 m for the height).
Its evolution is

$$
\partial_t u + \partial_h\big(S[u]\, g_h\, u\big) + \partial_d\big(S[u]\, g_d\, u\big)
= \nabla \cdot (D \nabla u) - K\,\big(1 - S[u]\big)\, u ,
$$

with no flux through the boundary of the size domain, where

- $S[u](t, h, d) = \frac{1}{N(t)} \int_0^h \int_0^d u(t, h', d')\, \mathrm{d}d'\, \mathrm{d}h'$
  is the **status** of a tree: the proportion of the $N(t)$ trees of the stand
  that are smaller in both height and DBH (non-local size hierarchy);
- $g_h$ and $g_d$ are the potential height and DBH growth velocities, reduced
  for suppressed trees by the factor $S[u]$;
- $K\,(1 - S[u])$ is the mortality rate, larger for suppressed trees;
- $D$ is a small diffusion coefficient.

The scheme is semi-implicit on a regular grid: explicit upwind transport,
implicit diffusion and mortality. The article gives the mathematical analysis
of the model (well-posedness).

## Installation

Python 3.11 or later. From the repository root:

    python -m pip install -e ".[dev]"

or, with conda:

    conda env create -f environment.yml
    conda activate pydynamicforest
    python -m pip install -e ".[dev]"

## Reproducing the results of the article

    python -m studies.ecouves_a5.run_all --config CONFIG.toml --data-dir DATA --output-dir OUT --with-sensitivity

`DATA` is the folder of the two tables of the Écouves A5 dataset (see
[Data](#data)), and `CONFIG.toml` only needs the values that differ from
`studies/ecouves_a5/config.toml`, usually the names of these files:

```toml
[data]
trees = "ecouves_a5_tree_inventories.csv"
measured_heights = "ecouves_measured_heights.csv"
```

For a quick check, `--grid-nodes 40` runs the pipeline on a coarse grid. The main trajectory on the 313×313 grid takes about 1 min,
the bootstrap about 4 min and the grid and sensitivity studies about 20 min.
`OUT/manifest.json` records the configuration, the code version, the library
versions and the SHA-256 checksums of the inputs and of every output.

The steps, options and outputs are described in
[`studies/ecouves_a5/README.md`](studies/ecouves_a5/README.md).

## Using the model

A simulation needs three objects, built here from a configuration dict:

```python
from examples.baseline import short_config
from pydynamicforest.config import context_from_config, initial_condition_from_config, parameters_from_config
from pydynamicforest.solver import simulate

config = short_config()                     # 10 x 10 grid, stand age 18 to 20
x0 = initial_condition_from_config(config)  # initial density (truncated Gaussian)
p = parameters_from_config(config)          # growth, mortality, diffusion, grid, time step
c = context_from_config(config)             # stand ages and states to store

results = simulate(x0, p, c)

ts = results.time_series                    # diagnostics at every time step
print(ts.ages[-1], ts.total_mass[-1], ts.top_height[-1])  # 20.0, ~2039 trees/ha, ~11.5 m
U = results.final_state.U                   # final density on the grid
states = results.observations               # states at the requested ages
```

[`examples/baseline.py`](examples/baseline.py) contains the complete,
commented configuration (initial state, coefficient laws, grid, time step,
solver, outputs). To build another scenario, copy it and change the values.
Other coefficient laws are functions of `(t, h, d)` wrapped in a
`CoefficientLaw` (`pydynamicforest.types`); `parameters_from_config` in
`pydynamicforest/config.py` shows how the default ones are built. The example
can also be run as a script, which writes the results and the standard
figures:

    python -m examples.baseline --short --output-dir outputs/short   # a few seconds
    python -m examples.baseline --output-dir outputs/baseline        # stand age 18 to 69

The solver is chosen from the numerical parameters and can be overridden with
`simulate(x0, p, c, solver_name=...)`: `"sparse"` (default), `"dense"` (small
grids only), `"vectorised"` or `"vectorised_cg"` (conjugate gradient, for
large grids).

## Repository structure

    pydynamicforest/       model, solvers, observation operators, diagnostics
    studies/ecouves_a5/    reproducible pipeline of the article
    examples/              example of use of the model
    tests/                 test suite
    legacy/                original script of the model, kept unchanged

The development versions, notes and audits that led to this version are kept
in version 1.0.0 (tag `v1.0.0`).

## Tests

    python -m pytest tests                        # fast tests (run in CI)
    python -m pytest tests -m "slow or not slow"  # all tests

The regression tests check that the package reproduces the original script on
small reference cases, and the pipeline tests run `studies/ecouves_a5` on
synthetic data.

## Data

The individual-tree records of the Écouves A5 trial come from the GIS
Coopérative de données sur la croissance des peuplements forestiers (GIS
Coop). The two tables used by the pipeline (tree inventories of plot A5, and
measured circumference–height pairs of plots A1, A2 and A5) are deposited in
Recherche Data Gouv (Data INRAE); the DOI will be given here. No empirical
data is stored in this repository.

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
