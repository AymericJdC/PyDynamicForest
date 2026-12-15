# PyDynamicForest

PyDynamicForest simulates the dynamics of a forest stand described by a tree
density structured by height and diameter at breast height (DBH), with a
non-local size hierarchy (the growth of a tree depends on its status in the
stand). The equation is solved by a semi-implicit finite-difference scheme.

It is the code of the article

> A. Jacob de Cordemoy, J. Sainte-Marie and T. Takahashi,
> *Beyond stand-level variables: a well-posed height–diameter model of forest
> dynamics with non-local competition*, submitted to the Journal of Mathematical
> Biology.

The numerical results of this article (completion of missing heights,
calibration, simulation of the Écouves A5 stand from 1985 to 2020,
sensitivity analyses, Figures 2–4 and the tables of Online Resource 1 except
Table S5) are produced by the pipeline `studies/ecouves_a5`.

## The model

The state is the density $u(t, h, d)$ (trees per hectare per unit of
normalised size) of trees of height $H h$ and DBH $\Phi d$, with
$(h, d) \in [0, 1]^2$ and $H$, $\Phi$ the bounds of the size domain. Its evolution is

$$
\partial_t u + \partial_h\big(S[u]\, g_h\, u\big) + \partial_d\big(S[u]\, g_d\, u\big)
= \kappa\, \Delta u - K\,\big(1 - S[u]\big)\, u ,
$$

with no flux through the boundary of the size domain, where

- $S[u](t, h, d) = \frac{1}{N(t)} \int_0^h \int_0^d u(t, h', d')\, \mathrm{d}d'\, \mathrm{d}h'$
  is the **status** of a tree: the proportion of the $N(t)$ trees of the stand
  that are smaller in both height and DBH (non-local size hierarchy);
- $g_h(h) = \frac{c_h}{H}(1 - h)$ and $g_d(d) = \frac{c_\varphi}{\Phi}(1 - d)$
  are the potential growth velocities, reduced for suppressed trees by the
  factor $S[u]$;
- $K\,(1 - S[u])$ is the mortality rate, larger for suppressed trees;
- $\kappa$ is a small constant diffusion coefficient (in physical units, the
  diffusion matrix is $\kappa\,\mathrm{diag}(H^2, \Phi^2)$).

In physical units, the growth of a tree of status $S$ is
$\mathrm{d}h_\text{phys}/\mathrm{d}t = S\, c_h\, (1 - h_\text{phys}/H)$ and
$\mathrm{d}\varphi/\mathrm{d}t = S\, c_\varphi\, (1 - \varphi/\Phi)$: monomolecular growth
towards $H$ and $\Phi$, which are therefore parameters of the model and not
only normalisation scales.

| Article | Meaning | Unit | Code (`config.toml`, `examples/baseline.py`) |
|---|---|---|---|
| $H$, $\Phi$ | bounds of the size domain, asymptotic height and DBH | m | `physical_scales`: `height_scale`, `dbh_scale` |
| $c_h$ | height growth rate of a dominant tree of negligible size | m yr⁻¹ | `height_growth_rate` (`height_growth.physical_rate`) |
| $c_\varphi$ | DBH growth rate of a dominant tree of negligible size | m yr⁻¹ | `dbh_growth_rate` (`dbh_growth.physical_rate`) |
| $K$ | mortality rate of the most suppressed trees | yr⁻¹ | `mortality` |
| $\kappa$ | diffusion coefficient (normalised coordinates) | yr⁻¹ | `diffusion.value` (× `diffusion_scale` in the study) |
| $\gamma$ | exponent of $S$ in height growth (sensitivity analysis) | – | `height_status_exponent` of `ConstantCoefficientStepper`; `[sensitivity] height_status_exponents` |

**Ecological interpretation.** $S \approx 1$ for dominant trees and
$S \approx 0$ for suppressed ones. Dominant trees grow at the full potential
rate and do not die; the most suppressed trees hardly grow and die at the
rate $K$. Mortality depends on the social rank of a tree, not on the absolute
density of the stand. The diffusion represents the variability of growth
between trees of equal status (in the study, $\kappa = 10^{-5}$ yr⁻¹, i.e.
0.025 m² yr⁻¹ in height and 0.1 cm² yr⁻¹ in DBH). There is no recruitment and
no harvest: the number of trees $N$ can only decrease. In the sensitivity
analysis of the article, $S$ is replaced by $S^\gamma$ in height growth only
($\gamma < 1$: suppressed trees keep a larger part of their height growth).

**Numerical scheme.** On a regular grid of $n \times n$ nodes, each time step
computes the status from the current density (cumulative trapezoidal rule),
then solves

$$
\big(I + \Delta t\, L_D + \Delta t\, \mathrm{diag}(K(1 - S^n))\big)\, U^{n+1} = U^n - \Delta t\, T(S^n U^n),
$$

where $T$ is the explicit upwind finite-volume transport of $S u$ (no flux
through the boundary faces) and $L_D$ the 5-point diffusion operator with
homogeneous Neumann conditions. The matrix is symmetric positive definite; it
is solved by sparse LU or by Jacobi-preconditioned conjugate gradient. The
density stays non-negative if the time step satisfies the CFL condition of the
transport. The scheme, its conservation properties and the observation
operators are detailed in [`docs/model.md`](docs/model.md); the article gives
the mathematical analysis of the model (well-posedness).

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

ts = results.time_series                    # stand variables at every time step
print(ts.stand_density[-1], ts.basal_area[-1], ts.dominant_height[-1])  # ~2039 trees/ha, ~24.8 m2/ha, ~12.4 m
U = results.final_state.U                   # final density on the grid
states = results.observations               # states at the requested ages
```

[`examples/baseline.py`](examples/baseline.py) contains the complete,
commented configuration (initial state, coefficient laws, grid, time step,
solver, outputs). To build another scenario, copy it and change the values.
The example can also be run as a script, which writes the results and the
standard figures:

    python -m examples.baseline --short --output-dir outputs/short   # a few seconds
    python -m examples.baseline --output-dir outputs/baseline        # stand age 18 to 69

The linear system of each step is solved directly (`"direct"`, default) or
by conjugate gradient (`"cg"`, faster on large grids), as set in
`p.numerics.linear_solver` or with `simulate(x0, p, c, linear_solver="cg")`.
`simulate` warns if the time step violates the CFL condition of the
transport. The article pipeline uses
`pydynamicforest.scheme.ConstantCoefficientStepper`, which performs the same
steps with the constant part of the matrix assembled once.

### Other coefficient laws

Each coefficient (diffusion, mortality, height and DBH growth) is a
`CoefficientLaw` (`pydynamicforest.types`) wrapping a function of the time
and of the normalised sizes, `f(t, h, d)`; `parameters_from_config` in
`pydynamicforest/config.py` builds the default ones. A law declared with
`state_aware=True` also receives the current density, the derived quantities
(status field, number of trees) and the simulation context, which allows
extensions such as a density-dependent mortality:

```python
from dataclasses import replace
from pydynamicforest.types import CoefficientLaw

def mortality(t, h, d, *, state, derived, context, parameters, node):
    # K (1 - S) N / N_ref: mortality of suppressed trees increasing with density
    return parameters["K"] * derived.total_mass / parameters["N_ref"]

law = CoefficientLaw("density_dependent_mortality", mortality,
                     parameters={"K": 0.0365, "N_ref": 2000.0}, state_aware=True)
p2 = replace(p, model=replace(p.model, mortality_law=law))
results = simulate(x0, p2, c)
```

`node` gives the grid indices of `(h, d)`, e.g. to read the local status
`derived.status_field[node]`. The factor $(1 - S)$ of the mortality and the
factor $S$ of the growth are applied by the scheme.

## Repository structure

    pydynamicforest/       model, solvers, observation operators, diagnostics
    studies/ecouves_a5/    reproducible pipeline of the article
    examples/              example of use of the model
    tests/                 test suite
    legacy/                original scripts of the model, kept unchanged

The development versions and notes that led to this version are kept in
version 1.0.0 (tag `v1.0.0`).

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
Recherche Data Gouv (Data INRAE), with the DOI given in the article. No empirical
data is stored in this repository.

## Citation

See [`CITATION.cff`](CITATION.cff), also available through the "Cite this
repository" button of GitHub.

## Authors

See also [`AUTHORS.md`](AUTHORS.md).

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
