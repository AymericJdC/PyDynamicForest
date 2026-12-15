# Changelog

All notable changes to PyDynamicForest are documented in this file. The
detailed history of each version is available in git.

## 1.1.1 - 2026-12-15

Metadata only; the code is that of version 1.1.0.

- Final title of the article in the documentation and in `codemeta.json`.
- `AUTHORS.md`.
- README: figures and tables of the article produced by the pipeline.

## 1.1.0 - 2026-12-14

Version of the revised article. The numerical results of the article are
unchanged.

### Added

- State-aware coefficient laws: a `CoefficientLaw` with `state_aware=True`
  receives the current state, the derived quantities (status, number of
  trees), the context and its grid node, at every step, for the transport and
  for the implicit diffusion and mortality. This replaces the option
  `model_field_evaluation` and the fallback on `TypeError`;
  `evaluate_model_fields` returns a `ModelFields` object.
- CFL number of the transport (`scheme.cfl_number`); `simulate` and
  `ConstantCoefficientStepper` warn when it exceeds 1.
- `docs/model.md`: continuous model, discrete scheme, observation operators.
- `simulate`, `CoefficientLaw` and the configuration builders are importable
  from `pydynamicforest` directly.
- The continuous integration also runs the slow regression tests.
- Published Écouves A5 dataset: `studies/ecouves_a5/dataset.py` exports the
  tree inventories and measured heights from the source files, and the
  pipeline reads them through `[data] trees` and `[data] measured_heights`,
  with results identical to those obtained from the source files.

### Changed

- Repository reorganised for external users: the article pipeline
  `studies/ecouves_a5` no longer depends on the development scenarios (its base
  parameters are in `studies/ecouves_a5/parameters.py`, numerically
  unchanged); the README describes installation, reproduction of the article
  and use of the model.
- The baseline scenario and the command-line tools (`simulations/baseline`,
  `scripts/`, `pydf-*` commands) are replaced by one commented example,
  `examples/baseline.py`; the construction of `x0`, `p` and `c` from a
  configuration dict is in `pydynamicforest.config`.
- Tests grouped by theme (solvers, model fields, diagnostics, outputs,
  regression against the original script, fast solver, example, pipeline).
- The reference outputs of the regression tests moved to
  `tests/data/reference_outputs/`, and the original script to
  `legacy/DynamicForestModel_2D.py`; the script of the submitted manuscript is
  `legacy/Modele2DImpliciteV3.py`.
- One implementation of the scheme in the package,
  `pydynamicforest/scheme.py` (formerly `fast_solver.py`): `simulate` uses it
  with `linear_solver="direct"` or `"cg"` (the options `solver_name` and
  `matrix_storage`, and the loop solvers `dense`/`sparse`, are removed). The
  loop implementation that follows the original script node by node moved to
  `tests/reference_scheme.py`, where the tests compare both.
- The time series of `simulate` are the stand variables of the article:
  `stand_density`, `basal_area`, `dominant_height` (100 largest-DBH stems per
  hectare, continuous operator) and `minimum_density` (formerly `total_mass`,
  `legacy_mass`, `top_height` on rectangles, `basal_area`).
- Study `ecouves_a5`: inventory years and ages of the figures read from the
  configuration; one checksum helper (`settings.sha256`); the figures use
  `dynamics.summarize`; the manifest records the versions of the package,
  scipy and matplotlib; `config.toml` installed with the package; tests of
  the sensitivity and figure steps and of `calibrate_rates`.
- Minimum versions `numpy>=2.0` and `scipy>=1.12` (required by
  `numpy.trapezoid` and `scipy.sparse.linalg.cg(rtol=...)`).

### Removed

- Development notes and audits (`docs/`), intermediate article scenarios
  (`simulations/article*`, `simulations/dominant_height_sensitivity`,
  `scripts/article`), prototype scripts (`legacy/ecouves_prototype`), copies of
  the original script, `COMMANDS.md`, `README_refactor.md` and the tests of
  these modules. They remain available in version 1.0.0 (tag `v1.0.0`).
- Unused fields `OutputSpecification.compute_time_series`, `save_figures`,
  `save_tables` and `DerivedQuantities.transport_term`.
- Unused functions: `solver.compute_transport_components_legacy`,
  `diagnostics.legacy_top_height`, `diagnostics.proportional_top_height`,
  `diagnostics.height_distribution`, `diagnostics.dbh_distribution`,
  `observation_operators.joint_moment_summary`,
  `observation_operators.height_marginal_density`; unused dependency
  `openpyxl`.

## 1.0.0 — 2026-11-25

Complete development version, with the notes and audits of the work on the
Écouves A5 study.

### Added

- Vectorised semi-implicit solver (`pydynamicforest/fast_solver.py`) with a
  direct or conjugate-gradient (Jacobi) linear solve, and
  `ConstantCoefficientStepper` with an optional exponent of the status in
  height growth.
- Reproducible pipeline `studies/ecouves_a5`: height completion,
  regularisation, calibration, simulation, completion sensitivity, bootstrap,
  grid and height-status sensitivity studies and figures, driven by one TOML
  configuration and recorded in a manifest with SHA-256 checksums.
- Observation operators, state-aware evaluation of the model fields,
  baseline presets and command-line options, progress bar, continuous
  integration.
- `codemeta.json` and `CITATION.cff` software metadata.

### Fixed

- Grid projection of trees with several height components: every component
  is projected and clipping is counted per tree.

## 0.2.0 — 2026-07-09

Modular reimplementation of the original script (package `pydynamicforest`,
API `simulate(x0, p, c)`, dense and sparse solvers, exports, plots, tests).
It reproduces the original script on reduced reference cases.

## 0.1.0 — 2026-06-09

Original research script by Aymeric Jacob de Cordemoy
(`DynamicForestModel_2D.py`), first version published in this repository. The
script used for the initial submission of the article to the Journal of
Mathematical Biology is `Modele2DImpliciteV3.py` (in `legacy/`).
