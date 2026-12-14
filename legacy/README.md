# Original scripts

Both scripts are by Aymeric Jacob de Cordemoy and are kept unchanged.

- `Modele2DImpliciteV3.py` is the script used for the numerical results of
  the manuscript initially submitted to the Journal of Mathematical Biology.
  Its parameter values (domain scales, initial condition, growth, mortality,
  diffusion, grid and time step) are those of the submitted manuscript, and
  `studies/ecouves_a5/parameters.py` starts from them.
- `DynamicForestModel_2D.py` is the first version of the script published in
  this repository (version 0.1.0, tag `v0.1.0-original`). It implements the
  same numerical scheme with other parameter values. The reference outputs of
  `tests/data/reference_outputs/` were produced with shortened runs of this
  script, and the regression tests check that the `pydynamicforest` package
  reproduces them.

The `pydynamicforest` package is a modular reimplementation of this scheme.
The intermediate versions of the code and the development notes are available
in version 1.0.0 (tag `v1.0.0`).
