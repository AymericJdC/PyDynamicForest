# Écouves A5 study (JoMB article)

This folder reproduces the numerical results of the article *Beyond
stand-level variables: a well-posed height–diameter model of forest dynamics
with non-local competition*: completion of missing heights, regularised observations,
calibration, simulation 1985–2020, diagnostics, sensitivity analyses and
Figures 2–4.

## The stand

The empirical comparison uses five inventories of the Écouves A5 Douglas-fir
(*Pseudotsuga menziesii*) stand of the GIS Coop network (Seynave et al.
2018, *A guide for the GIS Coop network*, Annals of Forest Science), made in
1985, 1992, 1998, 2016 and 2020, at stand ages 37, 44, 50, 68 and 72 years.
The stand was planted at 2000 stems per hectare and has not been managed
since plantation (unthinned control plot; Ningre et al. 2016, *Revue
forestière française* 68(4), 323–343, doi:10.4267/2042/62130): the decrease of the number of trees
is natural mortality. The plot covers 0.1216 ha, so each tree represents
1/0.1216 = 8.22 stems per hectare.

## Data

The two input tables are deposited in Recherche Data Gouv (Data INRAE; DOI
given in the article). They are exported from the GIS Coop source files
by `dataset.py`.

`ecouves_a5_tree_inventories.csv`: one row per measured tree of plot A5 and
inventory year.

| Column | Content |
|---|---|
| `site`, `plot`, `tree_id` | site (`Ecouves`), plot (`Ecouves A5`), tree number |
| `year`, `age` | inventory year and stand age (years since plantation) |
| `circumference_cm`, `diameter_cm` | girth and DBH at 1.30 m (cm), $D = C/\pi$ |
| `status` | tree status in the inventory: `rest` living tree, `sec` standing dead tree, `chab` windthrown tree |
| `included_in_reference_state` | `True` for the living trees (`rest`) used in the stand state |
| `plot_area_ha`, `expansion_factor_ha` | plot area (ha) and stems per hectare represented by the tree |

`ecouves_measured_heights.csv`: measured circumference–total height pairs
of plots A1, A2 and A5, used to fit the height–DBH allometries; columns
`plot`, `tree_id`, `year`, `circumference_cm`, `height_m`, `origin` (source
file).

Access to the original GIS Coop records is subject to the conditions of the
GIS Coop data cooperative.

## Data processing and stand variables

- **Population.** Living trees of plot A5 (`included_in_reference_state`)
  with a positive DBH, weighted by `expansion_factor_ha`.
- **Missing heights.** For each inventory, $h = b_0 + b_1 \log D$ is fitted
  by least squares on the measured pairs of plots A1, A2 and A5 pooled.
  Measured A5 heights are kept. A tree without measured height is replaced
  by $m$ components $b_0 + b_1 \log D + e_l$ ($e_l$: centred residuals of the
  fit), each with weight $w/m$, which keeps the number of trees and the
  residual dispersion. 1998 has no measured height and uses the 2001 fit
  (`[heights] allometry_source_year`). Table S2 (`completion` step) compares
  this completion with a deterministic one and with the measured heights
  alone.
- **Regularisation.** Each record is spread over the grid with a triangular
  kernel of half-widths 1.28 m in height and 2.56 cm in DBH, fixed in
  physical units so that the observed states do not depend on the grid. The
  smoothing slightly increases $\sigma_D$ and lowers $\rho_{H,D}$ compared with
  the tree values ([`docs/model.md`](../../docs/model.md)).
- **Simulation.** The initial state is the regularised 1985 inventory. The
  inventory dates are rounded to the nearest time step (error below
  0.003 year).
- **Calibration.** $K$ is fitted on $\log N$ and $c_\varphi$ on $\log D_m$ over
  the inventories after 1985, by bounded one-dimensional minimisation within
  ±3 % of the starting values (two alternating passes; `--recalibrate`). It
  refines values obtained beforehand and is not a global estimation. $c_h$ is
  fixed.
- **Stand variables** (computed with the same operators on the regularised
  and simulated states, see [`docs/model.md`](../../docs/model.md)): stand
  density $N$ (stems ha⁻¹), basal area $G$ (m² ha⁻¹), arithmetic and
  quadratic mean DBH $D_m$, $D_g$ (cm), DBH standard deviation $\sigma_D$ (cm),
  mean height $H_m$ (m), dominant height $H_0$ (m, mean height of the 100
  largest-DBH stems per hectare) and height–DBH correlation $\rho_{H,D}$.

## Parameters

| Symbol | Value | Unit | Origin | `config.toml` |
|---|---|---|---|---|
| $H$, $\Phi$ | 50, 1 | m | fixed (domain bounds, asymptotic sizes) | `parameters.py` |
| $c_h$ | 1.66 | m yr⁻¹ | fixed a priori | `[model] height_growth_rate` |
| $c_\varphi$ | 0.0164 | m yr⁻¹ | calibrated on $D_m$ | `[model] dbh_growth_rate` |
| $K$ | 0.0394 | yr⁻¹ | calibrated on $N$ | `[model] mortality` |
| $\kappa$ | 10⁻⁵ | yr⁻¹ | fixed | `parameters.py`, `[model] diffusion_scale` |
| $q$ | 100 | stems ha⁻¹ | fixed (definition of $H_0$) | `observation_operators.py` |
| $b_h$, $b_\varphi$ | 1.28 m, 2.56 cm | | fixed (regularisation kernel) | `[regularisation]` |
| grid | 313 × 313 | nodes | grid study 40–625 | `[model] grid_nodes` |
| $\Delta t$ | 0.0051 | yr | fixed | `parameters.py` |

## Run

From the repository root:

```
python -m studies.ecouves_a5.run_all --config CONFIG.toml --data-dir DATA --output-dir OUT
```

`DATA` contains the two tables of the published dataset, named in
`CONFIG.toml`:

```toml
[data]
trees = "ecouves_a5_tree_inventories.csv"
measured_heights = "ecouves_measured_heights.csv"
```

`CONFIG.toml` is merged over `config.toml`, which holds all the values of the
article (inventory years and ages, allometries, regularisation, model
parameters, calibration). The pipeline can also read the original GIS Coop
files (`inventory_long`, `gis`, `francois`), or start from an existing
assigned-height table (`assigned_heights`), with identical results.

| Step | Output (in `OUT`) | Duration (313×313) |
|---|---|---|
| `heights` | `heights/assigned_heights.csv`, `completion_summary.csv` | seconds |
| `regularise` | `regularised/observed_state_YYYY.npz`, `observed_summary.csv` | seconds |
| `calibrate` | `calibration/parameters.json` (and `history.csv`) | ~1 min per evaluation |
| `simulate` | `simulation/simulated_state_YYYY.npz`, `comparison.csv`, `time_series.csv` | ~1 min |
| `completion` | `completion/completion_sensitivity.csv` | seconds |
| `bootstrap` | `bootstrap/bootstrap_intervals.csv` (1000 resamplings of the trees) | ~4 min |
| `sensitivity` | `sensitivity/grid_study.json`, `height_status_sensitivity.json` | ~15–30 min |
| `figures` | `figures/figure_[1-3]_*.pdf` | seconds |

Options:

- `--from STEP --to STEP` runs part of the pipeline; each step reads the
  outputs of the previous ones in `OUT`.
- `--grid-nodes N` overrides the grid for quick checks (e.g. 40).
- `--recalibrate` re-estimates `K` and `c_phi`; otherwise the values of
  `[model]` are used and recorded.
- `--with-sensitivity` runs the grid study and the height-status exponents.

`OUT/manifest.json` records the configuration, the git commit (`-dirty` if
the working tree has changes), the versions of the package and of the libraries, the input checksums
(compared with those of the article inputs) and the checksum of every output.

## Outputs and the article

The figure files are numbered in the order of the pipeline, not of the
article; the tables of Online Resource 1 are typeset from the CSV and JSON
outputs.

| Article | Content | Output (in `OUT`) |
|---|---|---|
| Fig. 1 | conceptual diagram | none |
| Fig. 2 | joint height–DBH distributions, observed and simulated, 1985–2020 | `figures/figure_1_joint_states_regularized.pdf` |
| Fig. 3 | trajectories of $N$, $G$, $D_m$, $D_g$, $H_m$, $H_0$ | `figures/figure_2_stand_trajectories_regularized.pdf` |
| Fig. 4 | structural diagnostics $\sigma_D$, $H_0 - H_m$, $\rho_{H,D}$ | `figures/figure_3_structural_diagnostics_regularized.pdf` |
| Table 1 | definitions of the stand variables | none (see above) |
| Table S1 | height completion: $\beta_0$, $\beta_1$, measured and completed trees | `heights/completion_summary.csv` |
| Table S2 | sensitivity to the completion of missing heights | `completion/completion_sensitivity.csv` |
| Table S3 | observed and simulated stand variables, 5 inventories | `simulation/comparison.csv` |
| Table S4 | bootstrap intervals of the observed variables | `bootstrap/bootstrap_intervals.csv` |
| Table S5 | exploratory calibration of $c_h$ on $H_m$ | not produced by the pipeline; `calibration.calibrate_rates` with `rates` including `height_growth_rate` (target $H_m$) performs this kind of calibration |
| Table S6 | grid convergence, 2020 state, 40² to 625² nodes | `sensitivity/grid_study.json` |
| Table S7 | sensitivity to the exponent $\gamma$, 2020 values | `sensitivity/height_status_sensitivity.json` |

## Reproduction check

With the article configuration, the pipeline reproduces the values of the
article (Tables S1–S4, S6 and S7) to a relative difference below 1e-13.

## Code

- `settings.py`: configuration of the study.
- `parameters.py`: base model and numerical parameters (domain, time step, solver).
- `dataset.py`: export of the published dataset from the source files.
- `heights.py`: allometry and completion of missing heights.
- `regularise.py`: grid-independent triangular-kernel regularisation.
- `dynamics.py`: simulation (`pydynamicforest.scheme.ConstantCoefficientStepper`) and diagnostics.
- `calibration.py`: sequential calibration of `K` and `c_phi`.
- `completion.py`: sensitivity to the completion of missing heights.
- `bootstrap.py`: sampling uncertainty of the regularised observations.
- `figures.py`: Figures 1–3.
- `run_all.py`: command-line pipeline.

Tests: `tests/studies/test_ecouves_a5_pipeline.py` (synthetic data).
