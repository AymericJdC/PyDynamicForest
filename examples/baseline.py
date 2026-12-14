# SPDX-License-Identifier: LGPL-3.0-or-later
"""Example: simulate a stand from age 18 to age 69 and plot the results.

Run from the repository root:

    python -m examples.baseline --output-dir outputs/baseline

Options: ``--short`` (10x10 grid, 2 years, a few seconds) and ``--max-steps N``.
The outputs are ``time_series.csv``, ``metadata.json``, ``summary.txt``, the
observed states (``observations/*.npz``) and figures (``figures/``).

The scenario is the reduced reference case of the original script
(``legacy/DynamicForestModel_2D.py``); the regression tests check that the
package reproduces it. To build another scenario, copy ``BASELINE_CONFIG`` and
change its values.
"""

from __future__ import annotations

import argparse
import copy
from pathlib import Path

from pydynamicforest.config import context_from_config, initial_condition_from_config, parameters_from_config
from pydynamicforest.io import load_observations_npz_dir, load_time_series_csv, save_simulation_results
from pydynamicforest.plotting import (
    plot_all_observation_comparison_figures,
    plot_all_observation_figures,
    plot_standard_time_series,
)
from pydynamicforest.solver import simulate

BASELINE_CONFIG = {
    "name": "baseline_reduced",
    "description": "Reduced reference case: stand age 18 to 69 on a 20 x 20 height-DBH grid.",
    "ages": {"initial_age": 18.0, "final_age": 69.0},
    # Truncated Gaussian initial density, heights and DBH in metres,
    # normalised to mass_target trees per hectare.
    "initial_condition": {
        "name": "baseline_gaussian_initial_condition",
        "mass_target": 2154.6,
        "distribution_kind": "gaussian_2d",
        "source": "reduced_legacy_reference",
        "h0_physical": 10.50887557,
        "d0_physical": 0.1176045686,
        "sigma_h_physical": 1.5,
        "sigma_d_physical": 0.04,
    },
    # Height and DBH are normalised by these scales (domain [0, 1] x [0, 1]).
    "physical_scales": {"height_scale": 50.0, "dbh_scale": 0.9},
    "grid": {"nx": 20, "ny": 20, "x_min": 0.0, "x_max": 1.0, "y_min": 0.0, "y_max": 1.0},
    "time": {"t_start": 0.0, "t_end": 51.0, "n_steps": 1000},
    "model": {
        "diffusion": {"name": "constant_diffusion", "value": 0.00001},
        "mortality": {"name": "constant_mortality", "value": 0.0365},
        "height_growth": {"name": "linear_height_growth", "physical_rate": 1.78},
        "dbh_growth": {"name": "linear_dbh_growth", "physical_rate": 0.0135},
        "status": {
            "name": "cumulative_status",
            "description": "Status based on the normalized cumulative distribution.",
        },
    },
    # matrix_storage selects the solver: "sparse" or "dense" (small grids only).
    "solver": {
        "scheme_name": "legacy_semi_implicit_sparse_reduced",
        "matrix_storage": "sparse",
        "linear_solver": "scipy.sparse.linalg.spsolve",
        "model_field_evaluation": "legacy",
        "epsilon_zero_mass": 1e-15,
        "positivity_tolerance": 1e-12,
    },
    # Model states stored at these stand ages; diagnostics at every step.
    "output": {
        "observation_ages": [18.0, 45.0, 69.0],
        "save_full_trajectory": False,
        "compute_time_series": True,
        "save_figures": False,
        "save_tables": False,
    },
}


def short_config(config: dict = BASELINE_CONFIG) -> dict:
    """Same scenario on a 10 x 10 grid over 2 years (20 steps), for quick runs and tests."""

    cfg = copy.deepcopy(config)
    cfg["name"] = f"{config['name']}_short"
    cfg["grid"].update(nx=10, ny=10)
    cfg["time"].update(t_end=2.0, n_steps=20)
    age0 = cfg["ages"]["initial_age"]
    cfg["ages"]["final_age"] = age0 + 2.0
    cfg["output"]["observation_ages"] = [age0, age0 + 1.0, age0 + 2.0]
    return cfg


def build_initial_condition(config: dict = BASELINE_CONFIG):
    return initial_condition_from_config(config)


def build_parameters(config: dict = BASELINE_CONFIG):
    return parameters_from_config(config)


def build_context(config: dict = BASELINE_CONFIG):
    return context_from_config(config)


def run(config: dict, output_dir: Path, max_steps: int | None = None) -> dict:
    """Simulate, save the results and draw the standard figures."""

    x0 = build_initial_condition(config)
    p = build_parameters(config)
    c = build_context(config)
    results = simulate(x0, p, c, max_steps=max_steps)

    files = save_simulation_results(results, output_dir)
    figures = output_dir / "figures"
    observations = load_observations_npz_dir(output_dir)
    for obs in observations:
        plot_all_observation_figures(obs, figures / f"age_{obs['age']:g}")
    plot_all_observation_comparison_figures(observations, figures / "comparisons")
    plot_standard_time_series(load_time_series_csv(output_dir / "time_series.csv"), figures / "time_series")
    return files


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output-dir", type=Path, default=Path("outputs/baseline"))
    parser.add_argument("--short", action="store_true", help="10x10 grid over 2 years")
    parser.add_argument("--max-steps", type=int, default=None, help="stop after N time steps")
    args = parser.parse_args(argv)

    config = short_config() if args.short else BASELINE_CONFIG
    run(config, args.output_dir, args.max_steps)
    print(f"Results written to {args.output_dir}")


if __name__ == "__main__":
    main()
