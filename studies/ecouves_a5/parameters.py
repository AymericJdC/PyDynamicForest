# SPDX-License-Identifier: LGPL-3.0-or-later
"""Base model and numerical configuration of the Ecouves A5 study.

The values of ``BASE_CONFIG`` (domain, physical scales, time step, solver,
default coefficient laws) come from the script of the submitted manuscript
(``legacy/Modele2DImpliciteV3.py``, A. Jacob de Cordemoy). The study overrides the
grid, the mortality, the growth rates and the diffusion scale from
``config.toml`` (see :func:`studies.ecouves_a5.settings.build_parameters`).
"""

from pydynamicforest.config import parameters_from_config
from pydynamicforest.types import Parameters

BASE_CONFIG = {
    "name": "ecouves_a5",
    "description": "Height-DBH model of the Ecouves A5 study (JoMB article).",

    # ------------------------------------------------------------------
    # Physical scales used to normalize height and DBH
    # ------------------------------------------------------------------
    "physical_scales": {
        "height_scale": 50.0,
        "dbh_scale": 1.0,
    },

    # ------------------------------------------------------------------
    # Numerical grid
    # ------------------------------------------------------------------
    "grid": {
        "nx": 40,
        "ny": 40,
        "x_min": 0.0,
        "x_max": 1.0,
        "y_min": 0.0,
        "y_max": 1.0,
    },

    # ------------------------------------------------------------------
    # Time discretization
    # ------------------------------------------------------------------
    "time": {
        "t_start": 0.0,
        "t_end": 51.0,
        "n_steps": 10000,
    },

    # ------------------------------------------------------------------
    # Model coefficients
    # ------------------------------------------------------------------
    "model": {
        "diffusion": {
            "name": "constant_diffusion",
            "value": 0.00001,
        },
        "mortality": {
            "name": "constant_mortality",
            "value": 0.033,
        },
        "height_growth": {
            "name": "linear_height_growth",
            "physical_rate": 1.66,
        },
        "dbh_growth": {
            "name": "linear_dbh_growth",
            "physical_rate": 0.0155,
        },
        "status": {
            "name": "cumulative_status",
            "description": "Status based on the normalized cumulative distribution.",
        },
    },

    # ------------------------------------------------------------------
    # Numerical solver configuration
    # ------------------------------------------------------------------
    "solver": {
        "scheme_name": "legacy_semi_implicit_sparse_article_submission",
        "matrix_storage": "sparse",
        "linear_solver": "scipy.sparse.linalg.spsolve",
        "model_field_evaluation": "legacy",
        "epsilon_zero_mass": 1e-15,
        "positivity_tolerance": 1e-12,
    },
}


def build_parameters(config: dict = BASE_CONFIG) -> Parameters:
    """Model and numerical parameters of the study (see ``parameters_from_config``)."""

    return parameters_from_config(config)
