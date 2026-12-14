# SPDX-License-Identifier: LGPL-3.0-or-later
"""Base model and numerical configuration of the Ecouves A5 study.

The values of ``BASE_CONFIG`` (domain, physical scales, time step, solver,
default coefficient laws) come from the script of the submitted manuscript
(``Modele2DImpliciteV3.py``, A. Jacob de Cordemoy). The study overrides the
grid, the mortality, the growth rates and the diffusion scale from
``config.toml`` (see :func:`studies.ecouves_a5.settings.build_parameters`).
"""

from pydynamicforest.types import (
    CoefficientLaw,
    GridDefinition,
    ModelParameters,
    NumericalParameters,
    Parameters,
    PhysicalScales,
    StatusModel,
    TimeDiscretization,
)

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


def build_parameters(config: dict) -> Parameters:
    """Model and numerical parameters (:class:`pydynamicforest.types.Parameters`) from a configuration dict."""

    scale_cfg = config["physical_scales"]
    grid_cfg = config["grid"]
    time_cfg = config["time"]
    model_cfg = config["model"]
    solver_cfg = config["solver"]

    # ------------------------------------------------------------------
    # Physical scales
    # ------------------------------------------------------------------

    physical_scales = PhysicalScales(
        height_scale=scale_cfg["height_scale"],
        dbh_scale=scale_cfg["dbh_scale"],
        height_unit="m",
        dbh_unit="m",
    )

    # ------------------------------------------------------------------
    # Coefficient laws
    # ------------------------------------------------------------------

    diffusion_value = model_cfg["diffusion"]["value"]
    mortality_value = model_cfg["mortality"]["value"]

    height_rate_normalized = (
        model_cfg["height_growth"]["physical_rate"]
        / physical_scales.height_scale
    )

    dbh_rate_normalized = (
        model_cfg["dbh_growth"]["physical_rate"]
        / physical_scales.dbh_scale
    )

    def diffusion(t: float, x: float, y: float) -> float:
        return diffusion_value

    def mortality(t: float, x: float, y: float) -> float:
        return mortality_value

    def height_growth(t: float, x: float, y: float) -> float:
        return height_rate_normalized * (1.0 - x)

    def dbh_growth(t: float, x: float, y: float) -> float:
        return dbh_rate_normalized * (1.0 - y)

    diffusion_law = CoefficientLaw(
        name=model_cfg["diffusion"]["name"],
        function=diffusion,
        description="Constant diffusion coefficient from the study configuration.",
        parameters={
            "value": diffusion_value,
        },
        units="normalized^2/year",
    )

    mortality_law = CoefficientLaw(
        name=model_cfg["mortality"]["name"],
        function=mortality,
        description="Constant mortality coefficient from the study configuration.",
        parameters={
            "value": mortality_value,
        },
        units="1/year",
    )

    height_growth_law = CoefficientLaw(
        name=model_cfg["height_growth"]["name"],
        function=height_growth,
        description=(
            "Linear height growth velocity normalized by the physical "
            "height scale."
        ),
        parameters={
            "physical_rate": model_cfg["height_growth"]["physical_rate"],
            "normalized_rate": height_rate_normalized,
        },
        units="normalized_height/year",
    )

    dbh_growth_law = CoefficientLaw(
        name=model_cfg["dbh_growth"]["name"],
        function=dbh_growth,
        description=(
            "Linear DBH growth velocity normalized by the physical "
            "DBH scale."
        ),
        parameters={
            "physical_rate": model_cfg["dbh_growth"]["physical_rate"],
            "normalized_rate": dbh_rate_normalized,
        },
        units="normalized_dbh/year",
    )

    status_model = StatusModel(
        name=model_cfg["status"]["name"],
        description=model_cfg["status"]["description"],
    )

    model = ModelParameters(
        physical_scales=physical_scales,
        diffusion_law=diffusion_law,
        mortality_law=mortality_law,
        height_growth_law=height_growth_law,
        dbh_growth_law=dbh_growth_law,
        status_model=status_model,
        description=(
            "Model parameters of the Ecouves A5 study."
        ),
    )

    # ------------------------------------------------------------------
    # Numerical grid
    # ------------------------------------------------------------------

    grid = GridDefinition(
        x_min=grid_cfg["x_min"],
        x_max=grid_cfg["x_max"],
        y_min=grid_cfg["y_min"],
        y_max=grid_cfg["y_max"],
        nx=grid_cfg["nx"],
        ny=grid_cfg["ny"],
    )

    # ------------------------------------------------------------------
    # Time discretization
    # ------------------------------------------------------------------

    time = TimeDiscretization(
        t_start=time_cfg["t_start"],
        t_end=time_cfg["t_end"],
        n_steps=time_cfg["n_steps"],
    )

    # ------------------------------------------------------------------
    # Numerical solver configuration
    # ------------------------------------------------------------------

    numerics = NumericalParameters(
        grid=grid,
        time=time,
        scheme_name=solver_cfg["scheme_name"],
        matrix_storage=solver_cfg["matrix_storage"],
        linear_solver=solver_cfg["linear_solver"],
        model_field_evaluation=solver_cfg["model_field_evaluation"],
        epsilon_zero_mass=solver_cfg["epsilon_zero_mass"],
        positivity_tolerance=solver_cfg["positivity_tolerance"],
        description=(
            "Numerical parameters of the Ecouves A5 study."
        ),
    )

    return Parameters(
        model=model,
        numerics=numerics,
        name=config["name"],
        description=config["description"],
    )
