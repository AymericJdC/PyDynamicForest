# SPDX-License-Identifier: LGPL-3.0-or-later
"""Construction of ``x0``, ``p`` and ``c`` from a configuration dict.

The configuration dict has the sections ``ages``, ``initial_condition``,
``physical_scales``, ``grid``, ``time``, ``model``, ``solver`` and
``output``; ``examples/baseline.py`` gives a complete example. Only the
sections used by each builder are required.
"""

from pydynamicforest.types import (
    CoefficientLaw,
    GridDefinition,
    InitialCondition,
    ModelParameters,
    NumericalParameters,
    OutputSpecification,
    Parameters,
    PhysicalScales,
    SimulationContext,
    StatusModel,
    TimeDiscretization,
)


def initial_condition_from_config(config: dict) -> InitialCondition:
    """Truncated Gaussian initial condition ``x0`` (heights and DBH in metres).

    The density is normalised to ``mass_target`` trees per hectare when it is
    discretised on the grid.
    """

    ic = config["initial_condition"]
    return InitialCondition(
        name=ic["name"],
        initial_age=config["ages"]["initial_age"],
        mass_target=ic["mass_target"],
        distribution_kind=ic["distribution_kind"],
        distribution_parameters={
            key: ic[key]
            for key in ("h0_physical", "d0_physical", "sigma_h_physical", "sigma_d_physical")
        },
        source=ic.get("source", ""),
        description=f"Gaussian initial condition of {config['name']}.",
    )


def context_from_config(config: dict) -> SimulationContext:
    """Simulation context ``c``: stand ages and requested observations."""

    ages = config["ages"]
    out = config["output"]
    output = OutputSpecification(
        observation_ages=out["observation_ages"],
        save_full_trajectory=out["save_full_trajectory"],
        compute_time_series=out["compute_time_series"],
        save_figures=out["save_figures"],
        save_tables=out["save_tables"],
    )
    return SimulationContext(
        name=f"{config['name']}_context",
        initial_age=ages["initial_age"],
        final_age=ages["final_age"],
        output=output,
        description=(
            f"Simulation from stand age {ages['initial_age']} to stand age "
            f"{ages['final_age']}."
        ),
    )


def parameters_from_config(config: dict) -> Parameters:
    """Model and numerical parameters ``p`` from a configuration dict.

    Constant diffusion and mortality, linear height and DBH growth towards
    the upper bound of the normalised domain, cumulative status.
    """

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
        description="Constant diffusion coefficient from the configuration.",
        parameters={
            "value": diffusion_value,
        },
        units="normalized^2/year",
    )

    mortality_law = CoefficientLaw(
        name=model_cfg["mortality"]["name"],
        function=mortality,
        description="Constant mortality coefficient from the configuration.",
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
            f"Model parameters of {config['name']}."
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
            f"Numerical parameters of {config['name']}."
        ),
    )

    return Parameters(
        model=model,
        numerics=numerics,
        name=config["name"],
        description=config["description"],
    )
