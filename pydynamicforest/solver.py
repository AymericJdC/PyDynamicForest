# SPDX-License-Identifier: LGPL-3.0-or-later
"""Simulation driver.

The high-level simulation API is::

    results = simulate(x0, p, c)

Each time step is computed by :func:`pydynamicforest.scheme.advance_one_step`;
the linear system is solved directly (``"direct"``, sparse LU) or by
Jacobi-preconditioned conjugate gradient (``"cg"``, for large grids).
"""

import warnings

from pydynamicforest.diagnostics import state_diagnostics
from pydynamicforest.initial_conditions import build_initial_state
from pydynamicforest.scheme import LINEAR_SOLVERS, advance_one_step, cfl_number
from pydynamicforest.types import (
    InitialCondition,
    Parameters,
    SimulationContext,
    SimulationResults,
    State,
    TimeSeries,
)


def make_progress_iterator(
    iterable,
    progress: bool = False,
    total: int | None = None,
    desc: str = "Simulating",
):
    """Return an iterator, optionally wrapped in a tqdm progress bar."""

    if not progress:
        return iterable

    from tqdm import tqdm

    return tqdm(iterable, total=total, desc=desc, unit="step")


def should_save_observation(
    state: State,
    c: SimulationContext,
    age_tolerance: float,
) -> bool:
    """Return True if the state age is one of ``c.output.observation_ages``."""

    if not c.output.observation_ages:
        return False

    return any(
        abs(state.age - requested_age) <= age_tolerance
        for requested_age in c.output.observation_ages
    )


def simulate(
    x0: InitialCondition,
    p: Parameters,
    c: SimulationContext,
    max_steps: int | None = None,
    linear_solver: str | None = None,
    progress: bool = False,
) -> SimulationResults:
    """Run a simulation from an InitialCondition, Parameters and SimulationContext.

    Parameters
    ----------
    x0:
        Initial condition.
    p:
        Model and numerical parameters.
    c:
        Simulation context (initial age, states to store).
    max_steps:
        Optional maximum number of time steps, to run a short simulation
        without executing the full configuration.
    linear_solver:
        ``"direct"`` or ``"cg"``; by default ``p.numerics.linear_solver``.
    progress:
        Show a progress bar (requires tqdm).

    Returns
    -------
    SimulationResults
        Final state, stored states and stand variables at every time step.
    """

    solver = linear_solver or p.numerics.linear_solver
    if solver not in LINEAR_SOLVERS:
        raise ValueError(f"Unknown linear solver: {solver}. Expected one of {LINEAR_SOLVERS}.")

    state = build_initial_state(x0, p, c)

    cfl = cfl_number(p, state.time, state, c)
    if cfl > 1.0:
        warnings.warn(
            f"CFL number {cfl:.3g} > 1: the density may become negative; reduce the time step.",
            RuntimeWarning,
            stacklevel=2,
        )

    n_steps = p.numerics.time.n_steps
    if max_steps is not None:
        n_steps = min(n_steps, max_steps)

    observations: list[State] = []
    time_series = TimeSeries()
    age_tolerance = 0.5 * p.numerics.time.dt

    def record_state(current_state: State) -> None:
        diagnostics = state_diagnostics(current_state, p)
        time_series.times.append(current_state.time)
        time_series.ages.append(current_state.age)
        time_series.stand_density.append(diagnostics["stand_density"])
        time_series.basal_area.append(diagnostics["basal_area"])
        time_series.dominant_height.append(diagnostics["dominant_height"])
        time_series.minimum_density.append(diagnostics["minimum_density"])

        if c.output.save_full_trajectory or should_save_observation(
            current_state, c, age_tolerance=age_tolerance
        ):
            observations.append(current_state)

    record_state(state)

    for _ in make_progress_iterator(range(n_steps), progress=progress, total=n_steps):
        state = advance_one_step(state, p, linear_solver=solver, context=c)
        record_state(state)

    metadata = {
        "n_steps_requested": p.numerics.time.n_steps,
        "n_steps_run": n_steps,
        "dt": p.numerics.time.dt,
        "linear_solver": solver,
        "cfl_number": cfl,
        "max_steps": max_steps,
    }

    return SimulationResults(
        initial_condition=x0,
        parameters=p,
        context=c,
        final_state=state,
        observations=observations,
        time_series=time_series,
        metadata=metadata,
    )
