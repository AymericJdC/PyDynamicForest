# SPDX-License-Identifier: LGPL-3.0-or-later
"""The simulate(x0, p, c) API."""

import numpy as np
import pytest

from examples.baseline import build_context, build_initial_condition, build_parameters
from pydynamicforest.initial_conditions import build_initial_state
from pydynamicforest.scheme import advance_one_step
from pydynamicforest.solver import simulate


def test_simulate_runs_short_baseline():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(x0, p, c, max_steps=3)

    assert results.final_state.step_index == 3
    assert results.metadata["n_steps_run"] == 3
    assert results.metadata["max_steps"] == 3
    assert results.metadata["linear_solver"] == p.numerics.linear_solver

    ts = results.time_series
    for series in (ts.times, ts.ages, ts.stand_density, ts.basal_area, ts.dominant_height, ts.minimum_density):
        assert len(series) == 4

    assert results.final_state.U.shape == (p.numerics.grid.nx, p.numerics.grid.ny)
    assert np.all(np.isfinite(results.final_state.U))
    assert ts.stand_density[0] == pytest.approx(x0.mass_target)
    assert np.all(np.diff(ts.stand_density) < 0.0)  # mortality only


def test_simulate_matches_step_by_step():
    setup_steps = 3
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(x0, p, c, max_steps=setup_steps)
    state = build_initial_state(x0, p, c)
    for _ in range(setup_steps):
        state = advance_one_step(state, p, linear_solver=p.numerics.linear_solver)
    assert np.array_equal(results.final_state.U, state.U)


def test_simulate_cg_matches_direct():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    direct = simulate(x0, p, c, max_steps=5, linear_solver="direct")
    cg = simulate(x0, p, c, max_steps=5, linear_solver="cg")
    assert cg.metadata["linear_solver"] == "cg"
    assert np.allclose(cg.final_state.U, direct.final_state.U, rtol=1e-10, atol=1e-10)
    with pytest.raises(ValueError):
        simulate(x0, p, c, max_steps=1, linear_solver="dense")


@pytest.mark.parametrize("progress", [False, True])
def test_simulate_runs_with_progress(progress):
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(x0, p, c, max_steps=2, progress=progress)

    assert results.final_state.step_index == 2
