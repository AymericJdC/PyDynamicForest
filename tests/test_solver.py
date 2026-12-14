# SPDX-License-Identifier: LGPL-3.0-or-later
"""Dense and sparse solvers and the simulate(x0, p, c) API."""


import numpy as np

from examples.baseline import build_context, build_initial_condition, build_parameters
from pydynamicforest.initial_conditions import build_initial_state
from pydynamicforest.solver import (
    advance_one_step_dense_legacy,
    advance_one_step_sparse_legacy,
    simulate,
)


def test_advance_one_step_dense_legacy_returns_valid_state():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)
    state1 = advance_one_step_dense_legacy(state0, p)

    assert state1.step_index == state0.step_index + 1
    assert np.isclose(state1.time, state0.time + p.numerics.time.dt)
    assert np.isclose(state1.age, state0.age + p.numerics.time.dt)

    assert state1.U.shape == state0.U.shape
    assert np.all(np.isfinite(state1.U))

    assert np.min(state1.U) >= -1e-8


def test_sparse_one_step_matches_dense_one_step():
    """
    Check that the sparse one-step solver reproduces the dense legacy
    one-step solver on the baseline initial state.

    This test is important because the dense solver is our current
    regression reference, while the sparse solver is intended to become
    the efficient implementation.
    """

    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)

    dense_state = advance_one_step_dense_legacy(state0, p)
    sparse_state = advance_one_step_sparse_legacy(state0, p)

    assert dense_state.step_index == sparse_state.step_index
    assert np.isclose(dense_state.time, sparse_state.time)
    assert np.isclose(dense_state.age, sparse_state.age)

    assert dense_state.U.shape == sparse_state.U.shape
    assert np.all(np.isfinite(sparse_state.U))

    assert np.allclose(
        dense_state.U,
        sparse_state.U,
        rtol=1e-10,
        atol=1e-10,
    )


def test_sparse_one_step_preserves_basic_state_validity():
    """
    Check basic validity properties of the sparse one-step output.
    """

    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)
    sparse_state = advance_one_step_sparse_legacy(state0, p)

    assert sparse_state.step_index == 1
    assert sparse_state.time > state0.time
    assert sparse_state.age > state0.age

    assert sparse_state.U.shape == state0.U.shape
    assert np.all(np.isfinite(sparse_state.U))

    assert np.min(sparse_state.U) >= -1e-8
    assert np.max(sparse_state.U) > 0.0


def test_sparse_short_simulation_matches_dense_short_simulation():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    dense_results = simulate(
        x0,
        p,
        c,
        max_steps=5,
        solver_name="dense",
    )

    sparse_results = simulate(
        x0,
        p,
        c,
        max_steps=5,
        solver_name="sparse",
    )

    assert dense_results.final_state.step_index == sparse_results.final_state.step_index
    assert np.isclose(dense_results.final_state.time, sparse_results.final_state.time)
    assert np.isclose(dense_results.final_state.age, sparse_results.final_state.age)

    assert np.allclose(
        dense_results.final_state.U,
        sparse_results.final_state.U,
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.allclose(
        dense_results.time_series.total_mass,
        sparse_results.time_series.total_mass,
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.allclose(
        dense_results.time_series.legacy_mass,
        sparse_results.time_series.legacy_mass,
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.allclose(
        dense_results.time_series.top_height,
        sparse_results.time_series.top_height,
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.allclose(
        dense_results.time_series.basal_area,
        sparse_results.time_series.basal_area,
        rtol=1e-10,
        atol=1e-10,
    )
    


def test_simulate_runs_short_baseline():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(x0, p, c, max_steps=3)

    assert results.final_state.step_index == 3
    assert results.metadata["n_steps_run"] == 3
    assert results.metadata["max_steps"] == 3

    assert len(results.time_series.times) == 4
    assert len(results.time_series.ages) == 4
    assert len(results.time_series.total_mass) == 4
    assert len(results.time_series.legacy_mass) == 4
    assert len(results.time_series.top_height) == 4
    assert len(results.time_series.basal_area) == 4

    assert results.final_state.U.shape == (
        p.numerics.grid.nx,
        p.numerics.grid.ny,
    )

    assert np.all(np.isfinite(results.final_state.U))
    assert results.time_series.total_mass[-1] > 0.0

def test_simulate_uses_solver_from_numerical_parameters():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(
        x0,
        p,
        c,
        max_steps=2,
    )

    assert results.metadata["solver"] == "sparse_legacy"
    assert results.metadata["solver_requested"] is None
    assert results.metadata["matrix_storage"] == "sparse"
    
def test_simulate_runs_with_progress_disabled():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(
        x0,
        p,
        c,
        max_steps=2,
        progress=False,
    )

    assert results.final_state.step_index == 2


def test_simulate_runs_with_progress_enabled():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(
        x0,
        p,
        c,
        max_steps=2,
        progress=True,
    )

    assert results.final_state.step_index == 2
