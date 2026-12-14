# SPDX-License-Identifier: LGPL-3.0-or-later
"""The vectorised scheme against the loop-based reference implementation."""

import warnings
from dataclasses import replace

import numpy as np
import pytest
import scipy.sparse as sp

from examples.baseline import build_context, build_initial_condition, build_parameters
from pydynamicforest.initial_conditions import build_initial_state
from pydynamicforest.model import evaluate_model_fields
from pydynamicforest.numerics import compute_derived_quantities, cumulative_integral_2d_trapezoidal
from pydynamicforest.scheme import (
    ConstantCoefficientStepper,
    advance_one_step,
    assemble_system,
    cfl_number,
    compute_transport,
    solve_linear_system,
)
from pydynamicforest.types import State
from tests.reference_scheme import (
    advance_one_step_dense_legacy,
    advance_one_step_sparse_legacy,
    assemble_sparse_legacy_system,
    compute_derived_quantities_loops,
    compute_transport_legacy,
)
from tests.reference_scheme import cumulative_integral_2d_trapezoidal as cumulative_integral_loops


@pytest.fixture(scope="module")
def setup():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()
    state = build_initial_state(x0, p, c)
    return x0, p, c, state


def _random_state(p, seed=0):
    rng = np.random.default_rng(seed)
    g = p.numerics.grid
    return State(time=0.0, age=37.0, U=rng.random((g.nx, g.ny)), step_index=0)


def _close(a, b, rtol=1e-12):
    scale = max(np.max(np.abs(a)), np.max(np.abs(b)), 1e-300)
    return np.max(np.abs(a - b)) <= rtol * scale


def test_cumulative_integral_matches_loops(setup):
    _, p, _, _ = setup
    U = _random_state(p).U
    g = p.numerics.grid
    assert _close(
        cumulative_integral_2d_trapezoidal(U, g.dx, g.dy),
        cumulative_integral_loops(U, g.dx, g.dy),
        rtol=1e-13,
    )


def test_derived_quantities_match_loops(setup):
    _, p, _, state = setup
    a = compute_derived_quantities(state, p)
    b = compute_derived_quantities_loops(state, p)
    assert a.total_mass == pytest.approx(b.total_mass, rel=1e-13)
    assert _close(a.status_field, b.status_field, rtol=1e-13)
    assert np.min(a.status_field) >= 0.0 and np.max(a.status_field) <= 1.0 + 1e-12


@pytest.mark.parametrize("signs", ["positive", "mixed"])
def test_transport_matches_loops(setup, signs):
    _, p, _, _ = setup
    state = _random_state(p, seed=1)
    derived = compute_derived_quantities(state, p)
    f0 = evaluate_model_fields(p, 0.0)
    fields = {"height_growth": f0.height_growth, "dbh_growth": f0.dbh_growth}
    if signs == "mixed":
        # velocities of both signs exercise the two upwind branches
        rng = np.random.default_rng(2)
        fields["height_growth"] = rng.normal(size=state.U.shape)
        fields["dbh_growth"] = rng.normal(size=state.U.shape)
    assert _close(
        compute_transport(state, p, derived, fields),
        compute_transport_legacy(state, p, derived, fields),
    )


def test_assembled_system_matches_loops(setup):
    _, p, _, _ = setup
    state = _random_state(p, seed=3)
    derived = compute_derived_quantities(state, p)
    fields = evaluate_model_fields(p, p.numerics.time.dt)
    transport = compute_transport_legacy(state, p, derived, fields)
    A1, b1 = assemble_system(state, p, derived, fields, transport)
    A0, b0 = assemble_sparse_legacy_system(state, p, derived, fields, transport)
    assert _close(A1.toarray(), A0.toarray(), rtol=1e-14)
    assert _close(b1, b0, rtol=1e-14)


def test_assembled_matrix_is_symmetric_positive_definite(setup):
    _, p, _, state = setup
    derived = compute_derived_quantities(state, p)
    fields = evaluate_model_fields(p, p.numerics.time.dt)
    A, _ = assemble_system(state, p, derived, fields, np.zeros_like(state.U))
    assert abs(A - A.T).max() == 0.0
    off = abs(A - sp.diags(A.diagonal()))
    assert np.all(A.diagonal() > np.asarray(off.sum(axis=1)).ravel())


def test_cg_matches_direct_solve(setup):
    _, p, _, state = setup
    derived = compute_derived_quantities(state, p)
    fields = evaluate_model_fields(p, p.numerics.time.dt)
    transport = compute_transport(state, p, derived, fields)
    A, b = assemble_system(state, p, derived, fields, transport)
    x_direct = solve_linear_system(A, b, "direct")
    x_cg = solve_linear_system(A, b, "cg", x0=state.U.ravel())
    assert _close(x_cg, x_direct, rtol=1e-11)


def test_unknown_linear_solver_is_rejected(setup):
    _, p, _, state = setup
    derived = compute_derived_quantities(state, p)
    fields = evaluate_model_fields(p, p.numerics.time.dt)
    A, b = assemble_system(state, p, derived, fields, np.zeros_like(state.U))
    with pytest.raises(ValueError):
        solve_linear_system(A, b, "gmres")


def test_dense_and_sparse_loops_agree(setup):
    _, p, _, state = setup
    assert _close(advance_one_step_dense_legacy(state, p).U, advance_one_step_sparse_legacy(state, p).U, rtol=1e-10)


@pytest.mark.parametrize("solver, rtol", [("direct", 1e-11), ("cg", 1e-10)])
def test_one_step_matches_loops(setup, solver, rtol):
    _, p, _, state = setup
    new = advance_one_step(state, p, linear_solver=solver)
    ref = advance_one_step_sparse_legacy(state, p)
    assert new.step_index == 1 and new.time == pytest.approx(p.numerics.time.dt)
    assert _close(new.U, ref.U, rtol=rtol)


@pytest.mark.parametrize("solver", ["direct", "cg"])
def test_ten_steps_match_loops(setup, solver):
    _, p, _, state = setup
    new, ref = state, state
    for _ in range(10):
        new = advance_one_step(new, p, linear_solver=solver)
        ref = advance_one_step_sparse_legacy(ref, p)
    assert _close(new.U, ref.U, rtol=1e-10)


@pytest.mark.parametrize("solver", ["direct", "cg"])
def test_constant_coefficient_stepper_matches_one_step(setup, solver):
    _, p, _, state = setup
    stepper = ConstantCoefficientStepper(p, linear_solver=solver)
    U = stepper.step(state.U)
    assert _close(U, advance_one_step(state, p, linear_solver=solver).U, rtol=1e-11)


def test_height_status_exponent_changes_only_height_transport(setup):
    _, p, _, state = setup
    a = ConstantCoefficientStepper(p, height_status_exponent=1.0)
    b = ConstantCoefficientStepper(p, height_status_exponent=0.5)
    S = a.status(state.U)
    assert not np.allclose(a.transport(state.U, S), b.transport(state.U, S))
    a.sum_x = np.zeros_like(a.sum_x)
    b.sum_x = np.zeros_like(b.sum_x)
    assert _close(a.transport(state.U, S), b.transport(state.U, S), rtol=1e-15)
    with pytest.raises(ValueError):
        ConstantCoefficientStepper(p, height_status_exponent=-1.0)


def test_cfl_number_and_warning(setup):
    _, p, _, _ = setup
    assert 0.0 < cfl_number(p) < 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ConstantCoefficientStepper(p)
    time = replace(p.numerics.time, n_steps=1)
    coarse = replace(p, numerics=replace(p.numerics, time=time))
    assert cfl_number(coarse) > 1.0
    with pytest.warns(RuntimeWarning, match="CFL"):
        ConstantCoefficientStepper(coarse)
