# SPDX-License-Identifier: LGPL-3.0-or-later
"""Coefficient laws and their evaluation on the grid, including state-aware laws."""

from dataclasses import replace

import numpy as np
import pytest

from examples.baseline import build_context, build_initial_condition, build_parameters
from pydynamicforest.initial_conditions import build_initial_state
from pydynamicforest.model import evaluate_model_fields, has_state_aware_law
from pydynamicforest.numerics import compute_derived_quantities
from pydynamicforest.scheme import ConstantCoefficientStepper, advance_one_step
from pydynamicforest.solver import simulate
from pydynamicforest.types import CoefficientLaw, ModelFields

NAMES = ("diffusion", "mortality", "height_growth", "dbh_growth")


@pytest.fixture()
def setup():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()
    state = build_initial_state(x0, p, c)
    return x0, p, c, state


def _with_law(p, attr, law):
    return replace(p, model=replace(p.model, **{attr: law}))


def test_model_fields_are_valid_on_baseline_grid(setup):
    _, p, _, _ = setup
    fields = evaluate_model_fields(p, time=0.0)

    assert isinstance(fields, ModelFields)
    assert fields.status is None
    for name in NAMES:
        values = getattr(fields, name)
        assert values.shape == (p.numerics.grid.nx, p.numerics.grid.ny)
        assert np.all(np.isfinite(values))
    assert not has_state_aware_law(p)


def test_baseline_model_fields_follow_the_laws(setup):
    _, p, _, _ = setup
    fields = evaluate_model_fields(p, time=0.0)
    grid = p.numerics.grid
    H, Phi = p.model.physical_scales.height_scale, p.model.physical_scales.dbh_scale
    h, d = np.meshgrid(grid.x, grid.y, indexing="ij")

    assert np.allclose(fields.diffusion, p.model.diffusion_law.parameters["value"])
    assert np.allclose(fields.mortality, p.model.mortality_law.parameters["value"])
    assert np.allclose(fields.height_growth, 1.78 / H * (1.0 - h))
    assert np.allclose(fields.dbh_growth, 0.0135 / Phi * (1.0 - d))


def test_state_aware_law_receives_state_derived_context_and_node(setup):
    _, p, c, state = setup
    derived = compute_derived_quantities(state, p)

    def height_growth(t, h, d, *, state, derived, context, parameters, node):
        # potential growth reduced by competition: depends on the local status
        assert context is c
        return parameters["rate"] * (1.0 - derived.status_field[node])

    law = CoefficientLaw("status_dependent", height_growth, parameters={"rate": 0.5}, state_aware=True)
    q = _with_law(p, "height_growth_law", law)
    assert has_state_aware_law(q)

    fields = evaluate_model_fields(q, state.time, state, derived, c)
    assert np.allclose(fields.height_growth, 0.5 * (1.0 - derived.status_field))
    assert fields.status is derived.status_field
    with pytest.raises(ValueError, match="depends on the state"):
        evaluate_model_fields(q, 0.0)


def test_density_dependent_mortality_changes_the_step(setup):
    _, p, c, state = setup

    def mortality(t, h, d, *, state, derived, context, parameters, node):
        return parameters["K"] * derived.total_mass / parameters["N_ref"]

    K = p.model.mortality_law.parameters["value"]
    derived = compute_derived_quantities(state, p)
    # N_ref equal to the current number of trees: identical to the constant law
    same = CoefficientLaw("density_mortality", mortality, parameters={"K": K, "N_ref": derived.total_mass}, state_aware=True)
    double = CoefficientLaw("density_mortality", mortality, parameters={"K": K, "N_ref": 0.5 * derived.total_mass}, state_aware=True)

    ref = advance_one_step(state, p)
    a = advance_one_step(state, _with_law(p, "mortality_law", same), context=c)
    b = advance_one_step(state, _with_law(p, "mortality_law", double), context=c)
    assert np.allclose(a.U, ref.U, rtol=1e-13, atol=0.0)
    assert np.sum(b.U) < np.sum(a.U)


def test_short_simulation_with_state_aware_law_matches_constant_law(setup):
    x0, p, c, _ = setup
    K = p.model.mortality_law.parameters["value"]

    def mortality(t, h, d, *, state, derived, context, parameters, node):
        return parameters["K"]

    law = CoefficientLaw("constant_but_state_aware", mortality, parameters={"K": K}, state_aware=True)
    q = _with_law(p, "mortality_law", law)
    a = simulate(x0, p, c, max_steps=3)
    b = simulate(x0, q, c, max_steps=3)
    assert np.array_equal(a.final_state.U, b.final_state.U)
    with pytest.raises(ValueError, match="do not depend on the state"):
        ConstantCoefficientStepper(q)
