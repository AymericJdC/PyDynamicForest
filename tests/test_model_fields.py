# SPDX-License-Identifier: LGPL-3.0-or-later
"""Coefficient laws and evaluation of the model fields (legacy and state pathways)."""

from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from examples.baseline import (
    build_context,
    build_initial_condition,
    build_parameters,
    short_config,
)
from pydynamicforest.initial_conditions import build_initial_state
from pydynamicforest.model import (
    check_model_fields_are_finite,
    check_model_fields_shapes,
    evaluate_model_fields,
    evaluate_state_model_fields,
)
from pydynamicforest.solver import (
    evaluate_model_fields_for_solver,
    get_model_field,
    model_fields_to_legacy_dict,
    simulate,
)
from pydynamicforest.types import CoefficientLaw, ModelFields


def test_model_fields_are_valid_on_baseline_grid():
    p = build_parameters()

    fields = evaluate_model_fields(p, time=0.0)

    expected_shape = (p.numerics.grid.nx, p.numerics.grid.ny)

    assert set(fields.keys()) == {
        "diffusion",
        "mortality",
        "height_growth",
        "dbh_growth",
    }

    assert check_model_fields_shapes(fields, expected_shape)
    assert check_model_fields_are_finite(fields)

    for values in fields.values():
        assert isinstance(values, np.ndarray)
        assert values.shape == expected_shape


def test_baseline_model_fields_have_expected_ranges():
    p = build_parameters()
    fields = evaluate_model_fields(p, time=0.0)

    diffusion = fields["diffusion"]
    mortality = fields["mortality"]
    height_growth = fields["height_growth"]
    dbh_growth = fields["dbh_growth"]

    assert np.all(diffusion >= 0.0)
    assert np.all(mortality >= 0.0)

    assert np.min(height_growth) >= 0.0
    assert np.max(height_growth) <= 1.78 / p.model.physical_scales.height_scale

    assert np.min(dbh_growth) >= 0.0
    assert np.max(dbh_growth) <= 0.0135 / p.model.physical_scales.dbh_scale


def test_model_fields_stores_expected_arrays():
    diffusion = np.ones((3, 4)) * 0.1
    mortality = np.ones((3, 4)) * 0.2
    height_growth = np.ones((3, 4)) * 0.3
    dbh_growth = np.ones((3, 4)) * 0.4
    status = np.ones((3, 4)) * 0.5

    fields = ModelFields(
        diffusion=diffusion,
        mortality=mortality,
        height_growth=height_growth,
        dbh_growth=dbh_growth,
        status=status,
        description="test model fields",
    )

    assert fields.diffusion.shape == (3, 4)
    assert fields.mortality.shape == (3, 4)
    assert fields.height_growth.shape == (3, 4)
    assert fields.dbh_growth.shape == (3, 4)
    assert fields.status.shape == (3, 4)

    assert np.allclose(fields.diffusion, diffusion)
    assert np.allclose(fields.mortality, mortality)
    assert np.allclose(fields.height_growth, height_growth)
    assert np.allclose(fields.dbh_growth, dbh_growth)
    assert np.allclose(fields.status, status)

    assert fields.description == "test model fields"


def test_model_fields_accepts_no_status():
    diffusion = np.ones((2, 2))
    mortality = np.ones((2, 2))
    height_growth = np.ones((2, 2))
    dbh_growth = np.ones((2, 2))

    fields = ModelFields(
        diffusion=diffusion,
        mortality=mortality,
        height_growth=height_growth,
        dbh_growth=dbh_growth,
    )

    assert fields.status is None
    assert fields.description is None


def test_evaluate_model_fields_returns_expected_shapes():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    fields = evaluate_state_model_fields(
        p,
        state,
        derived=None,
        context=c,
    )

    expected_shape = (
        p.numerics.grid.nx,
        p.numerics.grid.ny,
    )

    assert fields.diffusion.shape == expected_shape
    assert fields.mortality.shape == expected_shape
    assert fields.height_growth.shape == expected_shape
    assert fields.dbh_growth.shape == expected_shape
    assert fields.status is None


def test_evaluate_model_fields_preserves_baseline_laws():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    fields = evaluate_state_model_fields(
        p,
        state,
        derived=None,
        context=c,
    )

    grid = p.numerics.grid

    diffusion_value = p.model.diffusion_law.parameters["value"]
    mortality_value = p.model.mortality_law.parameters["value"]

    height_rate = p.model.height_growth_law.parameters["normalized_rate"]
    dbh_rate = p.model.dbh_growth_law.parameters["normalized_rate"]

    expected_height_growth = np.zeros((grid.nx, grid.ny))
    expected_dbh_growth = np.zeros((grid.nx, grid.ny))

    for i, x in enumerate(grid.x):
        for j, y in enumerate(grid.y):
            expected_height_growth[i, j] = height_rate * (1.0 - x)
            expected_dbh_growth[i, j] = dbh_rate * (1.0 - y)

    assert np.allclose(fields.diffusion, diffusion_value)
    assert np.allclose(fields.mortality, mortality_value)
    assert np.allclose(fields.height_growth, expected_height_growth)
    assert np.allclose(fields.dbh_growth, expected_dbh_growth)


def test_evaluate_model_fields_supports_context_dependent_law():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    def context_dependent_mortality(
        t,
        x,
        y,
        state=None,
        derived=None,
        context=None,
        parameters=None,
    ):
        base = parameters["base"]

        if context is not None and context.name.endswith("_context"):
            return base + parameters["context_increment"]

        return base

    mortality_law = CoefficientLaw(
        name="context_dependent_mortality_test",
        function=context_dependent_mortality,
        parameters={
            "base": 0.1,
            "context_increment": 0.2,
        },
        units="1/year",
    )

    modified_model = replace(
        p.model,
        mortality_law=mortality_law,
    )

    modified_parameters = replace(
        p,
        model=modified_model,
    )

    fields = evaluate_state_model_fields(
        modified_parameters,
        state,
        derived=None,
        context=c,
    )

    assert np.allclose(fields.mortality, 0.3)

def test_evaluate_model_fields_supports_derived_dependent_law():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    status_field = np.zeros_like(state.U)

    derived = SimpleNamespace(
        total_mass=1234.0,
        status_field=status_field,
    )

    def derived_dependent_mortality(
        t,
        x,
        y,
        state=None,
        derived=None,
        context=None,
        parameters=None,
    ):
        return parameters["base"] + parameters["alpha"] * derived.total_mass

    mortality_law = CoefficientLaw(
        name="derived_dependent_mortality_test",
        function=derived_dependent_mortality,
        parameters={
            "base": 0.1,
            "alpha": 0.001,
        },
        units="1/year",
    )

    modified_model = replace(
        p.model,
        mortality_law=mortality_law,
    )

    modified_parameters = replace(
        p,
        model=modified_model,
    )

    fields = evaluate_state_model_fields(
        modified_parameters,
        state,
        derived=derived,
        context=c,
    )

    expected_mortality = 0.1 + 0.001 * 1234.0

    assert np.allclose(fields.mortality, expected_mortality)


def test_evaluate_model_fields_propagates_derived_status_field():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    status_field = np.ones_like(state.U) * 0.75

    derived = SimpleNamespace(
        total_mass=1234.0,
        status_field=status_field,
    )

    fields = evaluate_state_model_fields(
        p,
        state,
        derived=derived,
        context=c,
    )

    assert fields.status is not None
    assert np.allclose(fields.status, status_field)


def test_evaluate_model_fields_supports_local_derived_status_law():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    grid = p.numerics.grid

    status_field = np.zeros_like(state.U)

    for i, x in enumerate(grid.x):
        for j, y in enumerate(grid.y):
            status_field[i, j] = x + y

    derived = SimpleNamespace(
        total_mass=1234.0,
        status_field=status_field,
    )

    def status_dependent_height_growth(
        t,
        x,
        y,
        state=None,
        derived=None,
        context=None,
        parameters=None,
    ):
        # Here we deliberately reconstruct the grid index from x and y
        # for test purposes. This is not meant as a production pattern.
        grid = parameters["grid"]

        i = int(np.argmin(np.abs(grid.x - x)))
        j = int(np.argmin(np.abs(grid.y - y)))

        return parameters["base"] * (1.0 - derived.status_field[i, j])

    height_growth_law = CoefficientLaw(
        name="status_dependent_height_growth_test",
        function=status_dependent_height_growth,
        parameters={
            "base": 0.5,
            "grid": grid,
        },
        units="normalized_height/year",
    )

    modified_model = replace(
        p.model,
        height_growth_law=height_growth_law,
    )

    modified_parameters = replace(
        p,
        model=modified_model,
    )

    fields = evaluate_state_model_fields(
        modified_parameters,
        state,
        derived=derived,
        context=c,
    )

    expected_height_growth = 0.5 * (1.0 - status_field)

    assert np.allclose(fields.height_growth, expected_height_growth)


def get_field(fields, name):
    """
    Return a model field from either the legacy dictionary format
    or the state-aware ModelFields format.
    """

    if isinstance(fields, dict):
        return fields[name]

    return getattr(fields, name)

def test_solver_model_field_evaluation_defaults_to_legacy():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    fields = evaluate_model_fields_for_solver(
        state,
        p,
        context=c,
    )

    assert fields is not None


def test_solver_model_field_evaluation_legacy_mode_matches_expected_diffusion():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    p = replace(
        p,
        numerics=replace(
            p.numerics,
            model_field_evaluation="legacy",
        ),
    )

    fields = evaluate_model_fields_for_solver(
        state,
        p,
        context=c,
    )

    expected_diffusion = p.model.diffusion_law.parameters["value"]

    assert isinstance(fields, dict)
    assert "diffusion" in fields
    assert np.allclose(fields["diffusion"], expected_diffusion)


def test_solver_model_field_evaluation_state_mode_returns_model_fields():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    p = replace(
        p,
        numerics=replace(
            p.numerics,
            model_field_evaluation="state",
        ),
    )

    fields = evaluate_model_fields_for_solver(
        state,
        p,
        context=c,
    )

    expected_shape = (
        p.numerics.grid.nx,
        p.numerics.grid.ny,
    )

    assert isinstance(fields, ModelFields)
    assert fields.diffusion.shape == expected_shape
    assert fields.mortality.shape == expected_shape
    assert fields.height_growth.shape == expected_shape
    assert fields.dbh_growth.shape == expected_shape
        
def test_legacy_and_state_model_field_modes_match_for_baseline():
    """
    For the current baseline laws, the legacy time-based and state-aware
    model-field evaluation modes should produce the same coefficient fields.

    This test provides a guard before any future migration of the solver
    toward the state-aware pathway.
    """

    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state = build_initial_state(x0, p, c)

    legacy_p = replace(
        p,
        numerics=replace(
            p.numerics,
            model_field_evaluation="legacy",
        ),
    )

    state_p = replace(
        p,
        numerics=replace(
            p.numerics,
            model_field_evaluation="state",
        ),
    )

    legacy_fields = evaluate_model_fields_for_solver(
        state,
        legacy_p,
        context=c,
    )

    state_fields = evaluate_model_fields_for_solver(
        state,
        state_p,
        context=c,
    )

    assert isinstance(legacy_fields, dict)
    assert isinstance(state_fields, ModelFields)

    field_names = [
        "diffusion",
        "mortality",
        "height_growth",
        "dbh_growth",
    ]

    for name in field_names:
        legacy_field = get_field(legacy_fields, name)
        state_field = get_field(state_fields, name)

        assert legacy_field.shape == state_field.shape
        assert np.allclose(legacy_field, state_field)

def test_short_simulation_runs_with_state_model_field_evaluation():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    p = replace(
        p,
        numerics=replace(
            p.numerics,
            model_field_evaluation="state",
        ),
    )

    results = simulate(
        x0,
        p,
        c,
        max_steps=2,
    )

    assert results.final_state.step_index == 2
    assert results.metadata["n_steps_run"] == 2

def test_short_simulation_matches_between_legacy_and_state_model_field_modes():
    """
    For the current baseline laws, a short simulation should give the same
    numerical results when model fields are evaluated through the legacy
    pathway or through the state-aware pathway.

    This test is a guard before any future migration of the solver toward
    state-aware model laws.
    """

    config = short_config()

    x0 = build_initial_condition(config)
    p = build_parameters(config)
    c = build_context(config)

    legacy_p = replace(
        p,
        numerics=replace(
            p.numerics,
            model_field_evaluation="legacy",
        ),
    )

    state_p = replace(
        p,
        numerics=replace(
            p.numerics,
            model_field_evaluation="state",
        ),
    )

    legacy_results = simulate(
        x0,
        legacy_p,
        c,
        max_steps=5,
    )

    state_results = simulate(
        x0,
        state_p,
        c,
        max_steps=5,
    )

    assert legacy_results.final_state.step_index == state_results.final_state.step_index
    assert legacy_results.final_state.time == state_results.final_state.time
    assert legacy_results.final_state.age == state_results.final_state.age

    assert np.allclose(
        legacy_results.final_state.U,
        state_results.final_state.U,
        rtol=1e-12,
        atol=1e-14,
    )

    time_series_fields = [
        "total_mass",
        "legacy_mass",
        "minimum_density",
        "top_height",
        "basal_area",
    ]

    for field_name in time_series_fields:
        legacy_values = np.asarray(
            getattr(legacy_results.time_series, field_name)
        )
        state_values = np.asarray(
            getattr(state_results.time_series, field_name)
        )

        assert np.allclose(
            legacy_values,
            state_values,
            rtol=1e-12,
            atol=1e-14,
        )


def test_get_model_field_from_legacy_dict():
    fields = {
        "diffusion": np.ones((2, 3)) * 0.1,
        "mortality": np.ones((2, 3)) * 0.2,
    }

    assert np.allclose(
        get_model_field(fields, "diffusion"),
        np.ones((2, 3)) * 0.1,
    )

    assert np.allclose(
        get_model_field(fields, "mortality"),
        np.ones((2, 3)) * 0.2,
    )


def test_get_model_field_from_model_fields():
    fields = ModelFields(
        diffusion=np.ones((2, 3)) * 0.1,
        mortality=np.ones((2, 3)) * 0.2,
        height_growth=np.ones((2, 3)) * 0.3,
        dbh_growth=np.ones((2, 3)) * 0.4,
        status=np.ones((2, 3)) * 0.5,
    )

    assert np.allclose(
        get_model_field(fields, "diffusion"),
        np.ones((2, 3)) * 0.1,
    )

    assert np.allclose(
        get_model_field(fields, "height_growth"),
        np.ones((2, 3)) * 0.3,
    )

    assert np.allclose(
        get_model_field(fields, "status"),
        np.ones((2, 3)) * 0.5,
    )


def test_get_model_field_unknown_field_raises():
    fields = ModelFields(
        diffusion=np.ones((2, 2)),
        mortality=np.ones((2, 2)),
        height_growth=np.ones((2, 2)),
        dbh_growth=np.ones((2, 2)),
    )

    with pytest.raises(KeyError, match="Unknown model field"):
        get_model_field(fields, "unknown")


def test_model_fields_to_legacy_dict_accepts_legacy_dict():
    fields = {
        "diffusion": np.ones((2, 2)) * 0.1,
        "mortality": np.ones((2, 2)) * 0.2,
        "height_growth": np.ones((2, 2)) * 0.3,
        "dbh_growth": np.ones((2, 2)) * 0.4,
        "status": None,
    }

    converted = model_fields_to_legacy_dict(fields)

    assert converted is fields


def test_model_fields_to_legacy_dict_converts_model_fields():
    fields = ModelFields(
        diffusion=np.ones((2, 2)) * 0.1,
        mortality=np.ones((2, 2)) * 0.2,
        height_growth=np.ones((2, 2)) * 0.3,
        dbh_growth=np.ones((2, 2)) * 0.4,
        status=np.ones((2, 2)) * 0.5,
    )

    converted = model_fields_to_legacy_dict(fields)

    assert isinstance(converted, dict)
    assert np.allclose(converted["diffusion"], fields.diffusion)
    assert np.allclose(converted["mortality"], fields.mortality)
    assert np.allclose(converted["height_growth"], fields.height_growth)
    assert np.allclose(converted["dbh_growth"], fields.dbh_growth)
    assert np.allclose(converted["status"], fields.status)
