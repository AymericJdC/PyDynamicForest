# SPDX-License-Identifier: LGPL-3.0-or-later
"""Quadrature, mass conventions and stand diagnostics."""


import numpy as np

from examples.baseline import build_context, build_initial_condition, build_parameters
from pydynamicforest.diagnostics import minimum_density, state_diagnostics
from pydynamicforest.initial_conditions import build_initial_state
from pydynamicforest.numerics import integrate_2d_trapezoidal, trapezoidal_weights_2d
from pydynamicforest.observation_operators import basal_area_consistent, stand_density
from tests.reference_scheme import legacy_basal_area, legacy_mass


def test_trapezoidal_weights_2d_shape_and_values():
    weights = trapezoidal_weights_2d(4, 5)

    assert weights.shape == (4, 5)

    # Corners
    assert weights[0, 0] == 0.25
    assert weights[0, -1] == 0.25
    assert weights[-1, 0] == 0.25
    assert weights[-1, -1] == 0.25

    # Edges
    assert weights[0, 2] == 0.5
    assert weights[-1, 2] == 0.5
    assert weights[2, 0] == 0.5
    assert weights[2, -1] == 0.5

    # Interior
    assert weights[1, 1] == 1.0


def test_integrate_constant_field_on_unit_square():
    nx = 11
    ny = 11

    V = np.ones((nx, ny))

    dx = 1.0 / (nx - 1)
    dy = 1.0 / (ny - 1)

    integral = integrate_2d_trapezoidal(V, dx, dy)

    assert np.isclose(integral, 1.0)


def test_integrate_linear_field_on_unit_square():
    nx = 21
    ny = 21

    x = np.linspace(0.0, 1.0, nx)
    y = np.linspace(0.0, 1.0, ny)

    X, Y = np.meshgrid(x, y, indexing="ij")

    V = X + Y

    dx = 1.0 / (nx - 1)
    dy = 1.0 / (ny - 1)

    integral = integrate_2d_trapezoidal(V, dx, dy)

    # Integral of x + y over [0,1]x[0,1] is 1.
    assert np.isclose(integral, 1.0)


def test_initial_stand_density_and_mass_conventions():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)

    assert np.isclose(stand_density(state0.U, p), x0.mass_target)
    # formula of the original script (right Riemann sum), used for regression
    leg_mass = legacy_mass(state0.U, p)
    assert leg_mass > 0.0
    assert not np.isnan(leg_mass)


def test_basal_area_matches_original_formula():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)

    assert np.isclose(basal_area_consistent(state0.U, p), legacy_basal_area(state0.U, p), rtol=1e-12)


def test_initial_state_diagnostics_are_valid():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)
    d = state_diagnostics(state0, p)

    assert set(d) == {"time", "age", "stand_density", "basal_area", "dominant_height", "minimum_density"}
    assert abs(d["stand_density"] - x0.mass_target) < 1e-8
    assert d["basal_area"] >= 0.0
    assert 0.0 <= d["dominant_height"] <= p.model.physical_scales.height_scale
    assert d["minimum_density"] == minimum_density(state0.U)
    assert d["minimum_density"] >= -p.numerics.positivity_tolerance
