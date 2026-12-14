# SPDX-License-Identifier: LGPL-3.0-or-later
"""Quadrature, mass conventions and stand diagnostics."""


import numpy as np

from examples.baseline import build_context, build_initial_condition, build_parameters
from pydynamicforest.diagnostics import (
    basal_area,
    legacy_mass,
    mass_diagnostics,
    minimum_density,
    top_height,
    total_mass,
    trapezoidal_mass,
)
from pydynamicforest.initial_conditions import build_initial_state
from pydynamicforest.numerics import integrate_2d_trapezoidal, trapezoidal_weights_2d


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


def test_initial_mass_conventions_are_explicit():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)

    trap_mass = trapezoidal_mass(state0.U, p)
    leg_mass = legacy_mass(state0.U, p)
    default_mass = total_mass(state0.U, p)

    assert np.isclose(trap_mass, x0.mass_target)
    assert np.isclose(default_mass, trap_mass)

    assert leg_mass > 0.0
    assert not np.isnan(leg_mass)


def test_mass_diagnostics_contains_expected_keys():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)

    diagnostics = mass_diagnostics(state0.U, p)

    assert set(diagnostics.keys()) == {
        "trapezoidal_mass",
        "legacy_mass",
        "absolute_difference",
    }

    assert diagnostics["trapezoidal_mass"] > 0.0
    assert diagnostics["legacy_mass"] > 0.0
    assert diagnostics["absolute_difference"] >= 0.0


def test_initial_state_diagnostics_are_valid():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)

    mass = total_mass(state0.U, p)
    ba = basal_area(state0.U, p)
    htop = top_height(state0.U, p)
    min_u = minimum_density(state0.U)

    assert abs(mass - x0.mass_target) < 1e-8
    assert ba >= 0.0
    assert 0.0 <= htop <= p.model.physical_scales.height_scale
    assert min_u >= -p.numerics.positivity_tolerance
