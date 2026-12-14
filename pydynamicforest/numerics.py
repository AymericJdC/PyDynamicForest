# SPDX-License-Identifier: LGPL-3.0-or-later
"""
Numerical utilities for PyDynamicForest.

This module contains low-level numerical operations used by the solver:
    - trapezoidal quadrature weights,
    - cumulative 2D integration,
    - status field computation,
    - derived numerical quantities.

The goal is to keep these operations separate from:
    - model definitions,
    - scenario definitions,
    - forest diagnostics,
    - plotting and exports.
"""

import numpy as np

from pydynamicforest.types import DerivedQuantities, Parameters, State


def trapezoidal_weights_1d(
    n_points: int,
    spacing: float,
) -> np.ndarray:
    """Return dimensional one-dimensional trapezoidal quadrature weights.

    The first and last nodes receive half weights, and interior nodes receive
    full weights. The weights include ``spacing`` so their sum is the length
    of a uniform grid interval.
    """

    if n_points < 2:
        raise ValueError("At least two grid points are required.")
    if spacing <= 0.0:
        raise ValueError("Grid spacing must be strictly positive.")

    weights = np.full(n_points, spacing, dtype=float)
    weights[0] *= 0.5
    weights[-1] *= 0.5
    return weights


def height_trapezoidal_weights(p: Parameters) -> np.ndarray:
    """Return trapezoidal weights for the normalized height coordinate."""

    grid = p.numerics.grid
    return trapezoidal_weights_1d(grid.nx, grid.dx)


def dbh_trapezoidal_weights(p: Parameters) -> np.ndarray:
    """Return trapezoidal weights for the normalized DBH coordinate."""

    grid = p.numerics.grid
    return trapezoidal_weights_1d(grid.ny, grid.dy)


def product_trapezoidal_weights(p: Parameters) -> np.ndarray:
    """Return dimensional tensor-product weights in height-DBH axis order."""

    return np.outer(
        height_trapezoidal_weights(p),
        dbh_trapezoidal_weights(p),
    )


def trapezoidal_weights_2d(nx: int, ny: int) -> np.ndarray:
    """
    Return 2D trapezoidal weights on a tensor-product grid.

    Interior points have weight 1.
    Boundary points have weight 1/2 in the corresponding direction.
    Corners have weight 1/4.
    """

    wx = np.ones(nx)
    wy = np.ones(ny)

    wx[0] = 0.5
    wx[-1] = 0.5

    wy[0] = 0.5
    wy[-1] = 0.5

    return np.outer(wx, wy)


def integrate_2d_trapezoidal(
    V: np.ndarray,
    dx: float,
    dy: float,
) -> float:
    """
    Integrate a 2D field using the tensor-product trapezoidal rule.
    """

    nx, ny = V.shape
    weights = trapezoidal_weights_2d(nx, ny)

    return float(dx * dy * np.sum(weights * V))

def compute_status_field(
    cumulative_distribution: np.ndarray,
    total_mass: float,
    epsilon_zero_mass: float,
) -> np.ndarray:
    """
    Compute the status field S = J / total_mass.

    If total_mass is too small, epsilon_zero_mass is used to avoid division
    by zero.
    """

    denominator = max(total_mass, epsilon_zero_mass)
    return cumulative_distribution / denominator


def cumulative_integral_2d_trapezoidal(
    U: np.ndarray,
    dx: float,
    dy: float,
) -> np.ndarray:
    """Cumulative 2D trapezoidal integral (exact for the bilinear interpolant).

    ``J[i, j]`` is the sum of the trapezoidal cell integrals over
    ``[x_0, x_i] x [y_0, y_j]``; the first row and column are zero.
    """

    cell = 0.25 * dx * dy * (U[1:, 1:] + U[:-1, 1:] + U[1:, :-1] + U[:-1, :-1])
    J = np.zeros_like(U, dtype=float)
    J[1:, 1:] = np.cumsum(np.cumsum(cell, axis=0), axis=1)
    return J


def compute_derived_quantities(state: State, p: Parameters) -> DerivedQuantities:
    """Cumulative integral J, total number of trees N = J[-1, -1] and status S = J / N."""

    grid = p.numerics.grid
    J = cumulative_integral_2d_trapezoidal(state.U, grid.dx, grid.dy)
    total_mass = float(J[-1, -1])
    S = compute_status_field(J, total_mass, p.numerics.epsilon_zero_mass)
    return DerivedQuantities(
        cumulative_distribution=J,
        status_field=S,
        total_mass=total_mass,
        minimum_density=float(np.min(state.U)),
    )
