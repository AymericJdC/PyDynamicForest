# SPDX-License-Identifier: LGPL-3.0-or-later
"""Loop-based reference implementation of the scheme, used by the tests.

These functions follow the original script node by node (dense or sparse
assembly, nine boundary cases of the transport, loop cumulative integral, and
the diagnostics printed by the script: right Riemann "mass", top height on
rectangles). The package implements the same scheme with vectorised operators
(:mod:`pydynamicforest.scheme`); the tests check that both coincide and that
they reproduce the console outputs of ``legacy/DynamicForestModel_2D.py``.
"""

import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

from pydynamicforest.model import evaluate_model_fields
from pydynamicforest.numerics import compute_status_field, integrate_2d_trapezoidal
from pydynamicforest.scheme import evaluate_model_fields_for_step as evaluate_model_fields_for_solver
from pydynamicforest.types import DerivedQuantities, Parameters, State


def flatten_index(i: int, j: int, ny: int) -> int:
    """
    Convert a 2D grid index (i, j) into a 1D vector index.

    This matches the legacy convention:

        p = i * Ny + j
    """

    return i * ny + j


def cumulative_integral_2d_trapezoidal(
    U: np.ndarray,
    dx: float,
    dy: float,
) -> np.ndarray:
    """
    Compute the cumulative 2D trapezoidal integral of U.

    J[i, j] approximates:

        integral_0^x_i integral_0^y_j U(xi, eta) d eta d xi

    This reproduces the cumulative integration logic used in the legacy code.
    """

    nx, ny = U.shape

    J = np.zeros((nx, ny), dtype=float)

    for i in range(1, nx):
        for j in range(1, ny):
            J[i, j] = (
                J[i - 1, j]
                + J[i, j - 1]
                - J[i - 1, j - 1]
                + 0.25
                * dx
                * dy
                * (
                    U[i, j]
                    + U[i - 1, j]
                    + U[i, j - 1]
                    + U[i - 1, j - 1]
                )
            )

    return J


def compute_derived_quantities_loops(
    state: State,
    p: Parameters,
) -> DerivedQuantities:
    """
    Compute numerical quantities derived from a State.

    These quantities are used by the numerical scheme and by diagnostic
    checks, but they are not part of the minimal dynamic state.
    """

    grid = p.numerics.grid

    J = cumulative_integral_2d_trapezoidal(
        state.U,
        grid.dx,
        grid.dy,
    )

    total_mass = float(J[-1, -1])

    S = compute_status_field(
        cumulative_distribution=J,
        total_mass=total_mass,
        epsilon_zero_mass=p.numerics.epsilon_zero_mass,
    )

    min_u = float(np.min(state.U))

    return DerivedQuantities(
        cumulative_distribution=J,
        status_field=S,
        total_mass=total_mass,
        minimum_density=min_u,
    )


def check_status_field_bounds(
    S: np.ndarray,
    tolerance: float = 1e-12,
) -> bool:
    """
    Check whether the status field is approximately within [0, 1].
    """

    return bool(
        np.min(S) >= -tolerance
        and np.max(S) <= 1.0 + tolerance
    )


def compute_transport_legacy(
    state: State,
    p: Parameters,
    derived,
    fields: dict[str, np.ndarray],
) -> np.ndarray:
    """
    Compute the explicit upwind transport term.

    This function reproduces the transport discretization of the legacy code.

    The transported quantity is S[u] * u, where S is the status field.
    """

    U = state.U
    J = derived.cumulative_distribution
    S = derived.status_field

    Ch = get_model_field(fields, "height_growth")
    Cd = get_model_field(fields, "dbh_growth")

    grid = p.numerics.grid
    nx = grid.nx
    ny = grid.ny
    dx = grid.dx
    dy = grid.dy

    den = max(derived.total_mass, p.numerics.epsilon_zero_mass)

    transport = np.zeros_like(U)

    for i in range(nx):
        for j in range(ny):
            Sij = S[i, j]

            upwindx_plus = 0.0
            upwindx_minus = 0.0
            upwindy_plus = 0.0
            upwindy_minus = 0.0

            # Right face in x direction.
            if i < nx - 1:
                condx_plus = Ch[i, j] + Ch[i + 1, j]

                if condx_plus >= 0.0:
                    upwindx_plus = Sij * U[i, j]
                else:
                    upwindx_plus = (J[i + 1, j] / den) * U[i + 1, j]

            # Left face in x direction.
            if i > 0:
                condx_minus = Ch[i, j] + Ch[i - 1, j]

                if condx_minus >= 0.0:
                    upwindx_minus = (J[i - 1, j] / den) * U[i - 1, j]
                else:
                    upwindx_minus = Sij * U[i, j]

            # Upper face in y direction.
            if j < ny - 1:
                condy_plus = Cd[i, j] + Cd[i, j + 1]

                if condy_plus >= 0.0:
                    upwindy_plus = Sij * U[i, j]
                else:
                    upwindy_plus = (J[i, j + 1] / den) * U[i, j + 1]

            # Lower face in y direction.
            if j > 0:
                condy_minus = Cd[i, j] + Cd[i, j - 1]

                if condy_minus >= 0.0:
                    upwindy_minus = (J[i, j - 1] / den) * U[i, j - 1]
                else:
                    upwindy_minus = Sij * U[i, j]

            # Interior points.
            if i > 0 and i < nx - 1 and j > 0 and j < ny - 1:
                transport[i, j] = (
                    (
                        0.5
                        * (Ch[i + 1, j] + Ch[i, j])
                        * upwindx_plus
                        - 0.5
                        * (Ch[i, j] + Ch[i - 1, j])
                        * upwindx_minus
                    )
                    / dx
                    + (
                        0.5
                        * (Cd[i, j + 1] + Cd[i, j])
                        * upwindy_plus
                        - 0.5
                        * (Cd[i, j] + Cd[i, j - 1])
                        * upwindy_minus
                    )
                    / dy
                )

            # Left boundary.
            elif i == 0 and j > 0 and j < ny - 1:
                transport[i, j] = (
                    (
                        0.5
                        * (Ch[i + 1, j] + Ch[i, j])
                        * upwindx_plus
                    )
                    / dx
                    + (
                        0.5
                        * (Cd[i, j + 1] + Cd[i, j])
                        * upwindy_plus
                        - 0.5
                        * (Cd[i, j] + Cd[i, j - 1])
                        * upwindy_minus
                    )
                    / dy
                )

            # Right boundary.
            elif i == nx - 1 and j > 0 and j < ny - 1:
                transport[i, j] = (
                    (
                        -0.5
                        * (Ch[i, j] + Ch[i - 1, j])
                        * upwindx_minus
                    )
                    / dx
                    + (
                        0.5
                        * (Cd[i, j + 1] + Cd[i, j])
                        * upwindy_plus
                        - 0.5
                        * (Cd[i, j] + Cd[i, j - 1])
                        * upwindy_minus
                    )
                    / dy
                )

            # Bottom boundary.
            elif j == 0 and i < nx - 1 and i > 0:
                transport[i, j] = (
                    (
                        0.5
                        * (Ch[i + 1, j] + Ch[i, j])
                        * upwindx_plus
                        - 0.5
                        * (Ch[i, j] + Ch[i - 1, j])
                        * upwindx_minus
                    )
                    / dx
                    + (
                        0.5
                        * (Cd[i, j + 1] + Cd[i, j])
                        * upwindy_plus
                    )
                    / dy
                )

            # Top boundary.
            elif j == ny - 1 and i < nx - 1 and i > 0:
                transport[i, j] = (
                    (
                        0.5
                        * (Ch[i + 1, j] + Ch[i, j])
                        * upwindx_plus
                        - 0.5
                        * (Ch[i, j] + Ch[i - 1, j])
                        * upwindx_minus
                    )
                    / dx
                    + (
                        -0.5
                        * (Cd[i, j] + Cd[i, j - 1])
                        * upwindy_minus
                    )
                    / dy
                )

            # Bottom-left corner.
            elif i == 0 and j == 0:
                transport[i, j] = (
                    0.5
                    * (Ch[i + 1, j] + Ch[i, j])
                    * upwindx_plus
                    / dx
                    + 0.5
                    * (Cd[i, j + 1] + Cd[i, j])
                    * upwindy_plus
                    / dy
                )

            # Top-left corner.
            elif i == 0 and j == ny - 1:
                transport[i, j] = (
                    0.5
                    * (Ch[i + 1, j] + Ch[i, j])
                    * upwindx_plus
                    / dx
                    - 0.5
                    * (Cd[i, j] + Cd[i, j - 1])
                    * upwindy_minus
                    / dy
                )

            # Bottom-right corner.
            elif i == nx - 1 and j == 0:
                transport[i, j] = (
                    -0.5
                    * (Ch[i, j] + Ch[i - 1, j])
                    * upwindx_minus
                    / dx
                    + 0.5
                    * (Cd[i, j + 1] + Cd[i, j])
                    * upwindy_plus
                    / dy
                )

            # Top-right corner.
            elif i == nx - 1 and j == ny - 1:
                transport[i, j] = (
                    -0.5
                    * (Ch[i, j] + Ch[i - 1, j])
                    * upwindx_minus
                    / dx
                    - 0.5
                    * (Cd[i, j] + Cd[i, j - 1])
                    * upwindy_minus
                    / dy
                )

    return transport


def _validate_implicit_component_factor(name: str, value: float) -> float:
    """Return a finite non-negative diagnostic implicit-component factor."""
    factor = float(value)
    if not np.isfinite(factor) or factor < 0.0:
        raise ValueError(f"{name} must be a finite non-negative number.")
    return factor


def assemble_dense_legacy_system(
    state: State,
    p: Parameters,
    derived,
    fields_next: dict[str, np.ndarray],
    transport: np.ndarray,
    *,
    diffusion_factor: float = 1.0,
    mortality_factor: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Assemble the dense linear system A U^{n+1} = b.

    This reproduces the legacy implicit diffusion-reaction system
    with explicit transport.
    """

    U = state.U
    S = derived.status_field

    grid = p.numerics.grid
    time = p.numerics.time

    nx = grid.nx
    ny = grid.ny
    dx = grid.dx
    dy = grid.dy
    dt = time.dt

    diffusion_factor = _validate_implicit_component_factor(
        "diffusion_factor", diffusion_factor
    )
    mortality_factor = _validate_implicit_component_factor(
        "mortality_factor", mortality_factor
    )
    diffusion = diffusion_factor * fields_next["diffusion"]
    mortality = mortality_factor * fields_next["mortality"]

    n_unknowns = nx * ny

    A = np.zeros((n_unknowns, n_unknowns), dtype=float)
    b = np.zeros(n_unknowns, dtype=float)

    for i in range(nx):
        for j in range(ny):
            if i < nx - 1:
                aE = 0.5 * (diffusion[i, j] + diffusion[i + 1, j]) / (dx * dx)
            else:
                aE = 0.0

            if i > 0:
                aW = 0.5 * (diffusion[i, j] + diffusion[i - 1, j]) / (dx * dx)
            else:
                aW = 0.0

            if j < ny - 1:
                aN = 0.5 * (diffusion[i, j] + diffusion[i, j + 1]) / (dy * dy)
            else:
                aN = 0.0

            if j > 0:
                aS = 0.5 * (diffusion[i, j] + diffusion[i, j - 1]) / (dy * dy)
            else:
                aS = 0.0

            aP = aE + aW + aN + aS

            row = flatten_index(i, j, ny)
            Sij = S[i, j]

            A[row, row] = (
                1.0
                + dt * aP
                + dt * mortality[i, j] * (1.0 - Sij)
            )

            if i < nx - 1:
                A[row, flatten_index(i + 1, j, ny)] = -dt * aE

            if i > 0:
                A[row, flatten_index(i - 1, j, ny)] = -dt * aW

            if j < ny - 1:
                A[row, flatten_index(i, j + 1, ny)] = -dt * aN

            if j > 0:
                A[row, flatten_index(i, j - 1, ny)] = -dt * aS

            b[row] = U[i, j] - dt * transport[i, j]

    return A, b


def assemble_sparse_legacy_system(
    state: State,
    p: Parameters,
    derived,
    fields_next: dict[str, np.ndarray],
    transport: np.ndarray,
    *,
    diffusion_factor: float = 1.0,
    mortality_factor: float = 1.0,
):
    """
    Assemble the sparse linear system A U^{n+1} = b.

    This reproduces the same implicit diffusion-reaction system as
    assemble_dense_legacy_system, but stores A as a sparse matrix.
    """

    U = state.U
    S = derived.status_field

    grid = p.numerics.grid
    time = p.numerics.time

    nx = grid.nx
    ny = grid.ny
    dx = grid.dx
    dy = grid.dy
    dt = time.dt

    diffusion_factor = _validate_implicit_component_factor(
        "diffusion_factor", diffusion_factor
    )
    mortality_factor = _validate_implicit_component_factor(
        "mortality_factor", mortality_factor
    )
    diffusion = diffusion_factor * fields_next["diffusion"]
    mortality = mortality_factor * fields_next["mortality"]

    n_unknowns = nx * ny

    A = lil_matrix((n_unknowns, n_unknowns), dtype=float)
    b = np.zeros(n_unknowns, dtype=float)

    for i in range(nx):
        for j in range(ny):
            if i < nx - 1:
                aE = 0.5 * (diffusion[i, j] + diffusion[i + 1, j]) / (dx * dx)
            else:
                aE = 0.0

            if i > 0:
                aW = 0.5 * (diffusion[i, j] + diffusion[i - 1, j]) / (dx * dx)
            else:
                aW = 0.0

            if j < ny - 1:
                aN = 0.5 * (diffusion[i, j] + diffusion[i, j + 1]) / (dy * dy)
            else:
                aN = 0.0

            if j > 0:
                aS = 0.5 * (diffusion[i, j] + diffusion[i, j - 1]) / (dy * dy)
            else:
                aS = 0.0

            aP = aE + aW + aN + aS

            row = flatten_index(i, j, ny)
            Sij = S[i, j]

            A[row, row] = (
                1.0
                + dt * aP
                + dt * mortality[i, j] * (1.0 - Sij)
            )

            if i < nx - 1:
                A[row, flatten_index(i + 1, j, ny)] = -dt * aE

            if i > 0:
                A[row, flatten_index(i - 1, j, ny)] = -dt * aW

            if j < ny - 1:
                A[row, flatten_index(i, j + 1, ny)] = -dt * aN

            if j > 0:
                A[row, flatten_index(i, j - 1, ny)] = -dt * aS

            b[row] = U[i, j] - dt * transport[i, j]

    return A.tocsr(), b


def get_model_field(fields, name: str):
    """
    Return one model coefficient field from either the legacy dictionary
    format or the state-aware ModelFields format.

    This adapter allows the solver internals to be migrated progressively
    from dictionary-based access:

        fields["diffusion"]

    toward attribute-based access:

        fields.diffusion

    without changing the numerical behavior.
    """

    if isinstance(fields, dict):
        if name not in fields:
            raise KeyError(f"Unknown model field: {name}")
        return fields[name]

    if hasattr(fields, name):
        return getattr(fields, name)

    raise KeyError(f"Unknown model field: {name}")


def model_fields_to_legacy_dict(fields):
    """
    Convert model fields to the legacy dictionary format expected by
    the current dense and sparse legacy-like solvers.
    """

    if isinstance(fields, dict):
        return fields

    return {
        "diffusion": get_model_field(fields, "diffusion"),
        "mortality": get_model_field(fields, "mortality"),
        "height_growth": get_model_field(fields, "height_growth"),
        "dbh_growth": get_model_field(fields, "dbh_growth"),
        "status": get_model_field(fields, "status"),
    }


def advance_one_step_dense_legacy(
    state: State,
    p: Parameters,
) -> State:
    """
    Advance the model by one time step using the dense legacy scheme.

    This function intentionally keeps the legacy dense linear algebra
    approach. It is useful as a regression reference.
    """

    dt = p.numerics.time.dt

    t_current = state.time
    t_next = t_current + dt

    derived = compute_derived_quantities_loops(state, p)

    fields_current = evaluate_model_fields_for_solver(
        state,
        p,
    )
    fields_next = evaluate_model_fields(p, t_next)

    transport = compute_transport_legacy(
        state=state,
        p=p,
        derived=derived,
        fields=fields_current,
    )

    A, b = assemble_dense_legacy_system(
        state=state,
        p=p,
        derived=derived,
        fields_next=fields_next,
        transport=transport,
    )

    U_next_flat = np.linalg.solve(A, b)

    grid = p.numerics.grid
    U_next = U_next_flat.reshape((grid.nx, grid.ny))

    age_next = state.age + dt

    return State(
        time=t_next,
        age=age_next,
        U=U_next,
        step_index=state.step_index + 1,
    )


def advance_one_step_sparse_legacy(
    state: State,
    p: Parameters,
) -> State:
    """
    Advance the model by one time step using a sparse version of the
    legacy scheme.

    The numerical scheme is intended to be equivalent to
    advance_one_step_dense_legacy, but the implicit linear system is
    assembled and solved using sparse linear algebra.
    """

    dt = p.numerics.time.dt

    t_current = state.time
    t_next = t_current + dt

    derived = compute_derived_quantities_loops(state, p)

    fields_current = evaluate_model_fields_for_solver(
        state,
        p,
    )
    fields_next = evaluate_model_fields(p, t_next)

    transport = compute_transport_legacy(
        state=state,
        p=p,
        derived=derived,
        fields=fields_current,
    )

    A, b = assemble_sparse_legacy_system(
        state=state,
        p=p,
        derived=derived,
        fields_next=fields_next,
        transport=transport,
    )

    U_next_flat = spsolve(A, b)

    grid = p.numerics.grid
    U_next = U_next_flat.reshape((grid.nx, grid.ny))

    age_next = state.age + dt

    return State(
        time=t_next,
        age=age_next,
        U=U_next,
        step_index=state.step_index + 1,
    )


def legacy_mass(U: np.ndarray, p: Parameters) -> float:
    """
    Compute total population mass using the legacy formula.

    Legacy formula:
        dx * dy * np.sum(U[1:, 1:])

    This is intentionally kept for regression comparisons with the
    original script.
    """

    grid = p.numerics.grid
    return float(grid.dx * grid.dy * np.sum(U[1:, 1:]))


def legacy_top_height(
    U: np.ndarray,
    p: Parameters,
    target_stems_per_ha: float = 100.0,
) -> float:
    """
    Approximate top height.

    The top height is computed as the mean height of the target number
    of stems per hectare with the largest DBH.

    This reproduces the logic of the legacy code, but uses a more explicit
    structure.
    """

    grid = p.numerics.grid

    h_phys = physical_height_grid(p)
    d_phys = physical_dbh_grid(p)

    cells = []

    for i in range(grid.nx):
        for j in range(grid.ny):
            number_of_trees = grid.dx * grid.dy * U[i, j]

            if number_of_trees > 0.0:
                cells.append(
                    (
                        d_phys[j],
                        h_phys[i],
                        number_of_trees,
                    )
                )

    if not cells:
        return float("nan")

    cells.sort(key=lambda z: z[0], reverse=True)

    total_trees = 0.0
    height_sum = 0.0

    for dbh, height, number_trees in cells:
        remaining = target_stems_per_ha - total_trees
        used_trees = min(number_trees, remaining)

        height_sum += used_trees * height
        total_trees += used_trees

        if total_trees >= target_stems_per_ha:
            break

    if total_trees <= 0.0:
        return float("nan")

    return height_sum / total_trees


def legacy_basal_area(U: np.ndarray, p: Parameters) -> float:
    """
    Compute basal area in m²/ha.

    Formula:
        G = pi / 4 * integral d² u(h, d) dh dd

    The density U is defined on normalized coordinates.
    DBH is converted to physical units before computing d².
    """

    grid = p.numerics.grid
    d_phys = physical_dbh_grid(p)

    D2 = d_phys[np.newaxis, :] ** 2

    integrand = (np.pi / 4.0) * D2 * U

    return integrate_2d_trapezoidal(integrand, grid.dx, grid.dy)


def physical_height_grid(p: Parameters) -> np.ndarray:
    """
    Return height grid in physical units.
    """

    grid = p.numerics.grid
    Hphys = p.model.physical_scales.height_scale
    return grid.x * Hphys


def physical_dbh_grid(p: Parameters) -> np.ndarray:
    """
    Return DBH grid in physical units.
    """

    grid = p.numerics.grid
    Dphys = p.model.physical_scales.dbh_scale
    return grid.y * Dphys


def mass_diagnostics(U: np.ndarray, p: Parameters) -> dict[str, float]:
    """
    Return both mass conventions for comparison and traceability.
    """

    trap_mass = trapezoidal_mass(U, p)
    leg_mass = legacy_mass(U, p)

    return {
        "trapezoidal_mass": trap_mass,
        "legacy_mass": leg_mass,
        "absolute_difference": abs(trap_mass - leg_mass),
    }


def trapezoidal_mass(U: np.ndarray, p: Parameters) -> float:
    """
    Compute total population mass using the 2D trapezoidal rule.

    This is the stand density N used in the status function.
    """

    grid = p.numerics.grid
    return integrate_2d_trapezoidal(U, grid.dx, grid.dy)


def total_mass(U: np.ndarray, p: Parameters) -> float:
    """
    Compute total population mass.

    Uses the trapezoidal rule, as :func:`trapezoidal_mass`.
    """

    return trapezoidal_mass(U, p)
