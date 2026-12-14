# SPDX-License-Identifier: LGPL-3.0-or-later
"""Semi-implicit finite-volume scheme of the model.

One time step from ``U^n`` (see ``docs/model.md``):

- explicit first-order upwind transport of ``S[u] u`` with arithmetic face
  velocities and no flux through the boundary of the size domain;
- implicit five-point diffusion with arithmetic face coefficients and
  homogeneous Neumann conditions;
- implicit mortality ``K (1 - S[u])`` with the status of the current step.

The implicit matrix is symmetric (face coefficients are shared by the two
adjacent nodes) and strictly diagonally dominant with a positive diagonal
when the diffusion and mortality fields are non-negative and ``S <= 1``. It is
therefore symmetric positive definite, so the system can be solved either
directly (``spsolve``) or by the conjugate gradient method with a Jacobi
preconditioner.

:class:`ConstantCoefficientStepper` performs the same step for time-independent
coefficient fields, assembling the constant part of the matrix once; it is
used by the article pipeline. The tests compare this module with a loop-based
implementation that follows the original script node by node
(``tests/reference_scheme.py``).
"""

from __future__ import annotations

import warnings

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, cg, spsolve

from pydynamicforest.model import evaluate_model_fields, evaluate_state_model_fields
from pydynamicforest.numerics import (
    compute_derived_quantities,
    compute_status_field,
    cumulative_integral_2d_trapezoidal,
)
from pydynamicforest.types import DerivedQuantities, Parameters, SimulationContext, State

LINEAR_SOLVERS = ("direct", "cg")


def _field(fields, name: str) -> np.ndarray:
    if isinstance(fields, dict):
        return fields[name]
    return getattr(fields, name)


def compute_transport(
    state: State,
    p: Parameters,
    derived: DerivedQuantities,
    fields,
) -> np.ndarray:
    """Explicit upwind transport divergence of ``S u``.

    At the face between nodes ``k`` and ``k + 1`` of an axis, the velocity is
    the arithmetic mean of the nodal velocities and the transported quantity
    ``S u`` is taken at node ``k`` if this mean is non-negative and at node
    ``k + 1`` otherwise. Faces on the boundary of the domain carry no flux.
    """

    U = state.U
    S = derived.status_field
    Ch = _field(fields, "height_growth")
    Cd = _field(fields, "dbh_growth")
    grid = p.numerics.grid
    q = S * U

    sum_x = Ch[1:, :] + Ch[:-1, :]
    flux_x = 0.5 * sum_x * np.where(sum_x >= 0.0, q[:-1, :], q[1:, :])
    sum_y = Cd[:, 1:] + Cd[:, :-1]
    flux_y = 0.5 * sum_y * np.where(sum_y >= 0.0, q[:, :-1], q[:, 1:])

    transport = np.zeros_like(U, dtype=float)
    transport[:-1, :] += flux_x / grid.dx
    transport[1:, :] -= flux_x / grid.dx
    transport[:, :-1] += flux_y / grid.dy
    transport[:, 1:] -= flux_y / grid.dy
    return transport


def assemble_system(
    state: State,
    p: Parameters,
    derived: DerivedQuantities,
    fields_next,
    transport: np.ndarray,
) -> tuple[sp.csr_matrix, np.ndarray]:
    """Assemble ``A U^{n+1} = b`` (implicit diffusion and mortality).

    Unknowns are ordered as ``row = i * ny + j``.
    """

    grid = p.numerics.grid
    nx, ny, dx, dy = grid.nx, grid.ny, grid.dx, grid.dy
    dt = p.numerics.time.dt
    D = np.asarray(_field(fields_next, "diffusion"), dtype=float)
    K = np.asarray(_field(fields_next, "mortality"), dtype=float)
    S = derived.status_field

    aE = np.zeros((nx, ny))
    aW = np.zeros((nx, ny))
    aN = np.zeros((nx, ny))
    aS = np.zeros((nx, ny))
    aE[:-1, :] = 0.5 * (D[:-1, :] + D[1:, :]) / (dx * dx)
    aW[1:, :] = 0.5 * (D[1:, :] + D[:-1, :]) / (dx * dx)
    aN[:, :-1] = 0.5 * (D[:, :-1] + D[:, 1:]) / (dy * dy)
    aS[:, 1:] = 0.5 * (D[:, 1:] + D[:, :-1]) / (dy * dy)

    main = 1.0 + dt * (aE + aW + aN + aS) + dt * K * (1.0 - S)
    n = nx * ny
    A = sp.diags(
        [
            main.ravel(),
            -dt * aE[:-1, :].ravel(),
            -dt * aW[1:, :].ravel(),
            -dt * aN.ravel()[:-1],
            -dt * aS.ravel()[1:],
        ],
        [0, ny, -ny, 1, -1],
        shape=(n, n),
        format="csr",
    )
    A.eliminate_zeros()
    b = (state.U - dt * transport).ravel()
    return A, b


def solve_linear_system(
    A: sp.spmatrix,
    b: np.ndarray,
    method: str = "direct",
    x0: np.ndarray | None = None,
    rtol: float = 1e-13,
    maxiter: int = 500,
) -> np.ndarray:
    """Solve the implicit system directly or by Jacobi-preconditioned CG."""

    if method == "direct":
        return spsolve(A.tocsc(), b)
    if method == "cg":
        diagonal = A.diagonal()
        if np.any(diagonal <= 0.0):
            raise ValueError("conjugate gradient requires a positive diagonal.")
        preconditioner = LinearOperator(A.shape, matvec=lambda x: x / diagonal)
        x, info = cg(A, b, x0=x0, rtol=rtol, atol=0.0, M=preconditioner, maxiter=maxiter)
        if info != 0:
            raise RuntimeError(f"conjugate gradient did not converge (info={info}).")
        return x
    raise ValueError(f"Unknown linear solver: {method}. Expected one of {LINEAR_SOLVERS}.")


def cfl_number(p: Parameters, t: float = 0.0) -> float:
    """CFL number of the explicit transport at time ``t``.

    ``dt * max_ij [(v+_{i+1/2} + v-_{i-1/2}) / dx + (w+_{j+1/2} + w-_{j-1/2}) / dy]``
    with the face velocities of the scheme and ``S <= 1``. The density stays
    non-negative if this number is at most 1.
    """

    fields = evaluate_model_fields(p, t)
    grid = p.numerics.grid
    Ch = np.asarray(_field(fields, "height_growth"), dtype=float)
    Cd = np.asarray(_field(fields, "dbh_growth"), dtype=float)
    vx = 0.5 * (Ch[1:, :] + Ch[:-1, :])
    vy = 0.5 * (Cd[:, 1:] + Cd[:, :-1])
    out = np.zeros(Ch.shape)
    out[:-1, :] += np.maximum(vx, 0.0) / grid.dx
    out[1:, :] += np.maximum(-vx, 0.0) / grid.dx
    out[:, :-1] += np.maximum(vy, 0.0) / grid.dy
    out[:, 1:] += np.maximum(-vy, 0.0) / grid.dy
    return float(p.numerics.time.dt * out.max())


def evaluate_model_fields_for_step(
    state: State,
    p: Parameters,
    context: SimulationContext | None = None,
):
    """Coefficient fields used for the transport of the current step.

    ``p.numerics.model_field_evaluation`` selects how the laws are evaluated:
    ``"legacy"`` calls them with ``(t, h, d)``; ``"state"`` also passes the
    current state (see :func:`pydynamicforest.model.evaluate_state_model_fields`).
    """

    mode = getattr(p.numerics, "model_field_evaluation", "legacy")
    if mode == "legacy":
        return evaluate_model_fields(p, state.time)
    if mode == "state":
        return evaluate_state_model_fields(p, state, derived=None, context=context)
    raise ValueError(f"Unknown model_field_evaluation mode: {mode}. Expected 'legacy' or 'state'.")


def advance_one_step(
    state: State,
    p: Parameters,
    linear_solver: str = "direct",
) -> State:
    """Advance one time step.

    Transport and status at the current state, diffusion and mortality fields
    at ``t + dt``.
    """

    dt = p.numerics.time.dt
    t_next = state.time + dt
    derived = compute_derived_quantities(state, p)
    fields_current = evaluate_model_fields_for_step(state, p)
    fields_next = evaluate_model_fields(p, t_next)
    transport = compute_transport(state, p, derived, fields_current)
    A, b = assemble_system(state, p, derived, fields_next, transport)
    U_next = solve_linear_system(A, b, method=linear_solver, x0=state.U.ravel())
    return State(
        time=t_next,
        age=state.age + dt,
        U=U_next.reshape(state.U.shape),
        step_index=state.step_index + 1,
    )


class ConstantCoefficientStepper:
    """Vectorised stepper for time-independent model fields.

    The face velocities and the diffusion part of the implicit matrix are
    assembled once; each step only updates the status, the transport term and
    the mortality diagonal. With ``height_status_exponent = 1`` a step is
    identical to :func:`advance_one_step` (tested). Other exponents
    replace ``S`` by ``S**gamma`` in the height component of the transport
    only, for sensitivity analyses; ``gamma < 1`` is not Lipschitz at ``S = 0``
    and lies outside the analysed class of models.
    """

    def __init__(
        self,
        p: Parameters,
        linear_solver: str = "cg",
        height_status_exponent: float = 1.0,
        check_time_independence: bool = True,
    ) -> None:
        if linear_solver not in LINEAR_SOLVERS:
            raise ValueError(f"Unknown linear solver: {linear_solver}.")
        if not np.isfinite(height_status_exponent) or height_status_exponent < 0.0:
            raise ValueError("height_status_exponent must be finite and non-negative.")
        grid = p.numerics.grid
        self.p = p
        self.linear_solver = linear_solver
        self.gamma = float(height_status_exponent)
        self.dt = p.numerics.time.dt
        self.dx, self.dy = grid.dx, grid.dy
        fields = evaluate_model_fields(p, 0.0)
        if check_time_independence:
            later = evaluate_model_fields(p, p.numerics.time.dt * max(p.numerics.time.n_steps, 1))
            for name in ("diffusion", "mortality", "height_growth", "dbh_growth"):
                if not np.array_equal(_field(fields, name), _field(later, name)):
                    raise ValueError(f"model field '{name}' depends on time; use advance_one_step.")
        Ch, Cd = _field(fields, "height_growth"), _field(fields, "dbh_growth")
        self.mortality = np.asarray(_field(fields, "mortality"), dtype=float)
        self.sum_x = Ch[1:, :] + Ch[:-1, :]
        self.sum_y = Cd[:, 1:] + Cd[:, :-1]
        zero = np.zeros((grid.nx, grid.ny))
        dummy = State(time=0.0, age=0.0, U=zero, step_index=0)
        derived0 = DerivedQuantities(cumulative_distribution=zero, status_field=zero, total_mass=0.0, minimum_density=0.0)
        no_mortality = dict(diffusion=_field(fields, "diffusion"), mortality=np.zeros_like(zero))
        A0, _ = assemble_system(dummy, p, derived0, no_mortality, zero)
        self.A0 = A0.tocsr()
        cfl = cfl_number(p, 0.0)
        if cfl > 1.0:
            warnings.warn(
                f"CFL number {cfl:.3g} > 1: the density may become negative; reduce the time step.",
                RuntimeWarning,
                stacklevel=2,
            )

    def status(self, U: np.ndarray) -> np.ndarray:
        J = cumulative_integral_2d_trapezoidal(U, self.dx, self.dy)
        return compute_status_field(J, float(J[-1, -1]), self.p.numerics.epsilon_zero_mass)

    def transport(self, U: np.ndarray, S: np.ndarray) -> np.ndarray:
        Sh = S if self.gamma == 1.0 else np.clip(S, 0.0, 1.0) ** self.gamma
        qx, qy = Sh * U, S * U
        flux_x = 0.5 * self.sum_x * np.where(self.sum_x >= 0.0, qx[:-1, :], qx[1:, :])
        flux_y = 0.5 * self.sum_y * np.where(self.sum_y >= 0.0, qy[:, :-1], qy[:, 1:])
        T = np.zeros_like(U, dtype=float)
        T[:-1, :] += flux_x / self.dx
        T[1:, :] -= flux_x / self.dx
        T[:, :-1] += flux_y / self.dy
        T[:, 1:] -= flux_y / self.dy
        return T

    def step(self, U: np.ndarray) -> np.ndarray:
        S = self.status(U)
        b = (U - self.dt * self.transport(U, S)).ravel()
        A = self.A0 + sp.diags((self.dt * self.mortality * (1.0 - S)).ravel())
        return solve_linear_system(A, b, method=self.linear_solver, x0=U.ravel()).reshape(U.shape)
