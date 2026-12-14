# SPDX-License-Identifier: LGPL-3.0-or-later
"""Evaluation of the coefficient laws of the model on the grid.

A :class:`~pydynamicforest.types.CoefficientLaw` wraps a scalar function of
the time and of the normalised height and DBH, ``f(t, h, d)``. A law declared
with ``state_aware=True`` is called as::

    f(t, h, d, state=state, derived=derived, context=context,
      parameters=law.parameters, node=(i, j))

so that it can depend on the current density, on quantities derived from it
(status field ``derived.status_field``, number of trees ``derived.total_mass``)
or on the simulation context. ``node`` gives the grid indices of ``(h, d)``,
e.g. to read the local status ``derived.status_field[node]``. This is the
entry point for extensions of the model (density-dependent mortality,
competition indices other than the status, climate forcing...).
"""

import numpy as np

from pydynamicforest.types import (
    CoefficientLaw,
    DerivedQuantities,
    ModelFields,
    Parameters,
    SimulationContext,
    State,
)

FIELD_LAWS = {
    "diffusion": "diffusion_law",
    "mortality": "mortality_law",
    "height_growth": "height_growth_law",
    "dbh_growth": "dbh_growth_law",
}


def has_state_aware_law(p: Parameters) -> bool:
    """True if one of the coefficient laws depends on the state."""

    return any(getattr(p.model, attr).state_aware for attr in FIELD_LAWS.values())


def evaluate_coefficient_on_grid(
    law: CoefficientLaw,
    p: Parameters,
    time: float,
    state: State | None = None,
    derived: DerivedQuantities | None = None,
    context: SimulationContext | None = None,
) -> np.ndarray:
    """Evaluate a coefficient law at every node of the grid, shape ``(nx, ny)``."""

    grid = p.numerics.grid
    values = np.zeros((grid.nx, grid.ny), dtype=float)

    if not law.state_aware:
        for i, x in enumerate(grid.x):
            for j, y in enumerate(grid.y):
                values[i, j] = law.function(time, x, y)
        return values

    if state is None:
        raise ValueError(f"law '{law.name}' depends on the state: pass state (and derived quantities).")
    for i, x in enumerate(grid.x):
        for j, y in enumerate(grid.y):
            values[i, j] = law.function(
                time,
                x,
                y,
                state=state,
                derived=derived,
                context=context,
                parameters=law.parameters,
                node=(i, j),
            )
    return values


def evaluate_model_fields(
    p: Parameters,
    time: float,
    state: State | None = None,
    derived: DerivedQuantities | None = None,
    context: SimulationContext | None = None,
) -> ModelFields:
    """Evaluate the diffusion, mortality and growth fields at ``time``.

    ``state``, ``derived`` and ``context`` are only needed by state-aware laws.
    """

    fields = {
        name: evaluate_coefficient_on_grid(getattr(p.model, attr), p, time, state, derived, context)
        for name, attr in FIELD_LAWS.items()
    }
    return ModelFields(
        **fields,
        status=None if derived is None else derived.status_field,
    )
