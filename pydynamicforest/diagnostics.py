# SPDX-License-Identifier: LGPL-3.0-or-later
"""Stand variables recorded at every time step by :func:`pydynamicforest.solver.simulate`.

They use the observation operators of the article
(:mod:`pydynamicforest.observation_operators`).
"""

import numpy as np

from pydynamicforest.observation_operators import (
    basal_area_consistent,
    continuous_dominant_height,
    stand_density,
)
from pydynamicforest.types import Parameters, State


def minimum_density(U: np.ndarray) -> float:
    """Return the minimum density value (positivity check)."""

    return float(np.min(U))


def state_diagnostics(state: State, p: Parameters) -> dict[str, float]:
    """Stand density, basal area, dominant height and minimum density of a state."""

    return {
        "time": state.time,
        "age": state.age,
        "stand_density": stand_density(state.U, p),
        "basal_area": basal_area_consistent(state.U, p),
        "dominant_height": continuous_dominant_height(state.U, p),
        "minimum_density": minimum_density(state.U),
    }
