# SPDX-License-Identifier: LGPL-3.0-or-later
"""Regression against the original script (legacy/DynamicForestModel_2D.py)."""

from pathlib import Path
import re

import numpy as np
import pytest

from examples.baseline import build_context, build_initial_condition, build_parameters
from pydynamicforest.diagnostics import (
    basal_area,
    legacy_mass,
    minimum_density,
    top_height,
)
from pydynamicforest.initial_conditions import build_initial_state
from pydynamicforest.numerics import (
    check_status_field_bounds,
    compute_derived_quantities,
)
from pydynamicforest.solver import simulate


def test_initial_derived_quantities_are_valid():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    state0 = build_initial_state(x0, p, c)
    derived = compute_derived_quantities(state0, p)

    assert derived.cumulative_distribution.shape == state0.U.shape
    assert derived.status_field.shape == state0.U.shape

    assert abs(derived.total_mass - x0.mass_target) < 1e-8
    assert derived.minimum_density >= -p.numerics.positivity_tolerance

    assert check_status_field_bounds(
        derived.status_field,
        tolerance=p.numerics.positivity_tolerance,
    )


SHORT_OUTPUT_PATH = Path(__file__).parent / "data" / "reference_outputs" / "legacy_short_console_output.txt"


def parse_legacy_short_outputs(path: Path) -> dict[str, float]:
    """
    Parse scalar outputs from legacy_short_console_output.txt.
    """

    if not path.exists():
        raise FileNotFoundError(f"Legacy output file not found: {path}")

    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        text = path.read_text(encoding="cp1252")


    patterns = {
        "top_height_final": r"Simulated top height at final short age\s*=\s*([0-9eE+\-.]+)",
        "basal_area_final": r"Simulated basal area at final short age\s*=\s*([0-9eE+\-.]+)",
        "initial_mass": r"Initial mass\s*=\s*([0-9eE+\-.]+)",
        "final_mass": r"Final mass\s*=\s*([0-9eE+\-.]+)",
        "minimum_U": r"Minimum U\s*=\s*([0-9eE+\-.]+)",
    }

    values = {}

    for key, pattern in patterns.items():
        match = re.search(pattern, text)

        if match is None:
            raise ValueError(f"Could not parse '{key}' from {path}")

        values[key] = float(match.group(1))

    return values


def test_refactored_short_run_matches_legacy_short_reference():
    legacy = parse_legacy_short_outputs(SHORT_OUTPUT_PATH)

    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(x0, p, c, max_steps=10)

    U_final = results.final_state.U
    grid = p.numerics.grid

    refactored = {
        "top_height_final": top_height(U_final, p),
        "basal_area_final": basal_area(U_final, p),
        "final_mass": legacy_mass(U_final, p),
        "minimum_U": minimum_density(U_final),
    }

    assert results.final_state.step_index == 10
    assert np.isclose(results.final_state.time, 0.51)
    assert np.isclose(results.final_state.age, 18.51)

    assert np.isclose(
        refactored["top_height_final"],
        legacy["top_height_final"],
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.isclose(
        refactored["basal_area_final"],
        legacy["basal_area_final"],
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.isclose(
        refactored["final_mass"],
        legacy["final_mass"],
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.isclose(
        refactored["minimum_U"],
        legacy["minimum_U"],
        rtol=1e-10,
        atol=1e-10,
    )


REDUCED_OUTPUT_PATH = Path(__file__).parent / "data" / "reference_outputs" / "legacy_reduced_console_output.txt"


def read_text_windows_safe(path: Path) -> str:
    """
    Read a text file that may have been produced by Windows console redirection.
    """

    try:
        return path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        return path.read_text(encoding="cp1252")


def parse_legacy_reduced_outputs(path: Path) -> dict[str, float]:
    """
    Parse scalar outputs from the reduced legacy console output.
    """

    if not path.exists():
        raise FileNotFoundError(
            f"Legacy reduced output file not found: {path}. "
            "Run legacy/DynamicForestModel_2D_reduced_reference.py first."
        )

    text = read_text_windows_safe(path)

    patterns = {
        "top_height_final": (
            r"Simulated top height at stand age 69\s*=\s*([0-9eE+\-.]+)"
        ),
        "basal_area_final": (
            r"Simulated basal area at stand age 69\s*=\s*([0-9eE+\-.]+)"
        ),
        "initial_mass": r"Initial mass\s*=\s*([0-9eE+\-.]+)",
        "final_mass": r"Final mass\s*=\s*([0-9eE+\-.]+)",
        "minimum_U": r"Minimum U\s*=\s*([0-9eE+\-.]+)",
    }

    values = {}

    for key, pattern in patterns.items():
        match = re.search(pattern, text)

        if match is None:
            raise ValueError(f"Could not parse '{key}' from {path}")

        values[key] = float(match.group(1))

    return values


@pytest.mark.slow
def test_sparse_reduced_run_matches_legacy_reduced_reference():
    """
    Run the full reduced baseline case with the sparse refactored solver
    and compare key scalar outputs against the reduced legacy reference.

    This test is marked as slow because it runs the full reduced simulation:

        Nx = 20
        Ny = 20
        Nt = 1000
    """

    legacy = parse_legacy_reduced_outputs(REDUCED_OUTPUT_PATH)

    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(
        x0,
        p,
        c,
        max_steps=None,
        solver_name="sparse",
    )

    U_final = results.final_state.U
    grid = p.numerics.grid

    refactored = {
        "top_height_final": top_height(U_final, p),
        "basal_area_final": basal_area(U_final, p),
        "final_mass": legacy_mass(U_final, p),
        "minimum_U": min(results.time_series.minimum_density),
    }

    assert results.final_state.step_index == p.numerics.time.n_steps
    assert np.isclose(results.final_state.time, p.numerics.time.t_end)
    assert np.isclose(results.final_state.age, c.final_age)

    assert np.isclose(
        refactored["top_height_final"],
        legacy["top_height_final"],
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.isclose(
        refactored["basal_area_final"],
        legacy["basal_area_final"],
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.isclose(
        refactored["final_mass"],
        legacy["final_mass"],
        rtol=1e-10,
        atol=1e-10,
    )

    assert np.isclose(
        refactored["minimum_U"],
        legacy["minimum_U"],
        rtol=1e-10,
        atol=1e-240,
    )
