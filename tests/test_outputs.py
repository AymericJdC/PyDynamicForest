# SPDX-License-Identifier: LGPL-3.0-or-later
"""Observations, exports and figures."""

from dataclasses import replace

import numpy as np

from examples.baseline import build_context, build_initial_condition, build_parameters
from pydynamicforest.io import (
    load_observation_npz,
    load_observations_npz_dir,
    save_simulation_results,
)
from pydynamicforest.plotting import (
    plot_all_observation_comparison_figures,
    plot_all_observation_figures,
    plot_dbh_distribution_from_observation,
    plot_dbh_distributions_comparison,
    plot_density_fields_comparison,
    plot_height_distribution_from_observation,
    plot_height_distributions_comparison,
    plot_observation_density,
    plot_standard_time_series,
    plot_time_series_metric,
)
from pydynamicforest.solver import should_save_observation, simulate
from pydynamicforest.types import OutputSpecification, State


def test_should_save_observation_detects_requested_age():
    c = build_context()

    state = State(
        time=0.0,
        age=18.0,
        U=np.zeros((2, 2)),
        step_index=0,
    )

    assert should_save_observation(
        state,
        c,
        age_tolerance=1e-12,
    )


def test_should_save_observation_rejects_unrequested_age():
    c = build_context()

    state = State(
        time=0.123,
        age=18.123,
        U=np.zeros((2, 2)),
        step_index=1,
    )

    assert not should_save_observation(
        state,
        c,
        age_tolerance=1e-12,
    )


def test_simulate_saves_only_requested_observation_ages():
    """
    With dt = 0.051 and max_steps = 10, the simulated ages are:

        18.000
        18.051
        ...
        18.255  at step 5
        ...
        18.510  at step 10

    We request observations at steps 0, 5 and 10, and disable full trajectory
    storage. We therefore expect exactly 3 observations.
    """

    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    output = OutputSpecification(
        observation_ages=[18.0, 18.255, 18.51],
        save_full_trajectory=False,
        compute_time_series=True,
        save_figures=False,
        save_tables=False,
    )

    c = replace(c, output=output)

    results = simulate(
        x0,
        p,
        c,
        max_steps=10,
        solver_name="sparse",
    )

    observation_ages = [observation.age for observation in results.observations]
    observation_steps = [observation.step_index for observation in results.observations]

    assert len(results.observations) == 3

    assert observation_steps == [0, 5, 10]

    assert np.allclose(
        observation_ages,
        [18.0, 18.255, 18.51],
        rtol=1e-12,
        atol=1e-12,
    )


def test_simulate_saves_full_trajectory_when_requested():
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    output = OutputSpecification(
        observation_ages=[],
        save_full_trajectory=True,
        compute_time_series=True,
        save_figures=False,
        save_tables=False,
    )

    c = replace(c, output=output)

    results = simulate(
        x0,
        p,
        c,
        max_steps=10,
        solver_name="sparse",
    )

    # Initial state + 10 time steps
    assert len(results.observations) == 11

    assert results.observations[0].step_index == 0
    assert results.observations[-1].step_index == 10


def test_save_simulation_results_creates_expected_files(tmp_path):
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(
        x0,
        p,
        c,
        max_steps=2,
        solver_name="sparse",
    )

    files = save_simulation_results(results, tmp_path)

    assert "time_series" in files
    assert "metadata" in files
    assert "summary" in files
    assert "observations" in files

    assert files["time_series"].exists()
    assert files["time_series"].is_file()

    assert files["metadata"].exists()
    assert files["metadata"].is_file()

    assert files["summary"].exists()
    assert files["summary"].is_file()

    assert isinstance(files["observations"], list)

    time_series_content = files["time_series"].read_text(encoding="utf-8")
    metadata_content = files["metadata"].read_text(encoding="utf-8")
    summary_content = files["summary"].read_text(encoding="utf-8")

    assert "time,age,total_mass,legacy_mass" in time_series_content
    assert "baseline_gaussian_initial_condition" in metadata_content
    assert "PyDynamicForest simulation summary" in summary_content

    assert "observations" in metadata_content.lower()
    assert "Observations" in summary_content


def test_save_simulation_results_exports_observations_npz(tmp_path):
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(
        x0,
        p,
        c,
        max_steps=10,
        solver_name="sparse",
    )

    files = save_simulation_results(results, tmp_path)

    observation_files = files["observations"]

    assert isinstance(observation_files, list)
    assert len(observation_files) == len(results.observations)

    observations_dir = tmp_path / "observations"

    assert observations_dir.exists()
    assert observations_dir.is_dir()

    for file_path, observation in zip(observation_files, results.observations):
        assert file_path.exists()
        assert file_path.is_file()
        assert file_path.suffix == ".npz"

        data = np.load(file_path)

        assert "U" in data
        assert "time" in data
        assert "age" in data
        assert "step_index" in data
        assert "height_grid" in data
        assert "dbh_grid" in data
        assert "height_grid_physical" in data
        assert "dbh_grid_physical" in data

        assert data["U"].shape == observation.U.shape
        assert np.isclose(float(data["time"]), observation.time)
        assert np.isclose(float(data["age"]), observation.age)
        assert int(data["step_index"]) == observation.step_index
        
        assert data["height_grid"].shape == data["height_grid_physical"].shape
        assert data["dbh_grid"].shape == data["dbh_grid_physical"].shape

        assert np.allclose(
            data["height_grid_physical"],
            data["height_grid"] * p.model.physical_scales.height_scale,
        )

        assert np.allclose(
            data["dbh_grid_physical"],
            data["dbh_grid"] * p.model.physical_scales.dbh_scale,
        )


def test_load_observation_npz(tmp_path):
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(
        x0,
        p,
        c,
        max_steps=10,
        solver_name="sparse",
    )

    files = save_simulation_results(results, tmp_path)
    observation_files = files["observations"]

    assert len(observation_files) > 0

    loaded = load_observation_npz(observation_files[0])
    original = results.observations[0]

    assert np.allclose(loaded["U"], original.U)
    assert np.isclose(loaded["time"], original.time)
    assert np.isclose(loaded["age"], original.age)
    assert loaded["step_index"] == original.step_index

    assert "height_grid" in loaded
    assert "dbh_grid" in loaded
    assert "height_grid_physical" in loaded
    assert "dbh_grid_physical" in loaded

    assert loaded["height_grid"].shape == loaded["height_grid_physical"].shape
    assert loaded["dbh_grid"].shape == loaded["dbh_grid_physical"].shape


def test_load_observations_npz_dir(tmp_path):
    x0 = build_initial_condition()
    p = build_parameters()
    c = build_context()

    results = simulate(
        x0,
        p,
        c,
        max_steps=10,
        solver_name="sparse",
    )

    save_simulation_results(results, tmp_path)

    loaded_observations = load_observations_npz_dir(tmp_path)

    assert len(loaded_observations) == len(results.observations)

    loaded_steps = [
        observation["step_index"]
        for observation in loaded_observations
    ]

    expected_steps = [
        observation.step_index
        for observation in results.observations
    ]

    assert loaded_steps == expected_steps

    loaded_ages = [
        observation["age"]
        for observation in loaded_observations
    ]

    expected_ages = [
        observation.age
        for observation in results.observations
    ]

    assert np.allclose(loaded_ages, expected_ages)


def make_fake_observation():
    height_grid = np.linspace(0.0, 1.0, 5)
    dbh_grid = np.linspace(0.0, 1.0, 4)

    U = np.ones((len(height_grid), len(dbh_grid)))

    return {
        "U": U,
        "time": 0.0,
        "age": 18.0,
        "step_index": 0,
        "height_grid": height_grid,
        "dbh_grid": dbh_grid,
        "height_grid_physical": height_grid * 50.0,
        "dbh_grid_physical": dbh_grid * 0.9,
    }


def test_plot_observation_density_creates_file(tmp_path):
    observation = make_fake_observation()

    figure_path = plot_observation_density(
        observation,
        output_dir=tmp_path,
    )

    assert figure_path.exists()
    assert figure_path.is_file()
    assert figure_path.suffix == ".png"


def test_plot_height_distribution_creates_file(tmp_path):
    observation = make_fake_observation()

    figure_path = plot_height_distribution_from_observation(
        observation,
        output_dir=tmp_path,
    )

    assert figure_path.exists()
    assert figure_path.is_file()
    assert figure_path.suffix == ".png"


def test_plot_dbh_distribution_creates_file(tmp_path):
    observation = make_fake_observation()

    figure_path = plot_dbh_distribution_from_observation(
        observation,
        output_dir=tmp_path,
    )

    assert figure_path.exists()
    assert figure_path.is_file()
    assert figure_path.suffix == ".png"


def test_plot_all_observation_figures_creates_expected_files(tmp_path):
    observation = make_fake_observation()

    figures = plot_all_observation_figures(
        observation,
        output_dir=tmp_path,
    )

    assert set(figures.keys()) == {
        "density_linear",
        "density_log",
        "height_distribution",
        "dbh_distribution",
    }

    for figure_path in figures.values():
        assert figure_path.exists()
        assert figure_path.is_file()
        assert figure_path.suffix == ".png"

def make_fake_time_series():
    return {
        "time": [0.0, 1.0, 2.0],
        "age": [18.0, 19.0, 20.0],
        "total_mass": [2000.0, 1800.0, 1600.0],
        "legacy_mass": [1990.0, 1790.0, 1590.0],
        "minimum_density": [0.0, 1e-10, 1e-9],
        "top_height": [10.0, 12.0, 14.0],
        "basal_area": [20.0, 25.0, 30.0],
    }

def test_plot_time_series_metric_creates_file(tmp_path):
    time_series = make_fake_time_series()

    figure_path = plot_time_series_metric(
        time_series,
        metric_key="total_mass",
        output_dir=tmp_path,
        x_key="age",
    )

    assert figure_path.exists()
    assert figure_path.is_file()
    assert figure_path.suffix == ".png"


def test_plot_standard_time_series_creates_expected_files(tmp_path):
    time_series = make_fake_time_series()

    figures = plot_standard_time_series(
        time_series,
        output_dir=tmp_path,
        x_key="age",
    )

    assert set(figures.keys()) == {
        "total_mass",
        "legacy_mass",
        "minimum_density",
        "top_height",
        "basal_area",
    }

    for figure_path in figures.values():
        assert figure_path.exists()
        assert figure_path.is_file()
        assert figure_path.suffix == ".png"

def make_fake_observations():
    observations = []

    for step_index, age, multiplier in [
        (0, 18.0, 1.0),
        (5, 45.0, 0.7),
        (10, 69.0, 0.4),
    ]:
        observation = make_fake_observation()
        observation["step_index"] = step_index
        observation["age"] = age
        observation["time"] = age - 18.0
        observation["U"] = observation["U"] * multiplier
        observations.append(observation)

    return observations


def test_plot_height_distributions_comparison_creates_file(tmp_path):
    observations = make_fake_observations()

    figure_path = plot_height_distributions_comparison(
        observations,
        output_dir=tmp_path,
    )

    assert figure_path.exists()
    assert figure_path.is_file()
    assert figure_path.suffix == ".png"


def test_plot_dbh_distributions_comparison_creates_file(tmp_path):
    observations = make_fake_observations()

    figure_path = plot_dbh_distributions_comparison(
        observations,
        output_dir=tmp_path,
    )

    assert figure_path.exists()
    assert figure_path.is_file()
    assert figure_path.suffix == ".png"


def test_plot_density_fields_comparison_creates_file(tmp_path):
    observations = make_fake_observations()

    figure_path = plot_density_fields_comparison(
        observations,
        output_dir=tmp_path,
    )

    assert figure_path.exists()
    assert figure_path.is_file()
    assert figure_path.suffix == ".png"


def test_plot_all_observation_comparison_figures_creates_expected_files(tmp_path):
    observations = make_fake_observations()

    figures = plot_all_observation_comparison_figures(
        observations,
        output_dir=tmp_path,
    )

    assert set(figures.keys()) == {
        "height_distributions",
        "dbh_distributions",
        "density_fields_linear",
        "density_fields_log",
    }

    for figure_path in figures.values():
        assert figure_path.exists()
        assert figure_path.is_file()
        assert figure_path.suffix == ".png"
