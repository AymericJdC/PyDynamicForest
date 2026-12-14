# SPDX-License-Identifier: LGPL-3.0-or-later
"""The example of the README runs and writes its outputs."""

from examples.baseline import main


def test_short_example_writes_results_and_figures(tmp_path):
    main(["--short", "--output-dir", str(tmp_path)])

    assert (tmp_path / "time_series.csv").is_file()
    assert len(list((tmp_path / "observations").glob("*.npz"))) == 3
    assert (tmp_path / "figures" / "comparisons" / "height_distributions_comparison.png").is_file()
    assert (tmp_path / "figures" / "time_series" / "dominant_height_vs_age.png").is_file()
