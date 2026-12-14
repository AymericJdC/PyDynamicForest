# Reference outputs

Console outputs of the original script `legacy/DynamicForestModel_2D.py`
(A. Jacob de Cordemoy) on two shortened runs of its baseline case on a 20×20 grid (the
modified scripts are in version 1.0.0, tag `v1.0.0`):

- `legacy_short_console_output.txt`: 10 time steps of length 0.051 year;
- `legacy_reduced_console_output.txt`: 1000 time steps of length 0.051 year.

`tests/test_regression.py` checks that the `pydynamicforest` package
reproduces them.
