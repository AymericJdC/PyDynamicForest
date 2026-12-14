# SPDX-License-Identifier: LGPL-3.0-or-later
"""PyDynamicForest: forest stand dynamics described by a tree density
structured by height and diameter at breast height, with a non-local size
hierarchy.

Main entry points:

- :func:`pydynamicforest.solver.simulate`: run a simulation;
- :mod:`pydynamicforest.config`: build the initial condition, the parameters
  and the context from a configuration (see ``examples/baseline.py``);
- :mod:`pydynamicforest.observation_operators`: stand variables of a state;
- :mod:`pydynamicforest.scheme`: the numerical scheme.
"""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("pydynamicforest")
except PackageNotFoundError:  # running from a source tree that is not installed
    __version__ = "1.1.0"
