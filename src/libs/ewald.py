"""Deprecated location: use ``import ewald`` (package in ``src/ewald``).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
from . import _compat  # noqa: F401
from ewald import *  # noqa: F401,F403
from ewald.ewald import Ewald, _circle  # noqa: F401
