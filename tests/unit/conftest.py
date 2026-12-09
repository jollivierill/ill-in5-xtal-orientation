"""Shared pytest set-up: Agg backend and ``src`` on the path.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")

SRC = pathlib.Path(__file__).resolve().parents[2] / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
