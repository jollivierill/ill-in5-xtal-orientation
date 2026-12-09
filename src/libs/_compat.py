"""Make the ``ewald`` package importable from the old ``src.libs`` location.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import pathlib
import sys

_SRC = str(pathlib.Path(__file__).resolve().parents[1])
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)
