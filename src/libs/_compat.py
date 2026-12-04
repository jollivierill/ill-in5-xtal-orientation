"""Make the ``ewald`` package importable from the old ``src.libs`` location."""
import pathlib
import sys

_SRC = str(pathlib.Path(__file__).resolve().parents[1])
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)
