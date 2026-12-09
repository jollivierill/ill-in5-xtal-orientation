"""Lazy, optional access to ``mantid.geometry``.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Mantid is heavy and not always installed (or not on ``sys.path``).  The rest
of the library never imports it directly: it calls :func:`load_mantid_geometry`
which imports it once, on first use, and caches the result.

If ``mantid`` is not importable as is, the directories listed in the
environment variable ``EWALD_MANTID_PATH`` (``os.pathsep`` separated, e.g. the
``site-packages`` of a Mantid installation built for the *same* Python version)
are tried before giving up.
"""

from __future__ import annotations

import importlib
import os
import sys

__all__ = ["MantidNotAvailable", "load_mantid_geometry", "mantid_available"]

ENV_VAR = "EWALD_MANTID_PATH"

_geometry = None
_error: Exception | None = None
_tried = False


class MantidNotAvailable(ImportError):
    """Raised when a feature that needs Mantid is requested without Mantid."""


def _import_geometry():
    try:
        return importlib.import_module("mantid.geometry")
    except ImportError as first:
        extra = [p for p in os.environ.get(ENV_VAR, "").split(os.pathsep) if p]
        added = [p for p in extra if os.path.isdir(p) and p not in sys.path]
        if not added:
            raise
        sys.path.extend(added)
        try:
            return importlib.import_module("mantid.geometry")
        except Exception:
            for p in added:
                sys.path.remove(p)
            raise first from None


def load_mantid_geometry(required: bool = False):
    """Return the ``mantid.geometry`` module, or ``None`` if unavailable.

    The import is attempted only once per session.  With ``required=True`` a
    :class:`MantidNotAvailable` error explaining how to fix it is raised
    instead of returning ``None``.
    """
    global _geometry, _error, _tried
    if _geometry is None and not _tried:
        _tried = True
        try:
            _geometry = _import_geometry()
        except Exception as exc:  # ImportError, but also broken binary installs
            _error = exc
    if _geometry is None and required:
        raise MantidNotAvailable(
            "Mantid (mantid.geometry) could not be imported "
            f"({type(_error).__name__}: {_error}). Run in a Python environment "
            "where Mantid is installed (e.g. `conda install -c mantid mantid`), "
            f"or point the {ENV_VAR} environment variable to its site-packages."
        ) from _error
    return _geometry


def mantid_available() -> bool:
    """``True`` if ``mantid.geometry`` can be imported."""
    return load_mantid_geometry() is not None
