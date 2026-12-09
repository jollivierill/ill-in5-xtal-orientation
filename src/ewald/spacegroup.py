"""Space groups and reflection (extinction) conditions.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

With Mantid available, the symbol is validated against Mantid's space-group
factory and reflections are filtered with ``SpaceGroup.isAllowedReflection``
(the same rules as Mantid's ``ReflectionGenerator`` default filter).

Without Mantid, only the lattice-centering conditions (P, A, B, C, I, F, R)
are applied and a warning says so: glide/screw extinctions are then ignored.
"""

from __future__ import annotations

import difflib
import re
import warnings

import numpy as np

from ._mantid import load_mantid_geometry

__all__ = ["SpaceGroup", "list_space_groups"]

DEFAULT_SYMBOL = "P 1"


def _centering_mask(letter: str, hkl: np.ndarray) -> np.ndarray:
    h, k, l = hkl[:, 0], hkl[:, 1], hkl[:, 2]
    if letter == "P":
        return np.ones(len(hkl), dtype=bool)
    if letter == "A":
        return (k + l) % 2 == 0
    if letter == "B":
        return (h + l) % 2 == 0
    if letter == "C":
        return (h + k) % 2 == 0
    if letter == "I":
        return (h + k + l) % 2 == 0
    if letter == "F":
        return ((h + k) % 2 == 0) & ((k + l) % 2 == 0)
    if letter == "R":  # hexagonal axes, obverse setting
        return (-h + k + l) % 3 == 0
    raise ValueError(f"Unknown lattice centering {letter!r}")


def _squash(symbol: str) -> str:
    return re.sub(r"\s+", "", symbol)


def _resolve_with_mantid(geometry, symbol) -> str:
    factory = geometry.SpaceGroupFactory
    if isinstance(symbol, (int, np.integer)):
        number = int(symbol)
        if not factory.isSubscribedNumber(number):
            raise ValueError(f"Space group number must be in 1..230, got {number}")
        return factory.subscribedSpaceGroupSymbols(number)[0]

    text = str(symbol).strip()
    if factory.isSubscribedSymbol(text):
        return text
    all_symbols = list(factory.getAllSpaceGroupSymbols())
    for transform in (_squash, lambda s: _squash(s).lower()):
        matches = [s for s in all_symbols if transform(s) == transform(text)]
        if len(matches) == 1:
            return matches[0]
    close = difflib.get_close_matches(text, all_symbols, n=8, cutoff=0.5)
    hint = f" Close matches: {', '.join(repr(c) for c in close)}." if close else ""
    raise ValueError(
        f"Unknown space group {symbol!r}.{hint} "
        "Use ewald.list_space_groups() to see the symbols Mantid knows, "
        "or give the space-group number (1-230)."
    )


class SpaceGroup:
    """A space group used to filter allowed Bragg reflections.

    Parameters
    ----------
    symbol : str, int or None
        Hermann-Mauguin symbol as Mantid writes it (``'F d -3 m'``; spaces may
        be omitted, ``'Fd-3m'``), or the space-group number (1-230).
        ``None`` means ``'P 1'`` (every reflection allowed).
    use_mantid : bool or None
        ``None`` (default): use Mantid if it can be imported.  ``True``: require
        Mantid.  ``False``: never use it (centering conditions only).
    """

    def __init__(self, symbol=None, use_mantid: bool | None = None):
        if symbol is None or (isinstance(symbol, str) and not symbol.strip()):
            symbol = DEFAULT_SYMBOL
        if isinstance(symbol, str) and symbol.strip().isdigit():
            symbol = int(symbol.strip())
        if isinstance(symbol, float) and symbol.is_integer():
            symbol = int(symbol)
        if not isinstance(symbol, (str, int, np.integer)):
            raise TypeError(f"Space group must be a symbol or a number, got {symbol!r}")

        geometry = None if use_mantid is False else load_mantid_geometry(required=bool(use_mantid))
        self._mantid_group = None
        if geometry is not None:
            self.symbol = _resolve_with_mantid(geometry, symbol)
            self._mantid_group = geometry.SpaceGroupFactory.createSpaceGroup(self.symbol)
            self.number = int(self._mantid_group.getNumber())
            self.backend = "mantid"
        else:
            if isinstance(symbol, (int, np.integer)):
                if int(symbol) != 1:
                    raise ValueError(
                        "Space groups given by number need Mantid; give the "
                        "Hermann-Mauguin symbol instead (e.g. 'F d -3 m')."
                    )
                symbol = DEFAULT_SYMBOL
            self.symbol = str(symbol).strip()
            self.number = 1 if _squash(self.symbol) == "P1" else None
            self.backend = "centering"
            letter = self.centering
            if letter not in "PABCIFR":
                raise ValueError(
                    f"Cannot read the lattice centering of space group {self.symbol!r}: "
                    "the symbol must start with P, A, B, C, I, F or R."
                )
            if letter != "P" or _squash(self.symbol) not in ("P1", "P-1"):
                warnings.warn(
                    f"Mantid is not available: only the lattice-centering conditions of "
                    f"{self.symbol!r} are applied (glide/screw extinctions are ignored).",
                    RuntimeWarning,
                    stacklevel=2,
                )

    @property
    def centering(self) -> str:
        """Lattice-centering letter; ``'P'`` for rhombohedral axes (``':r'``)."""
        if self.symbol.replace(" ", "").lower().endswith(":r"):
            return "P"
        return self.symbol.lstrip()[:1].upper()

    def is_allowed(self, hkl) -> np.ndarray:
        """Boolean mask of the allowed reflections among integer ``hkl`` rows."""
        hkl = np.asarray(hkl, dtype=np.int64).reshape(-1, 3)
        if self._mantid_group is not None:
            allowed = self._mantid_group.isAllowedReflection
            mask = np.fromiter(
                (allowed([int(h), int(k), int(l)]) for h, k, l in hkl), dtype=bool, count=len(hkl)
            )
        else:
            mask = _centering_mask(self.centering, hkl)
        mask[~hkl.any(axis=1)] = True  # the origin is always kept
        return mask

    def __repr__(self) -> str:
        return f"SpaceGroup({self.symbol!r}, backend={self.backend!r})"


def list_space_groups(printout: bool = True) -> dict[int, list[str]]:
    """Symbols Mantid knows, by space-group number (needs Mantid)."""
    factory = load_mantid_geometry(required=True).SpaceGroupFactory
    table = {n: list(factory.subscribedSpaceGroupSymbols(n)) for n in range(1, 231)}
    if printout:
        for n, symbols in table.items():
            print(f"Space group no. {n}: {symbols}")
    return table
