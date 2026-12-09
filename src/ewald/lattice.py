"""Crystal lattice, reciprocal lattice and scattering-plane geometry.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Conventions
-----------
* Reciprocal vectors include the 2 pi factor: ``|Q| = 2 pi / d``.
* ``B`` is the Busing-Levy matrix: ``Q_cart = B @ (h, k, l)``.
* The *lab frame* of a scattering plane ``(U, V)`` has ``x`` along ``B @ U``,
  ``y`` in the plane on the side of ``B @ V`` and ``z`` normal to it.
"""

from __future__ import annotations

from math import gcd

import numpy as np

__all__ = [
    "HBAR2_OVER_2M",
    "Lattice",
    "ScatteringPlane",
    "energy_from_wavelength",
    "wavevector_from_energy",
]

# hbar^2 / 2 m_n in meV.A^2  (E = HBAR2_OVER_2M * k^2)
HBAR2_OVER_2M = 2.0721246


def energy_from_wavelength(wavelength: float) -> float:
    """Neutron energy (meV) for a wavelength in Angstrom."""
    return HBAR2_OVER_2M * (2.0 * np.pi / wavelength) ** 2


def wavevector_from_energy(energy):
    """Neutron wave vector (1/Angstrom) for an energy in meV."""
    return np.sqrt(np.asarray(energy, dtype=float) / HBAR2_OVER_2M)


def _as_triplet(values, name: str) -> np.ndarray:
    try:
        arr = np.asarray(values, dtype=float).reshape(-1)
    except (TypeError, ValueError):
        raise TypeError(f"{name} must be 3 numbers, got {values!r}") from None
    if arr.size == 1:
        arr = np.repeat(arr, 3)
    if arr.size != 3 or not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be 3 finite numbers, got {values!r}")
    return arr


def angles_to_radians(angles, units: str | None = None) -> np.ndarray:
    """Lattice angles in radians.

    ``units`` is ``'deg'``, ``'rad'`` or ``None`` to guess: all angles below pi
    are taken as radians, all above as degrees (a lattice angle below 3.14
    degrees is not physical); a mix is rejected.
    """
    arr = _as_triplet(angles, "latticeangles")
    if units is None:
        if np.all(arr <= np.pi):
            units = "rad"
        elif np.all(arr > np.pi):
            units = "deg"
        else:
            raise ValueError(
                f"Lattice angles {tuple(angles)} mix degrees and radians; "
                "give all three in the same unit (or pass angle_units='deg'/'rad')."
            )
    units = str(units).lower()
    if units.startswith("deg"):
        arr = np.deg2rad(arr)
    elif not units.startswith("rad"):
        raise ValueError(f"angle_units must be 'deg' or 'rad', got {units!r}")
    if np.any(arr <= 0) or np.any(arr >= np.pi):
        raise ValueError(f"Lattice angles must be strictly between 0 and 180 degrees, got {angles!r}")
    return arr


class Lattice:
    """Direct and reciprocal lattice of a unit cell.

    Parameters
    ----------
    parameters : (a, b, c) in Angstrom; default ``(2 pi, 2 pi, 2 pi)``.
    angles : (alpha, beta, gamma), degrees or radians (see
        :func:`angles_to_radians`); default 90 degrees.
    angle_units : ``'deg'``, ``'rad'`` or ``None`` (guess).
    """

    def __init__(self, parameters=None, angles=None, angle_units: str | None = None):
        self.parameters = _as_triplet((2.0 * np.pi,) * 3 if parameters is None else parameters,
                                      "latticeparameters")
        if np.any(self.parameters <= 0):
            raise ValueError(f"Lattice parameters must be positive, got {parameters!r}")
        if angles is None:
            angles, angle_units = (np.pi / 2.0,) * 3, "rad"
        self.angles = angles_to_radians(angles, angle_units)

        a, b, c = self.parameters
        ca, cb, cg = np.cos(self.angles)
        sa, sb, sg = np.sin(self.angles)
        factor = 1.0 + 2.0 * ca * cb * cg - ca**2 - cb**2 - cg**2
        if factor <= 1e-12:
            raise ValueError(
                f"Lattice angles {np.rad2deg(self.angles).round(4).tolist()} deg do not "
                "describe a valid (non-degenerate) unit cell."
            )
        self.volume = a * b * c * np.sqrt(factor)

        astar = 2.0 * np.pi * b * c * sa / self.volume
        bstar = 2.0 * np.pi * a * c * sb / self.volume
        cstar = 2.0 * np.pi * a * b * sg / self.volume
        self.reciprocal_parameters = np.array([astar, bstar, cstar])

        def _acos(x):
            return np.arccos(np.clip(x, -1.0, 1.0))

        alpha_s = _acos((cb * cg - ca) / (sb * sg))
        beta_s = _acos((ca * cg - cb) / (sa * sg))
        gamma_s = _acos((ca * cb - cg) / (sa * sb))
        self.reciprocal_angles = np.array([alpha_s, beta_s, gamma_s])

        # Busing & Levy (1967), with the 2 pi convention
        self.B = np.array([
            [astar, bstar * np.cos(gamma_s), cstar * np.cos(beta_s)],
            [0.0, bstar * np.sin(gamma_s), -cstar * np.sin(beta_s) * ca],
            [0.0, 0.0, 2.0 * np.pi / c],
        ])

    def q(self, hkl) -> np.ndarray:
        """Cartesian Q vectors (rows) of the ``hkl`` rows."""
        return np.asarray(hkl, dtype=float).reshape(-1, 3) @ self.B.T

    def d_spacing(self, hkl) -> np.ndarray:
        with np.errstate(divide="ignore"):
            return 2.0 * np.pi / np.linalg.norm(self.q(hkl), axis=1)

    def __repr__(self) -> str:
        a, b, c = self.parameters
        al, be, ga = np.rad2deg(self.angles)
        return f"Lattice(a={a:g}, b={b:g}, c={c:g}, alpha={al:g}, beta={be:g}, gamma={ga:g})"


def _as_index_vector(vec, name: str) -> np.ndarray:
    arr = _as_triplet(vec, name)
    rounded = np.rint(arr)
    if not np.allclose(arr, rounded, atol=1e-9):
        raise ValueError(f"{name} must be integer Miller indices, got {vec!r}")
    rounded = rounded.astype(np.int64)
    if not rounded.any():
        raise ValueError(f"{name} must not be the null vector")
    return rounded


class ScatteringPlane:
    """The reciprocal-lattice plane spanned by the Miller vectors ``U`` and ``V``."""

    def __init__(self, lattice: Lattice, U=None, V=None):
        self.lattice = lattice
        self.U = _as_index_vector((1, 0, 0) if U is None else U, "scattering plane U")
        self.V = _as_index_vector((0, 1, 0) if V is None else V, "scattering plane V")
        normal = np.cross(self.U, self.V)
        if not normal.any():
            raise ValueError(f"Scattering-plane vectors U={self.U} and V={self.V} are collinear")
        self.normal_index = normal // gcd(*(int(x) for x in normal))  # primitive, integer

        u, v = lattice.B @ self.U, lattice.B @ self.V
        e1 = u / np.linalg.norm(u)
        e3 = np.cross(u, v)
        e3 /= np.linalg.norm(e3)
        e2 = np.cross(e3, e1)
        self.rotation = np.vstack([e1, e2, e3])  # Cartesian -> lab frame
        self.u_lab = self.rotation @ u
        self.v_lab = self.rotation @ v
        self.angle = float(np.arccos(np.clip(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1)))

    @property
    def W(self) -> np.ndarray:
        return np.cross(self.U, self.V)

    def to_lab(self, hkl) -> np.ndarray:
        """Lab-frame coordinates (rows) of the ``hkl`` rows."""
        return np.asarray(hkl, dtype=float).reshape(-1, 3) @ (self.rotation @ self.lattice.B).T

    def contains(self, hkl) -> np.ndarray:
        """Exact (integer) test that the ``hkl`` rows lie in the plane."""
        return np.asarray(hkl, dtype=np.int64).reshape(-1, 3) @ self.normal_index == 0

    def integer_points(self, qmax: float) -> np.ndarray:
        """All integer ``hkl`` of the plane with ``|Q| <= qmax`` (rows)."""
        if not np.isfinite(qmax) or qmax < 0:
            raise ValueError(f"qmax must be a finite positive number, got {qmax}")
        # h = a_vec . Q / 2 pi  =>  |h| <= a |Q| / 2 pi
        bounds = np.floor(self.lattice.parameters * qmax / (2.0 * np.pi) + 1e-9).astype(np.int64)
        n = self.normal_index
        solve = int(np.argmax(np.abs(n)))  # index computed from the two others
        free = [i for i in range(3) if i != solve]
        g0, g1 = np.meshgrid(np.arange(-bounds[free[0]], bounds[free[0]] + 1),
                             np.arange(-bounds[free[1]], bounds[free[1]] + 1), indexing="ij")
        g0, g1 = g0.ravel(), g1.ravel()
        numerator = -(n[free[0]] * g0 + n[free[1]] * g1)
        ok = numerator % abs(n[solve]) == 0
        third = numerator[ok] // n[solve]
        ok_bound = np.abs(third) <= bounds[solve]
        hkl = np.empty((int(ok_bound.sum()), 3), dtype=np.int64)
        hkl[:, free[0]] = g0[ok][ok_bound]
        hkl[:, free[1]] = g1[ok][ok_bound]
        hkl[:, solve] = third[ok_bound]
        qn = np.linalg.norm(self.lattice.q(hkl), axis=1)
        keep = qn <= qmax * (1.0 + 1e-12)
        return hkl[keep]
