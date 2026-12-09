"""Bragg reflections of a crystal in a scattering plane.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

:class:`ReciprocalBraggs` finds the allowed reflections lying in the plane
``(U, V)``, draws them (with the in-plane Brillouin zones from a Voronoi
construction) and lists their scattering angles for a given wavelength.
"""

from __future__ import annotations

import csv
import os
import warnings

import numpy as np

from .lattice import Lattice, ScatteringPlane
from .spacegroup import SpaceGroup

__all__ = ["ReciprocalBraggs", "reciprocalBraggs"]

#: half width of the plotted region, in units of ki
VIEW_HALF_WIDTH = 2.5

# a darker steelblue: the labels used to be drawn twice, which darkened them
LABEL_STYLE = dict(fontsize=6, color="#1c5c98", verticalalignment="bottom",
                   horizontalalignment="center", clip_on=True)


def _hkl_label(h, k, l) -> str:
    return f"({h}, {k}, {l})"


def _shortest_basis_length(points: np.ndarray) -> float | None:
    """Length of the 2nd shortest non-collinear vector of a 2D point set."""
    norms = np.linalg.norm(points, axis=1)
    nonzero = norms > 1e-9
    if nonzero.sum() < 2:
        return None
    pts, norms = points[nonzero], norms[nonzero]
    order = np.argsort(norms)
    first = pts[order[0]]
    cross = np.abs(first[0] * pts[:, 1] - first[1] * pts[:, 0])
    non_collinear = cross > 1e-6 * norms * norms[order[0]]
    if not non_collinear.any():
        return None
    return float(norms[non_collinear].min())


class ReciprocalBraggs:
    """Allowed Bragg reflections in a scattering plane.

    Parameters
    ----------
    Lambda : float
        Incident wavelength (Angstrom). Default ``2 pi``.
    spacegroup : str, int or None
        Space group (see :class:`ewald.SpaceGroup`); ``None`` = ``'P 1'``.
    latticeparameters : (a, b, c) in Angstrom.
    latticeangles : (alpha, beta, gamma) in degrees or radians.
    scattplane : (U, V)
        Two Miller-index vectors spanning the scattering plane.
    plotRS : bool
        Draw the in-plane Brillouin zones (Voronoi cells).
    angle_units : ``'deg'``, ``'rad'`` or ``None`` (guess from the values).
    use_mantid : ``None`` (if available), ``True`` (required) or ``False``.
    """

    def __init__(self, Lambda=None, spacegroup=None, latticeparameters=None, latticeangles=None,
                 scattplane=None, plotRS=True, *, angle_units=None, use_mantid=None):
        self.Lambda = 2.0 * np.pi if Lambda is None else float(Lambda)
        if not np.isfinite(self.Lambda) or self.Lambda <= 0:
            raise ValueError(f"Lambda must be a positive wavelength in Angstrom, got {Lambda!r}")
        self.ki = 2.0 * np.pi / self.Lambda

        self.lattice = Lattice(latticeparameters, latticeangles, angle_units)
        if scattplane is None:
            scattplane = ((1, 0, 0), (0, 1, 0))
        try:
            U, V = scattplane
        except (TypeError, ValueError):
            raise ValueError(f"scattplane must be a pair of vectors (U, V), got {scattplane!r}") from None
        self.plane = ScatteringPlane(self.lattice, U, V)
        self.space_group = SpaceGroup(spacegroup, use_mantid=use_mantid)
        self.plotRS = bool(plotRS)

        self._compute_reflections()

    # -- legacy attribute names -------------------------------------------------
    @property
    def latticeparameters(self):
        return tuple(self.lattice.parameters)

    @property
    def latticeangles(self):
        """Lattice angles in radians."""
        return tuple(self.lattice.angles)

    @property
    def spacegroup(self) -> str:
        return self.space_group.symbol

    @property
    def B(self):
        return self.lattice.B

    @property
    def Vol(self):
        return self.lattice.volume

    @property
    def abc_star(self):
        return tuple(self.lattice.reciprocal_parameters)

    @property
    def UVW(self):
        return self.plane.U, self.plane.V, self.plane.W

    @property
    def UrePlan(self):
        return self.plane.u_lab[:2]

    @property
    def VrePlan(self):
        return self.plane.v_lab[:2]

    @property
    def AngRePlan(self):
        return self.plane.angle

    # -- computation -------------------------------------------------------------
    @property
    def view_half_width(self) -> float:
        return VIEW_HALF_WIDTH * self.ki

    def _allowed_points(self, qmax):
        hkl = self.plane.integer_points(qmax)
        return hkl[self.space_group.is_allowed(hkl)]

    def _compute_reflections(self):
        """Allowed in-plane reflections covering the view, plus a margin so
        that the Voronoi cells seen in the view are complete."""
        q_view = np.sqrt(2.0) * self.view_half_width  # corner of the square view
        hkl = self._allowed_points(q_view)
        step = _shortest_basis_length(self.plane.to_lab(hkl)[:, :2])
        if step is None:  # very few reflections in view: widen the search
            step = float(np.max(self.lattice.reciprocal_parameters))
            hkl = self._allowed_points(q_view + 4.0 * step)
            step = _shortest_basis_length(self.plane.to_lab(hkl)[:, :2]) or step
        hkl = self._allowed_points(q_view + 3.0 * step)

        lab = self.plane.to_lab(hkl)
        lab[:, 2] = 0.0  # in the plane by construction (exact integer test)
        lab[np.abs(lab) < 1e-12] = 0.0
        order = np.lexsort((hkl[:, 2], hkl[:, 1], hkl[:, 0], np.round(np.linalg.norm(lab, axis=1), 9)))
        self.hkl_idx = hkl[order]
        self.hkl = lab[order]
        self.hkl_labels = [_hkl_label(*x) for x in self.hkl_idx.tolist()]

    def q_norm(self):
        """|Q| (1/Angstrom) of the in-plane reflections."""
        return np.linalg.norm(self.hkl, axis=1)

    # -- output ------------------------------------------------------------------
    def plot(self, ax=None):
        """Draw the reciprocal plane on ``ax`` (a new figure if ``None``)."""
        if ax is None:
            from matplotlib.pyplot import subplots
            _, ax = subplots(figsize=(7, 7))

        pts = self.hkl[:, :2]
        drawn = False
        if self.plotRS and len(pts) >= 4:
            try:
                from scipy.spatial import Voronoi, voronoi_plot_2d
                voronoi_plot_2d(Voronoi(pts), ax=ax, show_points=True, show_vertices=False,
                                line_width=0.5, line_alpha=0.3)
                drawn = True
            except Exception as exc:  # degenerate point sets (QhullError) ...
                warnings.warn(f"Brillouin zones not drawn: {exc}", RuntimeWarning, stacklevel=2)
        if not drawn:
            ax.plot(pts[:, 0], pts[:, 1], ".")

        # scattering-plane axes
        u, v = self.UrePlan, self.VrePlan
        ax.axhline(0, color="gray", zorder=0, alpha=0.25, linewidth=0.5)
        ax.axline((0, 0), (v[0], v[1]), alpha=0.25, color="gray", zorder=0, linewidth=0.5)
        ax.arrow(0, 0, *u, head_width=0.05, color="gray", length_includes_head=True, alpha=0.5)
        ax.arrow(0, 0, *v, head_width=0.05, color="gray", length_includes_head=True, alpha=0.5)

        # Bragg labels, only where they can be seen
        w = self.view_half_width * 1.02
        visible = np.all(np.abs(pts) <= w, axis=1)
        for (x, y), label in zip(pts[visible], np.asarray(self.hkl_labels, dtype=object)[visible]):
            ax.text(x, y, label, **LABEL_STYLE)

        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(-self.view_half_width, self.view_half_width)
        ax.set_ylim(-self.view_half_width, self.view_half_width)
        ax.axis("off")
        return ax

    def two_theta(self, positiveOnly=True):
        """Scattering angles (deg) of the in-plane reflections reachable at
        this wavelength, sorted: list of ``(label, two_theta)``.

        ``positiveOnly`` keeps the reflections with h, k, l >= 0 only.
        """
        hkl, qn = self.hkl_idx, self.q_norm()
        keep = hkl.any(axis=1)
        if positiveOnly:
            keep &= np.all(hkl >= 0, axis=1)
        s = qn * self.Lambda / (4.0 * np.pi)
        keep &= s <= 1.0
        tth = np.rad2deg(2.0 * np.arcsin(np.clip(s[keep], 0.0, 1.0)))
        labels = np.asarray(self.hkl_labels, dtype=object)[keep]
        order = np.argsort(tth, kind="stable")
        return [(str(labels[i]), float(tth[i])) for i in order]

    def twoTheta(self, positiveOnly=True, printout=True, csv_file=None):
        """Print (and optionally save as CSV) the scattering angles of the
        in-plane reflections; returns the list of ``(label, two_theta)``."""
        rows = self.two_theta(positiveOnly)
        if printout:
            print(f"{'(h, k, l)':<14}\t{'2theta (deg)':>12}")
            if not rows:
                print("  no reflection reachable in this plane at this wavelength")
            for label, tth in rows:
                print(f"{label:<14}\t{tth:12.2f}")
        if csv_file is not None:
            with open(os.fspath(csv_file), "w", newline="") as fh:
                writer = csv.writer(fh)
                writer.writerow(["(h k l)", "2theta"])
                writer.writerows((label.replace(",", ""), f"{tth:.2f}") for label, tth in rows)
        return rows

    def __repr__(self) -> str:
        return (f"ReciprocalBraggs(Lambda={self.Lambda:g}, {self.space_group!r}, {self.lattice!r}, "
                f"U={self.plane.U.tolist()}, V={self.plane.V.tolist()}, n={len(self.hkl)})")


# Backwards compatible name
reciprocalBraggs = ReciprocalBraggs
