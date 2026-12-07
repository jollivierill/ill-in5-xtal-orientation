"""Interactive Ewald construction for single-crystal orientation on a
direct-geometry time-of-flight spectrometer (IN5, PANTHER).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

The reciprocal plane of the crystal is drawn once.  The instrument footprint
(elastic Ewald circle, kf circle, accessible region between the largest and
smallest kf, ki/kf arrows) is moved with the sliders:

* ``psi``   : sample rotation (deg); ``psi = 0`` puts ki along the first
  scattering-plane vector U;
* ``hbar omega``: energy transfer (meV).

Typing the measured goniometer angle Omega of a Bragg peak in "Set Omega"
while the corresponding Bragg is on the detector gives the reference angle
``Omega_0 = Omega + psi``.

Redraws are fast: only the moving artists change, and on backends that
support it (Qt / Mantid Workbench, Tk, ...) they are blitted over a cached
image of the static reciprocal plane.
"""

from __future__ import annotations

import math
import warnings

import numpy as np

from .lattice import energy_from_wavelength, wavevector_from_energy
from .reciprocal_space import ReciprocalBraggs

__all__ = ["Ewald", "INSTRUMENTS"]

#: Rotation convention of each instrument: psi -> direction of the Ewald centre
INSTRUMENTS = {
    "IN5": lambda psi: 180.0 - psi,      # clockwise
    "PANTHER": lambda psi: psi - 180.0,  # trigonometric
}

KF_ARROW_TWO_THETA = 110.0  # scattering angle (deg) at which the kf arrow is drawn
N_ARC = 180

FIGSIZE = (11.0, 8.5)
MAIN_AXES_RECT = (0.0038, 0.0049, 0.9924, 0.9902)
PSI_SLIDER_RECT = (0.15, 0.10, 0.45, 0.03)
HW_SLIDER_RECT = (0.15, 0.15, 0.45, 0.03)
OMEGA_BOX_RECT = (0.15, 0.05, 0.10, 0.03)


def _finite(value, name) -> float:
    try:
        out = float(value)
    except (TypeError, ValueError):
        raise TypeError(f"{name} must be a number, got {value!r}") from None
    if not math.isfinite(out):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return out


def _circle(R, Rf=None, Ang=0.0, scatAngMin=-12.0, scatAngMax=140.0, n=N_ARC):
    """Arc of radius ``Rf`` centred on ``R (cos Ang, sin Ang)`` covering the
    scattering angles ``[scatAngMin, scatAngMax]`` (deg); the arc of radius
    ``R`` passes through the origin at zero scattering angle."""
    Rf = R if Rf is None else Rf
    ang = np.deg2rad(Ang)
    tt = np.deg2rad(np.linspace(scatAngMin - 180.0, scatAngMax - 180.0, n)) + ang
    return R * np.cos(ang) + Rf * np.cos(tt), R * np.sin(ang) + Rf * np.sin(tt)


class _Blitter:
    """Redraw only the moving artists over a cached background.

    The moving artists, and the contents of the widget axes laid over the
    plot (sliders, text box), are *animated*: matplotlib leaves them out of
    normal draws (but not of ``savefig``).  The background is captured after
    each full draw (``draw_event``); an update restores it and draws the
    animated artists on top, in the same order as a full draw would.
    """

    def __init__(self, fig, artists, overlay_axes):
        self.fig = fig
        self.canvas = fig.canvas
        self.artists = sorted(artists, key=lambda a: a.get_zorder())
        self.overlays = [(ax, self._overlay_children(ax)) for ax in overlay_axes]
        self._background = None
        for artist in self._all_animated():
            artist.set_animated(True)
        self._cid = self.canvas.mpl_connect("draw_event", self._on_draw)

    @staticmethod
    def _overlay_children(ax):
        """The children of ``ax`` that ``Axes.draw`` would draw (but the patch)."""
        framed = ax.axison and ax.get_frame_on()
        skip = {id(ax.patch)}
        if not framed:
            skip.update(id(s) for s in ax.spines.values())
        if not ax.axison:
            skip.update((id(ax.xaxis), id(ax.yaxis)))
        children = [c for c in ax.get_children() if id(c) not in skip]
        return sorted(children, key=lambda a: a.get_zorder())

    def _all_animated(self):
        yield from self.artists
        for _, children in self.overlays:
            yield from children

    def _on_draw(self, event):
        if event is not None and (event.canvas is not self.canvas or self.canvas.is_saving()):
            return  # savefig: animated artists are drawn by matplotlib itself
        self._background = self.canvas.copy_from_bbox(self.fig.bbox)
        self._draw_animated(getattr(event, "renderer", None) or self.canvas.get_renderer())

    def _draw_animated(self, renderer):
        for artist in self.artists:
            if artist.get_visible():
                artist.draw(renderer)
        for ax, children in self.overlays:
            if not ax.get_visible():
                continue
            if ax.axison and ax.get_frame_on():
                ax.patch.draw(renderer)  # covers the moving artists, as in a full draw
            for child in children:
                if child.get_visible():
                    child.draw(renderer)

    def update(self) -> bool:
        """Blit the moving artists; ``False`` if a full draw is needed."""
        if self._background is None or self.fig.canvas is not self.canvas:
            return False
        try:
            self.canvas.restore_region(self._background)
            self._draw_animated(self.canvas.get_renderer())
            self.canvas.blit(self.fig.bbox)
            self.canvas.flush_events()
        except Exception:  # backend-specific failure: never break the GUI
            self._background = None
            return False
        return True

    def disconnect(self):
        """Stop blitting; artists go back to normal drawing."""
        self.canvas.mpl_disconnect(self._cid)
        for artist in self._all_animated():
            artist.set_animated(False)
        self._background = None


class Ewald:
    """Interactive Ewald construction in the scattering plane of a crystal.

    Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

    Parameters
    ----------
    angle : float
        Initial sample rotation psi (deg).
    Lambda : float
        Incident wavelength (Angstrom).
    hw : float
        Initial energy transfer (meV).
    Om0 : float
        Initial reference goniometer angle Omega_0 (deg).
    scatAngleMin, scatAngleMax : float
        Detector coverage in scattering angle (deg).
    rotationAngleMin, rotationAngleMax : float
        Range of the psi slider (deg).
    spacegroup, latticeparameters, latticeangles, scattplane, plotRS :
        Crystal and scattering plane, see :class:`ewald.ReciprocalBraggs`.
    positiveOnly : bool
        Restrict the printed list of scattering angles to h, k, l >= 0.
    instrument : str
        ``'IN5'`` or ``'PANTHER'`` (rotation sense).
    hwRange : (float, float)
        Energy-transfer range as fractions of Ei (default ``(-0.5, 0.8)``).
    angle_units : ``'deg'``, ``'rad'`` or ``None`` (guess) for latticeangles.
    printTable : bool
        Print the list of reachable reflections and their 2theta.
    blit : bool or None
        Use blitting for fast redraws; ``None`` = when the backend supports it.
    show : bool
        Call ``matplotlib.pyplot.show()`` at the end.
    """

    def __init__(self, angle=0.0, Lambda=4.8, hw=0.0, Om0=0.0,
                 scatAngleMin=-12.0, scatAngleMax=140.0,
                 rotationAngleMin=0.0, rotationAngleMax=360.0,
                 spacegroup=None, latticeparameters=None, latticeangles=None, scattplane=None,
                 plotRS=True, positiveOnly=True, instrument="IN5",
                 *, hwRange=(-0.5, 0.8), angle_units=None, use_mantid=None,
                 printTable=True, blit=None, show=False):

        # --- checks -----------------------------------------------------------
        self.instrument = str(instrument).strip().upper()
        if self.instrument not in INSTRUMENTS:
            raise ValueError(f"Unknown instrument {instrument!r}; known: {', '.join(INSTRUMENTS)}")
        self._lab_angle = INSTRUMENTS[self.instrument]

        self.scatAngleMin = _finite(scatAngleMin, "scatAngleMin")
        self.scatAngleMax = _finite(scatAngleMax, "scatAngleMax")
        if not self.scatAngleMin < self.scatAngleMax:
            raise ValueError("scatAngleMin must be smaller than scatAngleMax")
        self.rotationAngleMin = _finite(rotationAngleMin, "rotationAngleMin")
        self.rotationAngleMax = _finite(rotationAngleMax, "rotationAngleMax")
        if not self.rotationAngleMin < self.rotationAngleMax:
            raise ValueError("rotationAngleMin must be smaller than rotationAngleMax")

        lo, hi = (_finite(x, "hwRange") for x in hwRange)
        if not (lo <= 0.0 <= hi < 1.0) or lo == hi:
            raise ValueError(f"hwRange={hwRange!r}: must be fractions of Ei with min <= 0 <= max < 1")

        # --- neutron kinematics -------------------------------------------------
        self.reciprocal = ReciprocalBraggs(Lambda, spacegroup, latticeparameters, latticeangles,
                                           scattplane, plotRS, angle_units=angle_units,
                                           use_mantid=use_mantid)
        self.Lambda = self.reciprocal.Lambda
        self.Ei = energy_from_wavelength(self.Lambda)
        self.ki = self.reciprocal.ki
        self.Hw_min, self.Hw_max = lo * self.Ei, hi * self.Ei
        self.kf_min = float(wavevector_from_energy(self.Ei - self.Hw_max))
        self.kf_max = float(wavevector_from_energy(self.Ei - self.Hw_min))

        self.angle = self._clipped(_finite(angle, "angle"), self.rotationAngleMin,
                                   self.rotationAngleMax, "angle")
        self.hw = self._clipped(_finite(hw, "hw"), self.Hw_min, self.Hw_max, "hw")
        self.kf = self._kf(self.hw)
        self.Om0 = _finite(Om0, "Om0")
        self.Omega = self.Om0 - self.angle
        self.plotRS = self.reciprocal.plotRS
        self.positiveOnly = bool(positiveOnly)

        if printTable:
            self.reciprocal.twoTheta(positiveOnly=self.positiveOnly)

        self._blit_request = blit
        self._blitter = None
        self.run()
        if show:
            self.show()

    # -- legacy attribute names --------------------------------------------------
    @property
    def spaceGroup(self):
        return self.reciprocal.spacegroup

    @property
    def latticeparameters(self):
        return self.reciprocal.latticeparameters

    @property
    def latticeangles(self):
        return self.reciprocal.latticeangles

    @property
    def scattPlane(self):
        return self.reciprocal.plane.U, self.reciprocal.plane.V

    # -- helpers -----------------------------------------------------------------
    @staticmethod
    def _clipped(value, lo, hi, name):
        if lo <= value <= hi:
            return value
        clipped = min(max(value, lo), hi)
        warnings.warn(f"{name}={value:g} outside [{lo:g}, {hi:g}]; using {clipped:g}",
                      RuntimeWarning, stacklevel=3)
        return clipped

    def _kf(self, hw):
        return float(wavevector_from_energy(max(self.Ei - hw, 0.0)))

    def _arc(self, radius, lab_angle):
        return _circle(self.ki, Rf=radius, Ang=lab_angle,
                       scatAngMin=self.scatAngleMin, scatAngMax=self.scatAngleMax)

    def geometry(self, angle, hw):
        """Coordinates of the instrument footprint for rotation ``angle`` (deg)
        and energy transfer ``hw`` (meV)."""
        lab = self._lab_angle(angle)
        rad = np.deg2rad(lab)
        kf = self._kf(hw)
        centre = self.ki * np.array([np.cos(rad), np.sin(rad)])
        xo, yo = self._arc(self.kf_max, lab)
        xi, yi = self._arc(self.kf_min, lab)
        tt = np.deg2rad(lab + KF_ARROW_TWO_THETA - 180.0)
        kf_vec = kf * np.array([np.cos(tt), np.sin(tt)])
        return {
            "centre": centre,
            "ki_circle": self._arc(self.ki, lab),
            "kf_circle": self._arc(kf, lab),
            "show_kf": abs(kf - self.ki) > 0.025 * kf,
            # accessible region: between the kf_max and kf_min arcs
            "band": np.column_stack([np.concatenate([xo, xi[::-1]]), np.concatenate([yo, yi[::-1]])]),
            "ki_arrow": (centre[0], centre[1], -centre[0], -centre[1]),
            "kf_arrow": (centre[0], centre[1], kf_vec[0], kf_vec[1]),
            "ki_label": centre / 2.0,
            "kf_label": centre + kf_vec / 2.0,
        }

    # -- figure ------------------------------------------------------------------
    def run(self):
        """Build the figure, the static reciprocal plane and the widgets."""
        import matplotlib.pyplot as plt
        from matplotlib.widgets import Slider, TextBox

        self.fig = plt.figure(figsize=FIGSIZE)
        self.fig._ewald = self  # keep widgets & callbacks alive with the figure
        self.ax = self.fig.add_axes(MAIN_AXES_RECT)

        self.reciprocal.plot(ax=self.ax)
        self._create_ewald_artists()
        self.txt = self.ax.text(0.8, 0.95, self._omega_text(), transform=self.ax.transAxes, fontsize=18)
        self.ax.axis("off")

        self.angle_slider = Slider(ax=self.fig.add_axes(PSI_SLIDER_RECT), label=r"$\psi$",
                                   valmin=self.rotationAngleMin, valmax=self.rotationAngleMax,
                                   valstep=0.001, valfmt="%.2f", valinit=self.angle)
        self.hw_slider = Slider(ax=self.fig.add_axes(HW_SLIDER_RECT), label=r"$\hbar \omega$",
                                valmin=self.Hw_min, valmax=self.Hw_max,
                                valstep=0.01, valfmt="%.2f", valinit=self.hw)
        self.Omega_textBox = TextBox(self.fig.add_axes(OMEGA_BOX_RECT), r"Set $\Omega$ ",
                                     textalignment="center")
        self._set_box_text(f"{self.Omega:g}")
        self.txt_Om0 = self.ax.text(0.2, 0.055, self._omega0_text(), transform=self.ax.transAxes,
                                    fontsize=16)

        self._setup_blitting()
        self.angle_slider.on_changed(self.update)
        self.hw_slider.on_changed(self.update)
        self.Omega_textBox.on_submit(self.submit)

    def _setup_blitting(self):
        canvas = self.fig.canvas
        want = self._blit_request
        if want is None:
            want = bool(getattr(canvas, "supports_blit", False))
        if not want:
            return
        moving = [self._ki_circle, self._kf_circle, self._band, self._ki_arrow, self._kf_arrow,
                  self._ki_label, self._kf_label, self.txt]
        widgets = [self.angle_slider.ax, self.hw_slider.ax, self.Omega_textBox.ax]
        self._blitter = _Blitter(self.fig, moving, widgets)
        for slider in (self.angle_slider, self.hw_slider):
            slider.drawon = False  # the blitter redraws them

    def _create_ewald_artists(self):
        g = self.geometry(self.angle, self.hw)
        ax = self.ax
        (self._ki_circle,) = ax.plot(*g["ki_circle"], linewidth=1.5, color="black", alpha=0.5,
                                     label="ki_circle")
        (self._kf_circle,) = ax.plot(*g["kf_circle"], linewidth=1, color="darkred", alpha=0.5,
                                     label="kf_circle", visible=g["show_kf"])
        (self._band,) = ax.fill(g["band"][:, 0], g["band"][:, 1], "darkgreen", alpha=0.125,
                                label="hw_band_polygone")
        self._ki_arrow = ax.arrow(*g["ki_arrow"], color="darkgreen", head_width=0.1,
                                  length_includes_head=True, label="ki_arrow")
        self._kf_arrow = ax.arrow(*g["kf_arrow"], color="darkred", head_width=0.1,
                                  length_includes_head=True, label="kf_arrow")
        self._ki_label = ax.text(*g["ki_label"], r"k$_i$", color="darkgreen")
        self._kf_label = ax.text(*g["kf_label"], r"k$_f$", color="darkred")

    @staticmethod
    def _set_arrow(arrow, x, y, dx, dy):
        if hasattr(arrow, "set_data"):  # matplotlib >= 3.5
            arrow.set_data(x=x, y=y, dx=dx, dy=dy)
        else:
            from matplotlib.patches import FancyArrow
            arrow.set_xy(FancyArrow(x, y, dx, dy, head_width=0.1, length_includes_head=True).get_xy())

    def ewald_circle(self, ax=None, angle=0.0, hw=0.0):
        """Move the instrument footprint to rotation ``angle`` and energy
        transfer ``hw`` (``ax`` is accepted for backwards compatibility)."""
        g = self.geometry(angle, hw)
        self.kf = self._kf(hw)
        self._ki_circle.set_data(*g["ki_circle"])
        self._kf_circle.set_data(*g["kf_circle"])
        self._kf_circle.set_visible(g["show_kf"])
        self._band.set_xy(g["band"])
        self._set_arrow(self._ki_arrow, *g["ki_arrow"])
        self._set_arrow(self._kf_arrow, *g["kf_arrow"])
        self._ki_label.set_position(g["ki_label"])
        self._kf_label.set_position(g["kf_label"])

    def _omega_text(self):
        return rf"$\Omega$ = {self.Omega:.2f}$^\circ$"

    def _omega0_text(self):
        return rf"$\Longrightarrow \Omega_o$ = {self.Om0:.2f}$^\circ$"

    def _redraw(self, full=False):
        if full or self._blitter is None or not self._blitter.update():
            self.fig.canvas.draw_idle()

    # -- callbacks ---------------------------------------------------------------
    def update(self, val=None):
        """Slider callback: move the footprint and update Omega."""
        self.angle = float(self.angle_slider.val)
        self.hw = min(max(float(self.hw_slider.val), self.Hw_min), self.Hw_max)
        self.ewald_circle(angle=self.angle, hw=self.hw)
        self.Omega = self.Om0 - self.angle
        self.txt.set_text(self._omega_text())
        self._redraw()

    def submit(self, val):
        """"Set Omega" callback: Omega typed for the current psi gives Omega_0."""
        try:
            omega = float(str(val).strip().replace(",", "."))
            if not math.isfinite(omega):
                raise ValueError
        except ValueError:
            warnings.warn(f"Set Omega: {val!r} is not a number; ignored", RuntimeWarning, stacklevel=2)
            self._set_box_text(f"{self.Omega:g}")
            self._redraw(full=True)
            return
        self.Omega = omega
        self.Om0 = omega + float(self.angle_slider.val)
        self.txt.set_text(self._omega_text())
        self.txt_Om0.set_text(self._omega0_text())
        self._redraw(full=True)

    def _set_box_text(self, text):
        """Set the "Set Omega" box text without firing its callbacks."""
        box = self.Omega_textBox
        box.eventson, events = False, box.eventson
        try:
            box.set_val(text)
        finally:
            box.eventson = events
        cursor = getattr(box, "cursor", None)
        if cursor is not None and not getattr(box, "capturekeystrokes", False):
            cursor.set_visible(False)  # set_val shows the typing cursor

    def show(self):
        import matplotlib.pyplot as plt
        plt.show()

    def __repr__(self) -> str:
        return (f"Ewald({self.instrument}, Lambda={self.Lambda:g} A, Ei={self.Ei:.3f} meV, "
                f"psi={self.angle:g}, Omega_0={self.Om0:g})")
