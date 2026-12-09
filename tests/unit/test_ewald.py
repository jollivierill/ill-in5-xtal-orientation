"""Unit tests of :mod:`ewald.ewald` (the interactive figure).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import gc
import io
import pathlib
import sys

import matplotlib.pyplot as plt
import numpy as np
import pytest

from ewald import Ewald
from ewald.ewald import _circle

MONO = dict(Lambda=5.0, spacegroup="P 1 2/m 1", latticeparameters=(6.146, 6.807, 9.096),
            latticeangles=(90.0, 99.85, 90.0), scattplane=([0, 1, 0], [1, 0, -1]), printTable=False)


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def _pixels(fig):
    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba()).copy()


def test_omega_logic():
    e = Ewald(Om0=10.0, **MONO)
    e.angle_slider.set_val(30.0)
    assert e.Omega == pytest.approx(-20.0)
    e.submit("85.7")
    assert e.Omega == pytest.approx(85.7) and e.Om0 == pytest.approx(115.7)
    e.submit("85,5")  # decimal comma
    assert e.Om0 == pytest.approx(115.5)
    e.angle_slider.set_val(40.0)
    assert e.Omega == pytest.approx(75.5)
    assert "75.50" in e.txt.get_text() and "115.50" in e.txt_Om0.get_text()


@pytest.mark.parametrize("bad", ["abc", "", "nan", "inf"])
def test_bad_omega_input_is_ignored(bad):
    e = Ewald(**MONO)
    e.submit("12")
    with pytest.warns(RuntimeWarning):
        e.Omega_textBox.set_val(bad)  # what typing + Enter does
    assert e.Om0 == pytest.approx(12.0) and e.Omega_textBox.text == "12"


def test_rotation_sense_and_ki_direction():
    for instrument, sign in (("IN5", -1), ("PANTHER", 1)):
        e = Ewald(instrument=instrument, **MONO)
        ki = e.geometry(0.0, 0.0)["ki_arrow"]
        assert ki[2] == pytest.approx(e.ki) and ki[3] == pytest.approx(0, abs=1e-12)  # ki // U
        ki = e.geometry(90.0, 0.0)["ki_arrow"]
        assert ki[3] == pytest.approx(sign * e.ki)


def test_elastic_circle_through_origin():
    x, y = _circle(2.0, Ang=37.0, scatAngMin=0.0, scatAngMax=120.0)
    assert np.hypot(x[0], y[0]) == pytest.approx(0, abs=1e-12)


def test_energy_transfer():
    e = Ewald(**MONO)
    e.hw_slider.set_val(e.Hw_max)
    assert e.kf == pytest.approx(e.kf_min) and e._kf_circle.get_visible()
    e.hw_slider.set_val(0.0)
    assert e.kf == pytest.approx(e.ki) and not e._kf_circle.get_visible()


def test_input_validation():
    with pytest.raises(ValueError, match="instrument"):
        Ewald(instrument="IN6", **MONO)
    with pytest.raises(ValueError):
        Ewald(scatAngleMin=100, scatAngleMax=10, **MONO)
    with pytest.raises(ValueError):
        Ewald(hwRange=(-0.5, 1.2), **MONO)
    with pytest.warns(RuntimeWarning):
        e = Ewald(angle=400.0, **MONO)
    assert e.angle == 360.0


def test_blit_frame_equals_full_draw():
    """The fast (blitted) update gives the same picture as a full redraw."""
    slow, fast = Ewald(blit=False, **MONO), Ewald(blit=True, **MONO)
    assert fast._blitter is not None and slow._blitter is None
    _pixels(fast.fig)  # first full draw caches the background
    for e in (slow, fast):
        for psi, hw in ((10.0, -0.5), (47.3, 1.2)):  # several frames: no smearing
            e.angle_slider.set_val(psi)
            e.hw_slider.set_val(hw)
    blitted = np.asarray(fast.fig.canvas.buffer_rgba()).copy()  # not redrawn
    np.testing.assert_array_equal(blitted, _pixels(fast.fig))
    # Only difference with the non-blitted figure: the moving artists are drawn
    # over the Bragg points instead of under them.
    differ = np.any(blitted != _pixels(slow.fig), axis=2)
    assert differ.mean() < 3e-3


def test_savefig_contains_moving_artists():
    slow, fast = Ewald(blit=False, **MONO), Ewald(blit=True, **MONO)
    images = []
    for e in (slow, fast):
        e.angle_slider.set_val(20.0)
        buf = io.BytesIO()
        e.fig.savefig(buf, format="png", dpi=50)
        buf.seek(0)
        images.append(plt.imread(buf))
    np.testing.assert_array_equal(*images)


def test_widgets_survive_without_reference():
    Ewald(**MONO)  # not kept, as in a plain script
    gc.collect()
    fig = plt.gcf()
    e = fig._ewald
    e.angle_slider.set_val(12.5)
    assert "-12.50" in e.txt.get_text()


def test_legacy_import_path():
    root = str(pathlib.Path(__file__).resolve().parents[2])
    sys.path.insert(0, root)
    try:
        import src.libs.ewald as lev
        import src.libs.reciprocal_space as rs
    finally:
        sys.path.remove(root)
    assert lev.Ewald is Ewald and rs.reciprocalBraggs.__name__ == "ReciprocalBraggs"
