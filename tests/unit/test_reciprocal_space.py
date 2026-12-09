"""Unit tests of :mod:`ewald.reciprocal_space`.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import warnings

import numpy as np
import pytest

from ewald import ReciprocalBraggs, mantid_available, reciprocalBraggs

needs_mantid = pytest.mark.skipif(not mantid_available(), reason="Mantid not installed")

CASES = {
    "monoclinic": dict(Lambda=5.0, spacegroup="P 1 2/m 1", latticeparameters=(6.146, 6.807, 9.096),
                       latticeangles=(90.0, 99.85, 90.0), scattplane=([0, 1, 0], [1, 0, -1])),
    "fd3m": dict(Lambda=6.0, spacegroup="F d -3 m", latticeparameters=(3 * np.pi,) * 3,
                 latticeangles=(np.pi / 2,) * 3, scattplane=([1, 1, 0], [0, 0, 1])),
    "hexagonal": dict(Lambda=6.5, spacegroup="P -3 m 1", latticeparameters=(7.249, 7.249, 6.793),
                      latticeangles=(90.0, 90.0, 120.0), scattplane=([1, 0, 0], [0, 1, 0])),
    "triclinic": dict(Lambda=3.0, spacegroup="P -1", latticeparameters=(5.1, 6.3, 7.7),
                      latticeangles=(78.0, 95.5, 104.2), scattplane=([1, 1, 0], [0, 1, 2])),
}


@needs_mantid
@pytest.mark.parametrize("name", CASES)
def test_reflections_match_mantid_generator(name):
    """Same in-plane reflections as Mantid's ReflectionGenerator (as the old code used)."""
    from mantid.geometry import CrystalStructure, ReflectionGenerator

    kw = CASES[name]
    rb = ReciprocalBraggs(**kw)
    a, b, c = rb.latticeparameters
    al, be, ga = np.rad2deg(rb.latticeangles)
    xtal = CrystalStructure(f"{a} {b} {c} {al} {be} {ga}", rb.spacegroup, "Mn 0 0 0 1.0 0.01")
    qmax = 2 * rb.ki  # all reachable reflections
    gen = ReflectionGenerator(xtal).getHKLs(2 * np.pi / qmax, 1000.0)
    expected = {tuple(int(round(x)) for x in hkl) for hkl in gen}
    expected = {t for t in expected if np.dot(t, rb.plane.W) == 0}
    ours = {tuple(x) for x, q in zip(rb.hkl_idx.tolist(), rb.q_norm()) if 0 < q <= qmax}
    assert ours == expected


def test_two_theta_values_unchanged():
    # values printed by the original implementation
    rows = ReciprocalBraggs(**CASES["monoclinic"]).twoTheta(positiveOnly=True, printout=False)
    assert [(l, round(t, 2)) for l, t in rows] == [("(0, 1, 0)", 43.09), ("(0, 2, 0)", 94.54)]
    rows = ReciprocalBraggs(**CASES["hexagonal"]).twoTheta(printout=False)
    assert [(l, round(t, 2)) for l, t in rows] == [("(0, 1, 0)", 62.36), ("(1, 0, 0)", 62.36),
                                                    ("(1, 1, 0)", 127.45)]


def test_two_theta_all_and_csv(tmp_path):
    rb = ReciprocalBraggs(**CASES["monoclinic"])
    rows = rb.twoTheta(positiveOnly=False, printout=False, csv_file=tmp_path / "tt.csv")
    assert len(rows) > 2 and all(0 < t <= 180 for _, t in rows)
    assert (tmp_path / "tt.csv").read_text().splitlines()[0] == "(h k l),2theta"


def test_in_plane_geometry_non_orthogonal():
    """Distances in the drawn plane are the true |Q| (hexagonal (hh0)/(00l) plane)."""
    rb = ReciprocalBraggs(Lambda=4.0, latticeparameters=(4.0, 4.0, 6.0), latticeangles=(90, 90, 120),
                          scattplane=((1, 1, 0), (0, 0, 1)))
    np.testing.assert_allclose(np.linalg.norm(rb.hkl[:, :2], axis=1),
                               np.linalg.norm(rb.lattice.q(rb.hkl_idx), axis=1), rtol=1e-12)


def test_view_is_covered_and_labels_limited():
    import matplotlib.pyplot as plt

    rb = ReciprocalBraggs(**CASES["monoclinic"])
    w = rb.view_half_width
    assert np.abs(rb.hkl[:, :2]).max() > w  # margin beyond the view for the Voronoi cells
    fig, ax = plt.subplots()
    rb.plot(ax)
    inside = np.all(np.abs(rb.hkl[:, :2]) <= 1.02 * w, axis=1).sum()
    assert len(ax.texts) == inside
    plt.close(fig)


def test_few_points_do_not_crash():
    import matplotlib.pyplot as plt

    # tiny cell, long wavelength: only the origin is in view
    rb = ReciprocalBraggs(Lambda=20.0, latticeparameters=(1.0, 1.0, 1.0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fig, ax = plt.subplots()
        rb.plot(ax)
    assert rb.twoTheta(printout=False) == []
    plt.close(fig)


def test_legacy_name_and_defaults():
    rb = reciprocalBraggs()
    assert rb.Lambda == pytest.approx(2 * np.pi) and rb.spacegroup == "P 1"
    assert rb.AngRePlan == pytest.approx(np.pi / 2)


def test_bad_input():
    with pytest.raises(ValueError):
        ReciprocalBraggs(Lambda=-1)
    with pytest.raises(ValueError):
        ReciprocalBraggs(scattplane=[1, 0, 0])
