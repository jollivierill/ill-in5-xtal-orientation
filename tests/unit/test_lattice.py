"""Unit tests of :mod:`ewald.lattice`.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import itertools

import numpy as np
import pytest

from ewald import Lattice, ScatteringPlane, mantid_available
from ewald.lattice import angles_to_radians, energy_from_wavelength, wavevector_from_energy

needs_mantid = pytest.mark.skipif(not mantid_available(), reason="Mantid not installed")


def test_cubic_2pi_is_identity():
    lat = Lattice((2 * np.pi,) * 3, (90, 90, 90))
    np.testing.assert_allclose(lat.B, np.eye(3), atol=1e-12)
    np.testing.assert_allclose(Lattice().B, np.eye(3), atol=1e-12)


def test_angle_units():
    np.testing.assert_allclose(angles_to_radians((90, 90, 120)), np.deg2rad((90, 90, 120)))
    np.testing.assert_allclose(angles_to_radians((np.pi / 2,) * 3), (np.pi / 2,) * 3)
    np.testing.assert_allclose(angles_to_radians((1.0, 1.0, 1.0), "deg"), np.deg2rad((1, 1, 1)))
    with pytest.raises(ValueError, match="mix"):
        angles_to_radians((90, 1.5, 90))
    with pytest.raises(ValueError):
        angles_to_radians((90, 90, 200))
    with pytest.raises(ValueError):
        angles_to_radians((90, 90))


def test_invalid_lattices():
    with pytest.raises(ValueError):
        Lattice((1, -2, 3))
    with pytest.raises(ValueError):
        Lattice((1, 2, np.nan))
    with pytest.raises(ValueError, match="valid"):
        Lattice((5, 5, 5), (60, 60, 120))  # flat cell
    with pytest.raises(TypeError):
        Lattice(("a", "b", "c"))


@needs_mantid
def test_d_spacings_match_mantid():
    from mantid.geometry import UnitCell

    rng = np.random.default_rng(1)
    for params, angles in [((6.146, 6.807, 9.096), (90, 99.85, 90)),
                           ((7.249, 7.249, 6.793), (90, 90, 120)),
                           ((5.1, 6.3, 7.7), (78.0, 95.5, 104.2))]:
        lat, cell = Lattice(params, angles), UnitCell(*params, *angles)
        for hkl in rng.integers(-4, 5, size=(30, 3)):
            if hkl.any():
                assert lat.d_spacing(hkl)[0] == pytest.approx(cell.d(*map(float, hkl)), rel=1e-9)


def test_neutron_kinematics():
    assert energy_from_wavelength(5.0) == pytest.approx(3.2722, rel=1e-4)
    assert wavevector_from_energy(energy_from_wavelength(4.0)) == pytest.approx(2 * np.pi / 4.0)


def test_plane_frame_and_points():
    lat = Lattice((7.249, 7.249, 6.793), (90, 90, 120))
    plane = ScatteringPlane(lat, (1, 1, 0), (0, 0, 1))
    assert plane.u_lab[1] == pytest.approx(0) and plane.u_lab[0] > 0
    assert plane.v_lab[1] > 0
    hkl = plane.integer_points(4.0)
    lab = plane.to_lab(hkl)
    np.testing.assert_allclose(lab[:, 2], 0, atol=1e-12)  # truly in the plane
    np.testing.assert_allclose(np.linalg.norm(lab, axis=1), np.linalg.norm(lat.q(hkl), axis=1))
    # exhaustive comparison with a brute-force search
    rng = range(-8, 9)
    brute = {t for t in itertools.product(rng, rng, rng)
             if np.dot(t, plane.W) == 0 and np.linalg.norm(lat.q([t])) <= 4.0}
    assert {tuple(x) for x in hkl.tolist()} == brute


def test_plane_validation():
    lat = Lattice()
    with pytest.raises(ValueError, match="collinear"):
        ScatteringPlane(lat, (1, 1, 0), (2, 2, 0))
    with pytest.raises(ValueError, match="integer"):
        ScatteringPlane(lat, (1, 0.5, 0), (0, 0, 1))
    with pytest.raises(ValueError, match="null"):
        ScatteringPlane(lat, (0, 0, 0), (0, 0, 1))
