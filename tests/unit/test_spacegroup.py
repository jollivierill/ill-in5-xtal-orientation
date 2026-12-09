"""Unit tests of :mod:`ewald.spacegroup`.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import numpy as np
import pytest

from ewald import SpaceGroup, mantid_available

needs_mantid = pytest.mark.skipif(not mantid_available(), reason="Mantid not installed")


@needs_mantid
@pytest.mark.parametrize("given", ["F d -3 m", "Fd-3m", "fd-3m", 227, "227", 227.0])
def test_symbol_resolution(given):
    assert SpaceGroup(given).symbol == "F d -3 m"


@needs_mantid
def test_unknown_symbol_suggests():
    with pytest.raises(ValueError, match="Close matches"):
        SpaceGroup("F d -3 x")
    with pytest.raises(ValueError):
        SpaceGroup(231)


def test_default_is_p1():
    sg = SpaceGroup(None)
    assert sg.symbol == "P 1"
    assert sg.is_allowed(np.array([[1, 2, 3], [0, 0, 0]])).all()


@needs_mantid
@pytest.mark.parametrize("symbol", ["I m m m", "F m -3 m", "C 1 2/m 1", "R -3 m", "A m m 2", "P m m m"])
def test_centering_fallback_matches_mantid(symbol):
    hkl = np.array(np.meshgrid(*[np.arange(-4, 5)] * 3)).reshape(3, -1).T
    with pytest.warns(RuntimeWarning):
        plain = SpaceGroup(symbol, use_mantid=False)
    np.testing.assert_array_equal(plain.is_allowed(hkl), SpaceGroup(symbol).is_allowed(hkl))


@needs_mantid
def test_glide_extinctions_from_mantid():
    sg = SpaceGroup("F d -3 m")
    assert not sg.is_allowed([[2, 0, 0]])[0]
    assert sg.is_allowed([[4, 0, 0]])[0] and sg.is_allowed([[1, 1, 1]])[0]


def test_without_mantid_errors():
    with pytest.raises(ValueError, match="centering"):
        SpaceGroup("X 1", use_mantid=False)
    with pytest.raises(ValueError, match="Mantid"):
        SpaceGroup(227, use_mantid=False)
    with pytest.raises(TypeError):
        SpaceGroup([1, 2])
