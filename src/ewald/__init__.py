"""ewald -- single-crystal orientation in the scattering plane of a
direct-geometry time-of-flight spectrometer (IN5, PANTHER).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Quick start::

    from ewald import Ewald
    Ewald(Lambda=5.0, spacegroup="P 1 2/m 1",
          latticeparameters=(6.146, 6.807, 9.096), latticeangles=(90, 99.85, 90),
          scattplane=([0, 1, 0], [1, 0, -1]))

Mantid is optional: when ``mantid.geometry`` can be imported (see
:func:`ewald.mantid_available`) it gives the space-group extinction rules;
otherwise only lattice-centering conditions are used.
"""

from ._mantid import MantidNotAvailable, mantid_available
from .ewald import INSTRUMENTS, Ewald
from .lattice import Lattice, ScatteringPlane, energy_from_wavelength, wavevector_from_energy
from .reciprocal_space import ReciprocalBraggs, reciprocalBraggs
from .spacegroup import SpaceGroup, list_space_groups

__version__ = "1.0.0"

__all__ = [
    "Ewald",
    "INSTRUMENTS",
    "Lattice",
    "MantidNotAvailable",
    "ReciprocalBraggs",
    "ScatteringPlane",
    "SpaceGroup",
    "energy_from_wavelength",
    "list_space_groups",
    "mantid_available",
    "reciprocalBraggs",
    "wavevector_from_energy",
]
