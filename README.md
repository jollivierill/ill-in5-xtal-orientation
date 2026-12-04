# ewald — single-crystal orientation on time-of-flight spectrometers

[![tests](https://github.com/jollivierill/ill-in5-xtal-orientation/actions/workflows/tests.yml/badge.svg)](https://github.com/jollivierill/ill-in5-xtal-orientation/actions/workflows/tests.yml)

An interactive Ewald construction in the scattering plane of a crystal, for
direct-geometry time-of-flight spectrometers (IN5, PANTHER).

The figure shows the allowed Bragg reflections of the chosen plane and the
instrument footprint: the elastic Ewald circle, the kf circle, the region the
detectors can reach and the ki/kf arrows. You turn the sample with a slider
(ψ), set the energy transfer with a second slider (ħω), and enter the measured
goniometer angle Ω of a Bragg peak to get the reference angle Ω₀.

<img src="docs/ewald_doc.assets/Screenshot%202025-12-25%20at%2013.53.32.png" alt="Ewald figure: reciprocal plane, Ewald circle and detector coverage" width="600">

## Installation

The package needs Python ≥ 3.9 with `numpy`, `scipy` and `matplotlib`.

Mantid is optional but recommended. When `mantid.geometry` can be imported, it
checks the space-group symbol and applies the full space-group extinction
rules. Without Mantid, only the lattice-centering rules (P, A, B, C, I, F, R)
are applied, and a warning says so.

Install it in the Python environment that has Mantid:

```bash
git clone https://github.com/jollivierill/ill-in5-xtal-orientation.git
cd ill-in5-xtal-orientation
conda activate mantid_env        # any environment with Mantid (conda install -c mantid mantid)
pip install -e .
```

Without installing, you can instead add the `src` folder to the path, for
example at the top of a Mantid Workbench script:

```python
import sys
sys.path.append("/path/to/ill-in5-xtal-orientation/src")
```

If Mantid is installed but your Python can't import it, set the environment
variable `EWALD_MANTID_PATH` to Mantid's `site-packages` folder. That Mantid
must be built for the same Python version.

## Usage

### Interactive figure

```python
from ewald import Ewald

ew = Ewald(Lambda=5.0,                                 # incident wavelength (Å)
           spacegroup="P 1 2/m 1",                     # symbol, or number 1-230
           latticeparameters=(6.146, 6.803, 9.096),    # a, b, c (Å)
           latticeangles=(90.0, 99.85, 90.0),          # degrees or radians
           scattplane=([0, 1, 0], [1, 0, -1]),         # U, V (Miller indices)
           instrument="IN5")                           # or "PANTHER"
```

- In a plain Python script, add `show=True` (or call `ew.show()`) to open the
  window. Mantid Workbench and Jupyter (`%matplotlib widget`) show the figure
  by themselves.
- At ψ = 0, ki is parallel to the first scattering-plane vector U.
- Put a Bragg peak you measured on the detector (move ψ to it), then type the
  goniometer angle Ω you read for it in **Set Ω**. The figure then shows the
  reference angle Ω₀ = Ω + ψ.

Main optional parameters:

| parameter | default | meaning |
|---|---|---|
| `instrument` | `"IN5"` | `"IN5"` or `"PANTHER"` (sense of rotation) |
| `angle`, `hw`, `Om0` | 0 | initial ψ (deg), ħω (meV) and Ω₀ (deg) |
| `scatAngleMin`, `scatAngleMax` | −12, 140 | detector coverage in scattering angle (deg) |
| `rotationAngleMin`, `rotationAngleMax` | 0, 360 | range of the ψ slider (deg) |
| `hwRange` | (−0.5, 0.8) | range of the ħω slider, as fractions of Ei |
| `plotRS` | `True` | draw the in-plane Brillouin zones |
| `positiveOnly` | `True` | list only Braggs with h, k, l ≥ 0 |
| `printTable` | `True` | print the Braggs and their scattering angles |
| `use_mantid` | `None` | `None`: use Mantid if available; `True`: require it; `False`: never use it |
| `blit` | `None` | fast redraws when the backend supports them (Qt / Workbench) |

### Bragg list only

```python
from ewald import reciprocalBraggs

rows = reciprocalBraggs(Lambda=5.0, spacegroup="P 1 2/m 1",
                        latticeparameters=(6.146, 6.803, 9.096),
                        latticeangles=(90.0, 99.85, 90.0),
                        scattplane=([0, 1, 0], [1, 0, -1])
                        ).twoTheta(positiveOnly=False, csv_file="hkl_2theta.csv")
```

`twoTheta` prints the in-plane Braggs reachable at this wavelength, with their
scattering angle 2θ. It returns them as a list of `(hkl, 2θ)` and, if you give
`csv_file`, also saves them as CSV.

### Space groups

Give Mantid's Hermann–Mauguin symbol (`"F d -3 m"`; spaces may be left out,
`"Fd-3m"`) or the space-group number (`227`). An unknown symbol gives an error
that lists close matches. `ewald.list_space_groups()` prints every symbol
Mantid knows. `None` means `"P 1"`: every reflection is allowed.

More details and screenshots are in [docs/ewald_doc.md](docs/ewald_doc.md).

## Tests

```bash
pip install pytest
pytest
```

The tests are in `tests/unit`. The tests that need Mantid are skipped when it
isn't installed.

## License

[MIT](LICENSE)
