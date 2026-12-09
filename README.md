# ewald

[![tests](https://github.com/jollivierill/ill-in5-xtal-orientation/actions/workflows/tests.yml/badge.svg)](https://github.com/jollivierill/ill-in5-xtal-orientation/actions/workflows/tests.yml)

Single-crystal orientation on direct-geometry time-of-flight spectrometers
(IN5, PANTHER).

`ewald` draws the reciprocal-lattice plane of a crystal with the Ewald circle
and the detector coverage of the instrument. Turn the sample with a slider,
put a Bragg peak you measured on the detector, type the goniometer angle you
read, and get the reference angle Ω₀. It also lists the reachable Bragg
reflections of the plane with their scattering angles.

![Ewald figure: Bragg reflections of the scattering plane, elastic Ewald circle, reachable region, ki and kf](docs/figures/ewald_bragg_020.png)

## Install

In a Python environment with Mantid (optional, but needed for the full
space-group extinction rules):

```bash
git clone https://github.com/jollivierill/ill-in5-xtal-orientation.git
cd ill-in5-xtal-orientation
pip install -e .
```

## Use

```python
from ewald import Ewald

Ewald(Lambda=5.0,                               # wavelength (Å)
      spacegroup="P 1 2/m 1",
      latticeparameters=(6.146, 6.803, 9.096),  # a, b, c (Å)
      latticeangles=(90.0, 99.85, 90.0),        # alpha, beta, gamma (deg)
      scattplane=([0, 1, 0], [1, 0, -1]))       # U, V
```

Works in Mantid Workbench, in Jupyter with `%matplotlib widget`, and in plain
scripts (add `show=True`).

Example scripts: [`tests/test_ewald_simple.py`](tests/test_ewald_simple.py)
(plain Python) and [`tests/test_ewald_inside_mtd.py`](tests/test_ewald_inside_mtd.py)
(Mantid Workbench).

The [user manual](docs/user_manual.md) ([PDF](docs/user_manual.pdf)) explains
the figure, the orientation procedure step by step, all options and common
errors.

Changes between versions are listed in the [changelog](CHANGELOG.md).

## Tests

```bash
pip install pytest
pytest
```

## License

[MIT](LICENSE)

---

<sub>This version was written with the help of Claude Opus 5.5 (Anthropic), an AI assistant.</sub>
