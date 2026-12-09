---
title: "ewald — User manual"
subtitle: "Single-crystal orientation on direct-geometry time-of-flight spectrometers (IN5, PANTHER)"
---

# 1. What the tool is for

When a single crystal is mounted on a time-of-flight spectrometer, you need to
know how the goniometer angle relates to the crystal axes before you can
reconstruct $S(\mathbf{Q}, \omega)$. `ewald` helps you find that relation.

It draws the reciprocal-lattice plane of your crystal (the *scattering plane*)
together with the footprint of the instrument: the Ewald circle, the region the
detectors can reach, and the incident and scattered wave vectors. You rotate
the instrument over the reciprocal plane with a slider, the way the sample
turns on the goniometer.

When a Bragg peak shows up on the detector, you move the figure onto that
Bragg and type the goniometer angle $\Omega$ you read on the instrument. The
tool then gives the **reference angle** $\Omega_0$: the goniometer angle at
which $\mathbf{k}_i$ is parallel to the first scattering-plane vector
$\mathbf{U}$.

The same package also lists the Bragg reflections of the plane that can be
reached at a given wavelength, with their scattering angles $2\theta$.

# 2. Installation

## 2.1 Requirements

- Python 3.9 or later, with `numpy`, `scipy` and `matplotlib`.
- **Mantid** (optional, recommended). When `mantid.geometry` can be imported,
  `ewald` uses it to check space-group symbols and to apply the full
  space-group extinction rules (see section 7). Without Mantid, the tool still
  works but only applies the lattice-centering rules.

## 2.2 Install in a Mantid environment

Mantid is installed with conda, not pip. Install `ewald` in the same
environment:

```bash
git clone https://github.com/jollivierill/ill-in5-xtal-orientation.git
cd ill-in5-xtal-orientation
conda activate mantid_env          # an environment with Mantid
pip install -e .
```

The `-e` ("editable") option makes Python use the files of the cloned folder
directly: after a `git pull`, the new version is used without reinstalling.

To create a new environment with Mantid first:

```bash
conda create -n ewald -c mantid -c conda-forge python=3.12 mantid matplotlib scipy
conda activate ewald
```

## 2.3 Use without installing

You can also add the `src` folder of the clone to Python's search path, for
example at the top of a Mantid Workbench script:

```python
import sys
sys.path.append("/path/to/ill-in5-xtal-orientation/src")
```

## 2.4 Mantid installed but not importable

If Mantid is installed but your Python cannot import it, set the environment
variable `EWALD_MANTID_PATH` to the folder that contains Mantid's `mantid`
package (its `site-packages`). That Mantid must be built for the same Python
version. Several folders can be given, separated by `:` (`;` on Windows).

To check what `ewald` sees:

```python
import ewald
print(ewald.mantid_available())     # True when Mantid is used
```

# 3. Quick start

```python
from ewald import Ewald

ew = Ewald(Lambda=5.0,                              # incident wavelength (Å)
           spacegroup="P 1 2/m 1",                  # monoclinic
           latticeparameters=(6.146, 6.803, 9.096), # a, b, c (Å)
           latticeangles=(90.0, 99.85, 90.0),       # alpha, beta, gamma (deg)
           scattplane=([0, 1, 0], [1, 0, -1]))      # U, V
```

This prints the list of reachable Bragg reflections (section 6) and creates the
interactive figure. How the window appears depends on where you run it:

| Where | What to do |
|---|---|
| Mantid Workbench | Run the script from the editor. The figure opens as a plot window. If it is only listed in the *Plots* pane, click its eye icon to show it (section 3.1). |
| Jupyter | Start the notebook with `%matplotlib widget` (needs the `ipympl` package). With the default inline backend the figure is a still picture and the sliders do nothing. |
| Plain Python script | Add `show=True` to the call, or call `ew.show()` (or `matplotlib.pyplot.show()`) at the end. |

Keeping the result in a variable (`ew = Ewald(...)`) is not required for the
figure to work, but gives access to the values afterwards (section 8).

Two ready-to-run examples, both with the monoclinic crystal above, are in
the `tests/` folder of the repository:

| Script | For |
|---|---|
| `tests/test_ewald_simple.py` | a plain Python script: ends with `plt.show()` to open the window |
| `tests/test_ewald_inside_mtd.py` | the Mantid Workbench editor; also sets the $\psi$ slider to $-180°$ … $180°$ (`rotationAngleMin`, `rotationAngleMax`) |

Copy one and change the crystal, wavelength and scattering plane.

## 3.1 In Mantid Workbench

The screenshots below show a session in Mantid Workbench, with the
monoclinic example. They were taken with the first version of the tool: the
script in the editor uses the old import lines (section 10) and the printed
list has a different layout, but the steps are the same.

Run the script from the editor (green arrow). The list of Bragg reflections
is printed in the *Messages* pane. The figure is listed in the *Plots* pane:
if its window does not open, click the eye icon of the figure.

![Mantid Workbench after running the script: the figure in the *Plots* pane (red arrow: eye icon that shows it), the script in the *Editor*, the list of Bragg reflections in *Messages*.](<../tests/Figures/Screenshot 2025-12-25 at 16.55.15.png>)

The figure opens in its own window, with the matplotlib toolbar (zoom, pan,
save, ...) at the top:

![The figure window at start ($\psi = 0$, $\Omega = 0$), next to the *Messages* pane.](<../tests/Figures/Screenshot 2025-12-25 at 14.00.59.png>)

Moving $\psi$ onto a Bragg observed on the instrument and typing its measured
$\Omega$ in *Set $\Omega$* gives $\Omega_0$ (section 5.4):

![The $(0, 2, 0)$ Bragg on the elastic circle at $\psi = 137.52°$; the measured $\Omega = 85.7°$ gives $\Omega_0 = 223.22°$.](<../tests/Figures/Screenshot 2025-12-25 at 13.53.32.png>)

# 4. Describing the crystal

## 4.1 Wavelength

`Lambda` is the incident wavelength in ångström. It sets the incident energy
$E_i = 81.804/\lambda^2$ meV and the incident wave vector
$k_i = 2\pi/\lambda$ Å$^{-1}$.

## 4.2 Unit cell

- `latticeparameters`: $(a, b, c)$ in Å.
- `latticeangles`: $(\alpha, \beta, \gamma)$, all three either in degrees or in
  radians. The unit is guessed: values all below $\pi$ are taken as radians,
  values all above as degrees. A mix is refused. Pass
  `angle_units="deg"` or `angle_units="rad"` to state it explicitly.

Defaults: $a=b=c=2\pi$ Å and right angles.

## 4.3 Space group

`spacegroup` sets which reflections are allowed. It accepts:

- a Hermann–Mauguin symbol as Mantid writes it: `"F d -3 m"`, `"P 1 2/m 1"`,
  `"P 63/m m c"`. Spaces may be left out (`"Fd-3m"`) and the case is not
  significant;
- a space-group number from 1 to 230 (`227`). The first setting Mantid lists
  for that number is used; give the full symbol for another setting
  (for example `"F d -3 m :2"` for origin choice 2);
- `None` (default): `"P 1"`, every reflection allowed.

An unknown symbol stops with an error that lists the closest symbols Mantid
knows. `ewald.list_space_groups()` prints all of them.

## 4.4 Scattering plane

`scattplane=(U, V)` gives two reciprocal-lattice vectors, in Miller indices,
that lie in the horizontal scattering plane. They must be integer and not
parallel. Every Bragg $(h, k, l)$ of that plane is drawn.

In the figure, $\mathbf{U}$ points to the right (horizontal axis) and
$\mathbf{V}$ is on the upper side. Both are drawn as grey arrows from the
origin.

# 5. Using the interactive figure

## 5.1 What the figure shows

![Figure at start ($\psi = 0$, $\hbar\omega = 0$). Monoclinic example of section 3: $\mathbf{U} = (0,1,0)$ to the right, $\mathbf{V} = (1,0,-1)$ upwards.](figures/ewald_start.png)

- **Bragg reflections**: blue dots, labelled $(h, k, l)$. Only the reflections
  allowed by the space group are drawn. The view spans $\pm 2.5\,k_i$ around
  the origin $(0, 0, 0)$.
- **Zone boundaries** (thin grey lines): the Voronoi cells of the Bragg
  points of the plane, i.e. the two-dimensional Brillouin zones of the plane.
  They are not always the section of the three-dimensional Brillouin zone by
  this plane. Set `plotRS=False` to hide them.
- **Elastic Ewald circle** (dark grey arc): the points reached with no energy
  transfer. It passes through the origin. The arc covers the scattering angles
  of the detectors, $-12°$ to $140°$ by default.
- **$\mathbf{k}_i$** (green arrow): the incident wave vector, ending at the
  origin.
- **$\mathbf{k}_f$** (red arrow): a scattered wave vector, drawn at a fixed
  scattering angle of $110°$ as a guide.
- **Reachable region** (light green): the points the detectors can reach for
  energy transfers in the range of the $\hbar\omega$ slider. Its outer edge
  is the largest energy gain of the neutron, its inner edge the largest
  energy loss.
- **$\Omega$** (top right): the goniometer angle that corresponds to the
  current position (section 5.3).

## 5.2 Controls

| Control | Effect |
|---|---|
| $\psi$ slider | Rotates the instrument over the reciprocal plane (degrees). At $\psi = 0$, $\mathbf{k}_i$ is parallel to $\mathbf{U}$. |
| $\hbar\omega$ slider | Energy transfer (meV), positive for neutron energy loss. Draws the $k_f$ circle (dark red) when it differs from the elastic one. |
| Set $\Omega$ | Type the goniometer angle read on the instrument and press Enter: $\Omega_0$ is computed (section 5.3). |

The sense of rotation depends on `instrument`: increasing $\psi$ turns
$\mathbf{k}_i$ clockwise in the figure for `"IN5"` (default) and
anticlockwise for `"PANTHER"`.

The matplotlib toolbar (zoom, pan, save) works as usual. With the Qt backend
used by Mantid Workbench, moving a slider only redraws the moving parts and
stays smooth. In Jupyter, the whole figure is redrawn at each move, which is
slower.

## 5.3 Angles: $\psi$, $\Omega$ and $\Omega_0$

- $\psi$ is the rotation of the crystal in the figure's convention: the angle
  between $\mathbf{k}_i$ and $\mathbf{U}$.
- $\Omega$ is the goniometer angle read on the instrument.
- $\Omega_0$ is the goniometer angle at which $\psi = 0$.

They are related by
$$\Omega = \Omega_0 - \psi \qquad\Longleftrightarrow\qquad \Omega_0 = \Omega + \psi .$$

At the start $\Omega_0 = 0$ (or the value given with `Om0`), so the $\Omega$
shown is $-\psi$. Typing a value in *Set $\Omega$* sets $\Omega$ for the
current $\psi$, which fixes $\Omega_0$. Moving $\psi$ afterwards updates
$\Omega$ with the new $\Omega_0$.

Check this convention against the one of the software you use to build
$S(\mathbf{Q}, \omega)$ (for example Horace): conventions differ on the
direction of $\mathbf{k}_i$ at zero angle.

## 5.4 Orienting a crystal, step by step

1. Run `Ewald(...)` with your crystal, wavelength and scattering plane.
2. Choose a strong, low-angle Bragg from the printed list (section 6), for
   example $(0, 2, 0)$ at $2\theta = 94.61°$.
3. On the instrument, find that Bragg: rotate the sample until the peak
   appears on the detectors at that scattering angle. Note the goniometer
   angle $\Omega$.
4. In the figure, move $\psi$ until the same Bragg lies on the elastic
   circle, on the detector side.
5. Type the measured $\Omega$ in *Set $\Omega$* and press Enter. The figure
   shows $\Omega_0$.

![The $(0, 2, 0)$ Bragg is on the elastic circle at $\psi = 137.3°$. A measured $\Omega = 85.7°$ gives $\Omega_0 = 85.7° + 137.3° = 223.0°$. These values are an illustration, not a measurement.](figures/ewald_bragg_020.png)

6. Check with other Braggs: move $\psi$ onto another reflection. The
   $\Omega$ shown is where it should appear on the goniometer. If it is found
   at a slightly different angle, enter that value to refine $\Omega_0$.
7. Use $\Omega_0$ as the reference angle when you build the
   $S(\mathbf{Q}, \omega)$ data set, and the observed Braggs as candidates for
   a later refinement of the goniometer offsets.

A Bragg must be on the elastic circle to be seen at zero energy transfer, and
inside the detector arc to be seen at all. With the $\hbar\omega$ slider you
can see which part of reciprocal space an inelastic measurement covers:

![The same position with $\hbar\omega = 1.5$ meV: the $k_f$ circle (dark red) is smaller than the elastic one.](figures/ewald_energy_transfer.png)

# 6. The list of Bragg reflections

`Ewald` prints, at start, the Bragg reflections of the scattering plane that
can be reached at this wavelength ($|\mathbf{Q}| \le 2k_i$), sorted by
scattering angle. The list does not take the detector range into account: a
reflection at $160°$ is listed even if the detectors stop at $140°$.

You can get the same list without the figure:

```python
from ewald import reciprocalBraggs

rows = reciprocalBraggs(Lambda=5.0, spacegroup="P 1 2/m 1",
                        latticeparameters=(6.146, 6.803, 9.096),
                        latticeangles=(90.0, 99.85, 90.0),
                        scattplane=([0, 1, 0], [1, 0, -1])
                        ).twoTheta(positiveOnly=False)
```

which prints:

```
(h, k, l)     	2theta (deg)
(0, -1, 0)    	       43.12
(0, 1, 0)     	       43.12
(-1, 0, 1)    	       54.39
(1, 0, -1)    	       54.39
(-1, -1, 1)   	       71.81
...
(2, 1, -2)    	      160.22
```

`twoTheta` also returns the list as `(label, two_theta)` pairs.

**Only positive indices or all?** By default (`positiveOnly=True`), only
reflections with $h, k, l \ge 0$ are listed, to avoid long lists of
equivalent reflections. This can hide reflections: in the example above, the
plane contains $(1, 0, -1)$ but no reflection with all indices $\ge 0$ along
that direction, so the default list only shows $(0, 1, 0)$ and $(0, 2, 0)$.
Use `positiveOnly=False` when the scattering-plane vectors have negative
indices, or when in doubt.

Options of `twoTheta`:

| option | default | meaning |
|---|---|---|
| `positiveOnly` | `True` | list only reflections with $h, k, l \ge 0$ |
| `printout` | `True` | print the table |
| `csv_file` | `None` | also save the table as CSV, e.g. `"hkl_2theta.csv"` |

The reciprocal plane can also be drawn alone with `.plot()`:

```python
from ewald import ReciprocalBraggs
rb = ReciprocalBraggs(Lambda=6.5, spacegroup="P -3 m 1",
                      latticeparameters=(7.249, 7.249, 6.793),
                      latticeangles=(90, 90, 120),
                      scattplane=([1, 0, 0], [0, 1, 0]))
rb.plot()
```

![Reciprocal plane $(h, k, 0)$ of a trigonal crystal, with its hexagonal zones.](figures/reciprocal_plane_hexagonal.png)

# 7. Space groups and extinctions

With Mantid, a reflection is drawn when the space group allows it, as given by
Mantid's `SpaceGroup.isAllowedReflection`. These are the general reflection
conditions of the group (lattice centering, glide planes, screw axes). They do
not depend on the atoms in the cell: a reflection that is allowed but very
weak is still drawn.

Without Mantid, only the lattice-centering conditions are applied:

| Centering | Allowed reflections |
|---|---|
| P | all |
| A | $k + l$ even |
| B | $h + l$ even |
| C | $h + k$ even |
| I | $h + k + l$ even |
| F | $h, k, l$ all even or all odd |
| R (hexagonal axes) | $-h + k + l$ multiple of 3 |

A warning then says that glide and screw extinctions are ignored. Space
groups can then only be given by symbol, not by number.

`use_mantid` chooses the behaviour: `None` (default) uses Mantid if it is
available, `True` stops with an error if it is not, `False` never uses it.

# 8. Reference

## 8.1 `Ewald` parameters

| parameter | default | meaning |
|---|---|---|
| `Lambda` | 4.8 | incident wavelength (Å) |
| `spacegroup` | `None` | space group (section 4.3) |
| `latticeparameters` | $(2\pi, 2\pi, 2\pi)$ | $a, b, c$ (Å) |
| `latticeangles` | right angles | $\alpha, \beta, \gamma$, degrees or radians |
| `scattplane` | `((1,0,0), (0,1,0))` | scattering-plane vectors $\mathbf{U}, \mathbf{V}$ |
| `instrument` | `"IN5"` | `"IN5"` or `"PANTHER"` (sense of rotation) |
| `angle` | 0 | initial $\psi$ (deg) |
| `hw` | 0 | initial energy transfer (meV) |
| `Om0` | 0 | initial $\Omega_0$ (deg) |
| `scatAngleMin`, `scatAngleMax` | $-12$, 140 | scattering angles covered by the detectors (deg) |
| `rotationAngleMin`, `rotationAngleMax` | 0, 360 | range of the $\psi$ slider (deg) |
| `hwRange` | $(-0.5, 0.8)$ | range of the $\hbar\omega$ slider, as fractions of $E_i$ |
| `plotRS` | `True` | draw the zone boundaries |
| `positiveOnly` | `True` | printed list: only $h, k, l \ge 0$ (section 6) |
| `printTable` | `True` | print the list of Braggs at start |
| `angle_units` | `None` | `"deg"`, `"rad"` or `None` (guess) for `latticeangles` |
| `use_mantid` | `None` | use Mantid: if available / required / never |
| `blit` | `None` | fast redraws: when the backend supports them / always / never |
| `show` | `False` | open the window at the end (plain scripts) |

Starting values outside the slider ranges are brought back inside the range,
with a warning.

## 8.2 Values available after the run

With `ew = Ewald(...)`:

| attribute | content |
|---|---|
| `ew.Omega`, `ew.Om0` | current $\Omega$ and $\Omega_0$ (deg) |
| `ew.angle`, `ew.hw` | current $\psi$ (deg) and $\hbar\omega$ (meV) |
| `ew.Ei`, `ew.ki`, `ew.kf` | incident energy (meV), wave vectors (Å$^{-1}$) |
| `ew.reciprocal` | the `ReciprocalBraggs` object of the plane |
| `ew.fig`, `ew.ax` | the matplotlib figure and its main axes |
| `ew.angle_slider`, `ew.hw_slider`, `ew.Omega_textBox` | the widgets |

`ew.angle_slider.set_val(30)` moves the figure from a script;
`ew.submit("85.7")` does what typing in *Set $\Omega$* does.

`ReciprocalBraggs` keeps the reflections of the plane in `hkl_idx` (Miller
indices), `hkl` (coordinates in the figure, Å$^{-1}$) and `hkl_labels`, and
the crystal in `lattice` (with the Busing–Levy matrix `lattice.B`), `plane`
and `space_group`.

## 8.3 Conventions and formulas

- Neutron energy and wave vector: $E = 2.0721\,k^2$ (meV, Å$^{-1}$).
- $k_f = \sqrt{k_i^2 - \hbar\omega / 2.0721}$, so positive $\hbar\omega$ is a
  neutron energy loss.
- $|\mathbf{Q}| = 2\pi / d$; Bragg's law $|\mathbf{Q}| = 2 k_i \sin\theta$.
- $\mathbf{Q} = B\,(h, k, l)$ with the Busing–Levy matrix $B$ (including
  the $2\pi$ factor).

# 9. Troubleshooting

**"Unknown space group 'P 2/m'. Close matches: ..."** Mantid needs the full
symbol, here `"P 1 2/m 1"`. Use one of the suggestions, the number, or
`ewald.list_space_groups()`.

**"Scattering-plane vectors U=... and V=... are collinear"** /
**"... must be integer Miller indices"**: give two non-parallel integer
vectors.

**"Lattice angles ... mix degrees and radians"**: give the three angles in the
same unit, or pass `angle_units`.

**Warning "Mantid is not available: only the lattice-centering conditions
..."**: Mantid could not be imported (section 2.4). Reflections forbidden by
glide planes or screw axes are then drawn.

**The figure does not appear** (plain script): add `show=True`. In Workbench,
click the eye icon of the figure in the *Plots* pane.

**The sliders do nothing** (Jupyter): use `%matplotlib widget`, not the
inline backend.

**A value typed in *Set $\Omega$* is refused**: it is not a number. The
previous value is kept and a warning is printed. A decimal comma is accepted.

# 10. Coming from the old scripts

Scripts written for the first version used

```python
import sys
sys.path.append("/some/path/...")
from Ewald import *
```

Replace these lines with

```python
from ewald import Ewald, reciprocalBraggs
```

The calls `Ewald(...)` and `reciprocalBraggs(...).twoTheta(...)` take the
same arguments as before. The old modules `src.libs.ewald` and
`src.libs.reciprocal_space` still work and lead to the new package. The code
of the first version is kept in the `legacy/` folder of the repository.

---

<sub>This version was written with the help of Claude Opus 5.5 (Anthropic), an AI assistant.</sub>
