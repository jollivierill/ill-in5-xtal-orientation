r"""Regenerate the figures of the user manual (docs/figures/).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

    python docs/make_figures.py

Then rebuild the PDF from the docs/ folder:

    pandoc user_manual.md -o user_manual.pdf --pdf-engine=xelatex --resource-path=. \
        -V geometry:margin=2.2cm -V mainfont="Noto Serif" -V sansfont="Noto Sans" \
        -V monofont="Noto Sans Mono" -V fontsize=10pt -V colorlinks=true \
        -V header-includes='\setkeys{Gin}{width=0.8\linewidth}' --toc --toc-depth=2
"""

import pathlib

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

from ewald import Ewald, ReciprocalBraggs  # noqa: E402

OUT = pathlib.Path(__file__).resolve().parent / "figures"
OUT.mkdir(exist_ok=True)

EXAMPLE = dict(Lambda=5.0, spacegroup="P 1 2/m 1", latticeparameters=(6.146, 6.803, 9.096),
               latticeangles=(90.0, 99.85, 90.0), scattplane=([0, 1, 0], [1, 0, -1]),
               printTable=False)

# Figure at start
e = Ewald(**EXAMPLE)
e.fig.savefig(OUT / "ewald_start.png", dpi=90)

# (0, 2, 0) on the elastic circle, Omega = 85.7 deg typed in "Set Omega"
q = e.reciprocal.hkl[e.reciprocal.hkl_labels.index("(0, 2, 0)"), :2]
psi = brentq(lambda p: np.linalg.norm(q - e.geometry(p, 0.0)["centre"]) - e.ki, 130.0, 145.0)
e.angle_slider.set_val(round(psi, 1))
e.Omega_textBox.set_val("85.7")
e.Omega_textBox.cursor.set_visible(False)
e.fig.savefig(OUT / "ewald_bragg_020.png", dpi=90)

# Same position with an energy transfer
e.hw_slider.set_val(1.5)
e.fig.savefig(OUT / "ewald_energy_transfer.png", dpi=90)
plt.close("all")

# Reciprocal plane alone, trigonal crystal
rb = ReciprocalBraggs(Lambda=6.5, spacegroup="P -3 m 1", latticeparameters=(7.249, 7.249, 6.793),
                      latticeangles=(90, 90, 120), scattplane=([1, 0, 0], [0, 1, 0]))
fig, ax = plt.subplots(figsize=(6, 6))
rb.plot(ax)
fig.savefig(OUT / "reciprocal_plane_hexagonal.png", dpi=120, bbox_inches="tight")
print(f"figures written to {OUT}")
