"""Example: ``Ewald`` in a plain Python script (``plt.show()`` opens the window).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import numpy as np
from ewald import Ewald, reciprocalBraggs
import matplotlib.pyplot as plt

spaceGroup = 'P 1 2/m 1' # monoclinic
Lambda0 = 5.0
a,b,c = 6.146,6.803,9.096
alpha,beta,gamma = 90., 99.85, 90.
U,V = np.array([0,1,0]), np.array([1, 0, -1])

# Create the dynamic figure
ew = Ewald(Lambda=Lambda0,
           spacegroup = spaceGroup,
           latticeparameters = (a,b,c),
           latticeangles = (alpha,beta,gamma),
           scattplane = (U,V),
           plotRS=True,
           positiveOnly=False,
           )

plt.show()
