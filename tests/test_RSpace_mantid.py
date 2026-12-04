# import mantid algorithms, numpy and matplotlib
from mantid.simpleapi import *
import matplotlib.pyplot as plt
import numpy as np

import sys
sys.path.append("/home/ollivier/serhome/utils/programmes/SingleCrystalStuffs/Ewald/")

from matplotlib.pyplot import subplots

import src.libs.reciprocal_space as rs
from importlib import reload


Lambda = 6.0
Ei = 81.8049/Lambda**2
ki = 2 * np.pi / Lambda
# Lattice parameters

# Cubic
# # a,b,c = (2. * np.pi,) * 3 # lattice parameter in A
a,b,c = ( 3. * np.pi,) * 3 # lattice parameter in A
alpha, beta, gamma= (np.pi / 2.0,) * 3 # Caution: values in radian 

# # Monoclinic case true example
# a,b,c = 16.91, 11.65, 5.25
# alpha, beta, gamma = np.deg2rad(90.),  np.deg2rad(107.1),  np.deg2rad(90.) 



# # Projection axes (U matrix) : cubic plane perp. to (111)
# U,V = np.array([1,1,-2]), np.array([-1, 1, 0])
# W = np.cross(U,V)

# Projection axes (U matrix) : cubic or tetragonal diagonal plane (hhl)
U,V = np.array([1,0,0]), np.array([0,0, 1])
W = np.cross(U,V)





_ = [print(f"{x:.2f} A") for x in (a,b,c)]
_ = [print(f"{np.rad2deg(x):.2f} deg") for x in (alpha,beta,gamma)]


reload(rs)

# spaceGroup = "F d -3 m" # Cubic (227)
# spaceGroup = "P m -3 n" # Cubic (225)
spaceGroup = "P 1"      # triclinic P1 the only available in `mantid` (default)


aa = rs.reciprocalBraggs(Lambda = Lambda,
                        spacegroup = spaceGroup, 
                        latticeparameters = (a,b,c),
                        latticeangles = (alpha,beta,gamma),
                        scattplane = (U,V),plotRS=True)

aa.plot()

