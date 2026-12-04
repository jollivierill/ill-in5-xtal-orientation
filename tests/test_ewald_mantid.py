# import mantid algorithms, numpy and matplotlib
# from mantid.simpleapi import *
# import matplotlib.pyplot as plt
import numpy as np

import sys
sys.path.append("/home/ollivier/serhome/utils/programmes/SingleCrystalStuffs/Ewald/src/")

import libs.ewald as lev
from importlib import reload
import warnings
warnings.simplefilter('ignore')
reload(lev);

# basic tests case 
# -----------------
# Lambda0 = 3.0
# spaceGroup = 'P 1'
# a,b,c = (2.0 * np.pi, ) * 3
# alpha,beta,gamma = (np.pi/2.0,) * 3
# # U,V = np.array([1, 0, 0]), np.array([0, 1, 0])
# U,V = np.array([1, 1, 0]), np.array([0, 0, 1])
# # U,V = np.array([1, 1, -2]), np.array([-1, 1, 0])
# 


# # Cubic training case
# Lambda0 = 6.0
# spaceGroup = 'F d -3 m' # cubic 227
# a,b,c = ( 3. * np.pi,) * 3 # lattice parameter in A
# alpha, beta, gamma= (np.pi / 2.0,) * 3 # Caution: values in radian 
# U,V = np.array([1, 1, 0]), np.array([0, 0, 1])
 


# # Living case: 4-01-1883 (252) 
# # ------------------------------
# Lambda0 = 6.5
# spaceGroup = 'P -3 m 1'
# a,b,c =7.249,7.249,6.793
# alpha,beta,gamma = 90., 90., 120.
# U,V = np.array([1,0,0]), np.array([0, 1, 0])
# Lambda0 = 6.5

# # Living case: 4-05-916 (252)
# # ----------------------------
spaceGroup = 'P 1 2/m 1' # monoclinic No. 11
Lambda0 = 5.0
a,b,c = 6.146,6.807,9.096
alpha,beta,gamma = 90., 99.85, 90.
U,V = np.array([0,1,0]), np.array([1, 0, -1])
 
 

# Create the dynamic figure 
lev.Ewald(Lambda=Lambda0, 
          spacegroup = spaceGroup, 
          latticeparameters = (a,b,c),
          latticeangles = (alpha,beta,gamma),
          scattplane = (U,V),
          plotRS=True,
          positiveOnly=True)


