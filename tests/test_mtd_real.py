# import mantid algorithms, numpy and matplotlib
import numpy as np
import sys
print(sys.platform)

if sys.platform == 'darwin':
    sys.path.append("/Users/ollivier/Gits/mantid-scripts/in5/Utils/SingleCrystals/")
else:
    sys.path.append("/home/ollivier/serhome/utils/programmes/SingleCrystalStuffs/")

from  Ewald import *




# # basic tests case 
# # -----------------
# Lambda0 = 5.0
# spaceGroup = 'P -1'
# a,b,c = (2.0 * np.pi, ) * 3
# alpha,beta,gamma = (np.pi/2.0,) * 3
# # U,V = np.array([1, 0, 0]), np.array([0, 1, 0])
# U,V = np.array([1, 1, 0]), np.array([0, 0, 1])
# # U,V = np.array([1, 1, -2]), np.array([-1, 1, 0])

 
# # Living case: 4-05-916 (252)
# # ----------------------------
spaceGroup = 'P 1 2/m 1' # monoclinic No. 11
Lambda0 = 5.0
a,b,c = 6.146,6.803,9.096
alpha,beta,gamma = 90., 99.85, 90.
U,V = np.array([0,1,0]), np.array([1, 0, -1])
 


# Create the dynamic figure 
Ewald(Lambda=Lambda0, 
          spacegroup = spaceGroup, 
          latticeparameters = (a,b,c),
          latticeangles = (alpha,beta,gamma),
          scattplane = (U,V),
          plotRS=True,
          # positiveOnly=False
          )


## hkl and 2 theta only
# -----------------------------------------
print("-------------------------------------------------------\n")
reciprocalBraggs(Lambda = Lambda0,
                 spacegroup = spaceGroup, 
                 latticeparameters = (a,b,c),
                 latticeangles = (alpha,beta,gamma),
                 scattplane = (U,V)
                 ).twoTheta(positiveOnly=False)
