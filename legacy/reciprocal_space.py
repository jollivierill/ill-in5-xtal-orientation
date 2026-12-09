"""
Docstring for libs.reciprocal_space

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Call and plot the reciprocal space with given lattice parameters.
Shuold be called by and before `Ewald`.


"""

import numpy as np
# import sys
from numpy.linalg import norm
from scipy.spatial import Voronoi, voronoi_plot_2d
import operator
# import matplotlib
from matplotlib.pyplot import subplots
# from matplotlib.patches import Circle
from mantid.geometry import CrystalStructure, ReflectionGenerator, SpaceGroupFactory
# import pandas as pd

class reciprocalBraggs:
    def __init__(self, Lambda = None,
                 spacegroup = None, 
                 latticeparameters = None,
                 latticeangles = None,
                 scattplane = None,
                 plotRS=True):
        
        # incident wavelength
        self.Lambda = 2.0 * np.pi if Lambda is None else Lambda
        self.ki =  2. * np.pi / self.Lambda
        
        # Lattice parameters
        self.latticeparameters = (2.0*np.pi,) * 3 if latticeparameters is None else latticeparameters
        self.latticeangles = (np.pi/2.0,) * 3 if latticeangles is None else latticeangles

        # check if rad or degree
        if  latticeangles[0] > np.pi: self.latticeangles = [np.deg2rad(x) for x in latticeangles]

        U,V = (np.array([1,0,0]), np.array([0,1,0])) if scattplane is None else [np.array(x) for x in scattplane]
        W = np.cross(U,V)
        self.UVW = U,V,W       

        # space group for forbiden Braggs
        self.spacegroup = "P 1" if spacegroup is None else spacegroup

        # Plot reciprocal space?
        self.plotRS = plotRS

        # Crystal calculations
        Unorm = U / norm(U)
        Vnorm = V / norm(V)
        Wnorm = np.cross(Unorm, Vnorm)

        # display(Unorm, Vnorm,Wnorm)
        Umat = np.concat((Unorm, Vnorm, Wnorm), axis=0).reshape(3,3)

        # Reciprocal parameters
        a,b,c = self.latticeparameters
        alpha,beta,gamma = self.latticeangles
        self.Vol =np.sqrt(a**2 * b**2 * c**2 * (1. + 2.*np.cos(alpha) * np.cos(beta) * np.cos(gamma) - \
                          np.cos(alpha)**2 - np.cos(beta)**2 - np.cos(gamma)**2))
        

        # Reciprocal parameters
        astar = 2.0 * np.pi * b * c * np.sin(alpha) / self.Vol 
        bstar = 2.0 * np.pi * a * c * np.sin(beta)  / self.Vol 
        cstar = 2.0 * np.pi * a * b * np.sin(gamma) / self.Vol 
        self.abc_star = astar, bstar, cstar

        # reciprocal angles
        alpha_star = np.arccos((np.cos(beta) * np.cos(gamma) - np.cos(alpha)) / (np.sin(beta) * np.sin(gamma)))
        beta_star  = np.arccos((np.cos(alpha) * np.cos(gamma) - np.cos(beta)) / (np.sin(alpha) * np.sin(gamma)))
        gamma_star = np.arccos((np.cos(alpha) * np.cos(beta) - np.cos(gamma)) / (np.sin(alpha) * np.sin(beta)))

        # B matrix (Busing-Levy)
        B = np.array([[astar, bstar * np.cos(gamma_star),  cstar * np.cos(beta_star)], 
                      [0,    bstar * np.sin(gamma_star), -cstar * np.cos(alpha) * np.sin(beta_star)],
                      [0, 0, 2 * np.pi / c]])
        
        # reciprocal axes 
        Ure = np.dot(Umat, np.dot(B,U))
        Vre = np.dot(Umat, np.dot(B,V))
        Wre = np.cross(Ure,Vre)
        
        # reciprocal axes in the 2D scattering plane
        self.UrePlan, self.VrePlan  = Ure[:2], Vre[:2]

        # angle between axes in the scattering plane
        self.AngRePlan = np.arccos(np.dot(Ure,Vre) / (norm(Ure) * norm(Vre)))

        # Point in RS and labels
        hkl, hkl_idx, hkl_labels  = _hklWithlabels(self.spacegroup, Umat, B, Wre, self.ki, self.abc_star)

        self.B = B
        self.hkl = hkl
        self.hkl_idx = hkl_idx
        self.hkl_labels = hkl_labels


    def plot(self, ax=None):
        """ Plot the reciprocal space starting a figure before if necessary. """

        if ax is None: _,ax = subplots(figsize=(7,7), clip_on=True)
        
        # Compute the Brillouin zone by the in-plane Voronoi 
        # Warning : does not work in all cases (in that case:  `plotRS` to False)
        # WARNING 2: Voronoi plot the Braggs thus is used even if no Voronoi cells shown

        vor = Voronoi(np.array(self.hkl)[:,:2], furthest_site=False)
        # LineWidth = 0.5 if self.plotRS else 0
        _ = voronoi_plot_2d(vor, 
                            show_points=True, 
                            ax = ax, 
                            show_vertices=False, 
                            line_width= 0.5 if self.plotRS else 0, 
                            line_alpha=0.3)
        
        # plot scattering plane axes 
        ax.axhline(0, color='gray', zorder=0, alpha=0.25, linewidth=0.5)
        ax.axline((0, 0), slope=np.tan(self.AngRePlan), alpha=0.25, color='gray', zorder=0, linewidth=0.5)
        ax.arrow(0,0, *self.UrePlan, head_width=0.05, color="gray", length_includes_head=True, alpha=0.5)
        ax.arrow(0,0, *self.VrePlan, head_width=0.05, color="gray", length_includes_head=True, alpha=0.5)

        # Bragg labels
        for p,t in zip(self.hkl, self.hkl_labels):  

	    # ????
	    
            ax.text(*p[:2], t, fontsize=6, color='steelblue', 
                    verticalalignment='bottom', 
                    horizontalalignment='center', clip_on=True)

            # Changes: to keep positions 2 numbers with 3 digit values
            ax.text(*p[:2], t, fontsize=6, color='steelblue', 
                    verticalalignment='bottom', 
                    horizontalalignment='center', clip_on=True)


        ax.axis('square')
        ax.set_aspect('equal', adjustable='box')

        Coef = 2.5
        ax.set_xlim(-Coef * self.ki, Coef * self.ki)
        ax.set_ylim(-Coef * self.ki, Coef * self.ki)

        ax.axis('off')

    def twoTheta(self, positiveOnly=True):
              

        # print(len(self.hkl), len(self.hkl_labels))

        # If the in-plane hkls are positif 
        if positiveOnly:
            hkls  = [([h,k,l], lab) for (h,k,l),lab in zip(self.hkl_idx, self.hkl_labels) if ((h >= 0) & (k >= 0) & (l >= 0))]
            # _=[print(h,k,l, lab) for (h,k,l),lab in zip(self.hkl_idx, self.hkl_labels)] # if (h >= 0) & (k >= 0)]
            HKLs, labels = zip(*hkls)
        else:
            HKLs   = self.hkl_idx
            labels = self.hkl_labels 

        Phi = _computePhi(HKLs, labels, self.B, self.Lambda)

        aaa,bbb  = '(h, k, l)', r'2$\theta$'
        print(f"{aaa:<8} \t {bbb:8>}")
        _ = [print(f"{y:<8} \t {x:<8.2f}") for x,y in Phi]

        # dct = {}
        # phi,hkl = zip(*Phi)
        # dct['(h k l)']    = [f"{x.replace(',', ' ')}" for x in hkl]
        # dct[r'$2\theta$'] = [f"{x:.2f}" for x in phi]
        # df = pd.DataFrame(dct)
        # df.to_csv(f"hkl_2theta_{self.Lambda:.2f}A".replace('.','p') + ".csv", index=False)



def _computePhi(hkl, hkl_labels, B, Lambda):

    Q = [norm(np.dot(B, x)) for x in hkl]
    phi = [(np.rad2deg(2.0 * np.asin(q*Lambda/(4.0 * np.pi))), lab) for q,lab in zip(Q,hkl_labels) if (np.abs(q*Lambda/(4.0*np.pi)) <= 1.0)]
    phi = [(x,y) for x,y in phi if x > np.finfo(np.float32).eps]
    phi.sort(key=operator.itemgetter(0))

    return phi



def _hklWithlabels(spaceGroup, Umat, B, Wre, ki, abc_star):

    EPS = np.finfo(np.float32).eps

    # Points in the reciprocal space
    dum = 2.5 * ki / np.min([*abc_star])
    N = int(np.ceil(dum))
    N = np.max([21, N])


    # hkl = [[h,k,l] for h in range(-N,N+1) for k in range(-N,N+1) for l in range(-N,N+1)]
    # this above unusefull now, see below

    # Here select the true hkl according to the space group reflection conditions
    # WARNING: Here `latticeParameters`is not used effectively
    latticeParameters = f"{2.0 * np.pi} " * 3

    try:
        xtal = CrystalStructure(latticeParameters, spaceGroup, "Mn 0 0 0 0 0")
    except ValueError as e:
        print("ERROR: `space group`", e, '\n')
        print("Space group should be one of the following or `None`:\n")
        for Num in range(230):
            print(f"Space group no. {Num+1}: {SpaceGroupFactory.subscribedSpaceGroupSymbols(Num+1)}")
        raise

    # Get allowed reflections corresponding to the space group (low limit decides the accessible Braggs)
    # If number of Braggs large ==> slow rotation (0.5 is fine fo most cases)
    minBraggCut = min(abc_star)
    hkl = ReflectionGenerator(xtal).getHKLs(minBraggCut, 100.0) 

    hkl.insert(0, [0,0,0])
    # WARNING: h,k,l should be `int` for  `voronoi`
    hkl = [[int(h), int(k), int(l)] for h,k,l in hkl]

    # Select the points in the scattering plane
    # ToDo: group both hkl and labels in the same [...]
    pts = [np.dot(Umat,np.dot(B,x)) for x in hkl]
    hkl_labels =  [f"{tuple(x)}" for x,y in zip(hkl,pts) if np.abs(np.dot(y,Wre)) < EPS]
    hkl = [x for x,y in zip(hkl,pts) if np.abs(np.dot(y,Wre)) < EPS]

    # This ok for the position 
    # pts = [x[:2] for x in pts if np.abs(np.dot(x,Wre)) < np.finfo(np.float32).eps]
    # Pb with twoTheta, I need all indices -> to be said to `voronoi`who takes only 2 in the plane
    pts = [x for x in pts if np.abs(np.dot(x,Wre)) < EPS]

    # To ensure the computed zeros are really 0.0
    pts = np.where(np.abs(pts) < EPS, 0, pts)

    return pts, hkl, hkl_labels


