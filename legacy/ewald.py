"""Ewald construction before the ``ewald`` package, kept for reference: use ``import ewald``.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
import numpy as np

from matplotlib.pyplot import subplots
from matplotlib.widgets import Button, Slider, TextBox
# from .reciprocal_space import reciprocalBraggs

# ToDo: See how to do though the `init`
import sys
sys.path.append("/nethome/tofhr/ollivier/Gits/mantid-scripts/IN5/Utils/singlecrystals/ewald/")
import src.libs.reciprocal_space as rs


class Ewald:
    def __init__(self, angle=0.0, Lambda=4.8, hw=0.0, Om0=0.0,
                 scatAngleMin = -12.0,
                 scatAngleMax = 140.0,
                 rotationAngleMin=0.0,
                 rotationAngleMax=360.0,
                 spacegroup = None, 
                 latticeparameters = None,
                 latticeangles = None,
                 scattplane = None,
                 plotRS=True,
                 positiveOnly=True,
                 instrument="IN5"):

        self.angle = angle
        self.hw = hw
        self.Om0 = Om0
        self.Omega =  Om0 - angle
        self.scatAngleMin = scatAngleMin
        self.scatAngleMax = scatAngleMax
        self.rotationAngleMin = rotationAngleMin
        self.rotationAngleMax = rotationAngleMax

        # Initila parameters (to improve)
        self.Lambda = Lambda
        self.Ei = 81.8049/Lambda**2
        self.ki = 2*np.pi/Lambda
        self.kf = 0.6947 * np.sqrt(self.Ei - self.hw)
        self.Hw_min, self.Hw_max = -0.5*self.Ei, 0.8*self.Ei
        # self.Hw_min = -2.0*self.Ei # <-- cases when up-scattering side(anti-Stokes) not treated properly
        self.kf_min  =  0.6947 * np.sqrt(self.Ei - self.Hw_max)
        self.kf_max  =  0.6947 * np.sqrt(self.Ei - self.Hw_min)

        self.instrument = instrument.upper()

        # space group
        self.spaceGroup = "P 1" if spacegroup is None else spacegroup
        
        # Lattice parameters
        self.latticeparameters = (2.0*np.pi,) * 3 if latticeparameters is None else latticeparameters
        self.latticeangles = (np.pi/2.0,) * 3 if latticeangles is None else latticeangles
        if latticeangles[0] > np.pi: self.latticeangles = [np.deg2rad(x) for x in latticeangles]
        
        # scattering plane
        self.scattPlane = (np.array([1,0,0]), np.array([0,1,0])) if scattplane is None else [np.array(x) for x in scattplane]

        self.plotRS = plotRS

        _ = rs.reciprocalBraggs(Lambda = Lambda,
                                spacegroup = self.spaceGroup, 
                                latticeparameters = self.latticeparameters,
                                latticeangles = self.latticeangles,
                                scattplane = self.scattPlane).twoTheta(positiveOnly=positiveOnly)

        self.run()



    def run(self):

        self.fig, self.ax = subplots(figsize=(11., 8.5), 
                                     layout='constrained', 
                                     clip_on=True)

        # adjust the main plot to make room for the sliders
        self.fig.subplots_adjust(bottom=0.25)

        # Draw the braggs of the reciprocal space
        #  ax, Lambda, spaceGroup, lattParams, lattAngles, scattPlane, plotRS
        _braggs(self.ax, self.Lambda, self.spaceGroup, self.latticeparameters, 
                self.latticeangles, self.scattPlane, self.plotRS) 
    

        # Draw Ewald, sectors and 
        self.ewald_circle(self.ax, angle=self.angle, hw=self.hw)

        # Omega value
        self.txt = self.ax.text(0.8,0.95, fr"$\Omega$ = {self.Omega}$^\circ$", transform=self.ax.transAxes, fontsize=18)

        # Cosmetics
        self.ax.axis('off')

        # add Slider for rotation
        # ax_angle = self.fig.add_axes([0.15, 0.1, 0.65, 0.03])
        ax_angle = self.fig.add_axes([0.15, 0.1, 0.45, 0.03])
        self.angle_slider = Slider(
                                   ax=ax_angle,
                                   label=r'$\psi$',
                                   valmin=self.rotationAngleMin,
                                   valmax=self.rotationAngleMax,
                                   valstep=0.001,
                                   valfmt="%.2f",
                                   valinit=self.angle,)
    
        # add Slider for energy
        # ax_hw = self.fig.add_axes([0.15, 0.15, 0.65, 0.03])
        ax_hw = self.fig.add_axes([0.15, 0.15, 0.45, 0.03])
        self.hw_slider = Slider(
                                ax=ax_hw,
                                label=r'$\hbar \omega$',
                                valmin=self.Hw_min,
                                valmax=self.Hw_max,
                                valstep=0.01,
                                valfmt="%.2f",
                                valinit=self.hw,)

        ax_Om0 = self.fig.add_axes([0.15,0.05,0.1,0.03])
        # self.Om0_textBox = TextBox(ax_Om0, f"$\Omega_o$", textalignment="center")
        # self.Om0_textBox.set_val(self.Om0)

        self.Omega_textBox = TextBox(ax_Om0, f"Set $\Omega$ ", textalignment="center")
        self.Omega_textBox.set_val(self.Omega)

        # Omega_0 value
        self.txt_Om0 = self.ax.text(0.2, 0.055, fr"$\Longrightarrow \Omega_o$ = {self.Om0:.2f}$^\circ$", 
                                    transform=self.ax.transAxes, fontsize=16)


        # register the update function with each slider
        self.angle_slider.on_changed(self.update)
        self.hw_slider.on_changed(self.update)

        # self.Om0_textBox.on_submit(self.submit) # old concept
        self.Omega_textBox.on_submit(self.submit) # New: set Om (from coder) it gives Om0 instead 




    def ewald_circle(self, ax, angle=-180., hw=0.):

        if self.instrument == 'PANTHER':
            angle = angle - 180 # trigonometric direction for `panther`
        else: # (IN5 then, other instrunents might follow)
            angle = 180.0 - angle # Reverse direction on IN5 ...
    


        # display(kf_min, kf_max)
        self.kf = 0.6947 * np.sqrt(self.Ei - hw)
        R0,Rf,Rmin, Rmax = self.ki, self.kf, self.kf_min, self.kf_max

        x0,y0 = R0 * np.cos(np.deg2rad(angle)), R0 * np.sin(np.deg2rad(angle))
        x1,y1 = _circle(R0, Ang=angle, scatAngMin=self.scatAngleMin, scatAngMax=self.scatAngleMax)

        # Ewald at hw = 0
        ax.plot(x1,y1, linewidth=1.5, color='black', alpha=0.5, label='ki_circle')

        # Ewald at Ef
        if np.abs(Rf - R0) > 0.025*self.kf:
            xf,yf = _circle(R0, Rf=Rf, Ang=angle, scatAngMin=self.scatAngleMin, scatAngMax=self.scatAngleMax)
            ax.plot(xf,yf, linewidth=1, color='darkred', alpha=0.5, label='kf_circle')


        # Detector: energy max
        xmax,ymax = _circle(R0, Rf=Rmax, Ang=angle, scatAngMin=self.scatAngleMin, scatAngMax=self.scatAngleMax)
        xmax, ymax = np.insert(xmax, 0, x0), np.insert(ymax, 0, y0)
        self.ax.fill(xmax,ymax, 'darkgreen', alpha=0.125, label='hw_max_polygone')

        # Detector: energy min 
        xmin,ymin = _circle(R0, Rf=Rmin, Ang=angle, scatAngMin=self.scatAngleMin, scatAngMax=self.scatAngleMax)
        xmin, ymin = np.insert(xmin, 0, x0), np.insert(ymin, 0, y0)
        self.ax.fill(xmin,ymin, 'white', alpha=0.9, label='hw_min_polygone')

        TT = 110.
        X,Y = Rf*np.cos(np.deg2rad(angle + TT)), Rf*np.sin(np.deg2rad(angle + TT))
        
        # ki/kf arrows & annotations 
        self.ax.arrow(x0,y0, -x0, -y0, color='darkgreen', head_width=0.1, length_includes_head=True, label='ki_arrow')
        self.ax.annotate(r"k$_i$", xytext=(x0/2,y0/2), xy=(-x0/2, -y0/2), color="darkgreen", label='ki_label')
        self.ax.arrow(x0, y0, -X, -Y, color='darkred', head_width=0.1, length_includes_head=True, label='kf_arrow')
        self.ax.annotate(r"k$_f$",  xy=(x0 - X/2, y0 -Y/2), color="darkred", label='kf_label')


    # The function to be called anytime a slider's value changes
    # The changes are "minimals" to avoid slowness  
    def update(self,val):

        # Ewald cilcles for ki and kf
        _ =  [x.remove() for x in self.ax.lines if '_circle' in x.get_label()]
    
        # ki/kf arrows annotations (labels)
        _ = [x.remove() for x in self.ax.texts if x.get_text().startswith('k')]

        # ki/kf arrows 
        _= [x.remove() for x in [x for x in self.ax.patches if x.get_label() is not None] if '_arrow' in x.get_label()]

        # energy sectors (see MA version)
        _= [x.remove() for x in [x for x in self.ax.patches if x.get_label() is not None] if '_polygone' in x.get_label()]

        # Redraw the whole stuff

        # test for panther '-'in front of

        self.ewald_circle(self.ax, angle=self.angle_slider.val, hw=self.hw_slider.val)
        # self.ewald_circle(self.ax, angle=-self.angle_slider.val, hw=self.hw_slider.val)

        # Omega angle accordingly
        self.Omega = self.Om0 - self.angle_slider.val
        self.txt.set_text(fr"$\Omega$ = {self.Omega:.2f}$^\circ$")
        # self.Omega_textBox.set_val(f"{self.Omega:.2f}") # <-- misleading if updated each rotaiton ?

        self.fig.canvas.draw_idle()

     
    def submit(self, val):
        """ Update Om_0 and Omega """

        val = float(val)
        self.Omega = val
        # get value from slider for angle value (cause does not exist elsewhere except the init value)
        self.Om0 = val + self.angle_slider.val
        self.txt.set_text(fr"$\Omega$ = {self.Omega:.2f}$^\circ$")

        # Omega_0 value
        self.txt_Om0.set_text(fr"$\Longrightarrow \Omega_o$ = {self.Om0:.2f}$^\circ$")





def _circle(R, Rf=None, Ang=0, scatAngMin=None, scatAngMax=None):
    if Rf == None: Rf = R
    # Angular range for IN5
    # ToDo: addapt to other instruments with the `inst` name in the `mantid` params
    # TT = np.linspace( -180.0 - 12.0, -40., 180 )
    scatAngMin = scatAngMin if scatAngMin is not None else -12.0
    scatAngMax = scatAngMax if scatAngMax is not None else 140.0

    TT = np.linspace( -180.0 + scatAngMin, scatAngMax - 180.0, 180 )
    
    x = R * np.cos(np.deg2rad(Ang)) + Rf * np.cos(np.deg2rad(TT + Ang))
    y = R * np.sin(np.deg2rad(Ang)) + Rf * np.sin(np.deg2rad(TT + Ang)) 
    return x,y



def _braggs(ax, Lambda, spaceGroup, lattParams, lattAngles, scattPlane, plotRS):
    """
        Braggs from the crystalographic group in the scatterimg plane
    
        Now should call `reciprocal_space` at start 

    """
    a,b,c= lattParams
    alpha,beta,gamma = lattAngles
    U,V = scattPlane
    aa = rs.reciprocalBraggs(Lambda = Lambda,
                             spacegroup = spaceGroup, 
                             latticeparameters = (a,b,c),
                             latticeangles = (alpha,beta,gamma),
                             scattplane = (U,V),plotRS=plotRS)

    aa.plot(ax=ax)


