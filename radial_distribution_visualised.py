"""
we visualise the result of the cdft with neutron scattering data and the theoretical lennnard johns 
data from;
Graaf and Mozer in Structure Study of Liquid Neon by Neutron
Diffraction, J. Chem. Phys. 55, 4967 (1971).
"""
import numpy as np 
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import scienceplots

plt.style.use('science') # more scientific style for matplotlib
plt.rcParams['text.usetex'] = False # this avoids an annoying latex installation

def main():
    #load expeimentla data 
    x,y = np.loadtxt("neon_experimental_data.txt",unpack=True)
    #load cDFT data 
    r,e = np.loadtxt("density_output.txt",unpack=True)
    plt.figure()
    plt.scatter(x,y)
    plt.plot(r,e)
    plt.xlabel("radius")
    plt.ylabel(r"$G_r$")
    plt.legend()
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()