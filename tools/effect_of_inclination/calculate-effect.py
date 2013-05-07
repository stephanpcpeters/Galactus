#!/usr/bin/python

"""Calculate the effect of self-absorption at various inclinations"""

import sys
sys.path.append("../..")
import pylab
from support.parameters import Galaxy
from support.mainmodel import model
from support.integrator import integrate
from numpy import arange, sum, array

from os import chdir
chdir("../..")


def process(filename):

    # Settings
    inclinations = [60., 65., 71., 75., 80.,82., 83., 84., 85.0, 86.0,86.5, 87.0, 87.5, 88.0, 88.5, 89.0, 89.5, 90.0]
    Tspins  = [None, 90.]
    factors = [1.0, 1.32318]

    # Loop
    for i, Tspin in enumerate(Tspins):
        factor = factors[i]
        results = []
        for inclination in inclinations:

            # Set the galaxy model
            galaxy = Galaxy(filename)
            galaxy.inclination_free = inclination
            galaxy.T_spin = Tspin
            galaxy.dofit = True
            
            print "\n\n-- Tspin, inclination, factor --", Tspin, inclination, factor, "\n\n"

            # Run the model
            atoms, smoothtemperatures = model(galaxy, factor)

            # Append (in solar masses)
            results.append(8.41729E-58*sum(atoms.flatten()))
        
        # Plot the results for this Tspin
        if Tspin is None:
            Tspin = 0
        pylab.plot(inclinations, results, label="%.0f K" % Tspin)
    
        
    [x0,x1,y0,y1] = pylab.axis()
    pylab.axis([x0,x1,0,y1])
    pylab.xlabel("Inclination")
    pylab.ylabel("Visible mass (M$_\odot$)")
    pylab.savefig("results/effect-of-inclination-%s.png" % factor)
    pylab.savefig("results/effect-of-inclination-%s.pdf" % factor)
    pylab.close('all')
    return



if __name__ == "__main__":
    
    process("galaxies/NGC3198.ini", 1.00)
