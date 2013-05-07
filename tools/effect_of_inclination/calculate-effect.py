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


def process(filename, factor=1.0):

    # Settings
    inclinations = [50, 55, 60, 65, 70, 75, 80,82, 83, 84, 85, 86,86.5, 87, 87.588, 88.5,89,89.5, 90]
    Tspins = [None, 90, 125]

    #Tspins = [None, 100]
    #inclinations = [70, 90]

    # Loop
    for Tspin in Tspins:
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
    process("galaxies/NGC3198.ini", 1.34)
