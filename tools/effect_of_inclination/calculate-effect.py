#!/usr/bin/python

"""Calculate the effect of self-absorption at various inclinations"""

import sys
sys.path.append("../..")
import pylab
from support.parameters import Galaxy
from support.mainmodel import model
from numpy import arange, sum

from os import chdir
chdir("../..")


def process(filename):

    # Settings
    inclinations = [70, 80, 83, 85, 87, 90]
    Tspins = [100]

    # Loop
    for Tspin in Tspins:
        results = []
        for inclination in inclinations:

            # Set the galaxy model
            galaxy = Galaxy(filename)
            galaxy.inclination_free = inclination
            galaxy.T_spin = Tspin
            
            # Run the model
            atoms, smoothtemperatures = model(galaxy)

            # Append
            results.append(sum(atoms.flatten()))
        
        # Plot the results for this Tspin
        pylab.plot(inclinations, results, label="%.0f K" % Tspin)
    
    pylab.show()
    return



if __name__ == "__main__":
    
    process("galaxies/NGC3198.ini")
