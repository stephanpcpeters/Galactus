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


def calculate_factor(filename, T_spin = 150):
    """Calculate by how much we need to upscale the self-absorption to match the initial
    optically thin model"""
    
    # Get the data
    galaxy = Galaxy(filename)

    # Get the initial model
    galaxy.T_spin = None
    atoms, temperature = model(galaxy, 1.0)
    referencesum = 8.41729E-58*sum(atoms.flatten())
    del atoms, temperature

    # Run over a range of factors
    factors = [1.0, 1.05, 1.1, 1.15, 1.2]
    sums = []
    galaxy.T_spin = T_spin
    for factor in factors:
        atoms, temperature = model(galaxy, factor)
        sums.append(8.41729E-58*sum(atoms.flatten()))






    pylab.plot(factors, sums)
    pylab.axhline(referencesum)
    pylab.xlabel("factor")
    pylab.ylabel("sum")
    pylab.savefig("factor-%s.png" % T_spin)
    pylab.show()
        
    

    return



if __name__ == "__main__":
    
    #calculate_factor("galaxies/tests/inclinationtest.ini", 100.00)
    calculate_factor("galaxies/tests/inclinationtest.ini", 150.00)
