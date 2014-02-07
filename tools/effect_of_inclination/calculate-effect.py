#!/usr/bin/python

"""Calculate the effect of self-absorption at various inclinations"""

import sys
sys.path.append("../..")
import pylab
from support.parameters import Galaxy
import pyfits
from support.mainmodel import model
from support.integrator import integrate
from numpy import arange, sum, array
pylab.rc("font", family="serif", size=9)

single = 3.46457
double = 7.08661
golden = 1.2


fig = pylab.figure(figsize=(golden*single,single))

from os import chdir
chdir("../..")


def process(filename):

    # Settings
    inclinations = [60., 65., 71., 75., 80.,82., 83., 84., 85.0, 86.0,86.5, 87.0, 87.5, 88.0, 88.5, 89.0, 89.5, 90.0]
    Tspins  = [None, 100, 150.]
    factors = [1.0, 1.0, 1.0]
    masterresults = []
    # Loop
    for i, Tspin in enumerate(Tspins):
        factor = factors[i]
        results = []
        for inclination in inclinations:

            # Set the galaxy model
            galaxy = Galaxy(filename)
            galaxy.PA_free = 0.0
            galaxy.accuracy = 2.0
            galaxy.supersampling = 2.0
            galaxy.inclination_free = 90#inclination
            galaxy.T_spin = Tspin
            galaxy.dofit = True
            
            print "\n\n-- Tspin, inclination, factor --", Tspin, inclination, factor, "\n\n"

            # Run the model
            atoms = model(galaxy)[0]

            # Append (in solar masses)
            results.append(8.41729E-58*sum(atoms.flatten()))
        masterresults.append(results)
        
        # Plot the results for this Tspin
        if Tspin is None:
            Tspin = 0
        pylab.plot(inclinations, results, label="%.0f K" % Tspin)
    
    f = open("results.dat", "w")
    f.write(repr([inclinations, factors, Tspins, masterresults]))
    f.close()
        
    [x0,x1,y0,y1] = pylab.axis()
    pylab.axis([x0,x1,0,y1])
    pylab.xlabel("Inclination")
    pylab.ylabel("Visible mass (M$_\odot$)")
    pylab.savefig("results/effect-of-inclination.png" )
    pylab.savefig("results/effect-of-inclination.pdf" )
    pylab.close('all')
    return



if __name__ == "__main__":
    
    process("galaxies/tests/inclinationtest.ini")
