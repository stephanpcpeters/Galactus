#!/usr/bin/python

"""Main program for the data analysis"""

import sys
sys.path.append("../..")
from support.parameters import Galaxy
from sys import argv
from support import spline
from support.mainmodel import model
from support.spline import *
from support.output import save_opacity, save_intensities, save_atoms, \
    plot_integratedprofile, plot_moment0, plot_moment1, plot_moment2,  \
    plot_interpolated
from os import system
from support.fitting import perform_fitting, plot_error
#import support.bayesian
from numpy import float64, isnan, arange, array, zeros,abs, sum, mean
import pyfits
import pylab
import time
do_fit = True

filename = "../../galaxies/tests/inclinationtest.ini"



# Generate a high resolution cube
galaxy = Galaxy(filename)
galaxy.height = 38
galaxy.dofit = True
galaxy.supersampling = 5
galaxy.accuracy = 5
m31 = model(galaxy)[1][0].astype(float)
pyfits.writeto("m31.fits", m31, clobber=True)


supersamplings = [1,2,3,4,5]
accuracies     = [1,2,3,4,5]

results = zeros((len(supersamplings), len(accuracies)))
results2 = zeros((len(supersamplings), len(accuracies)))

# Initialize the galaxy parameters
for si,supersampling in enumerate(supersamplings):
    for ai,accuracy in enumerate(accuracies):
        
        galaxy = Galaxy(filename)
        galaxy.height = 38
        galaxy.supersampling = supersampling
        galaxy.accuracy = accuracy
        galaxy.dofit = True
        
        print ">>> %s %s <<<" % (supersampling, accuracy)
        # Run the model

        times = []

        for i in range(1):
            start = time.time()
            T = model(galaxy)[1][0].astype(float)
            finish = time.time()
            times.append(finish - start)
        results2[si,ai] = mean(times)


        #obj31 = pyfits.open("highres.fits")[0].data
        #m31 = obj31.sum(axis=0)
        assert m31.shape == T.shape
        
        error = abs(m31 - T).sum() / m31.sum() * 100.0
        print "error", error

        results[si,ai ] = error






pyfits.writeto("AA.results.fits", results, clobber=True)
pyfits.writeto("AA.times.fits", results2, clobber=True)


import pylab
pylab.figure()
pylab.imshow(results, interpolation='nearest', origin='lower')
pylab.xlabel("accuracy")
pylab.ylabel("sampling level")
pylab.colorbar()

pylab.figure()
pylab.imshow(results2, interpolation='nearest', origin='lower')
pylab.xlabel("accuracy")
pylab.ylabel("sampling level")
pylab.colorbar()





pylab.figure()
for i in range(results.shape[0]):
    pylab.plot(results2[i,:].flatten(), results[i,:].flatten(), linestyle="-",marker="o", label="supersampling %s" % (supersamplings[i]))
pylab.legend()
pylab.xlabel("Runtime [s]")
pylab.ylabel("Relative error")
pylab.tight_layout()

pylab.show()

