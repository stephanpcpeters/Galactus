#!/usr/bin/python

"""Main program for the data analysis"""

#import support.bayesian
from numpy import float64, isnan, arange, array, zeros,abs, sum, mean
import pyfits
import pylab
import time
pylab.rc("font", family="serif", size=9)

single = 3.46457
double = 7.08661
golden = 1.2

supersamplings = [1,2,3,4]
accuracies     = [1,2,3,4]

results = pyfits.open("AA.results.fits")[0].data[:4,:5]
results2 = pyfits.open("AA.times.fits")[0].data[:4,:5]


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





fig = pylab.figure(figsize=(golden*single,single))
for i in range(results.shape[0]):
    pylab.plot(results2[i,:].flatten(), results[i,:].flatten(), linestyle="-",marker="o", label="%.0f$\\times$" % (i+1))
pylab.legend()
pylab.xlabel("Runtime [s]")
pylab.ylabel("Relative error [$\%$]")
pylab.tight_layout()
pylab.savefig("AA.pdf")

pylab.show()

