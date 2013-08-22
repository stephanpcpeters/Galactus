0#!/usr/bin/python
"""Fitting routines"""

from fitting import plot_error_PV
import emcee
from io import say
from output import save_intensities, plot_interpolated, plot_errorprogression
from scipy.optimize import *
from spline import all_to_spline
from os import system
from os.path import exists
import functions
import pylab
from openopt import *
import boundaries
import transforms
import mainmodel
import leastsqbounds
import numpy.random
import masks
from numpy import sum as sum2
from numpy import isnan, log, arange, amax,exp, pi, float64, sqrt, array, nan, empty_like, product




def checkboundaries(galaxy, bounds, upper_bound, lower_bound):
    """Check the number of boundary violations"""
    
    #upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    a = array(galaxy.get_free_params())
    u = array(upper_bound)
    l = array(lower_bound)
    n = galaxy.get_free_names()

    m = (a > u) + (a < l)

    
    if sum(m) > 0:
        for i in range(len(m)):
            if m[i] > 0:
                say("Boundary condition violation! %s %s %s %s " % (l[i], a[i], u[i], n[i]), "highlightedred")

                raise SystemExit

    return sum(m)

    


def lnprob(internal_params, galaxy, i2e, nwalkers, bounds, upper_bound, lower_bound, PV_fit=False):
    
    print "\n=====================================================\n"

    # Convert internal to external
    external_params = i2e(internal_params)

    # Re-encode the new variables from the fitter
    galaxy.set_free_params(external_params)
      
    # Check the boundaries
    testbounds = checkboundaries(galaxy, bounds, upper_bound, lower_bound)
 
    # Run the model
    atoms, temperature = mainmodel.model(galaxy)    

    # Calculate the error    
    m = galaxy.mask_fitting != 1
    a = temperature[0].copy()
    b = galaxy.referenceimage[0].copy()
    a[m] = 0
    b[m] = 0
    if PV_fit:
        a = sum2(a, axis=1)
        b = sum2(b, axis=1)
    error = 1
    prob  = 0.5*sum2(-(a-b)**2/galaxy.unsmeared_noise**2)

    # Error progress
    probs = array(numpy.load("results/%s-errors.npy" % galaxy.name))

    # Save if this was an improvement
    if (len(probs) > 0) and (probs[isnan(probs)==False].max() < prob):
        say("High-score!", "highlightedblue")

        print "> Saving ini file"
        galaxy.save_ini("results/%s-best.ini" % galaxy.name)
        
        print "> Plotting interpolated data"
        name = galaxy.name
        galaxy.name = "%s-best" % name
        plot_interpolated(galaxy) 

        #print "> Plotting PV diagram"
        #plot_error_PV(temperature[0].copy(), \
        #                  galaxy.referenceimage[0].copy(), galaxy)

        #print "> Saving cube"
        #save_intensities(temperature[0].copy(), galaxy)

        galaxy.name = name


    # Add current error
    probs = list(probs)
    probs.append(prob)

    # Save back
    numpy.save("results/%s-errors.npy" % galaxy.name, array(probs))

    # Plot the error progression
    plot_errorprogression(-prob, galaxy, nwalkers)


    # User output
    say("\nError        %.4f" %  error, "highlightedgreen")
    say("Probability %s\n" %  prob, "highlightedgreen")
    return prob



def perform_bayesian(galaxy, PV_fit = False):
    """Fit the model"""

    # Starting stuff
    plot_interpolated(galaxy) 
    galaxy.phase = "mcmc"

    # Apply the masks
    galaxy.mask_fitting = masks.get_mask_from_maskedcube(galaxy)
    galaxy = masks.convert_fittingmask_to_VXYmask(galaxy)
    galaxy = masks.convert_VXYmask_to_ZYXmask(galaxy)

    # Error progression
    numpy.save("results/%s-errors.npy" % galaxy.name, array([]))

    # Get the parameters
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    scales = array(boundaries.get_scales(galaxy))

    upper_bound = array(upper_bound)
    lower_bound = array(lower_bound)

    # Set up all the walkers
    nwalkers = ((len(scales)*2) // 2 )*2
    say("Numbers of walkers: %s" % nwalkers, color="highlightedblue")
   
    # Initial result from previous fits
    p0 = [array(galaxy.get_free_params())]
    
    # Check boundaries for each item in p0
    for i in range(len(p0[0])):
        v = p0[0][i]
        if (v <= lower_bound[i]) or (v >= upper_bound[i]):
            m = (upper_bound[i]-lower_bound[i])/2.+lower_bound[i]
            p0[0][i] = m

    # create function which convert between internal and external parameters
    i2e = leastsqbounds._internal2external_func(bounds)
    e2i = leastsqbounds._external2internal_func(bounds)

    # convert external variables to internal
    i0 = [e2i(pi) for pi in p0]
    
    # Now add a random component on top of that..
    for i in range(nwalkers-1):
        t = i0[0] + (numpy.random.rand(len(i0[0])) - 0.5)*0.0001
        i0 += [t]
        

    # Sample
    sampler = emcee.EnsembleSampler(nwalkers, len(galaxy.get_free_params()), lnprob,  args=[galaxy, i2e,  nwalkers, bounds, upper_bound, lower_bound, PV_fit])


    # Run multiple times
    size  = 1000

    sampler.run_mcmc(i0, size)

    # Save the chain state
    chain = sampler.flatchain
    for i in range(chain.shape[0]):
        chain[i, :] = i2e(chain[i, :])


    result = sampler.flatlnprobability
    numpy.save("results/%s-chain" % galaxy.name, chain)
    numpy.save("results/%s-results" % galaxy.name, result)


    import matplotlib.pyplot as pl

    for i in range(chain.shape[1]):
        pl.figure()
        pl.hist(chain[:,i][-size*nwalkers:], 100, color="k", histtype="step")
        pl.title(galaxy.get_free_names()[i])
        [x0, x1, y0, y1] = pylab.axis()
        pylab.axis([x0, x1, 0, y1])
        pl.savefig("results/%s-bayesian-%s.png" % (galaxy.name, galaxy.get_free_names()[i]))
        pl.close('all')
        
        
    print "Acceptance fraction", sampler.acceptance_fraction
    print "ACOR", sampler.acor
    say("My job here is done", color="highlightedmagenta")
    raise SystemExit

    return

