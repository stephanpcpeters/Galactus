#!/usr/bin/python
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
import cPickle
import boundaries
import transforms
import mainmodel
import leastsqbounds
import numpy.random
import masks
from numpy import sum as sum2
from numpy import isnan, log, arange, amax,exp, pi, float64, sqrt, array, nan, empty_like, product, inf
from objects import HI



def checkboundaries(galaxy, bounds, upper_bound, lower_bound):
    """Check the number of boundary violations"""
    
    # First part: Check for violations of the 'hard' boundaries
    a = array(galaxy.get_free_params())
    u = array(upper_bound)
    l = array(lower_bound)
    n = galaxy.get_free_names()

    m = (a > u) + (a < l)

    okay = True
    if sum(m) > 0:
        for i in range(len(m)):
            if m[i] > 0:
                say("Boundary condition violation! %s %s %s %s " % (l[i], a[i], u[i], n[i]), "highlightedred")

                return False
                
    del a,u,l,n,m

    # Second part: Make sure that the model does not violate v_obs < v_gas. Probably hard to violate this one.
    hi = HI(galaxy)

    x = hi.rotationcurve_x[1:]
    v_gas = hi.get_vgas(x)
    if sum( hi.get_vobs(x) < v_gas) > 0:
        say("Observed rotation curve is lower than the theoretical curve based only on the gas", "highlightedred")
        return False


    # Third part: Make sure the model does not violate dK_tot/dz < dK_gas/dz
    height = 100 # parsec above plane
    dKdz_total = hi.get_dKdz_total(x, height)
    dKdz_gas = hi.get_dKdz(x, height)

    if sum(dKdz_total > dKdz_gas) > 0:
        say("Gradient of the total vertical potential is smaller than gradient from only the gas", "highlightedred")
        return False


    return True

    


def lnprob(external_params, galaxy, nwalkers, bounds, upper_bound, lower_bound, PV_fit=False):
    
    print "\n=====================================================\n"

    # Convert internal to external
    #i2e = leastsqbounds._internal2external_func(bounds)
    #external_params = i2e(internal_params)

    # Re-encode the new variables from the fitter
    galaxy.set_free_params(external_params)
      

    # Only run if the boundaries are okay
    if checkboundaries(galaxy, bounds, upper_bound, lower_bound):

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
        error = 0.5*sum2(-(a-b)**2/galaxy.unsmeared_noise**2)
        prob  = -sum2(0.5*((a-b)**2 / (2*(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2)) \
            + log(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2))) # based on arxiv:1104.2612v2


        # Save if this was an improvement
        if (galaxy.best_error < error):
            say("High-score!", "highlightedblue")

            print "> Saving ini file"
            galaxy.save_ini("results/%s-best.ini" % galaxy.name)

            print "> Plotting interpolated data"
            name = galaxy.name
            galaxy.name = "%s-best" % name
            plot_interpolated(galaxy) 

            galaxy.name = name
            galaxy.best_error = prob

        # Plot the error progression
        galaxy = plot_errorprogression(-prob, galaxy, nwalkers)

        # User output
        print "Uncertainty %s" % galaxy.uncertainty
        say("\nError        %.4f" %  error, "highlightedgreen")
        say("Probability %s\n" %  prob, "highlightedgreen")
    else:
        say("Log probability was -inf\n" , "highlightedgreen")
        prob = -inf
    
    return prob



def perform_bayesian(galaxy, PV_fit = False):
    """Fit the model"""

    # Starting stuff
    plot_interpolated(galaxy) 
    galaxy.phase = "mcmc"
    galaxy.best_error = 1e99

    # Get the parameters
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    scales = array(boundaries.get_scales(galaxy))

    upper_bound = array(upper_bound)
    lower_bound = array(lower_bound)

    # Set up all the walkers
    nwalkers = ((len(scales)*2) // 2 )*6
    say("Numbers of walkers: %s" % nwalkers, color="highlightedblue")
   
    # Initial result from previous fits
    p0 = [array(galaxy.get_free_params())]
    
    # Check boundaries for each item in p0
    for i in range(len(p0[0])):
        v = p0[0][i]
        if (v < lower_bound[i]) or (v > upper_bound[i]):
            m = (upper_bound[i]-lower_bound[i])/2.+lower_bound[i]
            
            print "Boundary violation", lower_bound[i], v, upper_bound[i], galaxy.get_free_names()[i]
	    p0[0][i] = m
    for i in range(len(p0[0])):
        v = p0[0][i]
        if (v < lower_bound[i]) or (v > upper_bound[i]):
            m = (upper_bound[i]-lower_bound[i])/2.+lower_bound[i]
            
            print "Boundary violation", lower_bound[i], v, upper_bound[i], galaxy.get_free_names()[i]
	    p0[0][i] = m

     # create function which convert between internal and external parameters
    i2e = leastsqbounds._internal2external_func(bounds)
    e2i = leastsqbounds._external2internal_func(bounds)

    # See if we can resume an operation 
    if not exists('results/%s-sampler.pkl' % galaxy.name):
        
        say("Starting new chain", "cyan")
        
        # convert external variables to internal
        i0 = [e2i(pi) for pi in p0] 

        # Now add a random component on top of that..
        for i in range(nwalkers-1):
            t = i0[0] + (numpy.random.rand(len(i0[0])) - 0.5)*0.1
            i0 += [t]       

        # Now add another component on top for all the velocity dispersions. Because I don't trust those.
        names = galaxy.get_free_names()
        for params in i0[1:]:
            for i in arange(len(params)):
                if names[i][:len("sigma")] == "sigma":
                    params[i] += numpy.random.rand() * 5. - 2.5
                 
        # Cast back to the original system
        e0 = []
        for pi in i0:
            e0.append(i2e(pi))

        from time import sleep
        sleep(2)                       

        
                    
        print len(e0), len(p0)

 

        # Sample
        sampler = emcee.EnsembleSampler(nwalkers, len(galaxy.get_free_params()), lnprob,  args=[galaxy,  nwalkers, bounds, upper_bound, lower_bound, PV_fit])
        lnprob0 = None
    else:
        
        # Load the chain
        say("Resuming chain", "cyan")
        sampler = cPickle.load(open('results/%s-sampler.pkl' % galaxy.name, 'rb'))

        # Load the previous parameters
        e0 = sampler.chain[:, -1, :]
        lnprob0 = sampler.lnprobability[:, -1]


    # Run multiple times
    size  = 3
    sampler.run_mcmc(e0, size, lnprob0=lnprob0)

    # Save the pickle
    output = open('results/%s-sampler.pkl' % galaxy.name, 'wb')
    cPickle.dump(sampler, output)
    output.close()

    # Save
    result = sampler.flatlnprobability
    numpy.save("results/%s-chain" % galaxy.name, sampler.chain)
    numpy.save("results/%s-results" % galaxy.name, sampler.lnprobability)
    galaxy.save_ini("results/%s-bayesian.ini" % galaxy.name)

    import matplotlib.pyplot as pl

    #chain = array([i2e(pi) for pi in sampler.flatchain])
    chain = array([pi for pi in sampler.flatchain])
    for i in range(sampler.chain.shape[2]):
        try:
            pl.figure()
            pl.hist(chain[:,i], 100, color="k", histtype="step")
            pl.title(galaxy.get_free_names()[i])
            [x0, x1, y0, y1] = pylab.axis()
            pylab.axis([x0, x1, 0, y1])
            pl.savefig("results/%s-bayesian-%s.png" % (galaxy.name, galaxy.get_free_names()[i]))
            pl.close('all')
        except ValueError:
            
            say("Unable to print a histogram for %s" % (galaxy.get_free_names()[i]), "highlightedred")
            pass
        
    try:    
        print "Acceptance fraction", sampler.acceptance_fraction
        print "ACOR", sampler.acor
    except RuntimeError:
        print "Unable to calculate auto-correlation, probably too small"
    say("My job here is done", color="highlightedmagenta")

    return

