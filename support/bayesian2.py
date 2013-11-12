#!/usr/bin/python
"""Contains the emcee fitting routines"""

from fitting import plot_error_PV
import emcee
from io import say
from output import save_intensities, plot_interpolated, plot_errorprogression
from os import rename
from os.path import exists
import shutil
import functions
import pylab
import cPickle
import gzip
import boundaries
import mainmodel
import numpy.random
import masks
from numpy import sum as sum2
from numpy import isnan, sum, log, arange, amax,exp, pi, float64, sqrt, array, nan, empty_like, product, inf, zeros, mean
from objects import HI



def smooth(data, dx=2):

    result = zeros(len(data))
    for i in range(len(data)):
        result[i] = mean(data[max([0,i-dx]):min([len(data),i+dx+1])])

    return list(result)


def check_hardboundaries(galaxy, upper_bound, lower_bound):
    """Check if none of the parameters is out of bounds""" 

    # Get all the parameters
    a = array(galaxy.get_free_params())
    u = array(upper_bound)
    l = array(lower_bound)
    n = galaxy.get_free_names()

    # The actual check
    m = (a > u) + (a < l)

    # See if one or more are out of bound
    if sum(m) > 0:
        for i in range(len(m)):
            if m[i] > 0:
                say("Boundary condition violation! %s %s %s %s " % (l[i], a[i], u[i], n[i]), "highlightedred")

        return False
    return True


def check_physics(galaxy):
    """Check the rotation curve and vertical pressure gradient. No more HI than maximally allowed for"""

    # Create the HI object
    hi = HI(galaxy)

    # Get the radius and value at each radius
    r = hi.rotationcurve_x[1:]
    v_gas = hi.get_vgas(r)
    
    # Test for violations
    if sum( hi.get_vobs(r) < v_gas) > 0:
        say("Observed rotation curve is lower than the theoretical curve based only on the gas", "highlightedred")
        return False



    # Third part: Make sure the model does not violate dK_tot/dz < dK_gas/dz
    height = 100 # parsec above plane
    dKdz_total = hi.get_dKdz_total(r, height)
    dKdz_gas = hi.get_dKdz(r, height)

    if sum(dKdz_total > dKdz_gas) > 0:
        say("Gradient of the total vertical potential is smaller than gradient from only the gas", "highlightedred")
        return False
    return True


def checkboundaries(galaxy, bounds, upper_bound, lower_bound, PV_fit=False):
    """Check the number of boundary violations"""
    
    # Check the hard boundaries
    hard_test = check_hardboundaries(galaxy, upper_bound, lower_bound)

    # Check for the rotation curve
    physics_test = check_physics(galaxy)

    return hard_test and physics_test



def findrange(names, keyword):
    """Find the range in the parameterset which belong to a certain variable type. For example vrot"""

    lower, upper = None, None

    for i in arange(len(names)):
        
        if (lower is None) and (names[i][:len(keyword)] == keyword):
            lower = i
        if (names[i][:len(keyword)] == keyword):
            upper = i
        
    return lower, upper+1
    

def set_smoothparameters(parameters, galaxy):
    """Rather than fit the data straight away, we are now fitting a smoothed parameter set"""

    # Just set everything first
    galaxy.set_free_params(parameters)

    # Get the names
    names = galaxy.get_free_names()

    # Get the range
    if galaxy.rotationcurve_function == 4:
        a, b = findrange(names, "vrot") 
        assert len(parameters[a:b]) == len(galaxy.rotationcurve_y), "Did not find all required components of the surface density"
        galaxy.rotationcurve_y = smooth(parameters[a:b])

    # Get the range
    if galaxy.velocitydispersion_function == 4:
        a, b = findrange(names, "sigma")
        assert len(parameters[a:b]) == len(galaxy.velocitydispersion_y), "Did not find all required components of the surface density"
        galaxy.velocitydispersion_y = smooth(parameters[a:b])

    # Get the range
    if galaxy.flaring_function == 4:
        a, b = findrange(names, "flaring")
        assert len(parameters[a:b]) == len(galaxy.flaring_y), "Did not find all required components of the surface density"
        galaxy.flaring_y = smooth(parameters[a:b])

    # Get the 
    if galaxy.surfacedensity_function == 4:
        a, b = findrange(names, "surfacedensity")
        assert len(parameters[a:b]) == len(galaxy.surfacedensity_y), "Did not find all required components of the surface density"
        galaxy.surfacedensity_y = smooth(parameters[a:b])
        

    return galaxy


def calc_error(galaxy, a, b):
    """Calculate the error, based on the absolute-differences"""

    # Mask the data   
    m = galaxy.mask_fitting != 1
    a[m] = 0
    b[m] = 0

    # Do the actual calculations
    error = abs((a-b).flatten()) / (galaxy.noise[0])
    prob  = -error.sum()

    return error, prob


def lnprob(external_params, galaxy, nwalkers, bounds, upper_bound, lower_bound, PV_fit=False):
    
    print "\n=====================================================\n"
      
    # Set the parameters 
    galaxy.set_free_params(external_params)

    # Only run if the boundaries are okay
    if checkboundaries(galaxy, bounds, upper_bound, lower_bound, PV_fit):

        # Now re-set the variables based on a smoothed version
        galaxy = set_smoothparameters(external_params, galaxy)

        # Run the model
        temperature = mainmodel.model(galaxy)[1][0]   

        # Calculate the error    
        error, prob = calc_error(galaxy, temperature, galaxy.referenceimage[0].copy())

        # Plot the error progression
        galaxy = plot_errorprogression(-prob, galaxy, nwalkers)

        # User output
        say("\nError        %.4f" %  -prob, "highlightedgreen")
        say("Probability %s\n" %  prob, "highlightedgreen")
    else:
        say("Log probability was -inf\n" , "highlightedgreen")
        prob = -inf
    return prob


def new_sampler(upper_bound, lower_bound, bounds, galaxy):
    """Create a new sampler"""

    upper_bound = array(upper_bound)
    lower_bound = array(lower_bound)

    # Set up all the walkers
    nwalkers = ((len(upper_bound)*2) // 2 )*2
    say("Numbers of walkers: %s" % nwalkers, color="highlightedblue")

    # Initial result from previous fits
    galaxy = set_smoothparameters(galaxy.get_free_params(), galaxy)
    p0 = [array(galaxy.get_free_params())]

    # Check boundaries for each item in p0
    for i in range(len(p0[0])):
        v = p0[0][i]
        if (v < lower_bound[i]):
            m = lower_bound[i] + 0.001
            print "Boundary violation", lower_bound[i], v, upper_bound[i], galaxy.get_free_names()[i], m
            p0[0][i] = m

        elif (v > upper_bound[i]):
            m = upper_bound[i] - 0.001
            print "Boundary violation", lower_bound[i], v, upper_bound[i], galaxy.get_free_names()[i], m
            p0[0][i] = m
    
    say("Starting new chain", "cyan")
    


    # Now add a random component on top of that..
    for i in range(nwalkers-1):
        t = p0[0] + numpy.random.normal(scale=0.3, size=len(p0[0]))
        p0 += [t]       
        assert len(t) == len(p0[0]), "Length of new set is not equal to the original set" 

    
    # Create the sampler
    sampler = emcee.EnsembleSampler(nwalkers, len(galaxy.get_free_params()), lnprob, \
                  args=[galaxy,  nwalkers, bounds, upper_bound, lower_bound, False])
    lnprob0 = None
    
    return sampler, lnprob0, p0


def load_sampler(filename):
    """Load a sampler from disk"""
    # Load the chain
    say("Resuming chain", "cyan")
    a = gzip.open(filename, 'rb').read()
    sampler = cPickle.loads(a)
    del a

    # Load the previous parameters
    e0 = sampler.chain[:, -1, :]
    lnprob0 = sampler.lnprobability[:, -1]
    return sampler, lnprob0, e0


def save_sampler(galaxy, sampler):
    """Save the sampler to disk"""

    # Check if we even want to save it
    assert sampler.flatlnprobability.max() != -inf, "This sampler has no accepted values!" + \
                                                    " Check your ini file for a better starting position"

    # Save the pickle
    print "> Saving sampler"
    output = gzip.open('results/%s-sampler2.pkl.gz' % galaxy.name, 'wb')
    cPickle.dump(sampler, output)
    output.close()
        
    # Check the pickle
    print "> Testing validity of saved sampler"
    a = gzip.open('results/%s-sampler2.pkl.gz' % galaxy.name, 'rb').read()
    tmp = cPickle.loads(a)
    del tmp,a
    
    print "> Sampler approved"
    try:
        rename("results/%s-sampler2.pkl.gz" % galaxy.name, "results/%s-sampler.pkl.gz" % galaxy.name)
    except OSError:
        shutil.copy("results/%s-sampler2.pkl.gz" % galaxy.name, "results/%s-sampler.pkl.gz" % galaxy.name)
        pass

    return


def save_chain_and_results(galaxy, sampler):
    """Save the chain, results"""

    print "> Saving chain"
    numpy.save("results/%s-chain.npy" % galaxy.name, sampler.chain)

    print "> Saving result values"
    numpy.save("results/%s-results.npy" % galaxy.name, sampler.lnprobability)

    return


def save_results(galaxy, sampler):
    """Save all results to disk"""

    # save the sampler
    save_sampler(galaxy, sampler)

    # save the chain
    save_chain_and_results(galaxy, sampler)

    # create and save the PV diagram of the best case
    make_best_PV(galaxy, sampler)

    return


def make_best_PV(galaxy, sampler):
    """Plot a PV diagram based on the best ln probability"""

    # Find the best chain
    best_chain = sampler.flatchain[sampler.flatlnprobability == sampler.flatlnprobability.max()][0]

    # Set the (smoothed) parameters
    galaxy = set_smoothparameters(best_chain, galaxy)

    # Run the model
    temperature = mainmodel.model(galaxy)[1][0]

    # Plot the image
    plot_error_PV(galaxy.referenceimage[0].copy(), temperature, galaxy)

    # Bonus: plot the interpolated data
    plot_interpolated(galaxy) 

    # save the ini file
    galaxy.set_free_params(best_chain)
    galaxy.save_ini("results/%s.ini" % galaxy.name)

    return


def print_autocor(sampler):
    """Print the autocorrelation of the sampler"""

    try:    
        print "Acceptance fraction", sampler.acceptance_fraction
        print "ACOR", sampler.acor
    except RuntimeError:
        print "Unable to calculate auto-correlation, probably too small"

    return


def perform_bayesian(galaxy, PV_fit = False):
    """Run a Bayesian fit"""

    # Starting stuff
    galaxy.phase = "MCMC"
    galaxy.best_error = 1e99

    # Get the parameters
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)

    # See if we can resume an operation 
    if not exists('results/%s-sampler.pkl.gz' % galaxy.name):
        sampler, lnprob0, e0 = new_sampler(upper_bound, lower_bound, bounds, galaxy)
    else:
        sampler, lnprob0, e0 = load_sampler('results/%s-sampler.pkl.gz' % galaxy.name)
        make_best_PV(galaxy, sampler)

    # Run MCMC
    size  = 10
    sampler.run_mcmc(e0, size, lnprob0=lnprob0)

    # Save results
    save_results(galaxy, sampler)

    # Print the results
    print_autocor(sampler)
 
    say("My job here is done", color="highlightedmagenta")

    return

