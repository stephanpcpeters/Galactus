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
from mymath import sech
import gzip
import boundaries
from scipy import optimize
import mainmodel
import numpy.random
import masks
from numpy import sum as sum2
from numpy import isnan, ones, sum, log, arange, amax,exp, pi, float64, float128,\
                  sqrt, array, nan, empty_like, product, inf, zeros, mean, arctanh, tanh
from objects import HI
#from leastsqbounds import leastsqbound

# Good imports
from transforms import parameter_transformation
from checks import check_all, fix_parameterset

def quick_optimize(galaxy):
    """I should be able to lower the damned results, right?"""


    # Get the progress
    try:
        y = eval(open("results/%s-fittingerrors.txt" % galaxy.name, "r").read())
    except:
        y = []
        pass

    def f(external_params, galaxy, bounds, upper_bound, lower_bound, initial_optimum, l=1):
        

        transformer = parameter_transformation(lower_bound, upper_bound)
        params = transformer.external_to_internal(external_params)

        error = lnprob(params, galaxy, None, bounds, upper_bound, lower_bound, False)[1]

        if error.sum() < 1e18:
            y.append(error)

        
        say( "\n\nRelative error %.4f" % (error.sum() - initial_optimum), "red")


        return error.sum()


    # Create the coordinate transformation module
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    scales = boundaries.get_scales(galaxy)
    transformer = parameter_transformation(lower_bound, upper_bound)

    a = transformer.internal_to_external(galaxy.get_free_params())
    galaxy.set_free_params(a)


    params = galaxy.get_free_params()
    result = optimize.fmin(f, params, maxfun=(100*len(galaxy.get_free_params())), full_output=1, args=(galaxy, bounds, upper_bound, lower_bound, 0))[0]


    # Save the progress
    f = open("results/%s-fittingerrors.txt" % galaxy.name, "w")
    f.write(repr(y))
    f.close()


    params = transformer.external_to_internal(result)
    galaxy.set_free_params(params)


    try:
        pylab.plot(y)
        pylab.savefig("results/%s-errors.png" % galaxy.name)
        pylab.close()
        galaxy.save_ini("results/%s.ini" % galaxy.name)
    except IOError:
        pass

    return galaxy



def calc_error(galaxy, a, b):
    """Calculate the error, based on the absolute-differences"""

    p = galaxy.get_free_params()
    norm = 0.01*(array(p)**2).sum()

    

    # Mask the data   
    m = galaxy.mask_fitting != 1
    a[m] = 0
    b[m] = 0


    # Do the actual calculations
    dy = (a-b).flatten()

    error = (dy**2 / (galaxy.noise[0]**2)) / (2. * len(p)) #+ norm
    prob  = -error.sum()


    if isnan(norm):
        say("One of your parameters has become NAN. Returning very larger error to fool your algorithm", "highlightedred")
        error = array([1e90])
        prob  = -inf

    return error, prob


def lnprob(external_params, galaxy, nwalkers, bounds, upper_bound, lower_bound, PV_fit=False):
    
    print "\n=====================================================\n"
      
    # Set the parameters 
    galaxy.set_free_params(external_params)

    # Only run if the boundaries are okay
    if check_all(galaxy, bounds, upper_bound, lower_bound, PV_fit):

        # Now re-set the variables based on a smoothed version
        galaxy.set_free_params(external_params)

        # Run the model
        temperature = mainmodel.model(galaxy)[1][0]   

        # Calculate the error    
        error, prob = calc_error(galaxy, temperature, galaxy.referenceimage[0].copy())

        # Calculate the priors
        transformer = parameter_transformation(lower_bound, upper_bound)
        prior = transformer.lninternalprior(external_params).sum()

        # Plot the error progression
        ##galaxy = plot_errorprogression(-prob, galaxy, nwalkers)

        # User output
        say("\nError        %.4f" %  error.sum(), "highlightedgreen")
        say("Probability %s" %  prob, "highlightedgreen")
        say("Prior       %s\n" %  prior, "highlightedgreen")
    else:
        say("Log probability was -inf\n" , "highlightedgreen")
        error = array([1e90])
        prob = -inf
        prior = 0

    return prob + prior, error

def lnprob2(external_params, galaxy, nwalkers, bounds, upper_bound, lower_bound, PV_fit=False):
    """Special function that returns only the probability from lnprob"""

    transformer = parameter_transformation(lower_bound, upper_bound)
    params = transformer.external_to_internal(external_params)

    return lnprob(params, galaxy, nwalkers, bounds, upper_bound, lower_bound, PV_fit)[0]




def initial_parameters(galaxy, upper_bound, lower_bound, nwalkers):
    """Generate a physicaly possible galaxy for the MCMC to begin with"""

    # Take the initial value from the .ini file and make sure it makes sense
    p0 = [fix_parameterset(galaxy, galaxy.get_free_params(), upper_bound, lower_bound)]
       
    # Add a small part plus to the parameters
    delta = 0.0001
    for i in range(len(p0[0])):
        val = array(p0[0]).copy()
        val[i] += delta
        p0.append(val)

        val = array(p0[0]).copy()
        val[i] -= delta
        p0.append(val)


    # Now add a random component on top of that for the rest of the items
    for i in arange(len(p0), nwalkers):
        t = p0[0] + numpy.random.normal(scale=0.001, size=len(p0[0]))
        p0 += [fix_parameterset(galaxy, t, upper_bound, lower_bound)] 

    # Transform the parameters to external parameters
    transformer = parameter_transformation(lower_bound, upper_bound)
    e0 = [transformer.internal_to_external(p) for p in p0]


    assert len(e0) == nwalkers, "Did not initialize enough walkers!"
    return e0


def new_sampler(upper_bound, lower_bound, bounds, galaxy):
    """Create a new sampler"""

    upper_bound = array(upper_bound)
    lower_bound = array(lower_bound)

    # Set up all the walkers
    nwalkers = len(upper_bound)*3
    if (nwalkers % 2) == 1:
        nwalkers += 1
    say("Numbers of walkers: %s" % nwalkers, color="highlightedblue")

    # Get the initial parameters
    print "Generating initial parameters"
    p0 = initial_parameters(galaxy, upper_bound, lower_bound, nwalkers)

    # Create the sampler
    sampler = emcee.EnsembleSampler(nwalkers, len(galaxy.get_free_params()), lnprob2, \
                  args=[galaxy,  nwalkers, bounds, upper_bound, lower_bound])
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


    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    transformer = parameter_transformation(lower_bound, upper_bound)
    best_chain = transformer.external_to_internal(best_chain)

    # Set the (smoothed) parameters
    galaxy.set_free_params(best_chain)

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

    # Check if name is debug, then just do the special optimization instead

    # Starting stuff
    galaxy.phase = "MCMC"
    galaxy.best_error = 1e99
    galaxy.velocitydispersion_function = 3
    galaxy.velocitydispersion_y = 14.0 * ones(len(galaxy.velocitydispersion_y))


    # Get the parameters
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)

    params = fix_parameterset(galaxy, galaxy.get_free_params(), upper_bound, lower_bound)
    galaxy.set_free_params(params)

    plot_interpolated(galaxy)

    galaxy = quick_optimize(galaxy)
    plot_interpolated(galaxy)


    galaxy.velocitydispersion_function = 4


    galaxy = quick_optimize(galaxy)
    plot_interpolated(galaxy)
    raise SystemExit

    # See if we can resume an operation 
    if not exists('results/%s-sampler.pkl.gz' % galaxy.name):
        sampler, lnprob0, e0 = new_sampler(upper_bound, lower_bound, bounds, galaxy)
    else:
        sampler, lnprob0, e0 = load_sampler('results/%s-sampler.pkl.gz' % galaxy.name)
        make_best_PV(galaxy, sampler)


    # Run MCMC
    size  = 5
    sampler.run_mcmc(e0, size, lnprob0=lnprob0)

    # Save results
    save_results(galaxy, sampler)

    # Print the results
    print_autocor(sampler)
 
    say("My job here is done", color="highlightedmagenta")

    return

