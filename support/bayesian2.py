#!/usr/bin/python
"""Contains the emcee fitting routines"""

import pylab
from os.path import exists
from scipy import optimize

from support.transforms import parameter_transformation
from numpy import  ones, array, sqrt
from support.output import plot_interpolated, plot_errorprogression
from support.io import say
from support import boundaries
from support.costfunctions import lnprob
from support.samplercontrol import make_best_PV, load_sampler, save_results, new_sampler, print_autocor
from support.checks import fix_parameterset
from support.leastsqbounds import leastsqbound


def initial_optimize(galaxy):
    """Initial optimization for the galaxy"""

    # Clear the error progression
    open("results/%s-fittingerrors.txt" % galaxy.name, "w").write("")

    # Set the velocity dispersion high
    galaxy.surfacedensity_function = 4

    # Get the boundaries
    upper_bound, lower_bound = boundaries.get_bounds(galaxy)[:2]
    
    # Fix the initial parameters to ensure they are feasable
    galaxy.set_free_params(fix_parameterset(galaxy, galaxy.get_free_params(), upper_bound, lower_bound))

    # User output
    plot_interpolated(galaxy)

    # First we fit assuming a fixed dispersion
    galaxy = quick_burn(galaxy, True)

    # Again some output
    plot_interpolated(galaxy)

    galaxy.save_ini("results/%s.ini" % galaxy.name)
    
    return galaxy

def quick_burn(galaxy, nophysics=False):
    """I should be able to lower the damned results, right?"""


    def functie(external_params, galaxy, bounds, upper_bound, lower_bound, initial_optimum, transformer, nophysics):
        """Private cost function to work with external parameters"""

        print "Initial burn-in optimization"
        print "Physics:", nophysics==False

        # Transform the parameters to internal parameters"""
        params = transformer.external_to_internal(external_params)

        # Calculate the error
        error = lnprob(params, galaxy, None, bounds, upper_bound, lower_bound, transformer, nophysics)[1]

        # Some user output
        esum = error.sum()
        say( "\n\nRelative error %.4f" % (esum - initial_optimum), "red")

        plot_errorprogression(esum, galaxy, len(galaxy.get_free_params())+1)

        return esum


    # Transform the initial internal parameters to external parameters
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    transformer = parameter_transformation(lower_bound, upper_bound)
    galaxy.set_free_params(transformer.internal_to_external(galaxy.get_free_params()))

    # Run the optimization
    result = optimize.fmin_slsqp(functie, galaxy.get_free_params(), full_output=1, iter=500,\
                                 args=(galaxy, bounds, upper_bound, lower_bound, 0, transformer, nophysics))[0]


    # Get the internal results back
    galaxy.set_free_params(transformer.external_to_internal(result))


    return galaxy





def perform_bayesian(galaxy, PV_fit = False):
    """Run a Bayesian fit"""

    # Check if name is debug, then just do the special optimization instead

    # Starting stuff
    galaxy.phase = "MCMC"
    galaxy.best_error = 1e99


    #raise SystemExit
    # Initial burnin phase    
    #galaxy = initial_optimize(galaxy)
    #raise SystemExit


    # See if we can resume an operation 
    if not exists('results/%s-sampler.pkl.gz' % galaxy.name):

        upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)

        # And only then create the new sampler
        sampler, lnprob0, e0 = new_sampler(upper_bound, lower_bound, bounds, galaxy)
    else:
        sampler, lnprob0, e0 = load_sampler('results/%s-sampler.pkl.gz' % galaxy.name)
        make_best_PV(galaxy, sampler)

    # Run MCMC

    size = 10
    while True:

        # Run the sampler
        sampler.run_mcmc(e0, size, lnprob0=lnprob0, thin=5)

        # Save results
        sampler, lnprob0, e0 = save_results(galaxy, sampler)

        # Print the results
        print_autocor(sampler)
 
    return

