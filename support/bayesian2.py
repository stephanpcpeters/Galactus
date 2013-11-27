#!/usr/bin/python
"""Contains the emcee fitting routines"""

import pylab
from os.path import exists
from scipy import optimize

from support.transforms import parameter_transformation
from numpy import  ones
from support.output import plot_interpolated
from support.io import say
from support import boundaries
from support.costfunctions import lnprob
from support.samplercontrol import load_sampler,  new_sampler, print_autocor
from support.checks import fix_parameterset





def initial_optimize(galaxy):
    """Initial optimization for the galaxy"""

    # Clear the error progression
    open("results/%s-fittingerrors.txt" % galaxy.name, "w").write("")

    # Set the velocity dispersion high
    galaxy.velocitydispersion_function = 3
    galaxy.velocitydispersion_y = list(14.0 * ones(len(galaxy.velocitydispersion_y)))

    # Get the boundaries
    upper_bound, lower_bound = boundaries.get_bounds(galaxy)[:2]
    
    # Fix the initial parameters to ensure they are feasable
    galaxy.set_free_params(fix_parameterset(galaxy, galaxy.get_free_params(), upper_bound, lower_bound))

    # User output
    plot_interpolated(galaxy)

    # First we fit assuming a fixed dispersion
    galaxy = quick_burn(galaxy)

    # Again some output
    plot_interpolated(galaxy)

    # Then we let the dispersion run free
    galaxy.velocitydispersion_function = 4
    galaxy = quick_burn(galaxy)

    # And some more plotting
    plot_interpolated(galaxy)

    return galaxy

def quick_burn(galaxy):
    """I should be able to lower the damned results, right?"""


    # Get the progress
    try:
        y = eval(open("results/%s-fittingerrors.txt" % galaxy.name, "r").read())
    except IOError:
        y = []
        pass
    except SyntaxError:
        y = []
        pass

    def functie(external_params, galaxy, bounds, upper_bound, lower_bound, initial_optimum, transformer):
        """Private cost function to work with external parameters"""

        print "Initial burn-in optimization"

        # Transform the parameters to internal parameters"""
        params = transformer.external_to_internal(external_params)

        # Calculate the error
        error = lnprob(params, galaxy, None, bounds, upper_bound, lower_bound, False)[1]

        # Check if the result was interesting enought
        if error.sum() < 1e18:
            y.append(error.sum())

        # Some user output
        say( "\n\nRelative error %.4f" % (error.sum() - initial_optimum), "red")

        return error.sum()


    # Transform the initial internal parameters to external parameters
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    transformer = parameter_transformation(lower_bound, upper_bound)
    galaxy.set_free_params(transformer.internal_to_external(galaxy.get_free_params()))

    # Run the optimization
    result = optimize.fmin(functie, galaxy.get_free_params(), maxfun=(100*len(galaxy.get_free_params())), full_output=1, \
                                      args=(galaxy, bounds, upper_bound, lower_bound, 0, transformer))[0]

    print "result", result


    # Save the progress
    f = open("results/%s-fittingerrors.txt" % galaxy.name, "w")
    f.write(repr(y))
    f.close()

    # Get the internal results back
    galaxy.set_free_params(transformer.external_to_internal(result))

    # Try to plot the progress
    try:
        pylab.plot(y)
        pylab.savefig("results/%s-errors.png" % galaxy.name)
        pylab.close()
        galaxy.save_ini("results/%s.ini" % galaxy.name)
    except IOError:
        pass

    return galaxy





def perform_bayesian(galaxy, PV_fit = False):
    """Run a Bayesian fit"""

    # Check if name is debug, then just do the special optimization instead

    # Starting stuff
    galaxy.phase = "MCMC"
    galaxy.best_error = 1e99

    # Initial burnin phase    
    initial_optimize(galaxy)
    raise SystemExit

    # See if we can resume an operation 
    if not exists('results/%s-sampler.pkl.gz' % galaxy.name):
        upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
        sampler, lnprob0, e0 = new_sampler(upper_bound, lower_bound, bounds, galaxy)
    else:
        sampler, lnprob0, e0 = load_sampler('results/%s-sampler.pkl.gz' % galaxy.name)
        make_best_PV(galaxy, sampler)


    # Run MCMC
    size  = 20
    while True:
        # Run the sampler
        sampler.run_mcmc(e0, size, lnprob0=lnprob0)

        # Save results
        save_results(galaxy, sampler)

        # Print the results
        print_autocor(sampler)
 
    return

