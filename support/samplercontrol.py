"""Sampler control functions"""

import gzip
import cPickle
import shutil
from numpy import array, arange, inf
import numpy.random
import emcee
from os import rename
from support.transforms import parameter_transformation
from support.checks import fix_parameterset
from support.io import say
from support import mainmodel
from support.fitting import plot_error_PV
from support.output import plot_interpolated
from support.costfunctions import lnprob2
from support import boundaries



def print_autocor(sampler):
    """Print the autocorrelation of the sampler"""

    try:    
        print "Acceptance fraction", sampler.acceptance_fraction
        print "ACOR", sampler.acor
    except RuntimeError:
        print "Unable to calculate auto-correlation, probably too small"

    return
    
def save_results(galaxy, sampler):
    """Save all results to disk"""

    # save the sampler
    save_sampler(galaxy, sampler)

    # save the chain
    #save_chain_and_results(galaxy, sampler)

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
    #plot_interpolated(galaxy) 

    # save the ini file
    galaxy.set_free_params(best_chain)
    galaxy.save_ini("results/%s.ini" % galaxy.name)

    return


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
    cPickle.dump(sampler, output, -1)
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