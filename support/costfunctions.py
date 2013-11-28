"""Error estimation functions"""


from support.transforms import parameter_transformation
from numpy import array, isnan, inf, ones
from support.mainmodel import model
from support.checks import check_all
from support.io import say

def calc_error(galaxy, a, b):
    """Calculate the error, based on the absolute-differences"""

    # Tests for NAN parameters. Those are bad.
    if isnan(array(galaxy.get_free_params()).sum()):
        say("One of your parameters has become NAN. Returning very larger error to fool your algorithm", "highlightedred")
        
        m = len(a.flatten())
        error = 1e40 * ones(m)
        prob  = -inf
        return error, prob

    # Mask the data   
    if not galaxy.mask_fitting is None:
        m = galaxy.mask_fitting != 1
        a[m] = 0
        b[m] = 0

    # Do the actual calculations
    dy = (a-b).flatten()

    # Number of free parameters
    N = len(galaxy.get_free_params())

    # Calculate the error
    error = (dy**2 / (galaxy.noise[0]**2)) / (2.*N) 
    prob  = -error.sum()

    return error, prob


def lnprob(external_params, galaxy, nwalkers, bounds, upper_bound, lower_bound, transformer):
    
    print "\n=====================================================\n"
      
    # Set the parameters 
    galaxy.set_free_params(external_params)

    # Only run if the boundaries are okay
    if check_all(galaxy, bounds, upper_bound, lower_bound, False):

        # Now re-set the variables based on a smoothed version
        galaxy.set_free_params(external_params)

        # Run the model
        temperature = model(galaxy)[1][0]   

        # Calculate the error    
        error, prob = calc_error(galaxy, temperature, galaxy.referenceimage[0].copy())

        # Normalization cost
        norm = transformer.normalizedcost(galaxy.get_free_params())

        # Calculate the priors
        transformer = parameter_transformation(lower_bound, upper_bound)
        prior = transformer.lninternalprior(external_params).sum()

        # Plot the error progression
        ##galaxy = plot_errorprogression(-prob, galaxy, nwalkers)

        # User output
        print "\n"
        say("Error           %.4f" %  error.sum(), "highlightedgreen")
        say("Probability    %s" %  prob, "highlightedgreen")
        say("Prior          %s" %  prior, "highlightedgreen")
        say("Normalization  %s" %  norm, "highlightedgreen")
        print "\n"
    else:
        say("Log probability was -inf\n" , "highlightedgreen")
        m = len(galaxy.referenceimage[0].flatten())
        error = 1e40 * ones(m)
        prob = -inf
        prior = 0
        norm = 0.0

    return prob + prior, error + norm/len(error)



def lnprob2(external_params, galaxy, nwalkers, bounds, upper_bound, lower_bound, PV_fit=False):
    """Special function that returns only the probability from lnprob"""

    transformer = parameter_transformation(lower_bound, upper_bound)
    params = transformer.external_to_internal(external_params)

    return lnprob(params, galaxy, nwalkers, bounds, upper_bound, lower_bound, transformer)[0]
