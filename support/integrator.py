"""Integration library that performs the line-of-sight integration"""

from support import *
import pyublas
import integrator2
import time
from numpy import * 

def _integrate_without_absorption(density, v_obs, sigma, cm_per_pixel, mask, galaxy, verbose=True):
    """Integrate the model assuming there is no absorption present."""

    # Important! Still has to be ported to the version below!
    sigma = abs(sigma) * sqrt(2.0)

    # Results folders
    total_atoms  = zeros((galaxy.v_cube_N, density.shape[0], density.shape[1]), dtype=float128)

    # Total mass
    starttime = time.time()

    if verbose:
        print "> Calculating total mass"
    integrator2.integrate_noabsorption(density, v_obs, sigma, galaxy.v_cube_min, galaxy.v_cube_N, galaxy.v_cube_delta, \
                                           cm_per_pixel/galaxy.accuracy, total_atoms, mask)
    if verbose:
        print "  %.2f seconds" % (time.time() - starttime)
   
    
    # Visible mass and missing mass
    if verbose:
        print "> Applying optically thin model"
    total_atoms   = total_atoms * cm_per_pixel**2
    temperatures = total_atoms / (1.8127107276220861e+18 * cm_per_pixel**2) / galaxy.v_cube_delta
    del mask

    return total_atoms, temperatures






def _integrate_withabsorption(density, v_obs, sigma, cm_per_pixel, mask, galaxy, verbose=True):
    """Integrate the model assuming there IS absorption present. Not using a special radiative transfer."""

    # Important! Still has to be ported to the version below!
    sigma = abs(sigma) * sqrt(2.0)

    # Results folders
    total_atoms  = zeros((galaxy.v_cube_N, density.shape[0], density.shape[1]), dtype=float128)

    # Total mass
    starttime = time.time()

    if verbose:
        print "> Calculating total mass"
    integrator2.integrate_noabsorption(density, v_obs, sigma, galaxy.v_cube_min, galaxy.v_cube_N, galaxy.v_cube_delta, \
                                           cm_per_pixel/galaxy.accuracy, total_atoms, mask)
    if verbose:
        print "  %.2f seconds" % (time.time() - starttime)
   
    
    # Convert this into tau
    tau = total_atoms / 1.8127107276220861e+18 / galaxy.v_cube_delta / galaxy.T_spin

    # Which gives us the observed temperatures
    if verbose:
        print "> Applying self-absorption model"
    temperatures = galaxy.T_spin * (1 - exp(-tau))

    # And from that we can get back to the total amount of atoms
    total_atoms = temperatures * 1.8127107276220861e+18 * galaxy.v_cube_delta * cm_per_pixel**2
    del mask

    return total_atoms, temperatures










def _integrate_withabsorption_old(density, v_obs, sigma, cm_per_pixel, mask, galaxy):
    """Integrate the model assuming absorption"""

    # Results folders
    starttime = time.time()
    tau          = zeros((galaxy.v_cube_N, density.shape[0], density.shape[1]), dtype=float128)
    temperatures = zeros((galaxy.v_cube_N, density.shape[0], density.shape[1]), dtype=float128)
 

    # Get tau 
    # TAU IS REFERENCED HERE, THIS IS NOT HOW PYTHON SHOULD BEHAVE!
    # HOWEVER IT IS EXPECTED! NO WORRIES
    print "> Calculating absorption tau"
    integrator2.integrate_tau(density * cm_per_pixel / galaxy.accuracy, v_obs, sigma, galaxy.v_cube_min, \
                                  galaxy.v_cube_N, galaxy.v_cube_delta, cm_per_pixel/galaxy.accuracy, \
                                  galaxy.T_spin * ones(density.shape), tau, temperatures, mask)
    print "  %.2f seconds" % (time.time() - starttime)

    # Visible mass and missing mass
    visible_atoms = temperatures * 1.8127107276220861e+18 * cm_per_pixel**2
    #temperatures  = temperatures / galaxy.v_cube_delta
    del tau, starttime

    return visible_atoms, temperatures





def integrate(density, v_obs, sigma , v_min, v_n, v_delta, \
                  T_spin,cm_per_pixel,mask,galaxy, verbose=True):
    """Main integration routine."""

    if galaxy.T_spin is None:
        return _integrate_without_absorption(density, v_obs, sigma, cm_per_pixel, mask, galaxy, verbose=verbose)
    else:
        return _integrate_without_absorption(density, v_obs, sigma, cm_per_pixel, mask, galaxy)
