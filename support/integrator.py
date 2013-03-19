#!/usr/bin/python

"""The integrators"""


from progressbar import *
from support import *
import pyublas
import integrator2
from mymath import cdf
import numpy
import time
from numpy import *

  

def _integrate_without_absorption(density, v_obs, sigma, cm_per_pixel, mask, galaxy, verbose=True):
    """Integrate the model assuming there is no absorption present."""

    # Important! Still has to be ported to the version below!
    sigma = abs(sigma) * sqrt(2.0)

    # Results folders
    starttime = time.time()
    tau          = None
    total_atoms  = zeros((galaxy.v_cube_N, density.shape[0], density.shape[1]), \
                             dtype=float128)
    temperatures = None

    # Total mass
    starttime = time.time()

    if verbose:
        print "> Calculating total mass"
    integrator2.integrate_noabsorption(density, v_obs, sigma, galaxy.v_cube_min, galaxy.v_cube_N, galaxy.v_cube_delta, \
                                           cm_per_pixel/galaxy.accuracy, total_atoms, mask)
    if verbose:
        print "  %.2f seconds" % (time.time() - starttime)
   
    
    # Visible mass and missing mass
    total_atoms   = total_atoms * cm_per_pixel**2
    visible_atoms = total_atoms
    missing_atoms = zeros(visible_atoms.shape)
    temperatures = visible_atoms / (1.8127107276220861e+18 * cm_per_pixel**2) / galaxy.v_cube_delta

    return visible_atoms, tau, temperatures, missing_atoms


def _integrate_withabsorption(density, v_obs, sigma, cm_per_pixel, mask, galaxy):
    """Integrate the model assuming absorption"""

    # Results folders
    starttime = time.time()
    tau          = zeros((galaxy.v_cube_N, density.shape[0], density.shape[1]), dtype=float128)
    total_atoms  = zeros((galaxy.v_cube_N, density.shape[0], density.shape[1]), dtype=float128)
    temperatures = zeros((galaxy.v_cube_N, density.shape[0], density.shape[1]), dtype=float128)
 

    # Get tau 
    # TAU IS REFERENCED HERE, THIS IS NOT HOW PYTHON SHOULD BEHAVE!
    # HOWEVER IT IS EXPECTED! NO WORRIES
    print "> Calculating absorption tau"
    integrator2.integrate_tau(density * cm_per_pixel / galaxy.accuracy, v_obs, sigma, galaxy.v_cube_min, \
                                  galaxy.v_cube_N, galaxy.v_cube_delta, cm_per_pixel/galaxy.accuracy, \
                                  galaxy.T_spin * ones(density.shape), tau, temperatures, mask)
    print "  %.2f seconds" % (time.time() - starttime)


    # Total mass
    starttime = time.time()
    print "> Calculating total mass"
    integrator2.integrate_noabsorption(density, v_obs,abs(sigma)*sqrt(2.0), galaxy.v_cube_min, \
                                       galaxy.v_cube_N, galaxy.v_cube_delta, cm_per_pixel/galaxy.accuracy,\
                                           total_atoms, mask)
    print "  %.2f seconds" % (time.time() - starttime)
   


    # Visible mass and missing mass
    total_atoms   = total_atoms * cm_per_pixel**2
    visible_atoms = temperatures * 1.8127107276220861e+18 * cm_per_pixel**2
    missing_atoms = total_atoms - visible_atoms.reshape(total_atoms.shape)
    temperatures  = temperatures / galaxy.v_cube_delta


    return visible_atoms, tau, temperatures , missing_atoms





def integrate(density, v_obs, sigma , v_min, v_n, v_delta, \
                  T_spin,cm_per_pixel,mask,galaxy, verbose=True):
    """Main integration routine."""

    if galaxy.T_spin is None:
        return _integrate_without_absorption(density, v_obs, sigma, cm_per_pixel, mask, galaxy, verbose=verbose)
    else:
        return _integrate_withabsorption(density, v_obs, sigma, cm_per_pixel, mask, galaxy)
