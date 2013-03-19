"""Tools for converting the main functions into interpolated functions"""

import functions
from scipy.interpolate import interp1d
from mainmodel import get_maxr
from numpy import linspace, ones, array, floor, float64, ceil


def all_to_spline(galaxy, N=None, scalar=1):
    """Convert all major functions into splines"""

    # Get the maximum value of r in the plane
    maxr = get_maxr(galaxy)

    # Set N to beam if unset
    if N == None:
        N = ceil(scalar*maxr / galaxy.beam[0] * galaxy.cell)


    # Convert all values
    if galaxy.halforwhole == "whole":

        galaxy = spline_rotationcurve(galaxy, maxr, N)
        galaxy = spline_flaring(galaxy, maxr, N)
        galaxy = spline_velocitydispersion(galaxy, maxr, N)
        galaxy = spline_surfacedensity(galaxy, maxr, N)
        if galaxy.warp_function == 4:
            galaxy = spline_warp(galaxy, maxr, N)

    elif galaxy.halforwhole == "half":

        galaxy = spline_rotationcurve(galaxy, maxr, 2*N)
        galaxy = spline_flaring(galaxy, maxr, 2*N)
        galaxy = spline_velocitydispersion(galaxy, maxr, 2*N)
        galaxy = spline_surfacedensity(galaxy, maxr, 2*N)
        if galaxy.warp_function == 4:
            galaxy = spline_warp(galaxy, maxr, N)

    else:
        print "Error: Unclear what the status of the half / whole is"
        raise

    return galaxy

def spline_warp(galaxy, width, N):
    
    x = linspace(0, width, N)

    galaxy.warp_r = list(x)
    galaxy.warp_z = [0 for i in list(x)]
    
    galaxy.warp_z_bounds =  [(-1e-22,1e-22)] + [(-1.5, 1.5) for i in list(x[1:])]

    return galaxy

def spline_rotationcurve(galaxy, width, N=10):
    """Create a B-Spline representation of the rotation curve"""
    
    # Create the points
    x = linspace(0, width, N)[1:]
    y = functions.rotationcurve(galaxy, x)

    # Set those into the galaxy
    galaxy.rotationcurve_free = list(y)
    galaxy.rotationcurve_fixed = list(x)

    # Set the new interpolation function
    galaxy.rotationcurve_function = 4

    return galaxy


def spline_velocitydispersion(galaxy,width,N=10):
    """Create a B-Spline representation of the velocity dispersion"""
    
    # Create the points
    x = linspace(0, width, N)
    y = functions.velocitydispersion(galaxy, x)
    
    # Set those into the galaxy
    galaxy.velocitydispersion_free = list(y)
    galaxy.velocitydispersion_fixed = list(x)

    # Set the new interpolation function
    galaxy.velocitydispersion_function = 4

    return galaxy




def spline_surfacedensity(galaxy,width,N=10):
    """Create a B-Spline representation of the surface density"""
    
    # Create the points
    x = linspace(0, width, N)
    y = functions.surfacedensity(galaxy, x) / 1e20
    # Set those into the galaxy
    galaxy.surfacedensity_free = list(y)
    galaxy.surfacedensity_fixed = list(x)

    # Set the new interpolation function
    galaxy.surfacedensity_function = 4

    return galaxy



def spline_flaring(galaxy,width,N=10):
    """Create a B-Spline representation of the previous curve"""
    
    # Create the points
    x = linspace(0, width, N)
    y = functions.flaring(galaxy, x)

    # Set those into the galaxy
    galaxy.flaring_free = list(y)
    galaxy.flaring_fixed = list(x)

    # Set the new interpolation function into galaxy
    galaxy.flaring_function = 4

    return galaxy





