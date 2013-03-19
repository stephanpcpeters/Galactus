#!/usr/bin/python

"""Mathematical functions not available inside numpy"""

from numpy import *
from scipy.special import erf
#from mpmath import erf
#from math import erf
from scipy.interpolate import interp1d

def hanning(cube):

    master = cube.copy() * 0.5

    master[1:, :, :] += cube[:-1, :, :] * 0.25
    master[:-1, :, :] += cube[1:, :, :] * 0.25

    return master

def cuberoot(val):
    """ Take the cubic root of value """

    # Building template
    template = zeros(val.shape)
    
    # Positive side
    positive = (val > 0) * (val ** (1./3))
    positive[isnan(positive)] = 0

    # Negative side
    negative = (val < 0) * -1 * ((-val) ** (1./3))
    negative[isnan(negative)] = 0

    # Combine
    template = positive + negative

    return template


def cdf(value):
    """Cummulative distribution function for a Gaussian. 
       Used by the integrator"""
    
    return 0.5 * (1 + erf(value))



def sech(data):
    """Just the sech function. Takes both single values and arrays

       Based on:
       http://en.wikipedia.org/wiki/Hyperbolic_function
    """
    return 2*exp(data)/(exp(2*data)+1)




def eval_spline(xnew, x, y):
    """Real spline interpolation"""

    # Create the interpolation function
    #f = interp1d(x, y, kind="cubic")
    f = interp1d(x, abs(array(y)), kind="linear")

    # Dummy holder
    ynew = zeros(xnew.shape)
    
    # Fill in all the details
    ynew[xnew <= max(x)] = f(array(xnew[xnew <= max(x)],dtype=float64))

    #ynew[ynew < 0] = 0

    return ynew
