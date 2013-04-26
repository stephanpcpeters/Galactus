"""Contains all functions related to beam smearing.

This module only generates the kernel and then sends the actual data to
the C++ beam2 module."""

import time
import beam2
from numpy import arange, array, exp, ceil, zeros, sqrt, log, float128

def smooth_cube(cube, galaxy, fwhm, verbose=True):
    """Expects a cube of shape VXY and applies a smooth"""
    
    # Convert the FWHM of the beam in arcsec to a sigma in pixels
    sigma = fwhm / galaxy.cell / (2.*sqrt(2.*log(2.)))

    # Create a placeholder for the smoothed cube
    cube2 = zeros(cube.shape, dtype=float128)


    starttime = time.time()

    # New kernel
    kernel = arange(ceil(sigma) * 10+1) - ceil(sigma) * 5.
    kernel = array([exp(-1 * i**2 / (2.*sigma**2)) for i in kernel])
    kernel = kernel / sum(kernel)
    
    kernel = array(kernel, dtype=float128)
    

    # Run the convolution
    for index in range(cube.shape[0]):
        cube2[index, :, :] = beam2.convolve(cube[index, :, :], \
                                           cube2[index, :, :], kernel)

    if verbose:
        print "  %.2f seconds" % (time.time() - starttime)

    return cube2
