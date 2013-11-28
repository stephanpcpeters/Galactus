"""Contains all functions related to beam smearing.

This module only generates the kernel and then sends the actual data to
the C++ beam2 module."""

import time
from support.io import say
import beam2
from numpy import isnan, arange, array, exp, ceil,  sqrt, log, float128,float64

def smooth_cube(cube, galaxy, fwhm, verbose=True, plot=False):
    """Expects a cube of shape VXY and applies a smooth"""
    
    # Convert the FWHM of the beam in arcsec to a sigma in pixels
    sigma = fwhm / galaxy.cell / (2.*sqrt(2.*log(2.)))*galaxy.supersampling

    # Compensate for the size of the pixel
    pixel = 1 / (2.*sqrt(2.*log(2.)))  # Assume FWHM of pixel can be seen as a Gaussian. Tricky..
    sigma =  sqrt(sigma**2 - pixel**2)

    # Return the input if sigma = 0.0
    if sigma == 0.0 or isnan(sigma):
        say("Effective sigma is too small for beam smearing. Not applying.", "highlightedred")
        return cube

    starttime = time.time()

    # New kernel
    kernel = arange(ceil(sigma) * 10+1) - ceil(sigma) * 5.
    kernel = array([exp(-1 * i**2 / (2.*sigma**2)) for i in kernel])
    kernel = kernel / sum(kernel)
    kernel = array(kernel, dtype=float128)
            
    # Channels
    channels = arange(cube.shape[0])

    # Run the convolution
    for index in channels:
        beam2.convolve(cube[index, :, :], kernel)
    if verbose:
        print "  %.2f seconds" % (time.time() - starttime)
    
    """
    === debug routines ===
    if plot:
        import pyfits
        from mainmodel import joinback_antialiasing
        cube2 = joinback_antialiasing(cube.copy(), galaxy)
        cube2[galaxy.mask_fitting == 0.0] = 0.0
        pyfits.writeto("with_vxy.fits", cube2.sum(axis=1).astype(float64), clobber=True)
    """
    
    return cube
