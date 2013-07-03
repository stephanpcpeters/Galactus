#!/usr/bin/python

import sys
sys.path.append("../..")

from os import system
from os.path import exists
from support import parameters, functions
from scipy.optimize import leastsq
from support.spline import all_to_spline
from scipy.interpolate import interp1d
import pyfits
import pylab
from numpy import sum,nan,  zeros, isnan, float, int, arange, array, float64, sqrt, pi, exp, sign, meshgrid, mgrid, amax, amin
from os import chdir
chdir("../..")




def load_galaxies(galaxyname):
    """Load both galaxies from the results files"""

    print "Loading sides for galaxy %s" % galaxyname

    left = parameters.Galaxy("results/%s-left.ini" % galaxyname)
    right = parameters.Galaxy("results/%s-right.ini" % galaxyname)
    
    return left, right

def smooth1d(a):
    a = array(a)
    b        = zeros(len(a))
    b[:]     = 0.5 * a[:]
    b[:-1]  += 0.25 * a[1:]
    b[1:]   += 0.25 * a[:-1]
    b[0]     = 2./3 * a[0] + 1./3 * a[1]
    b[-1]    = 2./3 * a[-1] + 1./3 * a[-2]
    return b

def join_profiles(a, b, view=False):
    """Smooth the profiles and combine them"""

    master = smooth1d(a) * 0.5 + smooth1d(b) * 0.5

    if view:
        pylab.plot(a, "x", color="red")
        pylab.plot(b, "x", color="blue")

        pylab.plot(smooth1d(a),  color="red")
        pylab.plot(smooth1d(b),  color="blue")

        pylab.plot(master, linestyle="--", color="black")

        pylab.show()

    return list(master)

def create_common(left, right):
    """Create a common Galaxy parameterset"""

    # smooth & join all
    left.rotationcurve_y      = right.rotationcurve_y      = join_profiles(left.rotationcurve_y, right.rotationcurve_y)
    left.surfacedensity_y     = right.surfacedensity_y     = join_profiles(left.surfacedensity_y, right.surfacedensity_y)
    left.flaring_y            = right.flaring_y            = join_profiles(left.flaring_y, right.flaring_y)
    left.velocitydispersion_y = right.velocitydispersion_y = join_profiles(left.velocitydispersion_y, right.velocitydispersion_y)

    return left, right


def mask_part(galaxy):
    """Mask a galaxy"""
    
    data = galaxy.referenceimage[0].copy()

    # Create the coordinate grid
    axis_x = arange(data.shape[2]) - data.shape[2] / 2  - galaxy.shift_y
    axis_v = arange(galaxy.v_cube_N) * galaxy.v_cube_delta + galaxy.v_cube_delta / 2. \
        - galaxy.v_cube_N * galaxy.v_cube_delta / 2.
   
    if galaxy.shift_y > 10: # assume left side
        axis_v = -axis_v
    
    # create a meshgrid
    x, v = meshgrid(axis_x, axis_v)
    print galaxy.name

    hdr = pyfits.open(galaxy.image[0])[0].header
   

    # ------------------------ BOUNDARIES --------------------------------
    f = interp1d([0]+list(galaxy.rotationcurve_x),[0] + list(array(galaxy.rotationcurve_y) - 2*galaxy.v_cube_delta))
    a = f(abs(x))

    data = galaxy.referenceimage[0].copy()
    m = a>=v
    for i in arange(data.shape[1]):
        data[:,i,:][m] = nan
    data[data == 0] = nan
    print "Masking for boundaries: %.1f per cent of cube is blanked" % (100.0 * sum(1*isnan(data)) / data.shape[0] / data.shape[1] / data.shape[2])
    pyfits.writeto("galaxies/%s-boundaries.fits" % galaxy.name, data, hdr, clobber=True)
    system("gzip galaxies/%s-boundaries.fits " % galaxy.name)
    galaxy.maskname = "galaxies/%s-boundaries.fits.gz" % galaxy.name





    # ------------------------ MASK --------------------------------
    f = interp1d([0]+list(galaxy.rotationcurve_x),[0] + list(array(galaxy.rotationcurve_y) - 3*galaxy.v_cube_delta))
    a = f(abs(x))

    data = galaxy.referenceimage[0].copy()
    m = a>=v
    for i in arange(data.shape[1]):
        data[:,i,:][m] = nan
    data[data == 0] = nan
    print "Masking for fit region: %.1f per cent of cube is blanked" % (100.0 * sum(1*isnan(data)) / data.shape[0] / data.shape[1] / data.shape[2])
    pyfits.writeto("galaxies/%s-mask.fits" % galaxy.name, data, hdr,clobber=True)
    system("gzip galaxies/%s-mask.fits " % galaxy.name)
    galaxy.boundariesname = "galaxies/%s-mask.fits.gz" % galaxy.name

    # Velocity dispersion free
    galaxy.velocitydispersion_function = 4

    # Save both optically thin and thick cases
    name = galaxy.name
    galaxy.T_spin = None
    galaxy.name = "%s-thin" % name
    galaxy.save_ini("galaxies/%s.ini" % galaxy.name)
    galaxy.T_spin = 100
    galaxy.name = "%s-100" % name
    galaxy.save_ini("galaxies/%s.ini" % galaxy.name)


    return

def process(galaxyname):
    """Main routines"""

    # Get the left and right side results
    left, right = load_galaxies(galaxyname)

    # Create an average masterset
    left, right = create_common(left, right)

    # Rename everything
    left.name = "pass3-%s" % left.name
    right.name = "pass3-%s" % right.name

    # Mask both sides and save
    mask_part(left)
    mask_part(right)

    return



if __name__ == "__main__":
    
    for galaxyname in sys.argv[1:]:
        process(galaxyname)
