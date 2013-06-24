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
from numpy import sum, isnan, float, int, arange, array, float64, sqrt, pi, exp, sign, meshgrid, mgrid, amax, amin
from os import chdir
chdir("../..")




def getleft(parameterfile):
    """Split the cube and extract the left side"""

    # Get the galaxy parametesr
    galaxy = parameters.Galaxy(parameterfile)
    galaxy = all_to_spline(galaxy)

    galaxy = functions.velocitydispersion_free_to_fixed(galaxy)

    # Get the observation
    obj    = pyfits.open(galaxy.image[0])[0]
    data   = obj.data
    header = obj.header

    # Set fitting functions to fixed
    galaxy.shift_y_free     = False
    galaxy.vsys_free        = False
    galaxy.shift_x_free     = False

    # Create the r axis
    r = arange(data.shape[2]) - data.shape[2]/2 - galaxy.shift_y
    rold = r[0]
    # Find left hand side
    r0 = None
    for ri, val in enumerate(r):
        if val <= 0:
            r0 = ri
        else:
            break

    name = galaxy.name

    # Select the data
    if not r0 is None:
        left = data[:, :, :r0+1]
        r = arange(left.shape[2]) - left.shape[2]/2  - galaxy.shift_y
        rnew = r[0]
        galaxy.shift_y += rnew - rold    
        r = arange(left.shape[2]) - left.shape[2]/2  - galaxy.shift_y
        pyfits.writeto("galaxies/%s-left.fits" % name, left, header, clobber=True)
        image = ["galaxies/%s-left.fits.gz" % name] 

        # If there are multiple images getting fit, parse those as well
        if len(galaxy.image) > 1:
            for i, imagename in enumerate(galaxy.image[1:]):
                obj = pyfits.open(imagename)[0]
                obj.data = obj.data[:, :, :r0+1]
                obj.writeto("galaxies/%s-left-%s.fits" % (name, i), clobber=True)
                image.append("galaxies/%s-left-%s.fits.gz" % (name, i))

        if galaxy.maskname != "":
            obj_mask = pyfits.open(galaxy.maskname)[0]
            pyfits.writeto("galaxies/%s-masked-left.fits" % name, obj_mask.data[:, :, :r0+1], obj_mask.header, clobber=True)
            galaxy.maskname = "galaxies/%s-masked-left.fits" % name

        if galaxy.boundariesname != "":
            obj_mask = pyfits.open(galaxy.boundariesname)[0]
            pyfits.writeto("galaxies/%s-boundaries-left.fits" % name, obj_mask.data[:, :, :r0+1], obj_mask.header, clobber=True)
        galaxy.boundariesname = "galaxies/%s-left-boundaries.fits.gz" % name

    else:
        print "Warning, can't find a negative r anywhere in your dataset!"
        raise SystemExit
    
    
    # Save to file
    galaxy.name  = "%s-left" % name
    galaxy.halforwhole = "half"
    galaxy.warp_theta_bounds = (0, 2*pi)
    galaxy.image = image

    galaxy.v_sys_free = "False"
    galaxy.pa_function = 1
    galaxy.inclination_function = 1

    galaxy.save_ini("galaxies/%s-left.ini" % name)

    return

def getright(parameterfile):
    """Split the cube and extract the left side"""

    # Get the galaxy parametesr
    galaxy = parameters.Galaxy(parameterfile)
    galaxy = all_to_spline(galaxy)

    galaxy = functions.velocitydispersion_free_to_fixed(galaxy)

    # Get the observation
    obj    = pyfits.open(galaxy.image[0])[0]
    data   = obj.data
    header = obj.header


    # Set fitting functions to fixed
    galaxy.shift_y_free     = False
    galaxy.vsys_free        = False
    galaxy.shift_x_free     = False

    # Create the r axis
    r = arange(data.shape[2]) - data.shape[2]/2 - galaxy.shift_y
    rold = r[-1]
    # Find left hand side
    r0 = None
    for ri, val in enumerate(r):
        if val <= 0:
            r0 = ri
        else:
            break

    name = galaxy.name

    # Select the data
    if not r0 is None:

        # Create the first image
        right = data[:, :, r0:]
        r = arange(right.shape[2]) - right.shape[2]/2  - galaxy.shift_y
        rnew = r[-1]
        galaxy.shift_y += rnew - rold    
        r = arange(right.shape[2]) - right.shape[2]/2  - galaxy.shift_y
        pyfits.writeto("galaxies/%s-right.fits" % name, right, header, clobber=True)
        image = ["galaxies/%s-right.fits.gz" % name] 

        # If there are multiple images getting fit, parse those as well
        if len(galaxy.image) > 1:
            for i, imagename in enumerate(galaxy.image[1:]):
                obj = pyfits.open(imagename)[0]
                obj.data = obj.data[:, :, r0:]
                obj.writeto("galaxies/%s-right-%s.fits" % (name, i), clobber=True)
                image.append("galaxies/%s-right-%s.fits" % (name, i))

        if galaxy.maskname != "":
            obj_mask = pyfits.open(galaxy.maskname)[0]
            pyfits.writeto("galaxies/%s-masked-right.fits" % name, obj_mask.data[:, :, r0:], obj_mask.header, clobber=True)
            galaxy.maskname = "galaxies/%s-masked-right.fits" % name

        if galaxy.boundariesname != "":
            obj_mask = pyfits.open(galaxy.boundariesname)[0]
            pyfits.writeto("galaxies/%s-boundaries-right.fits" % name, obj_mask.data[:, :, r0:], obj_mask.header, clobber=True)
        galaxy.boundariesname = "galaxies/%s-right-boundaries.fits.gz" % name

    else:
        print "Warning, can't find a negative r anywhere in your dataset!"
        raise SystemExit
    
    
    # Save to file
    galaxy.name  = "%s-right" % name
    galaxy.halforwhole = "half"
    galaxy.warp_theta_bounds = (0, 2*pi)
    galaxy.image = image
    galaxy.v_sys_free = "False"
    galaxy.pa_function = 1
    galaxy.inclination_function = 1
    galaxy.save_ini("galaxies/%s-right.ini" % name)
    return

def process(parameterfile):
    """Extract both sides"""

    getleft(parameterfile)
    getright(parameterfile)

    return

filenames = "ESO115-G021.ini  ESO138-G014.ini  ESO146-G014.ini  ESO274-G001.ini  IC2531.ini  IC5052.ini  IC5249.ini  UGC7321.ini".split()

#filenames = "test01-fitting.ini  test02-fitting.ini  test03-fitting.ini  test04-fitting.ini".split()
#filenames = ["UGC7321.ini"]

for filename in filenames:
    process("results/%s" % filename)


