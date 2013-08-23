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

    galaxy = functions.velocitydispersion_free_to_fixed(galaxy)

    # Get the observation
    obj    = pyfits.open(galaxy.image[0])[0]
    data   = obj.data
    header = obj.header

    # Set fitting functions to fixed
    galaxy.shift_y_free     = False
    galaxy.v_sys_free       = False
    galaxy.shift_x_free     = False
    galaxy.v_sys_bounds     = ( galaxy.v_sys - galaxy.v_cube_delta / 2., \
                                   galaxy.v_sys + galaxy.v_cube_delta / 2.)

    # Create the r axis
    r = arange(data.shape[2]) - data.shape[2]//2 - galaxy.shift_y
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
        left = data[:, :, :r0+2]
        r = arange(left.shape[2]) - left.shape[2]//2  - galaxy.shift_y
        rnew = r[0]
        galaxy.shift_y += rnew - rold    
        r = arange(left.shape[2]) - left.shape[2]//2  - galaxy.shift_y
        pyfits.writeto("galaxies/%s-left.fits" % name, left, header, clobber=True)
        system("gzip galaxies/%s-left.fits" % name)
        image = ["galaxies/%s-left.fits.gz" % name] 

        # If there are multiple images getting fit, parse those as well
        if len(galaxy.image) > 1:
            for i, imagename in enumerate(galaxy.image[1:]):
                obj = pyfits.open(imagename)[0]
                obj.data = obj.data[:, :, :r0+2]
                obj.writeto("galaxies/%s-left-%s.fits" % (name, i), clobber=True)
                image.append("galaxies/%s-left-%s.fits.gz" % (name, i))
                system("gzip galaxies/%s-left-%s.fits" % (name,i))

        if galaxy.maskname != "":
            obj_mask = pyfits.open(galaxy.maskname)[0]
            pyfits.writeto("galaxies/%s-left-masked.fits" % name, obj_mask.data[:, :, :r0+2], obj_mask.header, clobber=True)
            system("gzip galaxies/%s-left-masked.fits" % name)
            galaxy.maskname = "galaxies/%s-left-masked.fits.gz" % name
        else:
            #galaxy.maskname = "galaxies/%s-masked-left.fits.gz" % name
            galaxy.maskname = "galaxies/%s-left.fits.gz" % name
            
        if galaxy.boundariesname != "":
            obj_mask = pyfits.open(galaxy.boundariesname)[0]
            pyfits.writeto("galaxies/%s-left-boundaries.fits" % name, obj_mask.data[:, :, :r0+2], obj_mask.header, clobber=True)
            system("gzip galaxies/%s-left-boundaries.fits" % name)
            galaxy.boundariesname = "galaxies/%s-left-boundaries.fits.gz" % name
        else:
            #galaxy.boundariesname = "galaxies/%s-boundaries-left.fits.gz" % name
            galaxy.boundariesname = "galaxies/%s-left.fits.gz" % name
            
    else:
        print "Warning, can't find a negative r anywhere in your dataset!"
        raise SystemExit
    
    
    # Save to file
    galaxy.name  = "%s-left" % name
    galaxy.halforwhole = "half"
    galaxy.warp_theta_bounds = (0, 2*pi)
    galaxy.image = image

    galaxy.PA_function = 1

    galaxy.boundariesname = "galaxies/%s-left-boundaries.fits.gz" % name
    galaxy.maskname = "galaxies/%s-left-boundaries.fits.gz" % name
    galaxy.image = ["galaxies/%s-left-boundaries.fits.gz" % name]
    galaxy.velocitydispersion_function = 4
    galaxy.inclination_function = 1
    galaxy.inclination_bounds = (87.0, 90.0)
    galaxy.PA_bounds = (178.0, 182.0)
    galaxy.accuracy = 3.0

    galaxy.save_ini("galaxies/%s-left.ini" % name)

    return

def getright(parameterfile):
    """Split the cube and extract the left side"""

    # Get the galaxy parametesr
    galaxy = parameters.Galaxy(parameterfile)

    galaxy = functions.velocitydispersion_free_to_fixed(galaxy)

    # Get the observation
    obj    = pyfits.open(galaxy.image[0])[0]
    data   = obj.data
    header = obj.header


    # Set fitting functions to fixed
    galaxy.shift_y_free     = False
    galaxy.v_sys_free       = False
    galaxy.shift_x_free     = False
    galaxy.v_sys_bounds     = ( galaxy.v_sys - galaxy.v_cube_delta / 2., \
                                   galaxy.v_sys + galaxy.v_cube_delta / 2.)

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
        system("gzip galaxies/%s-right.fits" % name)
        image = ["galaxies/%s-right.fits.gz" % name] 

        # If there are multiple images getting fit, parse those as well
        if len(galaxy.image) > 1:
            for i, imagename in enumerate(galaxy.image[1:]):
                obj = pyfits.open(imagename)[0]
                obj.data = obj.data[:, :, r0:]
                obj.writeto("galaxies/%s-right-%s.fits" % (name, i), clobber=True)
                system("gzip galaxies/%s-right-%s.fits" % (name,i))
                image.append("galaxies/%s-right-%s.fits.gz" % (name, i))

        if galaxy.maskname != "":
            obj_mask = pyfits.open(galaxy.maskname)[0]
            pyfits.writeto("galaxies/%s-right-masked.fits" % name, obj_mask.data[:, :, r0:], obj_mask.header, clobber=True)
            galaxy.maskname = "galaxies/%s-right-masked.fits.gz" % name
            system("gzip galaxies/%s-right-masked.fits" % name)
        else:
            galaxy.maskname = "galaxies/%s-right.fits.gz" % name

        if galaxy.boundariesname != "":
            obj_mask = pyfits.open(galaxy.boundariesname)[0]
            pyfits.writeto("galaxies/%s-right-boundaries.fits" % name, obj_mask.data[:, :, r0:], obj_mask.header, clobber=True)
            galaxy.boundariesname = "galaxies/%s-right-boundaries.fits.gz" % name
            system("gzip galaxies/%s-right-boundaries.fits" % name)
        else:
            
            #galaxy.boundariesname = "galaxies/%s-right-boundaries.fits.gz" % name
            galaxy.boundariesname = "galaxies/%s-right.fits.gz" % name

    else:
        print "Warning, can't find a negative r anywhere in your dataset!"
        raise SystemExit
    
    
    # Save to file
    galaxy.name  = "%s-right" % name
    galaxy.halforwhole = "half"
    galaxy.warp_theta_bounds = (0, 2*pi)
    galaxy.image = image

    galaxy.boundariesname = "galaxies/%s-right-boundaries.fits.gz" % name
    galaxy.maskname = "galaxies/%s-right-boundaries.fits.gz" % name
    galaxy.image = ["galaxies/%s-right-boundaries.fits.gz" % name]
    galaxy.velocitydispersion_function = 4
    galaxy.PA_function = 1
    galaxy.inclination_function = 1
    galaxy.inclination_bounds = (87.0, 90.0)
    galaxy.PA_bounds = (178.0, 182.0)
    galaxy.accuracy = 3.0
    galaxy.save_ini("galaxies/%s-right.ini" % name)
    return

def process(parameterfile):
    """Extract both sides"""

    getleft(parameterfile)
    getright(parameterfile)

    return

#filenames = "ESO115-G021.ini  ESO138-G014.ini  ESO146-G014.ini  ESO274-G001.ini  IC2531.ini  IC5052.ini  IC5249.ini  UGC7321.ini".split()

#filenames = "test01-fitting.ini  test02-fitting.ini  test03-fitting.ini".split()
filenames = ["UGC7321.ini"]
filenames = ["ESO138-G014.ini"]

for filename in sys.argv[1:]:
    process("results/%s" % filename)


