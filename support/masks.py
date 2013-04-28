"""Tools for applying masks tool the model"""

import beam
import pyfits
from mainmodel import carthesian_coordinates, cylindrical_coordinates,\
    get_maxr
from numpy import array, zeros, sum, isnan, float128

def create_planefittingmask(galaxy):
    """Mask the central plane of the image"""

    mask = zeros((galaxy.v_cube_N, galaxy.height, galaxy.width))
    mask[:, mask.shape[1]/2, :] = 1
    galaxy.mask_fitting = mask

    return galaxy

def convert_fittingmask_to_VXYmask(galaxy):
    """Convert the fitting mask into another mask"""
    
    # Check if there actually is a fitting mask
    if galaxy.mask_fitting == None:
        galaxy.mask_VYX = None
        return galaxy

    # Placeholder
    VXY  = zeros((galaxy.v_cube_N, galaxy.height + 2*galaxy.padding, galaxy.width + 2*galaxy.padding))

    # Put the fittingmask in
    VXY[:,galaxy.padding:-galaxy.padding, galaxy.padding:-galaxy.padding] = galaxy.mask_fitting

    # Smooth this
    if not galaxy.beam == False:
	VXY = 1.0*(beam.smooth_cube(array(VXY, dtype=float128), galaxy, galaxy.beam[0]) > 0.01)

    # Store
    galaxy.mask_VYX = VXY


    return galaxy

def convert_VXYmask_to_ZYXmask(galaxy):
    """Make a XYZ mask based on the VXY mask"""

    # If no mask, then no mask
    if galaxy.mask_VYX == None:
        galaxy.mask_ZYX = None
        return galaxy

    x,y,z,i,shape = carthesian_coordinates(galaxy, verbose=False, padding=galaxy.padding, applymask=False)

    # Create the template for the new mask
    mask = zeros(shape)
    del x,y,z,i

    # Get the old mask
    VYX = galaxy.mask_VYX
    m   = 1 * (sum(VYX, axis=0) > 0)
    for i in range(mask.shape[2]):
        mask[:,:,i] = m
    del m, VYX


    # Create the coordinate system
    #x, y, z, i = carthesian_coordinates(galaxy, verbose=False, padding=0)
    
    # Generate the cylindrical system
    #r, theta = cylindrical_coordinates(x, y, verbose=False)

    #mask[r > get_maxr(galaxy)] = 0

    # Set the mask
    galaxy.mask_ZYX = mask
    
    return galaxy

def get_mask_from_maskedcube(galaxy):
    """Open an exisiting cube and use its mask"""

    try:
        cube = pyfits.open(galaxy.maskname)[0].data
        mask = 1*(isnan(cube) == 0)
        print "Succesfully loaded mask"
    except:
        print "Unable to apply mask"
        mask = None

    return mask
