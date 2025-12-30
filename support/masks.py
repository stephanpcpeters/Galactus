"""Tools for applying masks tool the model"""

from . import beam
from astropy.io import fits as pyfits
from .mainmodel import carthesian_coordinates, cylindrical_coordinates,\
    get_maxr
from numpy import array, zeros, sum, isnan, ones, float64

try:
    from numpy import float128
except (ImportError, AttributeError):
    from numpy import float64 as float128
    import warnings
    warnings.warn("float128 not available, using float64")

def depricated__create_planefittingmask(galaxy):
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
    VXY  = zeros((galaxy.v_cube_N, galaxy.supersampling*(galaxy.height + 2*galaxy.padding), \
                      galaxy.supersampling*(galaxy.width + 2*galaxy.padding)), dtype=float128)

    # Put the fittingmask in
    if galaxy.supersampling == 1:
        VXY[:, galaxy.padding:-galaxy.padding, galaxy.padding:-galaxy.padding] = galaxy.mask_fitting
    elif galaxy.supersampling == 2:
        VXY[:,galaxy.padding*galaxy.supersampling:-galaxy.padding*galaxy.supersampling:galaxy.supersampling, \
                  galaxy.padding*galaxy.supersampling:-galaxy.padding*galaxy.supersampling:galaxy.supersampling] = galaxy.mask_fitting

        VXY[:,galaxy.padding*galaxy.supersampling+1:-galaxy.padding*galaxy.supersampling:galaxy.supersampling, \
                  galaxy.padding*galaxy.supersampling:-galaxy.padding*galaxy.supersampling:galaxy.supersampling] = galaxy.mask_fitting

        VXY[:,galaxy.padding*galaxy.supersampling:-galaxy.padding*galaxy.supersampling:galaxy.supersampling, \
                  galaxy.padding*galaxy.supersampling+1:-galaxy.padding*galaxy.supersampling:galaxy.supersampling] = galaxy.mask_fitting

        VXY[:,galaxy.padding*galaxy.supersampling+1:-galaxy.padding*galaxy.supersampling:galaxy.supersampling, \
                  galaxy.padding*galaxy.supersampling+1:-galaxy.padding*galaxy.supersampling:galaxy.supersampling] = galaxy.mask_fitting

    else:
        print("Error, supersampling beyond 2 currently unsupported")
        raise


    # Smooth this with the beam
    if not (galaxy.beam == False):
	   VXY = 1.0*( beam.smooth_cube(VXY.astype(float128), galaxy, galaxy.beam[0]) > 0.0)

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
    del x,y,i,z

    # Create the template for the new mask
    mask = zeros(shape)

    # Get the old mask
    VYX = galaxy.mask_VYX
    m   = galaxy.mask_VYX.sum(axis=0) > 0
    for i in range(mask.shape[2]):
        mask[:,:,i] = m
    del m, VYX

    # Set the mask
    galaxy.mask_ZYX = mask
    
    return galaxy

def get_mask_from_maskedcube(galaxy):
    """Open an exisiting cube and use its mask"""

    try:
        cube = pyfits.open(galaxy.maskname)[0].data
        mask = 1.0*(isnan(cube) == 0)
        print("Succesfully loaded mask")
    except:
        print("Unable to apply mask")
        mask = None

    return mask
