#!/usr/bin/python

from sys import argv
import pyfits
from numpy import *

def process(filename, threshold):

    # Get the data
    obj = pyfits.open(filename)[0]

    # Get the beam
    beam = 3600. * float(obj.header["BMAJ"])

    # Get the data
    data = 606000 / beam**2 * obj.data

    # Get rid of stokes
    if len(data.shape) == 4:
        data = data[0,:,:,:]

    # Nax along the minor axis
    PV = data.max(axis=1)
    mask_bounds = zeros(PV.shape)
    mask_fit    = zeros(PV.shape)

    # Figure out if data is receding or approaching
    v = sum(sum(data, axis=1), axis=1)
    if sum(v[:floor(len(v)/2.)]) > sum(v[floor(len(v)/2.):]):
        print "> Approaching side"
        flip = False
    else:
        print "> Receding side"
        flip = True
    del v

    # Run over the data and always select the first x channels past threshold
    if flip:
        PV = PV[::-1, :]

    for i in arange(PV.shape[1]):

        for j in arange(PV.shape[0]):

            if PV[j, i] >= threshold:
                mask_bounds[(j+2):, i] = 1
                mask_fit[(j+2):, i] = 1
                break
    if flip:
        PV = PV[::-1, :]
        mask_fit = mask_fit[::-1, :]
        mask_bounds = mask_bounds[::-1, :]
        
    cube_bounds = data.copy()
    cube_fit    = data.copy()

    for plane in arange(cube_bounds.shape[1]):
        cube_bounds[:, plane, :] = mask_bounds
        cube_fit[:, plane, :]    = mask_fit

    data_bounds = data.copy()
    data_bounds[cube_bounds == 1] = nan
    data_fit = data.copy()
    data_fit[cube_fit == 1] = nan
    
    basename = filename.split("/")[-1][:-5]

    pyfits.writeto("%s-30K-bounds.fits" % basename, data_bounds, obj.header, clobber=True)
    pyfits.writeto("%s-30K-fit.fits" % basename, data_fit, obj.header, clobber=True)

    import pylab
    pylab.subplot(121)
    pylab.imshow(PV, origin='lower')
    pylab.colorbar()
    pylab.subplot(122)
    PV[mask_fit == 1] = nan
    pylab.imshow(PV, origin='lower')
    pylab.colorbar()
    pylab.show()

    return


if __name__ == "__main__":
    
    if len(argv) != 3:
        print "Usage: %s filename threshold" % argv[0]
        raise SystemExit

    filename = argv[1]
    threshold = float(argv[2])

    process(filename, threshold)
