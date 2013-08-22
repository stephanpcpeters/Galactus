#!/usr/bin/python

"""Considering that the program has a very hard time fitting data under beams, let's turn things around. 
   If we rescale the data to have a pixel size of one BMAJ, that should be enough. Right?"""

from numpy import zeros, floor
from numpy.random import rand
from sys import argv
from os import system
import pyfits

def regrid(filename):
    """Regrid a single file"""
    
    system("rm -fr a.mir a.fits b.fits b.mir out.mir")

    # Get the data
    obj = pyfits.open(filename)[0]
    header = obj.header

    del(header["CD1_1"])
    del(header["CD1_2"])
    del(header["CD2_1"])
    del(header["CD2_2"])
    
    # Set all reference pixels to one
    header["CRPIX1"] = 0.0
    header["CRPIX2"] = 0.0
    header["CDELT1"] = abs(float(header["CDELT1"]))
    header["CDELT2"] = abs(float(header["CDELT2"]))
    obj.writeto("a.fits", clobber=True)
    


    # Set up the new image
    a = header["CDELT1"] / header["BMAJ"]
    b = header["CDELT2"] / header["BMAJ"]
    obj.data = rand(obj.data.shape[0], floor(obj.data.shape[1]*b), floor(obj.data.shape[2]*a))

    header["CDELT1"] = header["BMAJ"]
    header["CDELT2"] = header["BMAJ"]
    obj.writeto("b.fits", clobber=True)


    # Convert all to miriad
    system("fits in=a.fits out=a.mir op=xyin")
    system("fits in=b.fits out=b.mir op=xyin")

    # Regrid
    system("regrid in=a.mir out=out.mir tin=b.mir")

    # Save back to fits
    system("fits in=out.mir out=%s op=xyout" % filename.split("/")[-1])
    return


for filename in argv[1:]:
    regrid(filename)
