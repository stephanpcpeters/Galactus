#!/usr/bin/python

"""Apply the XY mask to a radio cube"""

from sys import argv
import numpy as np
import pyfits
from createXYmask import findbasename
from os.path import exists

def point_inside_polygon(x,y,poly):
    """Check if a point is inside a polygon

    taken from http://www.ariel.com.au/a/python-point-int-poly.html
    """

    n = len(poly)
    inside =False

    p1x,p1y = poly[0]
    for i in range(n+1):
        p2x,p2y = poly[i % n]
        if y > min(p1y,p2y):
            if y <= max(p1y,p2y):
                if x <= max(p1x,p2x):
                    if p1y != p2y:
                        xinters = (y-p1y)*(p2x-p1x)/(p2y-p1y)+p1x
                    if p1x == p2x or x <= xinters:
                        inside = not inside
        p1x,p1y = p2x,p2y

    return inside

def createmaskedcube(filename):
    """Main routine. Takes the mask and applies it to the data"""

    # Names
    name = findbasename(filename)
    regionname = "%s.XY" % name
    outname  = "%s.fits" % name

    # Check if the file exists
    assert exists(filename), "Cube file not found!"
    assert exists(regionname), "Region file not found!"

    # Open the cube
    obj = pyfits.open(filename)[0]
    header = obj.header
    data   = obj.data
    del obj

    # Create the XY mask
    maskXY = np.zeros((data.shape[1], data.shape[2]))
    
    # Get the lines
    polygons = eval(open(regionname).read())

    # Run over the points and check if they are inside a polygon
    for polygon in polygons:
        print polygon
        for x in range(maskXY.shape[0]):
            for y in range(maskXY.shape[1]):
                if not maskXY[x,y]:
                    # Note, we use x+1 and y+1 as DS9 polygons starts at
                    #  (1,1) and not (0,0)
                    maskXY[x,y] = point_inside_polygon(y+2,x+2,polygon)
                    
    # Set these pixels to NAN in the mask
    for i in range(data.shape[0]):
        data[i,:,:][maskXY == 1] = np.nan

    # Store to disk
    pyfits.writeto(outname, data, header, clobber=True)
    return

filename = argv[1]
createmaskedcube(filename)
