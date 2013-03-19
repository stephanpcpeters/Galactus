#!/usr/bin/python

"""support.io deals with all input / output tasks"""

import pyfits
import pylab
from numpy import *

def say(text, color="gray"):
    
    if color == "gray" or color == "grey":
        print '\033[1;30m%s\033[1;m' % text
    elif color == "red":
        print '\033[1;31m%s\033[1;m' % text
    elif color == "green":
        print '\033[1;32m%s\033[1;m' % text
    elif color == "yellow":
        print '\033[1;33m%s\033[1;m' % text
    elif color == "blue":
        print '\033[1;34m%s\033[1;m' % text
    elif color == "magenta":
        print '\033[1;35m%s\033[1;m' % text
    elif color == "cyan":
        print '\033[1;36m%s\033[1;m' % text
    elif color == "white":
        print '\033[1;37m%s\033[1;m' % text
    elif color == "crimson":
        print '\033[1;38m%s\033[1;m' % text
    elif color == "highlightedred":
        print '\033[1;41m%s\033[1;m' % text
    elif color == "highlightedgreen":
        print '\033[1;42m%s\033[1;m' % text
    elif color == "highlightedbrown":
        print '\033[1;43m%s\033[1;m' % text
    elif color == "highlightedblue":
        print '\033[1;44m%s\033[1;m' % text
    elif color == "highlightedmagenta":
        print '\033[1;45m%s\033[1;m' % text
    elif color == "highlightedcyan":
        print '\033[1;46m%s\033[1;m' % text
    elif color == "highlightedgray" or color == "highlightedgrey":
        print '\033[1;47m%s\033[1;m' % text
    elif color == "highlightedcrimson":
        print '\033[1;48m%s\033[1;m' % text
    else:
        say("Unrecognised color: %s" % color, color="highlightedcrimson")
        raise

    return

def plotflaring(r, v0, PVobj, name=""):

    r = r[v0 > 0]
    v0 = v0[v0 > 0] 

    pylab.clf()
    pylab.title("Flaring")
    pylab.plot(r,v0, 'x',color="red")
    
    try:
        pylab.plot(PVobj.flaring_x,PVobj.flaring_y*PVobj.cell, color="blue")
        pylab.plot(-1*PVobj.flaring_x,PVobj.flaring_y*PVobj.cell, color="blue")
    except:
        pass

    pylab.xlabel("radius (arcsec)")
    pylab.ylabel("z0 (arcsec)")
    pylab.savefig("plots/%s-flaring.png" % PVobj.name)

    return

def plotresults(r, A, v0, sigma, PVobj, name=""):

    v = PVobj.v
    PV = PVobj.PV

    # Create the coordinates for the PV diagram later on
    # (do it here before the masks destroy r)
    vv,pp = meshgrid(r,v)

    # Mask the inner couple of points
    A     = A[abs(r) > 4]
    v0    = v0[abs(r) > 4]
    sigma = sigma[abs(r) > 4]
    r     = r[abs(r) > 4]

    # Mask the outer points
    r     = r[A > 1e15]
    v0    = v0[A > 1e15]
    sigma = sigma[A > 1e15]
    A     = A[A > 1e15]

    # Plot
    pylab.clf()
    pylab.xlabel("position (pixels)")
    pylab.ylabel("column density (atoms/cm$^2$)")
    pylab.plot(r,A,"x",color="red")
    try:
        pylab.plot(PVobj.surfacedensity_x,PVobj.surfacedensity_y, color="blue")
        pylab.plot(-1*PVobj.surfacedensity_x,PVobj.surfacedensity_y, color="blue")
    except:
        pass
    pylab.savefig("plots/%s-rA.png" % name)

    pylab.clf()
    pylab.xlabel("position (pixels)")
    pylab.ylabel("v (km/s)")
    pylab.contour(vv,pp,PV,12,cmap=pylab.cm.gray)
    pylab.plot(r,v0,'x',color="red")
    try:
        pylab.plot(PVobj.rotationcurve_x,-1*PVobj.rotationcurve_y,  color="blue")
        pylab.plot(PVobj.rotationcurve_x * -1,PVobj.rotationcurve_y,  color="blue")
    except:
        pass
    pylab.savefig("plots/%s-rv0.png" % name)

    pylab.clf()
    pylab.xlabel("position (pixels)")
    pylab.ylabel("dispersion (km/s)")
    pylab.plot(r,sigma, "x", color="red")
    try:
        pylab.plot(PVobj.velocitydispersion_x, PVobj.velocitydispersion_y, color="blue")
        pylab.plot(PVobj.velocitydispersion_x * -1, PVobj.velocitydispersion_y, color="blue")
    except:
        pass
    pylab.savefig("plots/%s-rsigma.png" % name)
    return


