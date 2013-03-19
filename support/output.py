#!/usr/bin/python

"""Contains the function that can output the data"""


from scipy.interpolate import interp1d
import pylab
import pyfits
from mainmodel import get_maxr
import functions
from numpy import *
from os.path import exists
from os import system

def plot_moment0(intensities, galaxy):
    """Plot the moment 0 map"""

    pylab.clf()

    data = sum(intensities, axis=0)
    #data[data < 0.01] = nan
    pylab.title("Moment 0")
    pylab.imshow(data)
    pylab.colorbar()
    pylab.savefig("results/%s-moment0.png" % galaxy.name)
    #pylab.savefig("results/%s-moment0.eps" % galaxy.name)
    #pylab.savefig("results/%s-moment0.pdf" % galaxy.name)
    pylab.close('all')
    
    return

def plot_moment1(T, galaxy):
    
    pylab.clf()

    # Get the velocity axis
    vaxis = arange(galaxy.v_cube_N) * galaxy.v_cube_delta + galaxy.v_cube_min

    Tv = zeros(T.shape)
    for i, vi in enumerate(vaxis):
        Tv[i, :, :] = vi * T[i, :, :]
        
    Tv = sum(Tv, axis=0)
    T = sum(T, axis=0)
    img = Tv / T
    

    img[T < 1] = nan

    pylab.title("Moment 1")
    pylab.imshow(img)
    pylab.colorbar()
    pylab.savefig("results/%s-moment1.png" % galaxy.name)
    #pylab.savefig("results/%s-moment1.eps" % galaxy.name)
    #pylab.savefig("results/%s-moment1.pdf" % galaxy.name)
    pylab.close('all')
    return
    
  
def plot_moment2(T, galaxy):
    
    pylab.clf()

    # Get the velocity axis
    vaxis = arange(galaxy.v_cube_N) * galaxy.v_cube_delta + galaxy.v_cube_min

    Tv = zeros(T.shape)
    for i, vi in enumerate(vaxis):
        Tv[i, :, :] = vi * T[i, :, :]
        
    Tva = sum(Tv, axis=0)
    Ta = sum(T, axis=0)
    M1 = Tva / Ta
    # Only M1 now..


    Tvm = zeros(T.shape)
    for i, vi in enumerate(vaxis):
        Tvm[i, :,:] = (-1.*M1 + vi)**2 * T[i,:,:]
    Tvma = sum(Tvm, axis=0)
    M2 = Tvma / Ta
    M2 = sqrt(M2)



    data = sum(T, axis=0)
    M2[data < 1] = nan

 
    pylab.title("Moment 2")
    pylab.imshow(M2)
    pylab.colorbar()
    pylab.savefig("results/%s-moment2.png" % galaxy.name)
    #pylab.savefig("results/%s-moment2.eps" % galaxy.name)
    #pylab.savefig("results/%s-moment2.pdf" % galaxy.name)
    pylab.close('all')
 

    return
      

def plot_errorprogression(error, galaxy):
    """Plot the progress of the fitting"""

    # Try to get the old errors
    try:
        olderrors = eval(open("results/%s-errors.txt" % galaxy.name).read())
    except:
        olderrors = [[],[]]
        pass

    x,y = olderrors

    # Append the errors
    y.append(error)
    if len(x) == 0:
        x.append( 0)
    else:
        x.append(x[-1] + 1.0 / (len(galaxy.get_free_params()) + 1))


    # Store to file
    f = open("results/%s-errors.txt" % galaxy.name,"w")
    f.write(repr([x,y]))
    f.close()

    N = len(galaxy.get_free_params())

    if (galaxy.fitting_counter % N) == 0:
        # Clip annoyingly high nan masked points
        x = array(x)
        y = array(y)
        x = x[y < 1e42]
        y = y[y < 1e42]
    

        # Plot
        pylab.clf()

        pylab.semilogy(x,y)
        pylab.xlabel("iteration number")
        pylab.ylabel("error")

        pylab.savefig("results/%s-errors.png" % galaxy.name)
        #pylab.savefig("results/%s-errors.eps" % galaxy.name)
        #pylab.savefig("results/%s-errors.pdf" % galaxy.name)

        pylab.close('all')
    return

def plot_interpolated(galaxy):
    """Plot the interpolated functions"""

    if galaxy.output_radius_rotationcurve:
        plot_radius_rotationcurve(galaxy)

    if galaxy.output_radius_surfacedensity:
        plot_radius_surfacedensity(galaxy)

    if galaxy.output_radius_flaring:
        plot_radius_flaring(galaxy)

    if galaxy.output_radius_velocitydispersion:
        plot_radius_velocitydispersion(galaxy)

    plot_radius_warp(galaxy)

    return


def plot_radius_warp(galaxy):


    # Extract the rotation curve
    x = arange(0, get_maxr(galaxy), 0.1)
    z = array([0 for i in range(len(x))])
    y = functions.warp(galaxy, x, z)

    # Scaling
    arcsec = galaxy.cell               
    kpc    = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22

    # Initiate the figure
    fig = pylab.figure()
    pylab.clf()


    ax1 = fig.add_subplot(111)
    ax1.plot(x*arcsec,y*arcsec,label="fit")
    ax1.set_ylabel("z0 (arcsec)")
    ax1.set_xlabel("r (arcsec)")


    ax2 = fig.add_subplot(111, sharey=ax1)
    ax2.plot(x*kpc, y*arcsec,label="fit")
    ax2.set_xlabel("r (kpc)")
    ax2.xaxis.set_label_position("top")
    ax2.xaxis.tick_top()

    ax3 = fig.add_subplot(111, sharex=ax1)
    ax3.plot(x*arcsec, y*kpc,label="fit")
    ax3.set_ylabel("z0 (kpc)")
    ax3.yaxis.set_label_position("right")
    ax3.yaxis.tick_right()

    pylab.savefig("results/%s-warp.png" % galaxy.name)
    #pylab.savefig("results/%s-rotationcurve.eps" % galaxy.name)
    #pylab.savefig("results/%s-rotationcurve.pdf" % galaxy.name)
    pylab.close('all')

    return

def plot_radius_rotationcurve(galaxy):

    # Extract the rotation curve
    x = arange(0, get_maxr(galaxy), 0.1)
    print "Y"
    y = functions.rotationcurve(galaxy, x)


    # Check if there is a comparison rotation curve
    #if galaxy.comparison != False:
    #    exec(eval(galaxy.comparison_rotationcurve_function_raw))
    #    y_comparison = rotationcurve_function(x, galaxy.comparison_rotationcurve_free, galaxy.comparison_rotationcurve_fixed, galaxy.width/2.)


    # Scaling
    arcsec = galaxy.cell               
    kpc    = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22

    # Initiate the figure
    fig = pylab.figure()
    pylab.clf()


    # arcsec / km/s
    ax1 = fig.add_subplot(111)
    ax1.plot(x*arcsec,y,label="fit")
    if galaxy.comparison != False:
        ax1.plot(x*arcsec,y_comparison,label="reference")
    ax1.set_ylabel("km/s")
    ax1.set_xlabel("arcsec")

    if galaxy.rotationcurve_function == 4:
        ax1.plot(arcsec*array(galaxy.rotationcurve_fixed),galaxy.rotationcurve_free)
    elif galaxy.rotationcurve_function == 3:
        ax1.plot(arcsec*array(galaxy.rotationcurve_fixed[0]),galaxy.rotationcurve_fixed[1])


    # kpc / km/s
    ax2 = fig.add_subplot(111, sharey=ax1)
    ax2.plot(x*kpc, y,label="fit")
    if galaxy.comparison != False:
        ax2.plot(x*kpc,y_comparison,label="reference")
        pylab.legend(loc=4)
    ax2.set_xlabel("kpc")
    ax2.xaxis.set_label_position("top")
    ax2.xaxis.tick_top()


    pylab.savefig("results/%s-rotationcurve.png" % galaxy.name)
    #pylab.savefig("results/%s-rotationcurve.eps" % galaxy.name)
    #pylab.savefig("results/%s-rotationcurve.pdf" % galaxy.name)
    pylab.close('all')
    return


def plot_radius_PA(galaxy):

    # Extract the rotation curve
    x = arange(0, get_maxr(galaxy), 0.1)
    y = functions.PA(galaxy, x)


    # Check if there is a comparison rotation curve
    #if galaxy.comparison != False:
    #    exec(eval(galaxy.comparison_rotationcurve_function_raw))
    #    y_comparison = rotationcurve_function(x, galaxy.comparison_rotationcurve_free, galaxy.comparison_rotationcurve_fixed, galaxy.width/2.)


    # Scaling
    arcsec = galaxy.cell               
    kpc    = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22

    # Initiate the figure
    fig = pylab.figure()
    pylab.clf()


    # arcsec / km/s
    ax1 = fig.add_subplot(111)
    ax1.plot(x*arcsec,y,label="fit")
    if galaxy.comparison != False:
        ax1.plot(x*arcsec,y_comparison,label="reference")
    ax1.set_ylabel("degrees")
    ax1.set_xlabel("arcsec")

    if galaxy.rotationcurve_function == 4:
        ax1.plot(arcsec*array(galaxy.rotationcurve_fixed),galaxy.rotationcurve_free)
    elif galaxy.rotationcurve_function == 3:
        ax1.plot(arcsec*array(galaxy.rotationcurve_fixed[0]),galaxy.rotationcurve_fixed[1])


    # kpc / km/s
    ax2 = fig.add_subplot(111, sharey=ax1)
    ax2.plot(x*kpc, y,label="fit")
    if galaxy.comparison != False:
        ax2.plot(x*kpc,y_comparison,label="reference")
        pylab.legend(loc=4)
    ax2.set_xlabel("kpc")
    ax2.xaxis.set_label_position("top")
    ax2.xaxis.tick_top()



    pylab.savefig("results/%s-PA.png" % galaxy.name)
    #pylab.savefig("results/%s-rotationcurve.eps" % galaxy.name)
    #pylab.savefig("results/%s-rotationcurve.pdf" % galaxy.name)
    pylab.close('all')
    return

def plot_radius_inclination(galaxy):

    # Extract the rotation curve
    x = arange(0, get_maxr(galaxy), 0.1)
    y = functions.inclination(galaxy, x)


    # Check if there is a comparison rotation curve
    #if galaxy.comparison != False:
    #    exec(eval(galaxy.comparison_rotationcurve_function_raw))
    #    y_comparison = rotationcurve_function(x, galaxy.comparison_rotationcurve_free, galaxy.comparison_rotationcurve_fixed, galaxy.width/2.)


    # Scaling
    arcsec = galaxy.cell               
    kpc    = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22

    # Initiate the figure
    fig = pylab.figure()
    pylab.clf()


    # arcsec / km/s
    ax1 = fig.add_subplot(111)
    ax1.plot(x*arcsec,y,label="fit")
    if galaxy.comparison != False:
        ax1.plot(x*arcsec,y_comparison,label="reference")
    ax1.set_ylabel("degrees")
    ax1.set_xlabel("arcsec")

    if galaxy.rotationcurve_function == 4:
        ax1.plot(arcsec*array(galaxy.rotationcurve_fixed),galaxy.rotationcurve_free)
    elif galaxy.rotationcurve_function == 3:
        ax1.plot(arcsec*array(galaxy.rotationcurve_fixed[0]),galaxy.rotationcurve_fixed[1])


    # kpc / km/s
    ax2 = fig.add_subplot(111, sharey=ax1)
    ax2.plot(x*kpc, y,label="fit")
    if galaxy.comparison != False:
        ax2.plot(x*kpc,y_comparison,label="reference")
        pylab.legend(loc=4)
    ax2.set_xlabel("kpc")
    ax2.xaxis.set_label_position("top")
    ax2.xaxis.tick_top()


    pylab.savefig("results/%s-inclination.png" % galaxy.name)
    #pylab.savefig("results/%s-rotationcurve.eps" % galaxy.name)
    #pylab.savefig("results/%s-rotationcurve.pdf" % galaxy.name)
    pylab.close('all')
    return




def plot_radius_surfacedensity(galaxy):
 
    #cm_per_pixel = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell
    pylab.clf()
    #x = arange(0,galaxy.surfacedensity_x[-1]+0.001,0.001)

    # Fitting result
    x = arange(0, galaxy.width,0.1)
    x = arange(0, get_maxr(galaxy), 0.1)
    y = functions.surfacedensity(galaxy, x)

    # Reference
    #if galaxy.comparison != False:
    #    exec(eval(galaxy.comparison_surfacedensity_function_raw))
    #    y_comparison = surfacedensity_function(x, galaxy.comparison_surfacedensity_free, galaxy.comparison_surfacedensity_fixed, galaxy.width/2.)



    # Scaling
    arcsec      = galaxy.cell               
    kpc         = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22
    solarmasses = 1.0 / (1.19e57) * (3.0856775821e18)**2

    fig = pylab.figure()
    pylab.clf()
    ax1 = fig.add_subplot(111)
    ax1.plot(x*arcsec,y/1e20,label="model")
    if galaxy.comparison != False:
        ax1.plot(x*arcsec,y_comparison/1e20,label="reference")
    ax1.set_ylabel(r"$10^{20}$ atoms / cm$^2$")
    ax1.set_xlabel("arcsec")

    if galaxy.surfacedensity_function == 4:
        ax1.plot(arcsec*array(galaxy.surfacedensity_fixed),galaxy.surfacedensity_free, "x", color="red")
    elif galaxy.surfacedensity_function == 3:
        ax1.plot(arcsec*array(galaxy.surfacedensity_fixed[0]),galaxy.surfacedensity_fixed[1], "x", color="red")

    ax2 = fig.add_subplot(111, sharey=ax1)
    ax2.plot(x*kpc, y/1e20,label="model")
    if galaxy.comparison != False:
        ax2.plot(x*kpc,y_comparison/1e20,label="reference")
    ax2.set_xlabel("kpc")
    ax2.xaxis.set_label_position("top")
    ax2.xaxis.tick_top()

        
    ax3 = fig.add_subplot(111, sharex=ax1)
    ax3.plot(x*arcsec, y*solarmasses,label="model")
    if galaxy.comparison != False:
        ax3.plot(x*arcsec,y_comparison*solarmasses,label="reference")
        pylab.legend()
    ax3.set_ylabel(r"solar masses / pc$^2$")
    ax3.yaxis.set_label_position("right")
    ax3.yaxis.tick_right()



    pylab.savefig("results/%s-surfacedensity.png" % galaxy.name)
    #pylab.savefig("results/%s-surfacedensity.eps" % galaxy.name)
    #pylab.savefig("results/%s-surfacedensity.pdf" % galaxy.name)

    pylab.close('all')
    return


def plot_radius_flaring(galaxy):

    
    pylab.clf()
    #x = arange(0,galaxy.flaring_x[-1]+0.001,0.001)

    # Model
    x = arange(0, galaxy.width,0.1)
    x = arange(0, get_maxr(galaxy), 0.1)
    y = functions.flaring(galaxy, x)

    # Reference
    #if galaxy.comparison != False:
    #    exec(eval(galaxy.comparison_flaring_function_raw))
    #    #x = arange(0, galaxy.width / 2.,0.1)
    #    y_comparison = flaring_function(x, galaxy.comparison_flaring_free, galaxy.comparison_flaring_fixed, galaxy.width)
        


    arcsec      = galaxy.cell               
    kpc         = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22

    fig = pylab.figure()
    pylab.clf()
    ax1 = fig.add_subplot(111)
    ax1.plot(x*arcsec,y*arcsec,label="Model")

    if galaxy.flaring_function == 4:
        ax1.plot(arcsec*array(galaxy.flaring_fixed),arcsec*array(galaxy.flaring_free), "x", color="red")
    elif galaxy.flaring_function == 3:
        ax1.plot(arcsec*array(galaxy.flaring_fixed[0]),arcsec*array(galaxy.flaring_fixed[1]), "x", color="red")

    if galaxy.comparison != False:
        ax1.plot(x*arcsec,y_comparison*arcsec,label="Reference")
    ax1.set_ylabel(r"$z_0$ (arcsec)")
    ax1.set_xlabel("arcsec")


    ax2 = fig.add_subplot(111, sharey=ax1)
    ax2.plot(x*kpc, y*arcsec,label="Model")
    if galaxy.comparison != False:
        ax2.plot(x*kpc,y_comparison*arcsec,label="Reference")
    ax2.set_xlabel("kpc")
    ax2.xaxis.set_label_position("top")
    ax2.xaxis.tick_top()

        
    ax3 = fig.add_subplot(111, sharex=ax1)
    ax3.plot(x*arcsec, y*kpc*2.3548,label="Model")
    if galaxy.comparison != False:
        ax3.plot(x*arcsec,y_comparison*kpc*2.3548,label="Reference")
        pylab.legend()
    ax3.set_ylabel(r"$FWHM_z$ (kpc)")
    ax3.yaxis.set_label_position("right")
    ax3.yaxis.tick_right()

    
    [x0, x1, y0, y1] = ax1.axis()
    ax1.axis([x0, x1, 0, y1])
    [x0, x1, y0, y1] = ax2.axis()
    ax2.axis([x0, x1, 0, y1])
    [x0, x1, y0, y1] = ax3.axis()
    ax3.axis([x0, x1, 0, y1])
    
    pylab.savefig("results/%s-flaring.png" % galaxy.name)
    #pylab.savefig("results/%s-flaring.eps" % galaxy.name)
    #pylab.savefig("results/%s-flaring.pdf" % galaxy.name)


    pylab.close('all')
    return

def plot_radius_velocitydispersion(galaxy):

    pylab.clf()

    # Model
    x = arange(0, galaxy.width,0.1)
    x = arange(0, get_maxr(galaxy), 0.1)
    y = functions.velocitydispersion(galaxy, x)

    # Reference
    #if galaxy.comparison != False:
    #    exec(eval(galaxy.comparison_velocitydispersion_function_raw))
    #    y_comparison = velocitydispersion_function(x, galaxy.comparison_velocitydispersion_free, galaxy.comparison_velocitydispersion_fixed, galaxy.width/2.)
    
    # Scaling
    arcsec      = galaxy.cell               
    kpc         = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22


    fig = pylab.figure()
    pylab.clf()
    ax1 = fig.add_subplot(111)
    ax1.plot(x*arcsec,y,label="Model")
    if galaxy.comparison != False:
        ax1.plot(x*arcsec, y_comparison, label="Reference")
    ax1.set_ylabel("km/s")
    ax1.set_xlabel("arcsec")
    
    if galaxy.velocitydispersion_function == 4:
        ax1.plot(arcsec*array(galaxy.velocitydispersion_fixed),galaxy.velocitydispersion_free, "x", color="red")
    elif galaxy.velocitydispersion_function == 3:
        ax1.plot(arcsec*array(galaxy.velocitydispersion_fixed[0]),galaxy.velocitydispersion_fixed[1], "x", color="red")


    ax2 = fig.add_subplot(111, sharey=ax1)
    ax2.plot(x*kpc, y, label="Model")
    if galaxy.comparison != False:
        ax2.plot(x*kpc, y_comparison, label="Reference")
        pylab.legend()
    ax2.set_ylabel("km/s")
    ax2.set_xlabel("kpc")
    
    ax2.xaxis.set_label_position("top")
    ax2.xaxis.tick_top()
    
    [x0, x1, y0, y1] = ax1.axis()
    ax1.axis([x0, x1, 0, ceil(y1)])
    [x0, x1, y0, y1] = ax2.axis()
    ax2.axis([x0, x1, 0, y1])

    pylab.savefig("results/%s-velocitydispersion.png" % galaxy.name)
    #pylab.savefig("results/%s-velocitydispersion.eps" % galaxy.name)
    #pylab.savefig("results/%s-velocitydispersion.pdf" % galaxy.name)
    pylab.close('all')
    return

def plot_integratedprofile(intensity, galaxy):

    x = arange(galaxy.v_cube_N) * galaxy.v_cube_delta + galaxy.v_cube_min
    #intensity[intensity < galaxy.clip] = 0
    y = sum(sum(intensity, axis=1),axis=1)# * galaxy.v_cube_delta

    pylab.clf()
    pylab.plot(x,y,label="model")
    pylab.xlabel("channel (km/s)")
    pylab.ylabel("summated temperature (K / km/s)")
    pylab.title("integrated profile")
    
    

    if galaxy.image != "":
        try:
            data = galaxy.referenceimage[0].copy()
            y = sum(sum(data, axis=1),axis=1)  #* galaxy.v_cube_delta
            pylab.plot(x,y,label="real")
            pylab.legend()
        except:
            pass

    pylab.savefig("results/%s-integratedprofile.png" % galaxy.name)
    #pylab.savefig("results/%s-integratedprofile.eps" % galaxy.name)
    #pylab.savefig("results/%s-integratedprofile.pdf" % galaxy.name)
    
    pylab.close('all')

    f = open("results/%s-integratedprofile.data" % galaxy.name,"w")
    f.write(repr([x,y]))
    f.close()

    return

def save_atoms(atoms,galaxy,datatype="visible"):
    """Take a radio cube VYX and save it to disk"""
    

    # Mask if there is an image as template
    if galaxy.image:
        try:
            mask = isnan(pyfits.open(galaxy.image[0])[0].data[0,:,:,:])
        except IndexError:
            mask = isnan(pyfits.open(galaxy.image[0])[0].data[:,:,:])
            pass
        atoms[mask] = 0

    # Create a HDU for the FITS file
    hdu = pyfits.PrimaryHDU(array(atoms,dtype=float64))
    
    # Work with the header for a moment
    a = hdu.header

    # Some beam properties. Note sure if these are 
    a["BSCALE"] = 1.0
    a["BZERO"]  = 0.0
    a["BUNIT"]  = "atoms/cm**2"
    a["BTYPE"]  = "column density"

    # RA
    a["CRPIX1"] = 5.52000000000e2
    a["CDELT1"] = galaxy.cell
    a["CRVAL1"] = 2.28558333360e2
    a["CTYPE1"] = 'RA---NCP'

    # DEC, since I'm just running simulations these are completely
    # irrelevant to me
    a["CRPIX2"] = 5.78000000000E+02
    a["CDELT2"] = galaxy.cell/3600
    a["CRVAL2"] = -4.68124999949E+01
    a["CTYPE2"] = 'DEC--NCP'

    # Velocity axis. Note that this should be in meters!
    a["CRPIX3"] = 1
    a["CDELT3"] = galaxy.v_cube_delta*1000
    a["CRVAL3"] = galaxy.v_cube_min*1000
    a["CTYPE3"] = 'VELO-HEL'

    # The rest frequency! You'll want something else I guess
    a["RESTFREQ"] = 1.42040571183E+09

    # Objectname
    a["OBJECT"] = galaxy.name

    # J2000 coordinates
    a["EPOCH"] = 2000

    # And write to disk
    filename = "results/%s-%s.fits" % (galaxy.name, datatype)
    if exists(filename):
        system("rm -f %s" % filename)
    hdu.writeto(filename,clobber=True)
    return


def save_temperatures(intensities,galaxy):
    """Take a radio cube VYX and save it to disk"""
     
    # Mask if there is an image as template
    if galaxy.image:
        try:
            mask = isnan(pyfits.open(galaxy.image[0])[0].data[0,:,:,:])
        except IndexError:
            mask = isnan(pyfits.open(galaxy.image[0])[0].data[:,:,:])
            pass
        intensities[mask] = 0

    # Create a HDU for the FITS file
    hdu = pyfits.PrimaryHDU(array(intensities,dtype=float64))
    
    # Work with the header for a moment
    a = hdu.header

    # Some beam properties. Note sure if these are 
    a.update("BSCALE",1.00000000000E+00,"")
    a.update("BZERO",0.00000000000E+00,"")                                     
    a.update("BUNIT","JY/BEAM ","")
    a.update("BTYPE","intensity","")
    # RA
    a.update("CRPIX1",5.52000000000E+02,"")
    a.update("CDELT1",galaxy.cell/3600.,"")
    a.update("CRVAL1",2.28558333360E+02,"")
    a.update("CTYPE1",'RA---NCP',"")

    # DEC, since I'm just running simulations these are completely
    # irrelevant to me
    a.update("CRPIX2",5.78000000000E+02,"")
    a.update("CDELT2",galaxy.cell/3600.,"")
    a.update("CRVAL2",-4.68124999949E+01,"")
    a.update("CTYPE2",'DEC--NCP',"")

    # Velocity axis. Note that this should be in meters!
    a.update("CRPIX3",1,"")
    a.update("CDELT3",galaxy.v_cube_delta*1000,"meters/second") # delta velocity
    a.update("CRVAL3",galaxy.v_cube_min*1000,"meters/second")   # minimum velocity
    a.update("CTYPE3",'VELO-HEL',"")
    a.update("VOBS",galaxy.v_cube_min*1000,"meters/second")   # minimum velocity
    
    # The rest frequency! You'll want something else I guess
    a.update("RESTFREQ",1.42040571183E+09,"MHz")
    a.update("CELLSCAL", "1/F")
    # Objectname
    a.update("OBJECT",galaxy.name,"")

    # This could be the beam shape
    if galaxy.beam != False:
        a.update("BMAJ",galaxy.beam,"")
        a.update("BMIN",  galaxy.beam,"")
        a.update("BPA",0,"")
    else:
        a.update("BMAJ", 1.0/3600,"")
        a.update("BMIN", 1.0/3600,"")
        a.update("BPA",0,"")
        

    # J2000 coordinates
    a.update("EPOCH",2000,"")

    # And write to disk
    filename = "results/%s-temperatures.fits" % galaxy.name
    if exists(filename):
        system("rm -f %s" % filename)
    hdu.writeto(filename,clobber=True)

    return

def save_intensities(intensities,galaxy):
    """Take a radio cube VYX and save it to disk"""
     
    # Mask if there is an image as template
    #if galaxy.image:
    #    try:
    #        mask = isnan(pyfits.open(galaxy.image)[0].data[0,:,:,:])
    #    except IndexError:
    #        mask = isnan(pyfits.open(galaxy.image)[0].data[:,:,:])
    #        pass
    #    intensities[mask] = 0

    # Temperatures to intensities
    #intensities = intensities /  606. / 1000 * galaxy.beam**2


    # Create a HDU for the FITS file
    hdu = pyfits.PrimaryHDU(array(intensities,dtype=float64))
    
    # Work with the header for a moment
    a = hdu.header

    # RA
    a.update("CRPIX1",5.52000000000E+02,"")
    a.update("CDELT1",galaxy.cell/3600.,"")
    a.update("CRVAL1",2.28558333360E+02,"")
    a.update("CTYPE1",'RA---NCP',"")

    # DEC, since I'm just running simulations these are completely
    # irrelevant to me
    a.update("CRPIX2",5.78000000000E+02,"")
    a.update("CDELT2",galaxy.cell/3600.,"")
    a.update("CRVAL2",-4.68124999949E+01,"")
    a.update("CTYPE2",'DEC--NCP',"")

    # Velocity axis. Note that this should be in meters!
    a.update("CRPIX3",1,"")
    a.update("CDELT3",galaxy.v_cube_delta*1000,"meters/second") # delta velocity
    a.update("CRVAL3",galaxy.v_cube_min*1000,"meters/second")   # minimum velocity
    a.update("CTYPE3",'VELO-HEL',"")
    a.update("VOBS",galaxy.v_cube_min*1000,"meters/second")   # minimum velocity
    
    # The rest frequency! You'll want something else I guess
    a.update("RESTFREQ",1.42040571183E+09,"MHz")
    a.update("CELLSCAL", "1/F")

    # This could be the beam shape
    if galaxy.beam != False:
        a.update("BMAJ",galaxy.beam[0]/3600.,"")
        a.update("BMIN",galaxy.beam[0]/3600.,"")
        a.update("BPA",0,"")
    else:
        a.update("BMAJ", -1,"")
        a.update("BMIN", -1,"")
        a.update("BPA",0,"")
        

    # J2000 coordinates
    a.update("EPOCH",2000,"")


    # If there is a reference image, match exactly to that
    try:
        if exists(galaxy.image[0]):
            a = pyfits.open(galaxy.image[0])[0].header
    except:
        pass

    # Objectname
    a.update("OBJECT",galaxy.name,"")

    # Some beam properties. Note sure if these are 
    a.update("BSCALE",1.00000000000E+00,"")
    a.update("BZERO",0.00000000000E+00,"")                                     
    a.update("BUNIT","K ","")
    a.update("BTYPE","intensity","")

    # And write to disk
    filename = "results/%s-intensities.fits" % galaxy.name
    if exists(filename):
        system("rm -f %s" % filename)
    hdu.writeto(filename, clobber=True)

    return

def save_opacity(tau,galaxy):
    """Take a radio cube VYX and save it to disk"""
     
    # Mask if there is an image as template
    if galaxy.image:
        try:
            mask = isnan(pyfits.open(galaxy.image[0])[0].data[0,:,:,:])
        except IndexError:
            mask = isnan(pyfits.open(galaxy.image[0])[0].data[:,:,:])
            pass
        tau[mask] = 0

    # Create a HDU for the FITS file
    hdu = pyfits.PrimaryHDU(array(tau,dtype=float64))
    
    # Work with the header for a moment
    a = hdu.header

    # Some beam properties. Note sure if these are 
    a.update("BSCALE",1.00000000000E+00,"")
    a.update("BZERO",0.00000000000E+00,"")                                     
    a.update("BUNIT","tau","")
    a.update("BTYPE","opacity","")
    # RA
    a.update("CRPIX1",5.52000000000E+02,"")
    a.update("CDELT1",galaxy.cell,"")
    a.update("CRVAL1",2.28558333360E+02,"")
    a.update("CTYPE1",'RA---NCP',"")

    # DEC, since I'm just running simulations these are completely
    # irrelevant to me
    a.update("CRPIX2",5.78000000000E+02,"")
    a.update("CDELT2",galaxy.cell,"")
    a.update("CRVAL2",-4.68124999949E+01,"")
    a.update("CTYPE2",'DEC--NCP',"")

    # Velocity axis. Note that this should be in meters!
    a.update("CRPIX3",1,"")
    a.update("CDELT3",galaxy.v_cube_delta*1000,"meters/second") # delta velocity
    a.update("CRVAL3",galaxy.v_cube_min*1000,"meters/second")   # minimum velocity
    a.update("CTYPE3",'VELO-HEL',"")

    # The rest frequency! You'll want something else I guess
    a.update("RESTFREQ",1.42040571183E+09,"MHz")

    # Objectname
    a.update("OBJECT",galaxy.name,"")

    # This could be the beam shape
    if galaxy.beam != False:
        a.update("BMAJ","%s" % galaxy.beam,"")
        a.update("BMIN","%s" % galaxy.beam,"")
        a.update("BPA","0","")

    # J2000 coordinates
    a.update("EPOCH",2000,"")

    # And write to disk
    filename = "results/%s-opacity.fits" % galaxy.name
    if exists(filename):
        system("rm -f %s" % filename)
    hdu.writeto(filename,clobber=True)

    return
