#!/usr/bin/python
"""Fitting routines"""

from io import say
from output import save_intensities, save_atoms, \
    plot_integratedprofile, plot_moment0, plot_moment1, plot_moment2,  \
    plot_interpolated, plot_errorprogression
from scipy.optimize import *
from spline import all_to_spline
from os import system
import functions
import pylab
from leastsqbounds import leastsqbound
import boundaries
import mainmodel
import masks
from numpy import sum as sum2
from support.transforms import parameter_transformation
import numpy.random
from numpy import log, isnan, arange, amax, float64, array, ones, sqrt, absolute


def plot_error(data, temperature, galaxy, noise):

    temperature[galaxy.mask_fitting == 0] = 0
    data[galaxy.mask_fitting == 0] = 0
    

    plot_error_PV(data, temperature, galaxy)
#    plot_error_channels(data, temperature, galaxy, noise)

    return


def plot_error_channels(model, real, galaxy, noise):
    """Plot the channelmaps with their errors"""
    
    # Get the axis
    axis_v = arange(galaxy.v_cube_N) * galaxy.v_cube_delta \
        + galaxy.v_cube_min + galaxy.v_cube_delta / 2.
    axis_x = arange(real.shape[2]) - real.shape[2] / 2 \
        - galaxy.shift_y
    axis_y = arange(real.shape[1]) - real.shape[1] / 2 \
        - galaxy.shift_x


    axis_x *= galaxy.cell
    axis_y *= galaxy.cell

    if noise == 0:
        noise = 1
    levels = [-1.5*noise, 1.5*noise, 4*noise, 10*noise]

    for i, velocity in enumerate(axis_v):
        
        pylab.imshow(real[i, :, :], extent=[axis_x[0], axis_x[-1], \
                                                axis_y[0], axis_y[-1]], \
                         origin="lower", cmap=pylab.cm.gray)

        pylab.title("Velocity %.1f km/s" % velocity)

        pylab.contour(axis_x, axis_y, model[i, :, :], levels=levels, colors='red')
        pylab.contour(axis_x, axis_y, real[i, :, :], levels=levels, colors='green')

        
        pylab.savefig("results/%s-channelmaps-%.03d.png" % \
                      (galaxy.name, velocity))

        pylab.close("all")

    return

def plot_error_PV(data, temperature, galaxy):
    """Plot the PV diagrams from the model, the data and the difference"""
    
    # Mask the data
    m = galaxy.mask_fitting != 1
    data[m] = 0
    temperature[m] = 0

    # Get the PV diagrams
    pv_real  = sum2(data, axis=1)
    pv_model = sum2(temperature, axis=1)

    # Create the axis
    axis_x = arange(data.shape[2]) - data.shape[2] / 2. \
        - galaxy.shift_y
    axis_v = arange(galaxy.v_cube_N) * galaxy.v_cube_delta \
        + galaxy.v_cube_min + galaxy.v_cube_delta / 2. - galaxy.v_sys
    
    axis_x *= galaxy.cell

    # Get the maximum value. This creates an equal colormap for the 
    # two PV diagrams. The difference map gets its own colormap
    maximum = max([amax(pv_real), amax(pv_model)])

    # Begin the plot
    fig = pylab.figure()
    pylab.clf()

    # PV diagram of the observation
    ax1 = fig.add_axes([0.07, 0.36, 0.95, 0.3])
    pylab.imshow(pv_real, vmin=0, vmax=maximum, \
                     extent=[axis_x[0], axis_x[-1], axis_v[0], axis_v[-1]], \
                     interpolation="nearest", aspect='auto', origin='lower')
    pylab.colorbar()

        
    
    if galaxy.rotationcurve_function == 4 and galaxy.PA_free < 190 and galaxy.PA_free > 170:

        xii = array(list(array(galaxy.rotationcurve_x)*galaxy.cell) + list(-array(galaxy.rotationcurve_x)*galaxy.cell))
        yii = array(list(array(galaxy.rotationcurve_y)) + list( - array(galaxy.rotationcurve_y)))

        x0 = min([axis_x[-1], axis_x[0]])
        x1 = max([axis_x[-1], axis_x[0]])


        yii = yii[xii < x1]
        xii = xii[xii < x1]
        yii = yii[xii > x0]
        xii = xii[xii > x0]

        dispersions = functions.velocitydispersion(galaxy, abs(xii)/galaxy.cell)

        pylab.errorbar(xii, yii, yerr=dispersions, marker="x", linestyle=".", color="white", ecolor="white")
        extent=[axis_x[0], axis_x[-1], axis_v[0], axis_v[-1]]
        pylab.axis(extent)

    elif galaxy.rotationcurve_function == 4 and galaxy.PA_free < 10 and galaxy.PA_free > -10:

        xii = array(list(array(galaxy.rotationcurve_x)*galaxy.cell) + list(-array(galaxy.rotationcurve_x)*galaxy.cell))
        yii = array(list(-array(galaxy.rotationcurve_y)) + list( array(galaxy.rotationcurve_y)))

        x0 = min([axis_x[-1], axis_x[0]])
        x1 = max([axis_x[-1], axis_x[0]])


        yii = yii[xii < x1]
        xii = xii[xii < x1]
        yii = yii[xii > x0]
        xii = xii[xii > x0]

        dispersions = functions.velocitydispersion(galaxy, abs(xii)/galaxy.cell)

        pylab.errorbar(xii, yii, yerr=dispersions, marker="x", linestyle=".", color="white", ecolor="white")
        extent=[axis_x[0], axis_x[-1], axis_v[0], axis_v[-1]]
        pylab.axis(extent)


    # PV diagram of the model
    ax2 = fig.add_axes([0.07, 0.66, 0.95, 0.3])
    pylab.imshow(pv_model, vmin=0, vmax=maximum, \
                     extent=[axis_x[0], axis_x[-1], axis_v[0], axis_v[-1]], \
                     interpolation="nearest", aspect='auto', origin='lower')
    pylab.colorbar()


    #pylab.axis(axis_x[0], axis_x[-1], axis_v[0], axis_v[-1])

    # Disable some of the axis ticks and labels
    for tick in ax2.xaxis.get_ticklabels():
        tick.set_fontsize(10.0)
        tick.set_visible(False)
    for tick in ax1.xaxis.get_ticklabels():
        tick.set_fontsize(10.0)
        tick.set_visible(False)

    # Difference plot
    ax3 = fig.add_axes([0.07, 0.04, 0.95, 0.3])
    pylab.imshow(pv_real-pv_model, interpolation="nearest", aspect='auto',
                     extent=[axis_x[0], axis_x[-1], axis_v[0], axis_v[-1]], origin='lower')
    pylab.colorbar()

    ax3.axhline(0, color="white", linestyle="--")
    ax3.axvline(0, color="white", linestyle="--")


    # Save the result
    pylab.savefig("results/%s-diagnostic-%s.png" % \
                      (galaxy.name, galaxy.phase))
    pylab.close('all')

    return







    
def determine_error(temperature, galaxy, PV_fit = False):
    """Determine the error"""

    # User output
    say("\nCalculating Error", "cyan")

    # Databuffer placeholder
    errorsum = []


    # Run over all cubes
    for i in arange(len(temperature)):
    
        # Get the reference image from memory
        assert galaxy.mask_fitting.shape == galaxy.referenceimage[i].shape, "Fitting mask and input radio cube do not have the same shape!"
        assert galaxy.mask_fitting.shape == temperature[i].shape, "Fitting mask and model do not have the same shape!"

        a = galaxy.referenceimage[i].copy() 
        b = temperature[i].copy()       
        if not (galaxy.mask_fitting == None):
            print "> Error based on entire cube"
        else:
            print "> Error based on fitting mask, full cube"
            a[galaxy.mask_fitting == 0.0] = 0
            b[galaxy.mask_fitting == 0.0] = 0
        #error = sqrt(abs((a-b).flatten()) / (sqt(2)*galaxy.noise[i])) / sqrt(len(galaxy.get_free_params()))

        error = sqrt((a-b)**2 / (2*galaxy.noise[i]**2) / len(galaxy.get_free_params()))
        
        error[isnan(error)] = 0
    
        # Check if the error improved. If so, you will want to plot
        errorsum += list(abs(error.flatten())) # was **2

    if sum2(array(errorsum)) < galaxy.best_error:
        print "IMPROVED!"
        galaxy.best_error = sum2(array(errorsum)**2)
    galaxy.plotresults = True



    # Do we want to plot? 
    if galaxy.plotresults:

        # Counter of how many improvements there have been made
        galaxy.fitting_counter += 1

        # PLOT ROUNTINE
        if (galaxy.fitting_counter % len(galaxy.get_free_params())) == 0:
            
            name = galaxy.name

            for i in arange(len(galaxy.image)):
                
                #galaxy.name = "%s-%.1f" % (name, galaxy.beam[i])
                
                plot_error(array(temperature[i], dtype=float64), \
                               array(galaxy.referenceimage[i].copy(), dtype=float64), galaxy, galaxy.noise[i])
            
            galaxy.name = name



    return array(errorsum)
    










def error_array(free_params, *args):
    """Main comparison function. 

       Returns an array of the difference between the data and the model.
       Also runs a lot of the plotting rountines"""

    print "\n--------------------------------------------------------"
    text = args[1]
    say("Now running in phase: %s" % text, "highlightedgreen")

    # Recover galaxy
    galaxy = args[0]
    PV_fit = args[2]
    transformer = args[3]
    Lambda = 0.5
    galaxy.phase = text

    # Re-encode the new variables from the fitter
    galaxy.set_free_params(free_params)
      
    # Run the model
    temperature = mainmodel.model(galaxy)[1]    

    # Get the regularization
    norm = transformer.normalizedcost(galaxy.get_free_params(), Lambda)
    
    # Calculate the error    
    error = determine_error(temperature, galaxy, PV_fit)
    print "> Error:         %s" % sum2(error**2)
    print "> Regularization %s" % norm # start op 

    # Add the norm to the error term
    error = sqrt(error**2 + norm / len(error.flatten()))

    print "> Total Error:   %s\n" % sum2(error**2)

    # Plot the error progression
    galaxy = plot_errorprogression(sum2(error**2), galaxy, \
                               10*len(galaxy.get_free_params()))

    # Catch NaN
    temperature[0][isnan(temperature[0])] = 100

    # Plot intermediate results if desired
    if galaxy.output_intermediates and galaxy.plotresults \
            and (galaxy.fitting_counter % \
                     len(galaxy.get_free_params())) == 0:

        galaxy.save_ini("results/%s.ini" % galaxy.name)

        if galaxy.requires_interpolated_plots():
            plot_interpolated(galaxy) 
    galaxy.plotresults = False


    print "Error consists of %s parts" % len(error)    

    return error



def error_sum(free_params, *args):
    """Returns a single value: sum( error_array())"""

    return sum2(error_array(free_params, *args)**2)


def fit_phase_unconstrained(galaxy, PV_fit = False):
    """ First interpolated parameters fit. 

    We fit the rotationcurve and the surface density here"""

    
    # Fit the data
    galaxy.fitting_counter = 0

    
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    scales = boundaries.get_scales(galaxy)
    

    # Catch boundary violoations in the input parameters
    a = array(galaxy.get_free_params())
    u = array(upper_bound)
    l = array(lower_bound)
    for i, value in enumerate(a):
        if value > u[i]:
            print "Bad upper bound"
            a[i] = (u[i] - l[i]) / 2. + l[i]
        if value < l[i]:
            print "Bad under bound"
            a[i] = (u[i] - l[i]) / 2. + l[i]


    transformer = parameter_transformation(lower_bound, upper_bound)
          
    result = leastsqbound(error_array, a, bounds=bounds, \
                            args=(galaxy, "LEASTSQ_BOUNDS", PV_fit, transformer), \
                            full_output=1, \
                            diag=scales,\
                            factor=0.1,
                            maxfev=(len(galaxy.get_free_params())*100))
    error = result[1]

    # Set that result
    galaxy.set_free_params(result[0])

    return galaxy, error



def fit_phase_unconstrained_old(galaxy, PV_fit = False):
    """ First interpolated parameters fit. 

    We fit the rotationcurve and the surface density here"""

    
    # Fit the data
    galaxy.fitting_counter = 0
    
          
    result = leastsq(error_array, galaxy.get_free_params(), \
                            args=(galaxy, "LEASTSQ_BOUNDS", PV_fit), \
                            full_output=1, \
                            diag=scales,\
                            maxfev=(len(galaxy.get_free_params())*100))
    error = result[1]

    # Set that result
    galaxy.set_free_params(result[0])

    return galaxy, error



def perform_fitting(galaxy, constrained=False, PV_fit=False):
    """Fit the model"""

    # Best error
    galaxy.best_error = 1e99

    # Some plotting output
    plot_interpolated(galaxy) 

    # Check what mode to run
    if constrained:
        galaxy, error = fit_phase_constrained(galaxy, PV_fit)
    else:
        galaxy, error = fit_phase_unconstrained(galaxy, PV_fit)

    # Store the results
    galaxy.save_ini("results/%s.ini" % galaxy.name)
    
    # Some plotting output
    plot_interpolated(galaxy) 
    
    say("My job here is done", color="highlightedmagenta")

    return galaxy

