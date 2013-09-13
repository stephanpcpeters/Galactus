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
from openopt import *
import boundaries
import mainmodel
import masks
from numpy import sum as sum2
import numpy.random
from numpy import log, isnan, arange, amax, float64, array, ones, sqrt
from openopt import GLP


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
    axis_x = arange(data.shape[2]) - data.shape[2] / 2 \
        - galaxy.shift_y
    axis_v = arange(galaxy.v_cube_N) * galaxy.v_cube_delta \
        + galaxy.v_cube_min + galaxy.v_cube_delta / 2.
    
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
        yii = array(list(galaxy.v_sys + array(galaxy.rotationcurve_y)) + list(galaxy.v_sys - array(galaxy.rotationcurve_y)))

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
        pylab.plot(-array(galaxy.rotationcurve_x)*galaxy.cell, galaxy.v_sys + array(galaxy.rotationcurve_y), "x", color="white")
        pylab.plot(array(galaxy.rotationcurve_x)*galaxy.cell, galaxy.v_sys - array(galaxy.rotationcurve_y), "x", color="white")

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
    fig.add_axes([0.07, 0.04, 0.95, 0.3])
    pylab.imshow(pv_real-pv_model, interpolation="nearest", aspect='auto',
                     extent=[axis_x[0], axis_x[-1], axis_v[0], axis_v[-1]], origin='lower')
    pylab.colorbar()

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
        data = galaxy.referenceimage[i].copy()

        # Mask the data if needed
        if PV_fit:
            if galaxy.mask_fitting == None:
                print "> Error based on entire cube, PV mode"
                #error = sum(data, axis=1) - sum(temperature[i], axis=1)
                error =  0.5*((sum2(data, axis=1) - sum2(temperature[i], axis=1))**2 / \
                                  (2*(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2)) \
                                  + log(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2))
            else:
                print "> Error based on fitting mask, PV mode"
                m = galaxy.mask_fitting != 1
                a = data.copy()
                a[m] = 0
                b = temperature[i].copy()
                b[m] = 0
                #error = sum2(a, axis=1) - sum2(b, axis=1)
                error =  0.5*((sum2(a, axis=1) - sum2(b, axis=1))**2 / \
                                  (2*(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2)) \
                                  + log(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2))
                del m
        else:
            if galaxy.mask_fitting == None:
                print "> Error based on entire cube"
                #error = data -temperature[i]
                error =  0.5*((data-temperature[i])**2 / (2*(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2)) \
                                  + log(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2))
            else:
                print "> Error based on fitting mask, full cube"
                m = galaxy.mask_fitting != 1
                a = data.copy()
                a[m] = 0
                b = temperature[i].copy()
                b[m] = 0
                error =  0.5*((a-b)**2 / (2*(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2)) \
                                  + log(galaxy.unsmeared_noise**2 + galaxy.uncertainty**2))
                del m
            
        
        error[isnan(error)] = 0
    
    
        # Check if the error improved. If so, you will want to plot
        errorsum += list(abs(error.flatten())) # was **2
        del data, error

    if sum2(array(errorsum)) < galaxy.best_error:
        print "IMPROVED!"
        galaxy.best_error = sum2(array(errorsum))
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
    galaxy.phase = text

    # Re-encode the new variables from the fitter
    galaxy.set_free_params(free_params)
      
    # Run the model
    atoms, temperature = mainmodel.model(galaxy)    
    
    # Calculate the error    
    error = determine_error(temperature, galaxy, PV_fit)
    print "> Error:       %s\n" % sum2(error)
    print "> Uncertainty: %s\n"   % galaxy.uncertainty

    # Plot the error progression
    galaxy = plot_errorprogression(sum2(error), galaxy, \
                               len(galaxy.get_free_params()))

    # Catch NaN
    temperature[0][isnan(temperature[0])] = 0

    # Plot intermediate results if desired
    if galaxy.output_intermediates and galaxy.plotresults \
            and (galaxy.fitting_counter % \
                     len(galaxy.get_free_params())) == 0:

        galaxy.save_ini("results/%s.ini" % galaxy.name)

        if galaxy.requires_interpolated_plots():
            plot_interpolated(galaxy) 
#        if galaxy.output_cube_visible:
#            save_atoms(atoms, galaxy)   
#        name = galaxy.name
#        
#        for i in range(len(galaxy.image)):
#            galaxy.name = "%s-%.1f" % (name, i)
#
#            if galaxy.output_moment0:
#                plot_moment0(temperature[i], galaxy)
#            if galaxy.output_moment1:
#                plot_moment1(temperature[i], galaxy)
#            if galaxy.output_moment2:
#                plot_moment2(temperature[i], galaxy)
#            if galaxy.output_integratedprofile:
#                plot_integratedprofile(temperature[i], galaxy)
#            if galaxy.output_cube_intensity:
#                save_intensities(temperature[i], galaxy)    
    galaxy.plotresults = False
#        galaxy.name = name


    print "Error consists of %s parts" % len(error)    

    return error


def error_sum(free_params, *args):
    """Returns a single value: sum( error_array())"""
    result = sum2(error_array(free_params, *args))
    return result


def fit_phase1(galaxy, PV_fit = False):
    """ First interpolated parameters fit. 

    We fit the rotationcurve and the surface density here"""

    
    # Fit the data
    galaxy.fitting_counter = 0
    
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)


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
            
            
    galaxy.beam = False


    # Fit the data using the initial functions
    """result = leastsq(error_array, a, \
                        args=(galaxy, "LEASTSQ_NOBOUNDS"), maxfev=300000)"""
    result = leastsqbound(error_array, a, bounds=bounds, \
                        args=(galaxy, "LEASTSQ_BOUNDS", PV_fit),full_output=1, \
                              maxfev=len(galaxy.get_free_params()*100))
    
    error = result[1]

    # Set that result
    galaxy.set_free_params(result[0])


    return galaxy, error

def fit_phase2(galaxy):
    """ First interpolated parameters fit. 

    We fit the rotationcurve and the surface density here"""

    # Fit the data
    galaxy.fitting_counter = 0
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    scales = boundaries.get_scales(galaxy)

    # Maximum number of iterations
    maxcount = 60 * len(galaxy.get_free_params())

    # Fit the data using the initial functions
    result = fmin_l_bfgs_b(error_sum,  galaxy.get_free_params(), \
                        args=(galaxy, "PHASE2"), iprint=0, \
                               approx_grad=True, bounds=bounds, \
                               maxfun=maxcount, m=50) 
    
    error = result[1]

    # Set that result
    galaxy.set_free_params(result[0])

    return galaxy, error


def fit_phase3(galaxy, PV_fit=False):
    """ First interpolated parameters fit. 

    We fit the rotationcurve and the surface density here"""


    # Fit the data
    galaxy.fitting_counter = 0
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    scales = boundaries.get_scales(galaxy)
    

    # Fit the data using the initial functions
    result = fmin_l_bfgs_b(error_sum,  galaxy.get_free_params(), \
                        args=(galaxy, "BFGS", PV_fit), iprint=0, \
                               approx_grad=True,  bounds=bounds, \
                                m=50) 
    
    error = result[1]

    # Set that result
    galaxy.set_free_params(result[0])

    return galaxy, error


def fit_phase4(galaxy, PV_fit=False):
    """ First interpolated parameters fit. 

    We fit the rotationcurve and the surface density here"""


    

    # Fit the data
    galaxy.fitting_counter = 0
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    scales = boundaries.get_scales(galaxy)
    
    solver = 'pswarm'

    
    # Fit the data using the initial functions
    problem = GLP(error_sum, galaxy.get_free_params(),  \
                      maxNonSuccess=10000, mutationrate=0.2,\
                      lb=lower_bound, ub=upper_bound,  maxFunEvals = 1e8,\
                      args=(galaxy,"Particle swarming", PV_fit), maxIter=10000, size=len(galaxy.get_free_params()))
    time = 3600 * 14 # one month.. :(
    result = problem.solve(solver, maxTime=time, \
                               useStopByException = False)
    galaxy.set_free_params(result.xf)
    error = result.ff


    return galaxy, error







def fit_phase5(galaxy, method = "TNC"):
    """User friendly access to the scipy.optimize.minimize routine.

    Type of solver. Should be one of

            'Nelder-Mead'
            'Powell'
            'CG'
            'BFGS'
            'Newton-CG'
            'Anneal'
            'L-BFGS-B'
            'TNC'
            'COBYLA'
            'SLSQP'

    """


    # Fit the data
    galaxy.fitting_counter = 0
    upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
    scales = boundaries.get_scales(galaxy)
    # Fit the data using the initial functions
    result = minimize(error_sum,  galaxy.get_free_params(), \
                          bounds = bounds, \
                          method = method, \
                        args=(galaxy, "Velocity dispersion fixed, %s" % method))
    
    error = 0

    # Set that result
    galaxy.set_free_params(result.x)

    return galaxy, error









def perform_fitting(galaxy, PV_fit=False):
    """Fit the model"""

    # Best error
    galaxy.best_error = 1e99

    # Some plotting output
    plot_interpolated(galaxy) 

   
    # Convert all to spline interpolation
    galaxy.maxr = None    

    # Apply the masks
    galaxy.mask_fitting = masks.get_mask_from_maskedcube(galaxy)
    galaxy = masks.convert_fittingmask_to_VXYmask(galaxy)
    galaxy = masks.convert_VXYmask_to_ZYXmask(galaxy)
    galaxy.maxr = None


    galaxy, error = fit_phase1(galaxy, PV_fit)
    galaxy, error = fit_phase3(galaxy, PV_fit)
    
#galaxy, error = fit_phase4(galaxy, PV_fit)



    # Store the result
    galaxy.save_ini("results/%s.ini" % galaxy.name)
    
    say("My job here is done", color="highlightedmagenta")

    return galaxy

