#!/usr/bin/python
"""Fitting routines"""

import pymc

from io import say
from output import save_intensities, save_atoms, \
    plot_integratedprofile, plot_moment0, plot_moment1, plot_moment2,  \
    plot_interpolated, plot_errorprogression
from scipy.optimize import *
from spline import all_to_spline
from os import system
from os.path import exists
import functions
import pylab
from openopt import *
import boundaries
import mainmodel
import masks
from numpy import sum as sum2
from numpy import isnan, arange, amax, float64, array


def plot_error(data, temperature, galaxy, noise):

    temperature[galaxy.mask_fitting == 0] = 0
    data[galaxy.mask_fitting == 0] = 0
    

    plot_error_PV(data, temperature, galaxy)
    plot_error_channels(data, temperature, galaxy, noise)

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



    






def perform_bayesian(galaxy):
    """Fit the model"""

    for repeater in arange(100):

        # Some plotting output
        plot_interpolated(galaxy) 

        print "Free params: %s" % len(galaxy.get_free_params())


        # Convert all to spline interpolation
        galaxy.maxr = None    

        # Apply the masks
        galaxy.mask_fitting = masks.get_mask_from_maskedcube(galaxy)
        galaxy = masks.convert_fittingmask_to_VXYmask(galaxy)
        galaxy = masks.convert_VXYmask_to_ZYXmask(galaxy)
        galaxy.maxr = None


        # Create the Bayesian prior distributions
        upper_bound, lower_bound, bounds = boundaries.get_bounds(galaxy)
        values = galaxy.get_free_params()
        names  = galaxy.get_free_names()

        # Check if valid
        for i in range(len(names)):
            if values[i] > upper_bound[i]:
                values[i] = upper_bound[i]
            elif values[i] < lower_bound[i]:
                values[i] = lower_bound[i]       

        # Presets
        galaxy.phase = "bayesian"
        galaxy.counter   = 0
        galaxy.besterror = 1e80
        galaxy.savecounter = 0


        # Establish all priors
        priors = [pymc.Uniform(names[i], lower_bound[i], upper_bound[i], value=values[i]) for i in range(len(values))]

        # Main model
        @pymc.deterministic
        def f(priors=priors):

            print " ------------------- %s -------------------" % galaxy.counter
            galaxy.counter = galaxy.counter + 1

            # Re-encode the new variables from the fitter
            galaxy.set_free_params(priors)

            # Run the model
            atoms, temperature = mainmodel.model(galaxy)    
            del atoms

            # Apply masking
            data = galaxy.referenceimage[0].copy()
            if not (galaxy.mask_fitting == None):
                m = galaxy.mask_fitting == 1
                a = sum((temperature[0][m] - data[m])**2)
            else:
                a = sum((temperature[0].flatten() - data.flatten())**2)


            # Dump the progress
            f = open("results/%s-error.txt" % galaxy.name, "a")
            f.write("%s\n" % a)
            f.close()

            # Was this the best case so far?
            if a <= galaxy.besterror:
                print "\nImprovement!\n"
                galaxy.besterror    = a
                galaxy.savecounter  = galaxy.savecounter + 1
                galaxy.save_ini("results/%s.ini" % galaxy.name)

            # Check if we need to do plots and saves
            if galaxy.savecounter > 50:

                say("Plotting", "green")

                # Save to disk

                # Plot intermediate results if desired
                if galaxy.requires_interpolated_plots():
                    plot_interpolated(galaxy) 

                # Save the various cubes (mostly you only have one though)
                name = galaxy.name
                for i in range(len(galaxy.image)):
                    galaxy.name = "%s-%.1f" % (name, i)

                    if galaxy.output_moment0:
                        plot_moment0(temperature[i], galaxy)
                    if galaxy.output_moment1:
                        plot_moment1(temperature[i], galaxy)
                    if galaxy.output_moment2:
                        plot_moment2(temperature[i], galaxy)
                    if galaxy.output_integratedprofile:
                        plot_integratedprofile(temperature[i], galaxy)
                    if galaxy.output_cube_intensity:
                        save_intensities(temperature[i], galaxy)    
                galaxy.name = name

                # Save the channelmaps
                plot_error_channels(temperature[0], data, galaxy, galaxy.noise[0])

                # Save the PV
                plot_error_PV(data, temperature[0], galaxy)
                galaxy.savecounter = 0
                pylab.close('all')


            print "\n\nError: %s\n\n" % a
            return a



        obs = pymc.Normal('obs', mu=f, tau=1.0, value=0.0, observed=True)



        # Combine all variables
        model = pymc.Model( priors + [f, obs])



        # Set up the MCMC chain
        filename = "results/%s.db" % galaxy.name
        print "Total of %s free params" % len(galaxy.get_free_params())

        if exists(filename):
            print "Loading old database"
            db = pymc.database.pickle.load(filename)
            mcmc = pymc.MCMC( model, db=db)
            mcmc.restore_sampler_state()


        else:
            print "Beginning new database"
            mcmc = pymc.MCMC( model, db="pickle", dbname=filename)


        # Run the sampler!
        mcmc.sample(25, tune_interval=50, save_interval=50, progress_bar=False, verbose=3 )

        # Save the results
        mcmc.save_state()
        mcmc.db.close()


    

    say("My job here is done", color="highlightedmagenta")

    return

