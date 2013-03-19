#!/usr/bin/python

from progressbar import ProgressBar
from scipy.optimize import leastsq
import pylab
from numpy import zeros, isnan, nan, exp, arange


def filtersinglepoints(image):
    """Meant to filter out all those annoying single points"""
    
    # Placeholder
    newimage = zeros(image.shape)
    
    mask2 = isnan(image)
    mask = 1*(isnan(image) == False)


    # One to the left
    newimage[:-1,:] += mask[1:,:]

    # .. and one to the right 
    newimage[1:,:] += mask[:-1,:]

    # Jump up one time
    newimage[:,:-1] += mask[:,1:]

    # .. and down once more
    newimage[:,1:,] += mask[:,:-1]

    # Clap the bad once out
    newimage[mask2] = 0

    # And return it all back
    newimage[newimage == 0] = nan

    # Set the points in the image
    image[isnan(newimage)] = nan

    return image


def findpositionofmaximum(x,y):
    """Report x where y is max"""

    maxx = -1
    maxy = -1
    
    for i in range(len(x)):
        if maxy < y[i]:
            maxx = x[i]
            maxy = y[i]

    return maxx
        
    

def fitline(xa,ya, plot=False):
    """Fit a single gaussian"""
    
    #if sum(ya) < 0.05:
    #    return [0,0,0]

    # Fitting subfunctions
    #fitfunc = lambda p, x: p[0] / sqrt(pi*p[2]**2) * exp(-((x - p[1]) / p[2])**2)

    sech = lambda x: 2 * exp(x) / (exp(2*x)+1)

    fitfunc = lambda p, x: p[0] * sech((x - p[1]) / p[2])**2
    
    errfunc = lambda p, x, y: (fitfunc(p, x) - y )


    # Guess the input params
    A     = sum(ya)
    x0    = findpositionofmaximum(xa,ya)
    z0    = 15
    
    # Create the vector
    guess = [A, x0, z0]

    # LeastSQ
    result = leastsq(errfunc, guess[:], args=(xa,ya))

    # Check if the result was valid
    #if result[1] != 1:
    #    return [0,0,0]

    if plot:
        
        pylab.plot(xa,ya)
        yb = fitfunc(guess, xa)
        yc = fitfunc(result[0], xa)
        print guess
        print result[0]
        pylab.plot(xa,yb)
        pylab.plot(xa,yc)
        
        pylab.show()
        #raise SystemExit

    return result[0]

def fitplane(data, cellsize):

    # z axis, not very important, only to get the radius in arcsec
    z = arange(data.shape[0]) / 2. * cellsize

    # Run along the radius
    results = []
    for radius in range(data.shape[1]):
        
        # Get the intensitities for this line
        intensitities = data[:,radius]

        [A, x0, z0] = fitline(z, intensitities)

        z0 = abs(z0)

        results.append(z0)

    return results

def flarefitcube(data, cellsize):
    """Open a fits file and fit a Gaussian to every line"""


    # Masks to zero
    data[isnan(data)] = 0

    # Results placeholder
    results = zeros([data.shape[0],data.shape[2]])

    # Progressbar info
    pbar = ProgressBar().start()

    # Fit over every plane
    for i in range(data.shape[0]):

        # Select the plane
        plane = data[i,:,:]

        # Fit the plane
        results[i,:] = fitplane(plane, cellsize)

        # Update the progressbar
        pbar.update(100.0 * i / data.shape[0])
    
    # Finish the progressbar
    pbar.finish()

    def maxi(dataset):
        try:
            return max(dataset)
        except:
            return 0




    results[results == 15] = nan
    results = results * 2
    y = []
    for i in range(data.shape[0]):
        line = results[i,:]
        y.append( maxi(line[line > 0]))

    return results

