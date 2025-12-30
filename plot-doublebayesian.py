#!/usr/bin/python

"""Plot the Bayesian analysis results"""

import matplotlib
matplotlib.use('Agg')

from support.parameters import Galaxy
from sys import argv
from numpy import load, std, mean, histogram2d, percentile, arange, array, median
import pylab

def findrange(names, keyword):

    lower, upper = None, None

    for i in arange(len(names)):
        
        if (lower is None) and (names[i][:len(keyword)] == keyword):
            lower = i
        if (names[i][:len(keyword)] == keyword):
            upper = i
        
    return lower, upper+1


def plot_rotationcurve(galaxy, chain, result):
    
    # Get the names
    names = galaxy.get_free_names()

    # Get the range
    a, b = findrange(names, "vrot")
    kpc    = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22

    # Make sure we found all the required parameters
    assert (b-a) == len(galaxy.rotationcurve_x), "Did not find all required components of the surface density"
    
    # Percentile boxes
    p5 = []
    p95 = []
    p10 = []
    p90 = []
    p25, p75 = [], []

    # Figure out the percentiles
    for i in arange(a,b):
        p5.append(percentile(chain[:, i],  50 - 99.73/2 ))
        p95.append(percentile(chain[:, i], 50 + 99.73/2))
        p10.append(percentile(chain[:, i], 50 - 95.45/2 ))
        p90.append(percentile(chain[:, i], 50 + 95.45/2))
        p75.append(percentile(chain[:, i], 50 - 68.27/2))
        p25.append(percentile(chain[:, i], 50 + 68.27/2))

    # Convert to kpc
    x = [i*kpc for i in galaxy.rotationcurve_x]

    # Figure out the optimal
    best = chain[result[result == min(result)][0] , :][a:b]

    pylab.figure()
    pylab.fill_between([0]+x, [0]+p5, [0]+p95, color="red", alpha=0.5)
    pylab.fill_between([0]+x, [0]+p10, [0]+p90, color="yellow", alpha=0.5)
    pylab.fill_between([0]+x, [0]+p25, [0]+p75, color="green", alpha=0.5)
    #pylab.plot([0]+x, [0]+list(best), lw=2, color="black")
    pylab.xlabel("$r$ [kpc]")
    pylab.ylabel("$v_\mathrm{rot}$ [km/s]")
    pylab.title("rotation curve")
    pylab.savefig("results/%s-bayes-rotationcurve.pdf" % galaxy.name)
    pylab.savefig("results/%s-bayes-rotationcurve.png" % galaxy.name)

    return

def plot_velocitydispersion(galaxy, chain, result):
    
    # Get the names
    names = galaxy.get_free_names()
    kpc    = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22

    # Get the range
    print(names)
    a, b = findrange(names, "sigma")

    # Make sure we found all the required parameters
    assert (b-a) == len(galaxy.velocitydispersion_x), "Did not find all required components of the surface density"
    
    # Percentile boxes
    p5 = []
    p95 = []
    p10 = []
    p90 = []
    p25, p75 = [], []

    # Figure out the percentiles
    for i in arange(a,b):
        p5.append(percentile(chain[:, i],  50 - 99.73/2 ))
        p95.append(percentile(chain[:, i], 50 + 99.73/2))
        p10.append(percentile(chain[:, i], 50 - 95.45/2 ))
        p90.append(percentile(chain[:, i], 50 + 95.45/2))
        p75.append(percentile(chain[:, i], 50 - 68.27/2))
        p25.append(percentile(chain[:, i], 50 + 68.27/2))

    # Convert to kpc
    x = [i*kpc for i in galaxy.velocitydispersion_x]

    # Figure out the optimal
    best = chain[result[result == min(result)][0] , :][a:b]

    pylab.figure()
    pylab.fill_between(x, p5, p95, color="red", alpha=0.5)
    pylab.fill_between(x, p10, p90, color="yellow", alpha=0.5)
    pylab.fill_between(x, p25, p75, color="green", alpha=0.5)
    #pylab.plot(x, best, lw=2, color="black")
    pylab.title("velocity dispersion")
    pylab.xlabel("$r$ [kpc]")
    pylab.ylabel("$\\sigma$ [km/s]")
    pylab.savefig("results/%s-bayes-velocitydispersion.pdf" % galaxy.name)
    pylab.savefig("results/%s-bayes-velocitydispersion.png" % galaxy.name)

    return

def plot_flaring(galaxy, chain, result):
    
    # Get the names
    names = galaxy.get_free_names()

    kpc    = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22
    # Get the range
    a, b = findrange(names, "flaring")

    # Make sure we found all the required parameters
    assert (b-a) == len(galaxy.flaring_x), "Did not find all required components of the surface density"
    
    # Percentile boxes
    p5 = []
    p95 = []
    p10 = []
    p90 = []
    p25, p75 = [], []

    # Figure out the percentiles
    for i in arange(a,b):
        p5.append(percentile(chain[:, i],  50 - 99.73/2 ))
        p95.append(percentile(chain[:, i], 50 + 99.73/2))
        p10.append(percentile(chain[:, i], 50 - 95.45/2 ))
        p90.append(percentile(chain[:, i], 50 + 95.45/2))
        p75.append(percentile(chain[:, i], 50 - 68.27/2))
        p25.append(percentile(chain[:, i], 50 + 68.27/2))

    # Figure out the optimal
    best = chain[result[result == min(result)][0] , :][a:b]

    # Convert to kpc
    x = [i*kpc for i in galaxy.flaring_x]

    pylab.figure()
    pylab.fill_between(x, kpc*2.3548201*array(p5), kpc*2.3548201*array(p95), color="red", alpha=0.5)
    pylab.fill_between(x, kpc*2.3548201*array(p10), kpc*2.3548201*array(p90), color="yellow", alpha=0.5)
    pylab.fill_between(x, kpc*2.3548201*array(p25), kpc*2.3548201*array(p75), color="green", alpha=0.5)
    #pylab.plot(x, kpc*2.3548201*array(best), lw=2, color="black")
    pylab.title("flaring")
    pylab.xlabel("$r$ [kpc]")
    pylab.ylabel("FWHM [kpc]")
    pylab.savefig("results/%s-bayes-flaring.pdf" % galaxy.name)
    pylab.savefig("results/%s-bayes-flaring.png" % galaxy.name)


    return

def plot_surfacedensity(galaxy, chain, result):
    
    # Get the names
    names = galaxy.get_free_names()

    # Get the range
    a, b = findrange(names, "surfacedensity")

    kpc    = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22
    # Make sure we found all the required parameters
    assert (b-a) == len(galaxy.surfacedensity_x), "Did not find all required components of the surface density"
    
    # Percentile boxes
    p5 = []
    p95 = []
    p10 = []
    p90 = []
    p25, p75 = [], []

    # Figure out the percentiles
    for i in arange(a,b):
        p5.append(percentile(chain[:, i],  50 - 99.73/2 ))
        p95.append(percentile(chain[:, i], 50 + 99.73/2))
        p10.append(percentile(chain[:, i], 50 - 95.45/2 ))
        p90.append(percentile(chain[:, i], 50 + 95.45/2))
        p75.append(percentile(chain[:, i], 50 - 68.27/2))
        p25.append(percentile(chain[:, i], 50 + 68.27/2))

    # Figure out the optimal
    best = chain[result[result == min(result)][0] , :][a:b]

    # Convert to kpc
    x = [i*kpc for i in galaxy.surfacedensity_x]

    pylab.figure()
    pylab.fill_between(x, 1e20*array(p5), 1e20*array(p95), color="red", alpha=0.5)
    pylab.fill_between(x, 1e20*array(p10), 1e20*array(p90), color="yellow", alpha=0.5)
    pylab.fill_between(x, 1e20*array(p25), 1e20*array(p75), color="green", alpha=0.5)
    #pylab.plot(x, 1e20*array(best), lw=2, color="black")
    pylab.title("surface density")
    pylab.xlabel("$r$ [kpc]")
    pylab.ylabel("column density [atoms/cm$^2$]")
    pylab.savefig("results/%s-bayes-columndensity.pdf" % galaxy.name)
    pylab.savefig("results/%s-bayes-columndensity.png" % galaxy.name)

    return






# Usage info
if not len(argv) in [2,3]:
    print("Usage: %s galaxyname [position]" % argv[0])
    raise SystemExit
if len(argv) == 3:
    position = int(argv[2])
else:
    position = None

# Load the galaxy parameters
galaxyname = argv[1]
print("Loading data for galaxy %s" % galaxyname)
filename = "results/%s-left.ini" % galaxyname
galaxy = Galaxy()
galaxy.parse_ini(filename)

# Load the chains
chain2   = load("results/%s-right-chain.npy" % galaxyname)
result2 = load("results/%s-right-results.npy" % galaxyname)
chain   = load("results/%s-left-chain.npy" % galaxyname)
result = load("results/%s-left-results.npy" % galaxyname)


# Plot the Bayesian data and ask what part you want to use
if position is None:
    print("\nThe next plot shows the full chain of the data. If you want to use a subset, remember from where you want to use. Otherwise give value 0.")
    pylab.plot(result)
    pylab.plot(result2)
    pylab.show()
    position = int(input("Position?> "))


chain = array(list(chain[position:]) + list(chain2[position:]))
result = array(list(result[position:]) + list(result2[position:]))

# Plot the rotation curve
if galaxy.rotationcurve_function == 4:
    print("\nPlotting rotation curve")
    plot_rotationcurve(galaxy, chain, result)

if galaxy.surfacedensity_function == 4:
    print("\nPlotting surface density")
    plot_surfacedensity(galaxy, chain, result)

if galaxy.surfacedensity_function == 4:
    print("\nPlotting velocity dispersion")
    plot_velocitydispersion(galaxy, chain, result)

if galaxy.flaring_function == 4:
    print("\nPlotting flaring")
    plot_flaring(galaxy, chain, result)

pylab.show()
