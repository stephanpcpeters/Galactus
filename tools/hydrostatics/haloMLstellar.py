"""Estimate the maximum mass-to-light ratio of the stellar data"""

from support.objects import HI, Stellar
from numpy import array, sqrt, linspace
import pylab


def get_maxML(models, settings, galaxy, chain):
	"""Main routine"""

	# Set the data to the optimal solution
	galaxy.set_free_params(chain[-1,:])

	# Create a new HI object
	neutral_hydrogen = HI(galaxy)

	# Get the radii
	r = array(galaxy.rotationcurve_x) * galaxy.parsec_per_pixel 
	r = r[r <= settings['r2']]
	
	# Get the rotations from the HI
	v_HI      = neutral_hydrogen.get_vgas(r.copy())
	v_total   = neutral_hydrogen.get_vobs(r.copy())

	# Create the stellar module
	stellar  = Stellar(settings["stellar_left"])


	comparison = sqrt(v_total[0]**2 - v_HI[0]**2)

	pylab.plot(r, v_HI)
	pylab.plot(r, v_total)

	good = None
	for i in linspace(0.1, 50.0, 100):
		stellar.ML = i
		v_stars = stellar.get_vstar(r.copy())
		if v_stars[0] <= comparison:
			good = i
			pylab.plot(r, v_stars, '--', color='black')

	stellarmass = (good*stellar.luminosity)

	print "\n\nMaximum rotation curve decomposition: \nHighest M/L was", good
	print "This implies a maximum stellar disk mass of %.3g Msun\n\n" % stellarmass
	#pylab.show()

	return good