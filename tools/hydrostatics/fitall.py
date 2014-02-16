#!/usr/bin/python
"""C&C: Advanced halo fitting. This is where the magic happens"""

# Import the support libraries from Galactus as well
import sys
sys.path.append("../..")

# Private libraries
from halofitting import fit_halos
from halosampler import load_base_data
from haloplotting import plot_models
from halosettings import get_settings
from halorandominstance import various_models
from haloMLstellar import get_maxML

# Needed to get to the models in the main directory
from os import chdir
chdir("../..")

# Main routine
def parse(filename):
	"""Main routine"""

	# Get the settings
	settings = get_settings(filename)

	# Get the various data files
	galaxy, stellar, sampler = load_base_data(settings)
	galaxy.uncertainty_free= False

	# Fit the models to the data
 	models = various_models(galaxy, stellar, sampler, x1=settings["r1"], x2=settings["r2"], N_samples=settings["N"])

 	# Estimate ML
 	maximumML = get_maxML(models, settings, galaxy, sampler)

 	# Fit all the models
	models = fit_halos(models, settings, maximumML)

	# Plot the result
 	plot_models(models, settings)
	return






if __name__ == "__main__":

	if len(sys.argv) != 2:
		print "Usage: %s modelname"
		raise SystemExit

	parse(sys.argv[1])
