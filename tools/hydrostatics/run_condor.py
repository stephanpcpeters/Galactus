#!/usr/bin/python
"""Fit a single halo model"""

# Set matplotlib first
import matplotlib
matplotlib.use('pdf')  

# Import the support libraries from Galactus as well
import sys
sys.path.append("../..")

# Private libraries
from halofitting import fit_halo
from halosampler import load_base_data
from support.objects import Stellar
from halosettings import get_settings
from halorandominstance import various_models
from os.path import exists
from haloMLstellar import get_maxML

# Needed to get to the models in the main directory
from os import chdir
chdir("../..")

# Import to save to disk
import gzip, cPickle


# Main routine
def parse(filename, i):
	"""Main routine"""

	# Get the settings
	settings = get_settings(filename)


	# Check if there still is a result for this
	target = 'tools/hydrostatics/output/%s-%04d.data' % (settings['name'],i)
	if exists(target):
		print "Already found file", target, "and I hate redoing old work"
		return

	# Get the various data files
	galaxy, stellar, sampler = load_base_data(settings)
	galaxy.uncertainty_free= False

	# Fit the models to the data
 	models = various_models(galaxy, stellar, sampler, x1=settings["r1"], x2=settings["r2"], N_samples=settings["N"])

 	# Estimate ML
 	maximumML = get_maxML(models, settings, galaxy, sampler)

	# Create the stellar module
	stellar  = Stellar(settings["stellar_left"])

	# Run the fithalo routine
	result = fit_halo(models, i, None, stellar, maximumML)

	# Save the result to disk
	fp=gzip.open(target, 'wb')
	cPickle.dump(result, fp)
	fp.close()
	print result

	return






if __name__ == "__main__":

	if len(sys.argv) != 3:
		print "Usage: %s modelname index"
		raise SystemExit

	parse(sys.argv[1], int(sys.argv[2]))
