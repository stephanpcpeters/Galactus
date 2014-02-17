#!/usr/bin/python
"""C&C: Advanced halo fitting. This is where the magic happens"""

# Set up matplotlib
import matplotlib
matplotlib.use('Agg')  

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

# Locally required
from numpy import zeros, array, percentile, histogram2d, meshgrid, array
import glob
import triangle
import cPickle, gzip
import pylab

# Needed to get to the models in the main directory
from os import chdir
chdir("../..")


def fit_halos(models, settings, maximumML):



	# Get all the data objects
	validfiles = glob.glob("tools/hydrostatics/output/%s-*.data" % settings['name'])
	assert len(validfiles) > 0, "No valid files found!"
	validfiles.sort()





	# Templates
	Qs               = zeros(len(validfiles))
	centraldensities = zeros(len(validfiles))
	scalelengths     = zeros(len(validfiles))
	funs             = zeros(len(validfiles))
	Mhalos           = zeros(len(validfiles))
	vs               = zeros((models["v_total"].shape[0], len(validfiles)))
	Fs               = zeros((models["v_total"].shape[0], len(validfiles)))
	vstellar         = zeros((models["v_total"].shape[0], len(validfiles)))
	Fstellar         = zeros((models["v_total"].shape[0], len(validfiles)))
	


	print "\nLoading results from %s files" % len(validfiles)
	super_samples = []
	for i, filename in enumerate(validfiles):

		F, v, q, scalelength, density, ML, fun, Mhalo, samples, v_star, F_star = cPickle.loads(gzip.open(filename).read())
		Qs[i] = q
		centraldensities[i] = density
		funs[i] = fun
		scalelengths[i] = scalelength
		vs[:,i] = v
		Fs[:,i] = F
		Mhalos[i] = Mhalo
		vstellar[:,i]  = v_star  
		Fstellar[:,i]  = F_star  



	print "Done"


















	# Create a mask to only select the available data items
	m = array(["tools/hydrostatics/output/%s-%04d.data" % (settings['name'],i) in validfiles for i in range(settings['N'])])
	assert m.sum() == len(validfiles), "Initial list of models not compatible with final list"

	# Set the results
	models["Q"] = Qs
	models["centraldensity"] = centraldensities
	models["scalelength"] = scalelengths
	models["v_halo"] = vs
	models["F_halo"] = Fs
	models["v_stellar"] = vstellar
	models["F_stellar"] = Fstellar
	models["M_halo"] = Mhalos
	models["funs"]   = funs
	models["F_total"] = models["F_total"][:,m]  
	models["F_HI"] = models["F_HI"][:,m]        
	models["F_SMBH"] = models["F_SMBH"][:,m]  
	models["v_HI"] = models["v_HI"][:,m]        
	models["v_total"] = models["v_total"][:,m]     
	models["v_SMBH"] = models["v_SMBH"][:,m]  



	# Additional filtering
	m = models['funs'] <= percentile(models['funs'], 25)
	models["Q"] = Qs[m]
	models["centraldensity"] = centraldensities[m]
	models["scalelength"] = scalelengths[m]
	models["v_halo"] = vs[:,m]
	models["F_halo"] = Fs[:,m]
	models["v_stellar"] = vstellar[:,m]  
	models["F_stellar"] = Fstellar[:,m]  
	models["M_halo"] = Mhalos[m]
	models["funs"]   = funs[m]
	models["F_total"] = models["F_total"][:,m]  
	models["F_HI"] = models["F_HI"][:,m]        
	models["F_SMBH"] = models["F_SMBH"][:,m]  
	models["v_HI"] = models["v_HI"][:,m]        
	models["v_total"] = models["v_total"][:,m]     
	models["v_SMBH"] = models["v_SMBH"][:,m]  











	return models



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

 	# Fit all the models
	models = fit_halos(models, settings, None)

	# Plot the result
 	plot_models(models, settings)
	return






if __name__ == "__main__":

	if len(sys.argv) != 2:
		print "Usage: %s modelname"
		raise SystemExit

	parse(sys.argv[1])
