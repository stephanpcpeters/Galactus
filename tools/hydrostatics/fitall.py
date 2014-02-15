#!/usr/bin/python
"""C&C: Advanced halo fitting. This is where the magic happens"""

import sys
sys.path.append("../..")


from sys import argv
import pylab
import emcee, gzip, cPickle
from progressbar import ProgressBar
import numpy.random
from scipy.optimize import *
from numpy import array, linspace, zeros, swapaxes, percentile, arctan, complex128,arccos,pi, mean, arange, abs, sqrt, meshgrid, isnan
from support.parameters import Galaxy
from scipy.interpolate import interp1d
from support import costfunctions, boundaries
from support.objects import Stellar, HI, Halo, HaloGrid, SMBH
from support.transforms import parameter_transformation
from scipy.integrate import quad
from support import iniparse
from os.path import exists
#from astropy.nddata.convolution.convolve import convolve_fft
from astropy.convolution import convolve_fft
import triangle


G = 6.67384E-11 # N m^2 / kg^2
centimeter_per_parsec = 3.086e18
meter_per_parsec      = centimeter_per_parsec / 100
hydrogen_atom_in_kg   = 1.673533e-27
solarmass_in_kg     = 1.988435e30


from os import chdir
chdir("../..")



def findrange(names, keyword):

    lower, upper = None, None

    for i in arange(len(names)):
        
        if (lower is None) and (names[i][:len(keyword)] == keyword):
            lower = i
        if (names[i][:len(keyword)] == keyword):
            upper = i
        
    return lower, upper+1


def smoothchains(chain, galaxy):
    
    # Get the names
    names = galaxy.get_free_names()

    # Get the range
    if galaxy.rotationcurve_function == 4:
        a, b = findrange(names, "vrot") 
        chain[a:b] = smooth(chain[a:b],1)

    # Get the range
    if galaxy.surfacedensity_function == 4:
        a, b = findrange(names, "surfacedensity") 
        chain[a:b] = smooth(chain[a:b],1)

    # Get the range
    if galaxy.flaring_function == 4:
        a, b = findrange(names, "flaring") 
        chain[a:b] = smooth(chain[a:b],1)

    # Get the range
    if galaxy.velocitydispersion_function == 4:
        a, b = findrange(names, "sigma") 
        chain[a:b] = smooth2(chain[a:b],1)


    return chain


def smooth(data, dx=1):

    window = [1,2,1]
    result = convolve_fft(data, window, normalize_kernel=True, ignore_edge_zeros=True )
    assert len(result) == len(data)
    return result   

def smooth2(data, dx=1):

    window = [2,2,2,2,2]
    result = convolve_fft(data, window, normalize_kernel=True, ignore_edge_zeros=True )
    assert len(result) == len(data)
    return result   


def get_sane_sampler(filename, galaxy, N_samples=1000):
	"""Get a sampler which is based on the internal parameters"""

	# Get the HI sampler
	print "\nLoading the sampler"
	sampler = cPickle.loads(gzip.open(filename, 'rb').read())		


	# Reshape the chain
	chain = swapaxes(sampler.chain, 0, 1)
	chain = chain.reshape(chain.shape[0]*chain.shape[1], chain.shape[2])
	chain = chain[-N_samples:, :]

	chain[-1, :] = sampler.chain[sampler.lnprobability.max() == sampler.lnprobability][0]

	# Get the boundaries
	upper_bound, lower_bound = boundaries.get_bounds(galaxy)[:2]

	# Create a coordinate tranformer
	transformer = parameter_transformation(lower_bound, upper_bound)


    # Santize the chain to internal coordinates
	print "\nParsing the sampler into internal coordinates for %s samples" % (sampler.chain.shape[0]*sampler.chain.shape[1]) 

	#pbar = ProgressBar()
	#pbar.start()   
	#count = 0
	#for i in range(chain.shape[0]):
	#	chain[i,:] = smoothchains(chain[i,:], galaxy)
	#	#chain[i,:] = transformer.external_to_internal(chain[i,:])
	#	pbar.update(100.0*count / chain.shape[0] )
	#	count += 1
	#pbar.finish()
	return chain


def join_chains(chain1, chain2):
	"""Take the average of the two chains"""

	print "\nJoining the two chains"
	assert chain1.shape == chain2.shape, "Shape of chains does not match"

	tmp = zeros((chain1.shape[0], chain1.shape[1], 2))
	tmp[:,:,0] = chain1
	tmp[:,:,1] = chain2
	tmp = tmp.mean(axis=2)

	print tmp

	assert chain1.shape == tmp.shape, "Output chain shape does not make sense"

	return tmp

def load_base_data(settings):
	"""Load the various data files"""

	# Get the HI base model
	galaxy_left  = Galaxy(settings["HI_left"])
	galaxy_right = Galaxy(settings["HI_left"])

	# Get the Stellar base model
	stellar_left  = Stellar(settings["stellar_left"])
	#stellar_right = Stellar(settings["stellar_right"]) # TODO

	# Get the sampler
	chain_left = get_sane_sampler(settings["sampler_left"], galaxy_left, settings["N"])
	chain_right = get_sane_sampler(settings["sampler_right"], galaxy_right, settings["N"])

	# Combine the chains
	#chain = join_chains(chain_left, chain_right)

	# Combine the chains
	combined = zeros((2, chain_left.shape[0], chain_left.shape[1]))
	combined[0,:,:] = chain_left
	combined[1,:,:] = chain_right
	combined = combined.mean(axis=0)

	# Average the combined chain
	print "Averaging the combined chain"
	pbar = ProgressBar()
	pbar.start()   
	count = 0
	for i in range(combined.shape[0]):
		combined[i,:] = smoothchains(combined[i,:], galaxy_left)
		pbar.update(100.0*count / combined.shape[0] )
		count += 1
	pbar.finish()

	return galaxy_right, stellar_left, combined


def various_models(galaxy, stellar, chain, x1=2000, x2=9000, N_samples=10000):
	"""Return multiple models. We take N samples and between x1 and x2 (in pc)"""

	# The radii to which to fit
	# Note that we are excluding the outer two points because we have used smoothing
	r = array(galaxy.rotationcurve_x) * galaxy.parsec_per_pixel # [parsec]
	r = r[r >= x1] 
	r = r[r <= x2]


	N_positions = len(r)

	height = 100                                               # height in parsec

	# results placeholder
	v_HI      = zeros((N_positions, N_samples))
	v_stellar = zeros((N_positions, N_samples))
	v_total   = zeros((N_positions, N_samples))
	v_SMBH    = zeros((N_positions, N_samples))
	F_HI      = zeros((N_positions, N_samples))
	F_stellar = zeros((N_positions, N_samples))
	F_total   = zeros((N_positions, N_samples))
	F_SMBH    = zeros((N_positions, N_samples))


	# run over all points
	print "\nCalculating the forces for the last %s samples" % N_samples
	pbar = ProgressBar()
	pbar.start()
	for i in range(N_samples):

		pbar.update(100.0* i / N_samples)

		# Set the HI parameters
		galaxy.set_free_params(chain[i,:])
		neutral_hydrogen = HI(galaxy)

		# Set the stellar parameters
		stars = stellar.random_instance()

		# Get the rotations from the HI
		v_HI[:,i]      = neutral_hydrogen.get_vgas(r.copy())
		v_total[:,i]   = neutral_hydrogen.get_vobs(r.copy())
		v_stellar[:,i] = stars.get_vstar(r.copy())
		blackhole      = SMBH(v_HI[:,i].max())
		v_SMBH[:,i]    = blackhole.get_vSMBH(r.copy())


		# Get the forces
		F_total[:,i]   = neutral_hydrogen.get_dKdz_total(r.copy(), height) 
		F_HI[:,i]      = neutral_hydrogen.get_dKdz(r.copy(), height)
		F_stellar[:,i] = stars.get_dKdz(r.copy() , height) 
		F_SMBH[:,i]    = blackhole.get_dKdz(r.copy() , height) 
	pbar.finish()

    # Create a results object
	results = {}
	results["F_total"]   = F_total
	results["F_HI"]      = F_HI
	results["F_stellar"] = F_stellar
	results["F_SMBH"]    = F_SMBH
	results["v_HI"]      = v_HI
	results["v_total"]   = v_total
	results["v_stellar"] = v_stellar	
	results["v_SMBH"]    = v_SMBH	
	results["r"] = r
	return results



def get_percentiles(chain):
	"""Get the percentiles for a particular model"""

	p5  = percentile(chain,  50 - 99.73/2, axis=1)
	p95 = percentile(chain, 50 + 99.73/2, axis=1)
	p10 = percentile(chain, 50 - 95.45/2, axis=1)
	p90 = percentile(chain, 50 + 95.45/2, axis=1)
	p75 = percentile(chain, 50 - 68.27/2, axis=1)
	p25 = percentile(chain, 50 + 68.27/2, axis=1)

	return p5,p95,p10,p90,p75,p25

def plot_models(models, settings):
	"""Plot all models"""

	pylab.figure(1)
	pylab.title("Rotation")

	pylab.figure(2)
	pylab.title("Forces")

	r = models['r'] 

	# rotations
	pylab.figure(1)
	dr = (r.max() - r.min())/10.
	textpositions_x = linspace(r.min()+dr, r.max()-dr, 6)
	textpositions_y = []

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_SMBH"])
	pylab.fill_between(r, p5,  p95, color="#DD77AA", alpha=0.4)
	pylab.fill_between(r, p10, p90, color="#AA4477", alpha=0.4)
	pylab.fill_between(r, p25, p75, color="#771144", alpha=0.4)
	textpositions_y += [interp1d(r,p75)(textpositions_x[0])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_stellar"])
	pylab.fill_between(r, p5,  p95, color="#DDDD77", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#AAAA44", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#777711", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[1])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_halo"])
	pylab.fill_between(r, p5,  p95, color="#DD7777", alpha=0.4)
	pylab.fill_between(r, p10, p90, color="#AA4444", alpha=0.4)
	pylab.fill_between(r, p25, p75, color="#771111", alpha=0.4)
	textpositions_y += [interp1d(r,p75)(textpositions_x[2])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_total"])
	pylab.fill_between(r, p5,  p95, color="#99CCBB", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#44AA88", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#117755", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[3])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_HI"])
	pylab.fill_between(r, p5,  p95, color="#77AADD", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#4477AA", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#114477", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[4])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(sqrt(models["v_HI"]**2 + models["v_SMBH"]**2 + models["v_stellar"]**2 + models["v_halo"]**2))
	pylab.fill_between(r, p5,  p95, color="#C0C0C0", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#CCCCCC", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#666666", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[5])]
	texts = ['SMBH', 'Stellar',  'Halo', 'Observed','HI', 'Theoretical']

	for xi, yi, text in zip(textpositions_x, textpositions_y, texts):
		pylab.annotate(
	        text, 
	        xy = (xi, yi), xytext = (0,35),
	        textcoords = 'offset points', ha = 'center', va = 'top',
	        bbox = dict(boxstyle = 'round,pad=.1', fc='white', ec = 'white'),
	        arrowprops = dict(arrowstyle = '->', connectionstyle = 'arc3,rad=0'))








	pylab.xlabel("$r$ [pc]")
	pylab.ylabel("$v\_{rot}$ [km/s]")

	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-rotationcurve.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-rotationcurve.png" % settings["name"])



	# Forces
	pylab.figure(2)
	dr = (r.max() - r.min())/10.
	textpositions_x = linspace(r.min()+dr, r.max()-dr, 6)
	textpositions_y = []
	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_SMBH"])
	pylab.fill_between(r, p5,  p95, color="#DD77AA", alpha=0.4)
	pylab.fill_between(r, p10, p90, color="#AA4477", alpha=0.4)
	pylab.fill_between(r, p25, p75, color="#771144", alpha=0.4)
	textpositions_y += [interp1d(r,p75)(textpositions_x[0])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_stellar"])
	pylab.fill_between(r, p5,  p95, color="#DDDD77", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#AAAA44", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#777711", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[1])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_total"])
	pylab.fill_between(r, p5,  p95, color="#99CCBB", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#44AA88", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#117755", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[2])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_halo"])
	pylab.fill_between(r, p5,  p95, color="#DD7777", alpha=0.4)
	pylab.fill_between(r, p10, p90, color="#AA4444", alpha=0.4)
	pylab.fill_between(r, p25, p75, color="#771111", alpha=0.4)
	textpositions_y += [interp1d(r,p75)(textpositions_x[3])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_HI"])
	pylab.fill_between(r, p5,  p95, color="#77AADD", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#4477AA", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#114477", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[4])]


	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_HI"] + models["F_SMBH"] + models["F_stellar"] + models["F_halo"])
	pylab.fill_between(r, p5,  p95, color="#C0C0C0", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#CCCCCC", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#666666", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[5])]


	texts = ['SMBH', 'Stellar', 'Observed', 'Halo', 'HI', 'Theoretical']

	for xi, yi, text in zip(textpositions_x, textpositions_y, texts):
		pylab.annotate(
	        text, 
	        xy = (xi, yi), xytext = (0,-15),
	        textcoords = 'offset points', ha = 'center', va = 'top',
	        bbox = dict(boxstyle = 'round,pad=.1', fc='white', ec = 'white'),
	        arrowprops = dict(arrowstyle = '->', connectionstyle = 'arc3,rad=0'))




	pylab.xlabel("$r$ [pc]")
	pylab.ylabel("$dF/dz$ [km/s]$^2$ / [parsec]$^2$")

	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-zgradient.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-zgradient.png" % settings["name"])


	# Plot the individual points
	pylab.figure(3)
	pylab.title("Q")
	pylab.hist(models["Q"], bins=16)
	pylab.xlabel("$q$")
	pylab.ylabel("$N$")
	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-histogram_Q.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-histogram_Q.png" % settings["name"])

	pylab.figure(4)
	pylab.title("central density")
	pylab.xlabel("$\\rho_0$")
	pylab.ylabel("$N$")
	pylab.hist(models["centraldensity"], bins=16)
	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-histogram_rho0.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-histogram_rho0.png" % settings["name"])

	pylab.figure(5)
	pylab.xlabel("$z_0$")
	pylab.ylabel("$N$")
	pylab.title("scalelength")
	pylab.hist(models["scalelength"], bins=16)
	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-histogram_z0.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-histogram_z0.png" % settings["name"])


	pylab.figure(6)
	pylab.xlabel("")
	pylab.ylabel("$N$")
	pylab.title("Error distribution")
	pylab.hist(models["funs"], bins=16)
	#pylab.axvline(settings['threshold'], color="red")
	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-histogram_mass.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-histogram_mass.png" % settings["name"])


	pylab.show()
	return


def fit_halo(models, i, halomodels, height=100):

	# Get the data from the model
	F_total = models["F_total"][:,i]  
	F_HI = models["F_HI"][:,i]       
	F_stellar = models["F_stellar"][:,i]  
	F_SMBH = models["F_SMBH"][:,i]  
	v_HI = models["v_HI"][:,i]        
	v_total = models["v_total"][:,i]     
	v_stellar = models["v_stellar"][:,i]  
	v_SMBH = models["v_SMBH"][:,i]  
	r = models["r"]

	# HACK
	#v_SMBH = v_stellar = 0.0
	#F_stellar = F_SMBH = 0.0




	# Calculate the best fit to the rotation
	v_fit = (v_total**2 - v_HI**2 - v_stellar**2 - v_SMBH**2)
	F_fit = F_total - F_HI - F_stellar - F_SMBH



	# ======== FIT ROTATION CURVE ==========

	def get_F(R, height, rho0, scalelength, q):
		"""Calculate the vertical force Fz"""

		# Do the calculations
		# (based on Sackett 1994)
		density = rho0 / meter_per_parsec**3 * solarmass_in_kg
		z       = height * meter_per_parsec
		r       = R.copy() * meter_per_parsec
		r0      = scalelength * meter_per_parsec

		density = complex128(density)
		z = complex128(z)
		r0 = complex128(r0)
		q = complex128(q)
		r = r.astype(complex128)

		# Do the calculations
		# (based on Sackett 1994)




		v_H = lambda G, density, r0, q: sqrt(4 * pi * G * density * r0**2 * q * arccos(q) / sqrt(1-q**2)) # checks out

		a = lambda q, r0: (1 - q**2) * r0**2             
		b = lambda z, r, q, r0: z**2 + r**2 + (1 - q**2) * r0**2 
		c = lambda z: z**2                              

		h     = lambda z, r, q, r0:    sqrt(b(z, r, q, r0)**2 - 4 * a(q, r0) * c(z))                
		gamma = lambda q:              sqrt(1-complex(q)**2) / q                
		nu    = lambda z, r, q, r0: sqrt(complex(2.)*c(z) / (b(z, r, q, r0) - h(z, r, q, r0)))  
		mu    = lambda z, r, q, r0: sqrt(complex(2.)*c(z) / (b(z, r, q, r0) + h(z, r, q, r0)))                






		Fz = lambda G, density, r0, q, z, r: -v_H(G, density, r0, q)**2 * z * gamma(q) / (h(z, r, q, r0) * arctan(gamma(q))) * \
		           (arctan(gamma(q)*mu( z, r, q, r0)) / (gamma(q)*mu( z, r, q, r0)) - arctan(gamma(q)*nu( z, r, q, r0)) / (gamma(q)*nu( z, r, q, r0)))


		Fr = lambda G, density, r0, q, z, r: -v_H(G, density, r0, q)**2 * r * gamma(q) / (h(z, r, q, r0) * arctan(gamma(q))) * \
					(mu( z, r, q, r0)**2 / (mu( z, r, q, r0)**2 - 1) * (arctan(gamma(q)*mu( z, r, q, r0)) / (gamma(q)*mu( z, r, q, r0)) - arctan(gamma(q))/gamma(q)) -\
					nu( z, r, q, r0)**2 / (nu( z, r, q, r0)**2 - 1) * (arctan(gamma(q)*nu( z, r, q, r0)) / (gamma(q)*nu( z, r, q, r0)) - arctan(gamma(q))/gamma(q))) 
		 

		# Lots of self-checks. Self-checks are good.
		assert a(0.5, 11) == 90.75
		assert b(1, 2, 0.5, 11) == 95.75
		assert c(1) == 1.
		assert ("%.5g" % h(1,2,0.5,11)) == "93.835"
		assert '1.7321' == ("%.5g" % gamma(0.5))
		assert '1.022' == ("%.5g" % nu(1.,2.,0.5,11.))
		assert '0.10271' == ("%.5g" % mu(1,2,0.5,11))
		assert '30.32' == ("%.5g" % v_H(1,1,11,0.5))
		assert "-6.3647"  == ("%.5g" %  Fz(1,1,11,0.5,1,2))
		assert "-5.7423" == ("%.5g" % Fr(1,1,11,0.5,1,2))
		assert a(2,100) == -30000
		assert b(22,200,2,100) == 10484
		assert c(22) == 484
		assert h(22,200,2,100) == sqrt(167994256)
		assert gamma(2) == sqrt(complex(-3)) / 2
		assert "-0.625103455642j" == ("%s" % nu(22.,200.,2.,100.)),nu(22.,200.,2.,100.)
		assert '0.20319' == ("%.5f" % mu(22.,200.,2.,100.)),  ("%.5f" % mu(22.,200.,2.,100.))

		return Fz(G, density, r0, q, z, r), Fr(G, density, r0, q, z, r)

	def get_Fz(R, height, rho0, scalelength, q):
		"""Get the vertical force"""
		return get_F(R, height, rho0, scalelength, q)[0]


	def get_Fr(R, height, rho0, scalelength, q):
		"""Get the radial force"""
		return get_F(R, height, rho0, scalelength, q)[1]

	def get_v(R, height, rho0, scalelength, q):
		"""Get the rotation in km/s"""
		F = abs(get_Fr(R, height, rho0, scalelength, q))
		x = R * meter_per_parsec
		return sqrt(F*x) / 1000

	def get_dKdz(R, z, rho0, scalelength, q):
	
		# Take the derivative of Fz
		dKdz = (get_Fz(R, z+1, rho0, scalelength, q) - get_Fz(R, z-1, rho0, scalelength, q)) / (2*meter_per_parsec)

		# Convert from N kg / m^2 to N kg / pc^2
		dKdz *= meter_per_parsec**2 / 1000**2
		return -abs(dKdz)


	def rescale(x, reference):

		return (x - reference.min()) / (reference.max() - reference.min())

	def f(params, r):
		"""Fit the rotation assuming a spherical halo"""

		[rho0, Rc, q ] = params

		v0 = array(list(v_fit))
		#v1 = v(rho0, Rc, q, array(list(r)))**2
		v1 = get_v(models["r"].copy(), 100, rho0, Rc, q)**2
		F0 = F_fit
		F1 = get_dKdz(models["r"].copy(), 100, rho0, Rc, q)

		v0 = rescale(v0, v_fit)
		v1 = rescale(v1, v_fit)
		F0 = rescale(F0, F_fit)
		F1 = rescale(F1, F_fit)

		vrot   = ((v0-v1)**2).sum() 
		forces = ((F0-F1)**2).sum() 
		
		#print vrot, forces

		return forces + vrot



	#[rho0, Rc, q ] = fmin(f, [0.8, 800, 0.9], disp=False, maxiter=1000, maxfun=4000, args=(models["r"].copy(),))

	bounds = ((0.0, 2.0), (100.0, 10000), (0.5, 5.5))
	[rho0, Rc, q ] = minimize(f, [0.8, 800, 0.9], bounds=bounds, method='SLSQP', args=(models["r"].copy(),))["x"]







	def lnprob(theta, r):
		"""Fitting function for MCMC. Includes boundaries"""


		for i, param in enumerate(theta):
			if param < bounds[i][0] or param > bounds[i][1]:
				return -numpy.inf

		lp = -0.5*f(theta, r)
		if not numpy.isfinite([lp]):
			return -numpy.inf
		return lp



	ndim, nwalkers = 3, 50
	pos = [array([rho0, Rc, q ]) + 1e-4*numpy.random.randn(ndim) for i in range(nwalkers)]
	sampler = emcee.EnsembleSampler(nwalkers, ndim, lnprob, args=([r]))

	# Clear and run the production chain.	print("Running MCMC...")
	sampler.run_mcmc(pos, 5000, rstate0=numpy.random.get_state())
	print("Done.")


	"""
	pylab.close('all')
	for i in range(sampler.chain.shape[2]):
		pylab.figure()
		pylab.title("%s" % i)
		for j in range(sampler.chain.shape[0]):
			pylab.plot(sampler.chain[j,:,i], color='black', alpha=0.3)
		pylab.tight_layout()
	pylab.show()

	raise SystemExit


	"""












	burnin = 4000
	samples = sampler.chain[:, burnin:, :].reshape((-1, ndim))
	
	rho0, Rc, q = map(lambda v: (v[1], v[2]-v[1], v[1]-v[0]),
	                             zip(*numpy.percentile(samples, [16, 50, 84],
	                                                axis=0)))
	
	#print "rho0", rho0
	#print "Rc", Rc
	#print "q", q

	rho0 = rho0[0]
	Rc = Rc[0]
	q = q[0]




	error = f([rho0, Rc, q ], models["r"].copy())
	ve = get_v(models["r"].copy(), 100, rho0, Rc, q)
	F = get_dKdz(models["r"].copy(), 100, rho0, Rc, q)


















 
	if False:# q > 1.8:
		pylab.figure(1)
		pylab.plot(models['r'], v_total, label="observed")
		pylab.plot(models['r'], sqrt(ve**2 + v_stellar**2 + v_SMBH**2 + v_HI**2), "--", label="combined")
		pylab.legend()

		pylab.figure(2)
		pylab.plot(models['r'], F_total, label="observed")
		pylab.plot(models['r'], F_HI + F_stellar + F_SMBH + F, "--", label="combined")
		pylab.legend()

		pylab.show()

	return -abs(F), abs(ve), q, Rc, rho0, error, 1, samples




def fit_halos(models, settings):

	# Generate the fitting template
	#halomodels = HaloGrid(models["r"], name=models["name"])
	halomodels = None

	# Templates
	Qs               = zeros(models["v_total"].shape[1])
	centraldensities = zeros(models["v_total"].shape[1])
	scalelengths     = zeros(models["v_total"].shape[1])
	funs             = zeros(models["v_total"].shape[1])
	Mhalos           = zeros(models["v_total"].shape[1])
	vs               = zeros((models["v_total"].shape[0], models["v_total"].shape[1]))
	Fs               = zeros((models["v_total"].shape[0], models["v_total"].shape[1]))
	

	print "\nFitting models"

	pbar = ProgressBar()
	pbar.start()   
	super_samples = zeros((50000, models["v_total"].shape[1], 3))
	for i in range(models["v_total"].shape[1]):
		F, v, q, scalelength, density, fun, Mhalo, samples = fit_halo(models, i, halomodels)
		Qs[i] = q
		centraldensities[i] = density
		funs[i] = fun
		scalelengths[i] = scalelength
		vs[:,i] = v
		Fs[:,i] = F
		Mhalos[i] = Mhalo
		super_samples[:,i,:] = samples

		pbar.update(100.0 * i / models["v_total"].shape[1])


	pbar.finish()

	samples = super_samples.reshape((super_samples.shape[0]*super_samples.shape[1], 3))

	pylab.close('all')
	pylab.figure(1)
	pylab.xlabel('rho0 [Msun/pc$^3$')
	pylab.ylabel("N")
	pylab.hist(samples[:,0], bins=40)
	pylab.savefig("rho0.png")


	pylab.figure(2)
	pylab.xlabel('Rc')
	pylab.ylabel("N")
	pylab.hist(samples[:,1], bins=40)
	pylab.savefig("Rc.png")


	pylab.figure(3)
	pylab.xlabel('q')
	pylab.ylabel("N")
	pylab.hist(samples[:,2], bins=40)
	pylab.savefig("q.png")

	pylab.close('all')






	rho0, Rc, q = map(lambda v: (v[1], v[2]-v[1], v[1]-v[0]),
	                             zip(*numpy.percentile(samples, [16, 50, 84],
	                                                axis=0)))
	
	print "rho0", rho0
	print "Rc", Rc
	print "q", q




	fig = triangle.corner(samples, labels=["$\\rho_0$", "$R_c$", "$q$"], truths=[rho0[0], Rc[0], q[0]])
	fig.savefig("triangle.png")
	pylab.close('all')





	m = funs <= percentile(funs, 25)


	print "Valid models:", sum(1*m)
	assert sum(1*m) > 0, "No valid models left"

	# Set the results
	models["Q"] = Qs[m]
	models["centraldensity"] = centraldensities[m]
	models["scalelength"] = scalelengths[m]
	models["v_halo"] = vs[:,m]
	models["F_halo"] = Fs[:,m]
	models["M_halo"] = Mhalos[m]
	models["funs"]   = funs

	# Also set the unused ones
	models["F_total"] = models["F_total"][:,m]  
	models["F_HI"] = models["F_HI"][:,m]       
	models["F_stellar"] = models["F_stellar"][:,m]  
	models["F_SMBH"] = models["F_SMBH"][:,m]  
	models["v_HI"] = models["v_HI"][:,m]        
	models["v_total"] = models["v_total"][:,m]     
	models["v_stellar"] = models["v_stellar"][:,m]  
	models["v_SMBH"] = models["v_SMBH"][:,m]  
#
	return models


def get_settings(filename):
	"""Load all relevant settings from the main file"""

	settings = {}
	filename = "tools/hydrostatics/" + filename
	assert exists(filename), "Main control file does not exist! " + filename


	# Create a config object from the ini
	config = iniparse.ConfigParser()
	config.read(filename)

	# Get the radii
	settings["r1"] = config.getfloat("radii", "r1")
	settings["r2"] = config.getfloat("radii", "r2")
	settings["N"] = config.getint("fitting", "N")

	# Get the name
	settings["name"] = config.get("main", "name")

	# Get the sampler filenames
	settings["sampler_left"] = config.get("sampler", "left")
	settings["sampler_right"] = config.get("sampler", "right")

	# Get the galaxies filenames
	settings["HI_left"] = config.get("HI", "left")
	settings["HI_right"] = config.get("HI", "right")

	# Get the stellar data filenames
	settings["stellar_left"] = config.get("stellar", "left")
	settings["stellar_right"] = config.get("stellar", "right")

	# Check that all files exist
	assert exists(settings['stellar_left']), "Left stellar object does not exists"
	assert exists(settings['stellar_right']), "Right stellar object does not exists"
	assert exists(settings['stellar_left']), "Left stellar object does not exists"
	assert exists(settings['stellar_right']), "Right stellar object does not exists"
	assert exists(settings['HI_left']), "Left HI object does not exists"
	assert exists(settings['HI_right']), "Right HI object does not exists"

	return settings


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
	models = fit_halos(models, settings)

	# Plot the result
 	plot_models(models, settings)
	return






if __name__ == "__main__":

	if len(argv) != 2:
		print "Usage: %s modelname"
		raise SystemExit

	parse(argv[1])
