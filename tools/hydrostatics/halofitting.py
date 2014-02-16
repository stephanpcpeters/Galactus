"""Fitting routines"""

from support.objects import Stellar
import numpy.random
from numpy import zeros, array, arccos, save, sqrt, complex128, pi, arctan, percentile, sqrt
from progressbar import ProgressBar
from scipy.optimize import minimize
import emcee
import pylab
import triangle

G = 6.67384E-11 # N m^2 / kg^2
centimeter_per_parsec = 3.086e18
meter_per_parsec      = centimeter_per_parsec / 100
hydrogen_atom_in_kg   = 1.673533e-27
solarmass_in_kg     = 1.988435e30


def fit_halo(models, i, halomodels, stellar, maximumML, height=100):

	# Get the data from the model
	F_total = models["F_total"][:,i]  
	F_HI = models["F_HI"][:,i]       
	#F_stellar = models["F_stellar"][:,i]  
	F_SMBH = models["F_SMBH"][:,i]  
	v_HI = models["v_HI"][:,i]        
	v_total = models["v_total"][:,i]     
	#v_stellar = models["v_stellar"][:,i]  
	v_SMBH = models["v_SMBH"][:,i]  
	r = models["r"]

	# HACK
	#v_SMBH = v_stellar = 0.0
	#F_stellar = F_SMBH = 0.0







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
		assert '1.7321' == ("%.5g" % gamma(0.5).real)
		assert '1.022' == ("%.5g" % nu(1.,2.,0.5,11.).real)
		assert '0.10271' == ("%.5g" % mu(1,2,0.5,11).real)
		assert '30.32' == ("%.5g" % v_H(1,1,11,0.5))
		assert "-6.3647"  == ("%.5g" %  Fz(1,1,11,0.5,1,2).real)
		assert "-5.7423" == ("%.5g" % Fr(1,1,11,0.5,1,2).real)
		assert a(2,100) == -30000
		assert b(22,200,2,100) == 10484
		assert c(22) == 484
		assert h(22,200,2,100) == sqrt(167994256)
		assert gamma(2) == sqrt(complex(-3)) / 2
		assert "-0.625103455642j" == ("%s" % nu(22.,200.,2.,100.)),nu(22.,200.,2.,100.)
		assert '0.20319' == ("%.5f" % mu(22.,200.,2.,100.).real),  ("%.5f" % mu(22.,200.,2.,100.).real)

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

		[rho0, Rc, q, ML ] = params


		# Get the latest stellar models
		stellar.ML = ML
		v_stellar = stellar.get_vstar(models["r"].copy())
		F_stellar = stellar.get_dKdz(models["r"].copy(), 100) 

		# Halo parameters
		v_halo = get_v(models["r"].copy(), 100, rho0, Rc, q)
		F_halo = get_dKdz(models["r"].copy(), 100, rho0, Rc, q)

		# Calculate the best fit to the rotation
		v_fit = abs(sqrt((v_total**2 - v_HI**2 - v_stellar**2 - v_SMBH**2 - v_halo**2).astype(complex128)))
		F_fit = F_total - F_HI - F_stellar - F_SMBH - F_halo

		# Normalize the results
		#tmp = sqrt(v_total**2 - v_HI**2)
		#v_fit = ( abs(v_fit) - tmp.min() ) / ( tmp.max() - tmp.min() )
		
		#tmp = F_total - F_HI
		#F_fit = (F_fit - tmp.min() ) / ( tmp.max() - tmp.min() )


		#save("vfit.npy", v_fit)
		#save("Ffit.npy", F_fit)
		#save("vtotal.npy", v_total)
		#save("Ftotal.npy", F_total)
		#raise SystemExit


		#v_fit = v_fit / v_total.max()
		#F_fit = F_fit / F_fit.min()

		#dv = abs(v_fit) / 125**2
		#dF = F_fit**2 / (-0.0008)**2



		vrot   = v_fit**2 / v_total.max()**2
		forces = F_fit**2 / F_total.min()**2
		#print forces.sum() ,vrot.sum(), forces.sum() + vrot.sum()
		
		return forces.sum() + vrot.sum()



	#[rho0, Rc, q ] = fmin(f, [0.8, 800, 0.9], disp=False, maxiter=1000, maxfun=4000, args=(models["r"].copy(),))

	bounds = ((0.0, 2.0), (100.0, 10000), (0.5, 5.5), (0.0, maximumML))
	[rho0, Rc, q, ML ] = minimize(f, [0.8, 800, 0.9, 1.0], bounds=bounds, method='SLSQP', args=(models["r"].copy(),))["x"]



	print "Initial fit", [rho0, Rc, q, ML ]



	def lnprob(theta, r):
		"""Fitting function for MCMC. Includes boundaries"""


		for i, param in enumerate(theta):
			if param < bounds[i][0] or param > bounds[i][1]:
				return -numpy.inf

		lp = -0.5*f(theta, r)
		if not numpy.isfinite([lp]):
			return -numpy.inf
		return lp



	ndim, nwalkers = 4, 30
	pos = [array([rho0, Rc, q, ML ]) + 1e-4*numpy.random.randn(ndim) for i in range(nwalkers)]
	sampler = emcee.EnsembleSampler(nwalkers, ndim, lnprob, args=([r]))

	# Clear and run the production chain.	print("Running MCMC...")
	sampler.run_mcmc(pos, 5000, rstate0=numpy.random.get_state())
	print("Done.")

	
	pylab.close('all')
	for i in range(sampler.chain.shape[2]):
		pylab.figure()
		pylab.title("%s" % i)
		for j in range(sampler.chain.shape[0]):
			pylab.plot(sampler.chain[j,:,i], color='black', alpha=0.3)
		pylab.tight_layout()
	#pylab.show()

	








	# Flatten the list
	burnin = 4000
	samples = sampler.chain[:, burnin:, :].reshape((-1, ndim))



	# Lnprobability
	lnprob = sampler.lnprobability[:, burnin:].flatten()

	# Get the best sample
	best_sample = samples[lnprob.argmax(), :]

















	
	rho0, Rc, q, ML = map(lambda v: (v[1], v[2]-v[1], v[1]-v[0]),
	                             zip(*percentile(samples, [16, 50, 84],
	                                                axis=0)))
	
	print "rho0", rho0,best_sample[0]
	print "Rc", Rc,best_sample[1]
	print "q", q,best_sample[2]
	print "ML", ML,best_sample[3]

	rho0 = best_sample[0]
	Rc = best_sample[1]
	q = best_sample[2]
	ML = best_sample[3]



	error = f([rho0, Rc, q, ML], models["r"].copy())
	ve = get_v(models["r"].copy(), 100, rho0, Rc, q)
	F = get_dKdz(models["r"].copy(), 100, rho0, Rc, q)



	stellar.ML = ML
	v_stellar = stellar.get_vstar(r.copy())
	F_stellar = stellar.get_dKdz(r.copy() , 100) 









	return -abs(F), abs(ve), q, Rc, rho0, ML, error, 1, samples, v_stellar, F_stellar



def estimateML(settings, galaxy):



	return


def fit_halos(models, settings, maximumML):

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
	

	# Create the stellar module
	stellar  = Stellar(settings["stellar_left"])



	print "\nFitting models"

	pbar = ProgressBar()
	pbar.start()   
	super_samples = []#zeros((50000, models["v_total"].shape[1], 3))
	for i in range(models["v_total"].shape[1]):
		F, v, q, scalelength, density, ML, fun, Mhalo, samples, v_star, F_star = fit_halo(models, i, halomodels, stellar, maximumML)
		Qs[i] = q
		centraldensities[i] = density
		funs[i] = fun
		scalelengths[i] = scalelength
		vs[:,i] = v
		Fs[:,i] = F
		Mhalos[i] = Mhalo
		super_samples.append(samples)

		models["v_stellar"][:,i]  = v_star  
		models["F_stellar"][:,i]  = F_star  
		pbar.update(100.0 * i / models["v_total"].shape[1])

	pbar.finish()

	super_samples = array(super_samples)
	print super_samples.shape

	samples = super_samples.reshape((super_samples.shape[0]*super_samples.shape[1], 4))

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






	rho0, Rc, q, ML = map(lambda v: (v[1], v[2]-v[1], v[1]-v[0]),
	                             zip(*percentile(samples, [16, 50, 84],
	                                                axis=0)))
	
	print "rho0", rho0
	print "Rc", Rc
	print "q", q
	print "ML", ML




	fig = triangle.corner(samples, labels=["$\\rho_0$", "$R_c$", "$q$", "M/L"])
	fig.savefig("triangle.png")
	pylab.close('all')

	models["Q"] = Qs
	models["centraldensity"] = centraldensities
	models["scalelength"] = scalelengths
	models["v_halo"] = vs
	models["F_halo"] = Fs
	models["M_halo"] = Mhalos
	models["funs"]   = funs


	"""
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
	models["v_SMBH"] = models["v_SMBH"][:,m]  """
#
	return models
