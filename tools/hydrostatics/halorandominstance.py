"""Generate a random instance of everything"""

from support.objects import HI, SMBH
from progressbar import ProgressBar
from numpy import zeros, array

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
		#v_stellar[:,i] = stars.get_vstar(r.copy())
		#blackhole      = SMBH(v_HI[:,i].max())
		#v_SMBH[:,i]    = blackhole.get_vSMBH(r.copy())


		# Get the forces
		F_total[:,i]   = neutral_hydrogen.get_dKdz_total(r.copy(), height) 
		F_HI[:,i]      = neutral_hydrogen.get_dKdz(r.copy(), height)
		#F_stellar[:,i] = stars.get_dKdz(r.copy() , height) 
		#F_SMBH[:,i]    = blackhole.get_dKdz(r.copy() , height) 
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