"""Sampler control"""

from support.transforms import parameter_transformation
#from astropy.convolution import convolve_fft
from numpy import convolve
from support.parameters import Galaxy
from support.objects import Stellar, HI, SMBH, Halo
from support import costfunctions
from support import boundaries
import cPickle, gzip
from progressbar import ProgressBar
from numpy import swapaxes, zeros, arange, array

def findrange(names, keyword):

    lower, upper = None, None

    for i in arange(len(names)):
        
        if (lower is None) and (names[i][:len(keyword)] == keyword):
            lower = i
        if (names[i][:len(keyword)] == keyword):
            upper = i
        
    return lower, upper+1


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

    window = array([1,2,1], dtype=float)
    window = window / window.sum()
    result = convolve(data, window, mode='same' )
    assert len(result) == len(data)
    return result   

def smooth2(data, dx=1):

    window = array([2,2,2,2,2], dtype=float)
    window = window / window.sum()
    result = convolve(data, window, mode='same' )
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