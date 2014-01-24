"""The main physical model generation library"""

# Personal libraries
from integrator import integrate
from mymath import sech, hanning
from io import say
from beam import smooth_cube
import functions
from noise import add_noise
    
# General imports
import time
from scipy.interpolate import interp1d
from numpy import float128, float64, array, mgrid, pi, sin, cos, sqrt, meshgrid, \
                  arctan2, nan, isnan, ones, amax, exp,  zeros, log, ceil, empty, arange, linspace
from numpy.random import normal
from numpy import sum as sum2
from numpy import abs as abs2

# See if we can work float128 or have to stick to float64
try:
    bestfloat = float128(1)
    bestfloat = float128
except NameError:
    print "Error, your system does not seem to support float128"
    print "I'm really sorry, but your gonna want to buy a new pc"
    raise SystemExit

def get_maxr(galaxy):
    """Find the maximum radius within the central plane"""

    # If we already did this, skip the rest of the task
    if galaxy.maxr != None:
        return galaxy.maxr

    # Create the coordinate system
    x, y, z, i, shape = carthesian_coordinates(galaxy, verbose=False, padding=0, applymask=False)

    # Generate the cylindrical system
    r, theta = cylindrical_coordinates(x, y, verbose=False)
        
    # Set to galaxy
    galaxy.maxr = amax(r[:,:,r.shape[2]//2])
            
    return galaxy.maxr


def carthesian_coordinates(galaxy, verbose = True, applymask=True, padding = 0):
    """Generate the initial coordinate system x,y,z"""

    if verbose:
        print ""
        say("Establishing initial coordinate system",color="cyan")
        print "> Creating grid (accuracy of %.0f, supersampling of %.0f)" % (galaxy.accuracy, galaxy.supersampling)
    
    # Generate the initial coordinate system
    """if galaxy.halforwhole == "half":
        x, y, z = mgrid[-padding - galaxy.height/2. + 0.5: galaxy.height/2.+padding: \
                             1j*(galaxy.height + 2*padding)*galaxy.supersampling, \
                        -padding - galaxy.width/2. : galaxy.width/2.+padding: \
                             1j*(galaxy.width + 2*padding)*galaxy.supersampling, \
                        -padding - galaxy.width + 0.5 : galaxy.width + padding : \
                             1j*(2*galaxy.width + 2*padding)*galaxy.accuracy].astype(float64)
    else:
        x, y, z = mgrid[-padding - galaxy.height/2. : galaxy.height/2.+padding-1:
                             1j*(galaxy.height + 2*padding)*galaxy.supersampling, \
                        -padding - galaxy.width/2.  : galaxy.width/2.+padding-1:
                             1j*(galaxy.width + 2*padding)*galaxy.supersampling, \
                        -padding - galaxy.width/2.  : galaxy.width/2.+padding-1 : \
                             1j*(galaxy.width + 2*padding)*galaxy.accuracy].astype(float64)"""
                            

                             
    # Very confusing new scheme to generate coordinates. This makes sure that regardless of the supersampling / accuracy, the data
    #  remains centered on the same pixels. This is important when switching between accuracies.
    N = galaxy.height + 2*padding
    A = arange(N*galaxy.supersampling, dtype=float) / galaxy.supersampling
    A -= A.reshape((N,-1)).mean(axis=1)[0] + (padding + galaxy.height/2.) - 0.5
   
    N = galaxy.width + 2*padding
    B = arange(N*galaxy.supersampling, dtype=float) / galaxy.supersampling
    B -= B.reshape((N,-1)).mean(axis=1)[0] + (padding + galaxy.width/2.) - 0.5 
    
    
    if galaxy.halforwhole == "half":
        print 'half'
        N = galaxy.width*2 + 2*padding
        C = arange(N*galaxy.accuracy, dtype=float) / galaxy.accuracy
        C -= C.reshape((N,-1)).mean(axis=1)[0] + (padding + galaxy.width) - 0.5
    else:
        print 'whole'
        N = galaxy.width + 2*padding
        C = arange(N*galaxy.accuracy, dtype=float) / galaxy.accuracy
        C -= C.reshape((N,-1)).mean(axis=1)[0] + (padding + galaxy.width/2.) - 0.5

    # Fuse together into a 3D grid
    y,x,z = meshgrid(B,A,C)

    # Remember the current shape, required to restore the original data after the masking
    shape = x.shape

    # Supersampling
    if galaxy.supersampling == 2:
        if verbose:
            print "> Super-sampling grid scattering"
        x[::2,::2,:]   += 1./8
        x[::2,1::2,:]  -= 1./8
        x[1::2,::2,:]  -= 1./8
        x[1::2,1::2,:] += 1./8
        y[::2,::2,:]   += 1./8
        y[::2,1::2,:]  += 1./8
        y[1::2,::2,:]  -= 1./8
        y[1::2,1::2,:] -= 1./8

    # Apply a mask to the data
    if applymask:
        print "> Applying mask"
        x, y, z = apply_mask(x, y, z, galaxy)
        

    # Shift the positions of the center
    if verbose:
        print "> Centering positions"
    x = x - galaxy.shift_x
    y = y - galaxy.shift_y

    # Apply the position angle to the data
    if verbose:
        print "> Position angle"
    PA        = functions.PA(galaxy, sqrt(x**2 + y**2)) * pi / 180 + pi
    xn        = x * cos(PA) - y * sin(PA)
    yn        = x * sin(PA) + y * cos(PA)
    zn        = z
    x, y, z  = xn, yn, zn

    # And the inclination
    if verbose:
        print "> Applying the inclination"
    i        = functions.inclination(galaxy, sqrt(x**2 + y**2)) * pi / 180
    xn       = x * cos(i) + z * sin(i)
    yn       = y
    zn       = -x * sin(i) + z * cos(i)

    return xn, yn, zn, i, shape

def apply_mask(x, y, z, galaxy, verbose=True):
    """Apply a mask to the data"""
    
    if not galaxy.mask_ZYX is None:
        if verbose:
            print "> Selecting subgrid"

        shape   = x.shape
        mask = galaxy.mask_ZYX == 1
        z = z[mask]
        y = y[mask]
        x = x[mask]

    return x, y, z

def cylindrical_coordinates(x, y, verbose = True):
    """Generate the cylindrical coordinate system"""

    if verbose:
        print "> Establishing radial coordinates"
    r  = sqrt(x**2 + y**2)

    if verbose:
        print "> Establishing angular coordinates"
    theta = arctan2(1.*y,x)

    return r, theta



def get_v( galaxy, r, theta, z, i, verbose = True):
    """Calculate the observed velocity"""

    if verbose:
        print "> Rotation curve"
    v_rot = functions.rotationcurve(galaxy, r)

    if verbose:
        print "> Halo lag"
        v_rot = functions.halolag(galaxy, v_rot, z)

    if verbose:
        print "> Carthesian velocities"
    v_x = v_rot * sin(theta)

    if verbose:
        print "> Observed velocities"
    v_obs = v_x * sin(i) + galaxy.v_sys

    v_obs[isnan(v_obs)] = 0
    return v_obs

def get_sigma(galaxy, r, theta, i, verbose = True):
    """Calculate the observed velocity dispersion. This includes instrument smearing"""

    if verbose:
        print "> Velocity dispersions"

    sigma_scalar = functions.velocitydispersion(galaxy, r)

    sigma_z      = sigma_scalar * galaxy.dispersiontensor[0]
    sigma_r      = sigma_scalar * galaxy.dispersiontensor[1] 
    sigma_theta  = sigma_scalar * galaxy.dispersiontensor[2] 

    if verbose:
        print "> Projecting velocity dispersions"

    sigma_theta_obs = sigma_theta * sin(theta) * sin(i)
    sigma_z_obs     = sigma_z     * cos(i) 
    sigma_r_obs     = sigma_r     * sin(i) * cos(theta)


    if verbose:
        print "> Combining velocity dispersions"


    sigma_instrument = galaxy.v_cube_delta / (2. * sqrt(2. * log(2.)))
    sigma = sqrt(sigma_theta_obs**2 + sigma_z_obs**2 + sigma_r_obs**2 + sigma_instrument**2)
    return sigma

def get_thickness(galaxy, r, verbose=True):
    """Get the thickness of the galaxy"""
    
    if verbose:
        print "> Flaring"
    z0 = functions.flaring(galaxy, r)
    z0[z0==0] = nan # was 1e60
    z0[isnan(z0)] = 1e60
    z0 = array(z0, dtype=float64)

    return z0
    

def get_density(galaxy, r, z, z0, verbose = True):
    """Get the densities"""


    cm_per_pixel = 1000 * galaxy.distance * 4.8481368111E-6 * \
                     3.0856776e+21 * galaxy.cell

    if verbose:
        print "> Surface density"
    surface_density = functions.surfacedensity(galaxy, r)


    if verbose:
        print "> Central densities"
    central_density = surface_density / (sqrt(2*pi * z0**2)) / cm_per_pixel
    del surface_density, cm_per_pixel

    if verbose:
        print "> Local densities"
    density = central_density * exp(-z**2 / z0**2 / 2.)                     # cm^-3
    if verbose:
        print "  Maximum of %.2f atoms per cm^-3\n" % amax(density)
    
    return density
    
def get_warp(galaxy, r, theta, z, verbose=True):
    """Apply the warping model to the galaxy"""
    
    if verbose:
        print "> Applying warp model"

    z += functions.warp(galaxy, r, theta)

    return z

def model(galaxy, factor=1.0):
    """Modeling run, based on supplied Galaxy file.

    Factor can be used to increase the density by some factor"""
    say("Working on galaxy %s" % galaxy.name, "white")

    cm_per_pixel = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell
    # Start the clock
    starttime = time.time()

    # Generate the carthesian coordinate system
    x, y, z, i, shape = carthesian_coordinates(galaxy, padding=galaxy.padding)

    # Generate the cylindrical system
    r, theta = cylindrical_coordinates(x, y)
    del x,y

    # Get the warping
    z = get_warp(galaxy, r, theta, z)

    # Get the velocity
    print ""
    say("Applying physical models", color="cyan")
    v_obs = get_v( galaxy, r, theta, z, i)


    # Get the dispersion
    sigma = get_sigma(galaxy, r, theta, i)
    del theta, i

    # Get the thickness
    z0 = get_thickness(galaxy, r)
   
    # Get the density
    density = get_density(galaxy, r, z, z0)
    print "cm per pixel %.4g" % cm_per_pixel
    del r, z0, z
    

    # Convert back to float64 (C++ seems to have problems with 128)
    if galaxy.mask_ZYX == None:
        density = array(density, dtype=float64)
        v_obs   = array(v_obs, dtype=float64)
        sigma   = array(sigma, dtype=float64)
    else:
        mask = galaxy.mask_ZYX == 1
        
        densityT = zeros(shape, dtype=float64)
        v_obsT   = zeros(shape, dtype=float64)
        sigmaT   = zeros(shape, dtype=float64)
        
        densityT[mask] = density
        sigmaT[mask]   = sigma
        v_obsT[mask]   = v_obs

        density = densityT
        v_obs   = v_obsT
        sigma   = sigmaT
    
        del mask, sigmaT, v_obsT, densityT
    del shape


    
    # Deal with the factor
    if factor != 1.0:
        print "> Multiplying density by %.2f\n" % factor
        density *= factor
    del factor


    
    say("Integrating", color="cyan")
    # Check if there is a VYX mask
    if galaxy.mask_VYX == None:
        mask = ones((galaxy.v_cube_N, density.shape[0], density.shape[1]), dtype=float64)
    else:
        mask = galaxy.mask_VYX
    

    sigma[isnan(sigma)] = 0
    density[isnan(density)] = 0

    # Here we do the integrations
    atoms, T = integrate(density, v_obs, sigma , galaxy.v_cube_min, \
                             int(galaxy.v_cube_N), galaxy.v_cube_delta, galaxy.T_spin,\
                             cm_per_pixel, mask, galaxy)
    del v_obs, sigma, mask


    # Smooth the beam
    smoothtemperatures = []
    if not galaxy.beam is None:
        for beamsize in galaxy.beam:
            print "> Smoothing cube with %2.1f arcsec beam" % beamsize
            smoothtemperatures.append(smooth_cube(T.copy(), galaxy, beamsize, plot=True))
            del beamsize
    else:
        smoothtemperatures.append(T.copy())
    del T


    # Anti-aliasing (join up the supersamples) and remove the padding
    for j, plane in enumerate(smoothtemperatures):
        smoothtemperatures[j] = joinback_antialiasing(plane, galaxy)


    # Noise
    if not galaxy.noise is None and not galaxy.dofit:
        say("\nRandom noise", "cyan")
        for i in range(len(smoothtemperatures)):
            print "> Generating noise at %.1f Kelvin" % galaxy.noise[i]
            smoothtemperatures[i] = add_noise(smoothtemperatures[i].copy(), galaxy.beam[i], galaxy.noise[i], galaxy)
            

    # Some user output
    a = sum2(atoms)
    conversion = 8.41729E-58
    say("\nResults", color="cyan")
    print "> Total runtime", (time.time() - starttime),"seconds\n"
    print "  Input: %s atoms and %e solar masses" % (sum2(density)*cm_per_pixel**3/galaxy.accuracy, \
                                                         sum2(density)/galaxy.accuracy*cm_per_pixel**3*conversion)
    print "  Output: %s atoms and %e solar masses" % (a,(a)*conversion)

    

    return atoms, smoothtemperatures


def joinback_antialiasing(cube, galaxy):
    """Joins back the supersamples into regular pixels and removes the padding"""

    # Precalcs
    Nbig1   = galaxy.width*galaxy.supersampling
    Nbig2   = galaxy.height*galaxy.supersampling
    Nsmall1 = galaxy.width 
    Nsmall2 = galaxy.height 

    # Placeholder
    newplanes = zeros((cube.shape[0], Nsmall2, Nsmall1))

    # Run over all channels
    for i in range(cube.shape[0]):
        newplanes[i,:,:] = cube[i, galaxy.padding*galaxy.supersampling:-galaxy.padding*galaxy.supersampling,\
                                    galaxy.padding*galaxy.supersampling:-galaxy.padding*galaxy.supersampling].reshape(\
                                    [Nsmall2, Nbig2/Nsmall2, Nsmall1, Nbig1/Nsmall1]).mean(3).mean(1)


    return newplanes
