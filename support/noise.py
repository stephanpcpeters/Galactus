"""All routines related to generating noise in a cube"""

from .beam import smooth_cube
from numpy.random import normal
from numpy import std

try:
    from numpy import float128
except (ImportError, AttributeError):
    from numpy import float64 as float128
    import warnings
    warnings.warn("float128 not available, using float64")

def __real_noise(data, beamsize, smeared_noise, galaxy):
    """Convert the beamsmeared noise to an unsmeared one"""
    
    def f(unsmeared_noise, size, beamsize, smeared_noise, galaxy):
        """Test the value of unsmeared_noise"""
        
        # Draw the size
        x = normal(0, unsmeared_noise, size=size).astype(float128)

        # Smear the data
        x = smooth_cube(x, galaxy, beamsize, verbose=False)

        return x

    # Noise relation behaves linearly, so lets use that
    x0 = 0.1
    x1 = 45
    y0 = std(f(x0, data.shape, beamsize, smeared_noise, galaxy))
    y1 = std(f(x1, data.shape, beamsize, smeared_noise, galaxy))
    
    a = (y1 - y0) / (x1 - x0)
    b = y0 - a*x0 

    # Now what unsmeared_noise level do we need?
    unsmeared_noise = (smeared_noise - b) / a
    galaxy.unsmeared_noise = unsmeared_noise

    # Make the final noise set
    noise = f(unsmeared_noise, data.shape, beamsize, smeared_noise, galaxy)

    return data + noise

def add_noise(data, beamsize, smeared_noise, galaxy):
    """Add a noise with standard deviation 'noise' to the data"""

    # Since the user specifies the noise in a beam-smeared version,
    # we need to figure out the unsmeared value required
    
    data = __real_noise(data, beamsize, smeared_noise, galaxy)

    return data
