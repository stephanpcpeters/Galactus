"""Contains all the various objects"""


from scipy.integrate import quad as integrate
from scipy.misc import derivative
from scipy.special import ellipe as E
from copy import deepcopy
from scipy.special import ellipk as K
from numpy.random import normal
from . import functions
from .parameters import Galaxy
from os.path import exists
from scipy.interpolate import interp1d
from numpy import arange, array, zeros, sqrt, linspace, pi, exp, inf, arctan, arccos, mgrid, log, log10
try:
    from numpy import float128
except (ImportError, AttributeError):
    from numpy import float64 as float128
    import warnings
    warnings.warn("float128 not available, using float64")
#import ConfigParser
#import pylab
import pickle
import gzip
import pylab
from scipy.special import jn
from os.path import exists
from . import iniparse

# Constants
G = 6.67384E-11 # N m^2 / kg^2
centimeter_per_parsec = 3.086e18
meter_per_parsec      = centimeter_per_parsec / 100
hydrogen_atom_in_kg   = 1.673533e-27
solarmass_in_kg     = 1.988435e30



class HaloGrid:

    def __init__(self, r, height=100, name=''):
        """Create a grid of halo items"""

        scalelength, q, density = mgrid[300:1000:10, 0.2:2.0:0.015, 0.0:1.0:0.01]
        #scalelength, q, density = mgrid[300:1000:100, 0.5:1.0:0.05, 0.1:1.0:0.05]
        redo = True

        self.filename = "tools/hydrostatics/model-%s.gz" % name

        if exists(self.filename):
            models = self.load()
            if models.scalelength.shape == scalelength.shape and len(r) == len(models.r) and height == models.height and all(r == models.r):
                redo = False
                self.scalelength = models.scalelength
                self.q = models.q
                self.density = models.density
                self.r = models.r
                self.height = models.height
                self.v = models.v
                self.F = models.F
            del models

        if redo:
            self.scalelength = scalelength
            self.q = q
            self.density = density
            self.r = r
            self.height = height

            self.generate_v()
            self.generate_F()

            self.save()

        return

    def save(self):
        print("\nSaving halo models")
        with gzip.open(self.filename, 'wb') as output:
            pickle.dump(self, output, -1)
        return

    def load(self):
        print("\nLoading previous halo models")
        with gzip.open(self.filename, 'rb') as f:
            a = pickle.load(f)
        return a

    def generate_v(self):
        """Calculate the velocities for the grid"""

        print("\nGenerating velocity lookup map")
        def maptest(scalelength, density, q):
            rotation = Halo(density, scalelength, q).get_vhalo(self.r.copy())
            return abs(rotation)

        results = array(map(maptest, self.scalelength.flatten(), self.density.flatten(), self.q.flatten()))
        
        self.v = results
        return

    def generate_F(self):
        """Calculate the forces for the grid"""
        print("\nGenerating forces lookup map")
        def maptest(scalelength, density, q):
            forces = abs(Halo(density, scalelength, q).get_dKdz(self.r.copy(), self.height))
            return abs(forces)


        results = array(map(maptest, self.scalelength.flatten(), self.density.flatten(), self.q.flatten()))
        self.F = results
        return



class Halo:
    def __init__(self, density, scalelength, q):
        """Density in [solar masses / cubic parsec]. Scalelength in [parsec]. Q is dimensionless"""

        # Singularity at 1.0
        if q == 1.0:
            q = 0.999

        self.density = density          # [solar masses / parsec^3]
        self.scalelength = scalelength  # [parsec]
        self.q = complex(q)  # [dimensionless]


        return

    def get_vhalo(self, R, z=0):
        """Return the rotation curve of the halo at position R and height z [parsec]. 
           Returns [km/s].

           Code review: accepted"""

        # Convert the various items to meters
        density = self.density / meter_per_parsec**3 * solarmass_in_kg
        z = z * meter_per_parsec
        r = R.copy() * meter_per_parsec
        r0 = self.scalelength * meter_per_parsec
        q = self.q


        # Do the calculations
        # (based on Sackett 1994)
        v_H2 = 4 * pi * G * density * r0**2 * q * arccos(q) / sqrt(1-q**2)

        a = (1 - q**2)*r0**2
        b = z**2 + r**2 + (1 - self.q**2) * r0**2
        c = z**2

        h = sqrt(b**2 - 4*a*c)
        gamma = sqrt(1-q**2) / q
        mu = sqrt(2*c / (b+h))
        nu = sqrt(2*c / (b-h))

        v_H = v_H2 * (1 - (gamma / arctan(gamma)*((q**2 * r0**2)/(r**2+a))**0.5 * arctan((r**2 + a) / (q**2 + r0**2))**0.5))

        return abs(sqrt(v_H)/1000)

    def get_dKdz(self, R, z=100):
        """Calculate the vertical force gradient numerically. Returns in [N kg / pc^2]. Code review: approved"""

        def getFz(R, height):
            """Calculate the vertical force Fz"""

            # Do the calculations
            # (based on Sackett 1994)
            density = self.density / meter_per_parsec**3 * solarmass_in_kg
            z       = height * meter_per_parsec
            r       = R.copy() * meter_per_parsec
            r0      = self.scalelength * meter_per_parsec
            q       = self.q

            # Do the calculations
            # (based on Sackett 1994)
            v_H2 = sqrt(4 * pi * G * density * r0**2 * q * arccos(q) / sqrt(1-q**2))

            a = (1 - q**2)*r0**2
            b = z**2 + r**2 + (1 - self.q**2) * r0**2
            c = z**2

            h = sqrt(b**2 - 4*a*c)
            gamma = sqrt(1-q**2) / q
            mu = sqrt(2*c / (b+h))
            nu = sqrt(2*c / (b-h))

            Fz = -v_H2**2 * z * gamma / (h * arctan(gamma)) * \
                       (arctan(gamma*mu) / (gamma*mu) - arctan(gamma*nu) / (gamma*nu))

            return Fz
            
        # Take the derivative of Fz
        dKdz = (getFz(R, z+1) - getFz(R, z-1)) / (2*meter_per_parsec)

        # Convert from N kg / m^2 to N kg / pc^2
        dKdz *= meter_per_parsec**2 / 1000**2
        return -abs(dKdz)


class SMBH:
    """Supermassive black hole"""

    def __init__(self, vcirc):


        sigma = (log(vcirc) - normal(0.55, 0.19)) / normal(0.84, 0.09)

        mass = normal(1.66, 0.32) * 1e8 * (exp(sigma) / 200.)**normal(4.58,0.52)

        self.mass = mass*solarmass_in_kg

        return

    
    def get_vSMBH(self, R):
        """Get the rotation speed caused by the SMBG. R in [parsec], return [km/s]"""

        x = R * meter_per_parsec

        results = sqrt(G / x * self.mass) / 1000

        return results


    def get_dKdz(self, R, z=100):
        """Get the vertical force gradient, measured at positions R and height z in [parsec].
           Returns in [km/s]^2 per [parsec]^2""" 


        def Fz(x, y):
            """Calculate the vertical force""" 

            # Get the exact distance
            r = sqrt(x**2 + y**2)

            # Calculate the total force
            F = G / r**2 * self.mass

            # Take the portion that is in the z direction
            Fz = y / (x * sqrt(1 + (y**2 / x**2))) * F

            return Fz

        # Convert the data into meters
        x = R * meter_per_parsec
        y = z * meter_per_parsec
        dy = 5 * meter_per_parsec

        gradient = (Fz(x, y+dy) - Fz(x, y-dy)) / (2*dy)
        gradient *= meter_per_parsec**2 / 1000**2

        return -gradient



class Stellar:
    """Stellar parameters file"""

    def __init__(self, filename):
        self.load(filename)
        self.is_child = False
        return

    def random_instance(self):
        """Return a random instance of itself based on the errorbars"""
        
        assert not self.is_child, "I am already based on a copy of an instance"

        child = deepcopy(self)

        child.centralmass = max([0.0, normal(self.centralmass, self.centralmass_error)])
        child.scalelength = max([10.0, normal(self.scalelength, self.scalelength_error)])
        child.scaleheight = max([10.0, normal(self.scaleheight, self.scaleheight_error)])
        child.is_child = True

        return child


    def load(self, name):
        """Get the stellar components"""
        assert exists(name), "%s doet not exist" % name
        config = iniparse.ConfigParser()
        config.read(name)

        # Get the parameters
        self.scalelength = config.getfloat("stellar","scalelength")*meter_per_parsec
        self.scaleheight = config.getfloat("stellar","scaleheight")*meter_per_parsec
        self.ML = config.getfloat("stellar","ML")

        self.ML_error = config.getfloat("stellar","ML_error")
        self.scalelength_error = config.getfloat("stellar","scalelength_error")*meter_per_parsec
        self.scaleheight_error = config.getfloat("stellar","scaleheight_error")*meter_per_parsec

        # Solar flux per m^-3
        self.luminosity = config.getfloat("stellar","luminosity")
        self.luminosity_error = config.getfloat("stellar","luminosity_error")
        
        # Solar mass per m^-3
        self.centralmass = (self.luminosity * self.ML) / (4*pi*self.scalelength**2*self.scaleheight)
        self.centralmass_error = 0.1*self.centralmass#sqrt((self.ML_error / self.ML)**2 + \
                                  #    (self.centralflux_error / self.centralflux)**2) * self.centralmass

        # Kilogram per m^-3
        self.centralmass *= solarmass_in_kg
        return

    def potential(self,R,z):
        """Potential based on Kuijken & Gilmore 1989"""

        factor = -2 * pi * G * 2 * self.centralmass * self.scaleheight * self.scalelength**2

        f = lambda k: jn(0,k*R) / (1 + (k*self.scalelength**2))**(1.5) * (exp(-k*abs(z)) - (k*self.scaleheight)*exp(-abs(z)/self.scaleheight)) / (1 - (k * self.scaleheight)**2)

        b = integrate(f, 0, inf)[0]

        return b*factor


    def get_dKdz(self, R,z):
        
        # Convert R and z to meters
        r = R* meter_per_parsec
        z = z * meter_per_parsec

        
        # Solve the Poisson equation
        part1 = -4*pi*G*self.centralmass * exp(-r / self.scalelength) * exp(-z / self.scaleheight)

        # Convert from N kg / m^2 to N kg / pc^2
        part1 *= meter_per_parsec**2 / 1000**2

        # Correction term
        dr = 10                     # [parsec]
        part2 = (self.get_vstar(R+dr)**2 - self.get_vstar(R-dr)**2) / (2*dr) / R

        return part1 + part2


    def get_enclosedmass(self, x):

        centralmass = self.centralmass
        scalelength = self.scalelength
        scaleheight = self.scaleheight
    
        return  centralmass * 4 * pi * scaleheight * \
            scalelength * (scalelength - exp(-x/scalelength) * (scalelength+x)) 

    def get_vstar(self, xnew):
        """Get the stellar rotation component"""

        x = array(xnew) * meter_per_parsec

        G = 6.674E-11
        results = sqrt(G / x * self.get_enclosedmass(x)) / 1000


        return results




class HI:
    """HI parameters file"""
    def __init__(self, galaxy):
        self.load(galaxy)


    def load(self, galaxyname):
        """Get the HI components from the galaxy object"""
        
        if isinstance(galaxyname, Galaxy):
            galaxy = galaxyname # We just got the galaxy
        else:
            galaxy = Galaxy(galaxyname)
      
        # Parsec in meters
        pc    = galaxy.parsec_per_pixel

        # Get the variables
        if galaxy.rotationcurve_x[0] == 0.0:
            self.rotationcurve_x = array(galaxy.rotationcurve_x) * pc
            self.rotationcurve_y = array(galaxy.rotationcurve_y)
        else:
            self.rotationcurve_x = array([0] + list(galaxy.rotationcurve_x)) * pc
            self.rotationcurve_y = array([0] + list(galaxy.rotationcurve_y))

        self.velocitydispersion_y =  array(galaxy.velocitydispersion_y)
        self.velocitydispersion_x =  array(galaxy.velocitydispersion_x) * pc

        self.surfacedensity_y =  array(galaxy.surfacedensity_y)
        self.surfacedensity_x =  array(galaxy.surfacedensity_x) * pc
        
        self.flaring_y =  array(galaxy.flaring_y) * pc
        self.flaring_x =  array(galaxy.flaring_x) * pc

        self.galaxy = galaxy

        return    



    def get_dKdz(self, R,z):
        """Get the force gradients at position R, z (in [parsec]). 

        Returns in [km/s]^2 / [parsec]^2"""
        

        # Flaring
        f_z = interp1d(self.flaring_x, self.flaring_y)
        z0 = f_z(R)                      # [parsec]

        # Surface density
        SD  = self.get_surfacedensity(R) # [atoms per cm^-2]
        SD *= hydrogen_atom_in_kg        # [kg per cm^-2]
        SD *= 100*100                    # [kg per m^-2]
       
        # Solve the Poisson equation (-4 pi G rho(R,z)) [N kg m^-2]
        part1 = -4*pi*G/sqrt(2*pi*(z0*meter_per_parsec)**2) * SD * exp(-z**2 / z0**2)

        # Convert from [N kg / m^2] to [N kg / pc^2]
        part1 *= meter_per_parsec**2 / 1000**2

        # Solve the second part (+ 1/R dV_gas**2/dR**2)
        dr = 10                     # [parsec]
        part2 = (self.get_vgas(R+dr)**2 - self.get_vgas(R-dr)**2) / (2*dr) / R


        return part1 + part2



    def get_dKdz_total(self, R,z):
        """Get the total force gradients. 
           Takes R and z in [parsec], returns [km/s]^2 per [parsec]^2"""

        z0 = interp1d(self.flaring_x, self.flaring_y)  
        dispersion = interp1d(self.velocitydispersion_x, self.velocitydispersion_y)
                
        return -dispersion(R)**2 / (z0(R) )**2


    def get_vobs(self, xnew):
        """Get the velocity range. Takes in [parsec], returns in [km/s]"""

        #x, y = self.rotationcurve_x, self.rotationcurve_y            
        #f = interp1d(x, y, bounds_error=False, fill_value=0.0)

        return functions.rotationcurve(self.galaxy, xnew/ self.galaxy.parsec_per_pixel)


    def get_surfacedensity(self, xnew, factor=1.4):
        """Get the surface density at radius R. Takes in [parsec], returns [atoms / cm^2]"""

        #x, y = self.surfacedensity_x, self.surfacedensity_y
        #f = interp1d(x, y, bounds_error=False, fill_value=0.0)
        #return f(xnew) * 10**20 * factor

        return functions.surfacedensity(self.galaxy, xnew / self.galaxy.parsec_per_pixel)



    def get_enclosedmass(self, xnew):
        """Returns the enclosed mass, assuming an infinitely thin disk.
           Takes in [parsec], returns in [kg]"""
        
        # Create the grid
        x = linspace(0, xnew[-1], 500)
        dx = (x[1] - x[0]) * meter_per_parsec

        # Get the surface density and convert it to [atoms / m^2]
        surfacedensity = self.get_surfacedensity(x) * 100 * 100

        # Convert from atoms to mass [kg / m^2]
        surfacedensity = surfacedensity * hydrogen_atom_in_kg

        # Convert the mass into rings based on radius [kg]
        rings = surfacedensity * 2 * pi * dx * (x * meter_per_parsec)

        # Summate the rings [kg]
        result = [sum(rings[x <= xi]) for xi in xnew]

        return result

    def get_vgas(self, xnew):
        """Get the rotation curve based on the enclosed mass, in [km/s]. 

           Takes [parsec], returns in [km/s]"""

        return sqrt( G / (xnew * meter_per_parsec) * self.get_enclosedmass(xnew)) / 1000
