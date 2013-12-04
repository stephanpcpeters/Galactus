"""Contains all the various objects"""


from scipy.integrate import quad as integrate
from scipy.misc import derivative
from scipy.special import ellipe as E
from copy import deepcopy
from scipy.special import ellipk as K
from numpy.random import normal
from support.parameters import Galaxy
from scipy.interpolate import interp1d
from numpy import arange, array, sqrt, linspace, pi, exp, inf, float128, arctan, arccos
#import ConfigParser
#import pylab
from support import iniparse
G = 6.674E-11

class Halo:
    def __init__(self, density, scalelength, q):
        """Density in solar masses / cubic parsec. Scalelength in parsec. Q is dimensionless"""

        self.density = density * 1.988435e30 /float128(3.0857e+16)**3
        self.scalelength = scalelength * 3.0857e+16
        self.q = q

        return

    def get_vhalo(self, R):

        # Convert both to meters
        R *= 3.0857e+16
        z = 19

        # Do the calculations
        # (based on Sackett 1994)
        q = self.q
        v_H2 = 4 * pi * G * self.density * self.scalelength**2 * q * arccos(q) / sqrt(1-q**2)

        a = (1 - q**2)*self.scalelength**2
        b = z**2 + R**2 + (1 - self.q**2)*self.scalelength**2
        c = z**2

        h = sqrt(b**2 - 4*a*c)
        gamma = sqrt(1-q**2) / q
        mu = sqrt(2*c / (b+h))
        nu = sqrt(2*c / (b-h))

        v_H = v_H2 * (1 - (gamma / arctan(gamma)*((q**2*self.scalelength**2)/(R**2+a))**0.5 * arctan((R**2 + a) / (q**2 + self.scalelength**2))**0.5))

        return sqrt(v_H)/1000

    def get_dKdz(self, R, z):

        def getFz(R, z):

            # Do the calculations
            # (based on Sackett 1994)
            q = self.q
            v_H2 = 4 * pi * G * self.density * self.scalelength**2 * q * arccos(q) / sqrt(1-q**2)

            a = (1 - q**2)*self.scalelength**2                            # m**2
            b = z**2 + R**2 + (1 - self.q**2)*self.scalelength**2         # m**2
            c = z**2                                                      # m**2

            h = sqrt(b**2 - 4*a*c)                                        # m**2
            gamma = sqrt(1-q**2) / q                                      # None
            mu = sqrt(2*c / (b+h))                                        # None
            nu = sqrt(2*c / (b-h))                                        # None

            Fz = -v_H2 * z * gamma / (h * arctan(gamma)) * (arctan(gamma*mu) / (gamma*mu) - arctan(gamma*nu) / (gamma*nu))

            return array(Fz)
            
        # Convert both to meters
        R *= 3.0857e+16
        z *= 3.0857e+16

        # Take the derivative of Fz
        dKdz = (getFz(R, z+3.0857e+16) - getFz(R, z)) / 3.0857e+16

        # Convert from N kg / m^2 to N kg / pc^2
        dKdz *= (3.0857e+16)**2 / 1000**2
        return dKdz 


class SMBH:
    """Supermassive black hole"""
    def __init__(self, solarmasses):
        self.mass = 1.988435e30 * solarmasses
        return

    
    def get_vSMBH(self, xnew):

        G = 6.674E-11
        results = sqrt(G / xnew * self.mass) / 1000

        return results

class Stellar:
    """Stellar parameters file"""

    def __init__(self, galaxy):
        self.load(galaxy)
        self.is_child = False
        return

    def random_instance(self):
        """Return a random instance of itself based on the errorbars"""
        
        assert not self.is_child, "I am already based on a copy of an instance"

        child = deepcopy(self)

        child.centralmass = normal(self.centralmass, self.centralmass_error)
        child.scalelength = normal(self.scalelength, self.scalelength_error)
        child.scaleheight = normal(self.scaleheight, self.scaleheight_error)
        child.is_child = True

        return child


    def load(self, name):
        """Get the stellar components"""
        config = iniparse.ConfigParser()
        config.read('input/%s-stellar.ini' % name)


        # Get the parameters
        self.ML = config.getfloat("stellar","ML")
        self.scalelength = config.getfloat("stellar","scalelength")*3.0857e+16 
        self.scaleheight = config.getfloat("stellar","scaleheight")*3.0857e+16 

        self.ML_error = config.getfloat("stellar","ML_error")
        self.scalelength_error = config.getfloat("stellar","scalelength_error")*3.0857e+16 
        self.scaleheight_error = config.getfloat("stellar","scaleheight_error")*3.0857e+16 

        # Solar flux per m^-3
        self.centralflux = config.getfloat("stellar","centralflux")/float128(3.0857e+16)**3
        self.centralflux_error = config.getfloat("stellar","centralflux_error")/float128(3.0857e+16)**3
        
        # Solar mass per m^-3
        self.centralmass = self.ML * self.centralflux
        self.centralmass_error = sqrt((self.ML_error / self.ML)**2 + \
                                      (self.centralflux_error / self.centralflux)**2) * self.centralmass

        # Kilogram per m^-3
        self.centralmass *= 1.988435e30

        return


    def get_dKdz(self, R,z):
        
        # Convert R and z to meters
        R *= 3.0857e+16
        z *= 3.0857e+16

        # Gravitational constant
        G = 6.674E-11
        
        # Solve the Poisson equation
        part1 = -4*pi*G*self.centralmass * exp(-R / self.scalelength) * exp(-z / self.scaleheight)

        # Convert from N kg / m^2 to N kg / pc^2
        part1 *= (3.0857e+16)**2 / 1000**2




        # Correction term
        def v2(R):
            return self.get_vstar(R)**2

        def D(R):
            return v2(R) 

        dr = 3.66574926263e+20 - 3.62865852525e+20
        part2 = (D(R+dr/2) - D(R-dr/2)) / (dr / 3.0857e+16) / (R / 3.0857e+16)

        return part1 + part2


    def get_enclosedmass(self, xnew):

        centralmass = self.centralmass
        scalelength = self.scalelength
        scaleheight = self.scaleheight
    
        return  centralmass * 4 * pi * scaleheight * \
            scalelength * (scalelength - exp(-xnew/scalelength) * (scalelength+xnew)) 

    def get_vstar(self, xnew):
        """Get the stellar rotation component"""

        xnew = array(xnew)

        G = 6.674E-11
        results = sqrt(G / xnew * self.get_enclosedmass(xnew)) / 1000


        return results




class HI:
    """HI parameters file"""
    def __init__(self, galaxy):
        self.load(galaxy)


    def load(self, galaxyname):
        """Get the HI components from the galaxy object"""
        
        galaxy = Galaxy()
        galaxy.parse_ini(galaxyname)

        # Distance scale
        cell = galaxy.cell
        distance = galaxy.distance
        

        # Parsec in meters
        pc    = 1000000 * distance * 4.8481368111E-6 * 3.0856776e+21 * cell * 3.24077649E-22 * 3.0857e+16 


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

        return    




    def get_dKdz(self, R,z):
        

        # Flaring
        x = list(self.flaring_x) + [1e25]
        y = array(list(self.flaring_y) + [self.flaring_y[-1]])
        f_z = interp1d(x, y)

        # Surface density
        SD = self.get_surfacedensity(R) # atoms per m^-2
        SD *= 1.67372E-27               # kg per m^-2
        
        # Convert R and z to meters
        #R *= 3.0857e+16
        #z *= 3.0857e+16

        # Gravitational constant
        G = 6.674E-11

        z0 = f_z(R)

        # Solve the Poisson equation (-4 pi G rho(R,z))
        part1 = -4*pi*G/sqrt(2*pi*z0**2) * SD * exp(-z**2 / z0**2)

        # Convert from N kg / m^2 to N kg / pc^2
        part1 *= (3.0857e+16)**2 / 1000**2

        def v2(R):
            return self.get_vgas(R)**2

        def D(R):
            return v2(R) 

        # Solve the second part (+ 1/R dV_gas**2/dR**2)
        dr = 3.66574926263e+20 - 3.62865852525e+20
        part2 = (D(R) - D(R-dr)) / (dr / 3.0857e+16) / (R / 3.0857e+16)


        return part1 + part2


    def get_dKdz_total(self, R,z):
        
        # First part of the equation
        x = list(self.flaring_x/3.0857e+16) + [self.flaring_x[-1]/3.0857e+16+1e-4, 1e25]
        y = array(list(self.flaring_y) + [0, 0] )/3.0857e+16
        z0 = interp1d(x, y)  
    
        x = array(self.velocitydispersion_x)/3.0857e+16
        y = array(self.velocitydispersion_y)
        R = R / 3.0857e+16
        dispersion = interp1d(list(x) + [1e25], list(y) + [y[-1]])
        part1 =  -dispersion(R)**2 / (z0(R) )**2
        
        return part1



    def get_vobs(self, xnew):
        """Get the velocity range"""

        x, y = self.rotationcurve_x, self.rotationcurve_y
        if x[0] > 0.0:
            x = [0] + list(x) + [x[-1]+1e-4, 1e21]
            y = [0] + list(y) + [0, 0] 
        else:
            x = list(x) + [x[-1]+1e-4, 1e21]
            y = list(y) + [0, 0] 
        f = interp1d(x, y, bounds_error=False, fill_value=0.0)
        return f(xnew)

    def get_surfacedensity(self, xnew):
        """Get the surface density at radius R, in [atoms / m^2]"""
        x, y = self.surfacedensity_x, self.surfacedensity_y
        f = interp1d(x, y, bounds_error=False, fill_value=0.0)
        return f(xnew) * 10**20 * 100 * 100 

    def get_enclosedmass(self, xnew):
        """Returns the enclosed mass, assuming an infinitely thin disk, in [kg / m^2]"""
        dx = 1e16
        x = arange(0, max(xnew), dx)
        y = self.get_surfacedensity(x) * 2 * pi * x * dx * 1.67E-24 / 1000 * 1.4

        result = []
        for xi in xnew:
            result.append(sum(y[x < xi]))

        return result

    def get_vgas(self, xnew):
        """Get the rotation curve based on the enclosed mass, in [km / s]"""
        G = 6.67384E-11
        return sqrt( G / xnew * self.get_enclosedmass(xnew)) / 1000
