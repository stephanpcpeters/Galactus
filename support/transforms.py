"""Support file for coordinate transforms. 

   The parameter_transformation class allows users to transfer coordinates between 
   bounded (internal) coordinates and unbounded (external) coordinates"""

from numpy import array, exp, log, isnan, zeros

class parameter_transformation:
    """Support parameter transformation. Only works for fully bounded to unbounded. 
       Internal coordinates are bounded, external coordinates are unbounded."""

    def __init__(self, lower, upper):
        assert len(upper) == len(lower), "Length of boundary lists does not match"
        self.upper = array(upper)
        self.lower = array(lower)
        return

    def external_to_internal(self, x):
        """Convert external parameters to internal ones"""
        assert len(x) == len(self.lower), "Length of vector x does not match the boundaries.  %s %s" % (len(x), len(self.lower))

        I = lambda E, u, l: (u-l)/(1+exp(-0.01*E)) + l
        result = I(x, self.upper, self.lower)

        return result


    def external_to_internal2(self, x):
        return x
    def internal_to_external2(self, x):
        return x

    def internal_to_external(self, x):
        """Convert internal parameters to external ones"""
        assert len(x) == len(self.lower), "Length of vector x does not match the boundaries. %s %s" % (len(x), len(self.lower))
 
        E = lambda I, u, l: -100 * log((u-l)/(I-l) - 1)

        result = E(x, self.upper, self.lower)

        return result


    def lninternalprior(self, x):
        """Assuming the internal parameter prior was uniform, this returns the external lnprior"""
        assert len(x) == len(self.lower), "Length of vector x does not match the boundaries. %s %s" % (len(x), len(self.lower))
        
        #return zeros(len(x))
        prior = lambda I, u, l: 0.01 * exp(-0.01*x)/(1 + exp(-0.01*x))**2

        result = prior(x, self.upper, self.lower)
        result[isnan(result)] = 0

        return result

    def normalizedcost(self, x, l = 1):
        """Rescales all variables into a range from 0 to 1 and returns the normalized sum.
        This is useful for normalizing variations"""
        return 0.0
        x = ((array(x) - self.lower) / (self.upper - self.lower))**2 

        # Return double the error for each NAN
        x[isnan(x)] = 2
        return l*sum(x)
