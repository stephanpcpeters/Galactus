#!/usr/bin/python

"""Unit tests for major functions"""
import sys
from io import say
sys.path.append("../")
from numpy import array, arange, sqrt, ones, pi, exp
from integrator import integrate

class Galaxy:
    """Dummy version of the Galaxy paramaters"""

    def __init__(self):
        self.accuracy = 1.0


def test_integrate():
    """Test the integrate function"""

    def gausstest(A, B, C, D, E, F, name):
        
        print "Now at %s" % name

        gaussian = lambda x, A, sigma, mu: A / sqrt(2*pi*sigma**2) * exp(-0.5 * (x-mu)**2 / sigma**2)

        density = array([[[float(A)]]])
        v_obs   = array([[[float(B)]]])
        sigma   = array([[[float(C)]]])
        v_min   = float(D)
        v_delta = float(E)
        v_n     = int(F)
        mask    = ones((v_n,1,1))
        T_spin  = -1
        cm_per_pixel = 5e20
        galaxy = Galaxy()

        # Theoretical Gaussian
        x = arange(v_n) * v_delta + v_min
        f = gaussian(x, A, C, B)


        # Calculate the Gaussian
        result = integrate(density, v_obs, sigma , v_min, v_n, \
                               v_delta, T_spin,cm_per_pixel, mask, galaxy, verbose=False)
        atoms       = result[0] / cm_per_pixel**3 / v_delta
        temperatuur = result[2]


        delta = sum(f) - sum(atoms[:,0,0])
        
        assert abs(delta) < (0.001*sum(f)), "Too much variation between theoretical gaussian and integrated gaussian! In problem: %s" % name

        print "-> Pass\n"

        return 

    gausstest(1, 400, 8, 370, 1, 60, "Gauss Test 1")
    gausstest(100, 400, 8, 370, 1, 60, "Gauss Test 2")
    gausstest(100, 400, 8, 370, 5, 12, "Gauss Test 3")
    gausstest(100, 400, 3, 370, 3, 20, "Gauss Test 4")
    gausstest(100, 400, -3, 370, 3, 20, "Gauss Test 5")
    gausstest(100, 400, 4, 370, 8, 10, "Gauss Test 6")
    gausstest(102.3, 402.111, 4.3, 370, 4.2, 40, "Gauss Test 7")


    return


test_integrate()

print "All good!"
