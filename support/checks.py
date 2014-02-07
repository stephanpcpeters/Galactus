"""Checks contains various function for checking the validity of a parameterset and for automatically fixing it"""

from numpy import array, isnan
from objects import HI
from support.io import say

def check_hardboundaries(galaxy, upper_bound, lower_bound):
    """Check if none of the parameters is out of bounds""" 

    # Get all the parameters
    a = array(galaxy.get_free_params())
    u = array(upper_bound)
    l = array(lower_bound)
    n = galaxy.get_free_names()

    # The actual check
    m = (a > u) + (a < l)

    # See if one or more are out of bound
    if sum(m) > 0:
        for i in range(len(m)):
            if m[i] > 0:
                say("Boundary condition violation! %s %s %s %s " % (l[i], a[i], u[i], n[i]), "highlightedred")

        return False
    return True


def check_physics(galaxy):
    """Check the rotation curve and vertical pressure gradient. No more HI than maximally allowed for"""

    # Hack: Test if the galaxy is a test file
    if galaxy.name[:len("test")] == "test":
        print "Ignoring physics"
        return True


    # Create the HI object
    hi = HI(galaxy)

    # Get the radius and value at each radius
    r = array(hi.rotationcurve_x[1:])
    v_gas = hi.get_vgas(r)
    
    # Test for violations
    if sum( hi.get_vobs(r) < v_gas) > 0:
        say("Observed rotation curve is lower than the theoretical curve based only on the gas", "highlightedred")
        return False


    # Third part: Make sure the model does not violate dK_tot/dz < dK_gas/dz
    height = 100 # parsec above plane
    dKdz_total = hi.get_dKdz_total(r, height)
    dKdz_gas = hi.get_dKdz(r, height)

    if sum(dKdz_total >= dKdz_gas) > 0:
        say("Gradient of the total vertical potential is smaller than gradient from only the gas", "highlightedred")
        print dKdz_total >= dKdz_gas
        print galaxy.velocitydispersion_function
        return False

    return True


def check_all(galaxy, bounds, upper_bound, lower_bound, PV_fit=False):
    """Check the number of boundary violations"""
    
    # Check the hard boundaries
    hard_test = check_hardboundaries(galaxy, upper_bound, lower_bound)
    #hard_test = True


    # Check for the rotation curve
    physics_test = check_physics(galaxy)

    return hard_test and physics_test





def fix_hardboundaries(parameters, lower_bound, upper_bound):

    # Check boundaries for each item in p0
    for i in range(len(parameters)):
        v = parameters[i]

        if isnan(v):
            parameters[i] = (upper_bound[i] - lower_bound[i])/2. + lower_bound[i]

        # Move items away from their boundaries to give the fitter some room to play with
        elif (v <= lower_bound[i]): 
            m = lower_bound[i] + 0.1
            parameters[i] = m

        elif (v >= upper_bound[i]):
            m = upper_bound[i] - 0.1
            parameters[i] = m    

    return parameters



def fix_physicalboundaries(parameters, galaxy):

    galaxy.set_free_params(parameters)
    hi = HI(galaxy)
    r = hi.rotationcurve_x[1:]
    v_obs = hi.get_vobs(r)
    v_gas = hi.get_vgas(r)


    # Test for violations of the rotation curve
    if sum( v_obs < v_gas) > 0:
        m = v_obs < v_gas
        y = array(galaxy.rotationcurve_y)
        y[m] = v_gas[m]
        galaxy.rotationcurve_y = list(y)

    # Third part: Make sure the model does not violate dK_tot/dz < dK_gas/dz
    hi = HI(galaxy)
    height = 100 # parsec above plane
    dKdz_total = hi.get_dKdz_total(r, height)
    dKdz_gas = hi.get_dKdz(r, height)

    if sum(dKdz_total > dKdz_gas) > 0:
        m = dKdz_total > dKdz_gas
        y = array(galaxy.velocitydispersion_y)
        y[m] = 14.9
        galaxy.velocitydispersion_y = list(y)
        y = array(galaxy.flaring_y)
        y[m] = 0.4
        galaxy.flaring_y = list(y)

    return galaxy.get_free_params()



def fix_parameterset(galaxy, parameters, upper_bound, lower_bound):
    """Fix the initial parameter to oblige to the physics of the galaxy"""

    parameters = fix_hardboundaries(parameters, lower_bound, upper_bound)

    # Hack: only if parameters are not a test model
    if galaxy.name[:len("test")] == "test":
        print "Test model, ignoring physics"
        return parameters
        
    #parameters = fix_physicalboundaries(parameters, galaxy)
    parameters = fix_hardboundaries(parameters, lower_bound, upper_bound)
    
    return parameters