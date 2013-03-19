"""All the interpolation functions"""

from parameters import Galaxy
from numpy import ones, ndarray, float64, array, cos, zeros
from scipy.interpolate import interp1d

__all__ = ['flaring', 'surfacedensity', 'velocitydispersion', \
               'rotationcurve', 'halolag', 'flaring_free_to_fixed', \
               'flaring_fixed_to_free']

def flaring(galaxy, radius):
    """Master function for the flaring

    Galaxy.flaring_function =
    1: |a[0]| + |a[1]| * r + |a[2]| * r**2 (fixed parameters)
    2: |a[0]| + |a[1]| * r + |a[2]| * r**2 (free parameters)
    3: Interpolated value (fixed)
    4: Interpolated value (free)
    """

    radius = array(radius, dtype=float64)
    # Safety checks
    defaultchecks(galaxy, radius)
    assert galaxy.flaring_function in [1, 2, 3, 4], \
        "Function ID not valid. Expected 1-4, got %s" % galaxy.flaring_function

    # Select the right function
    if galaxy.flaring_function == 1:
        value = flaring_function_1(galaxy, radius)
    elif galaxy.flaring_function == 2:
        value = flaring_function_2(galaxy, radius)
    elif galaxy.flaring_function == 3:
        value = flaring_function_3(galaxy, radius)
    elif galaxy.flaring_function == 4:
        value = flaring_function_4(galaxy, radius)

    return value

def rotationcurve(galaxy, radius):
    """Master function for the rotationcurve

    Galaxy.rotationcurve_function =
    1: a[0] - a[0] / (r / a[1]**2 + 1) (fixed parameters)
    2: a[0] - a[0] / (r / a[1]**2 + 1) (free parameters)
    3: Interpolated value (fixed)
    4: Interpolated value (free)
    """
    
    radius = array(radius, dtype=float64)

    # Safety checks
    defaultchecks(galaxy, radius)
    assert galaxy.rotationcurve_function in [1, 2, 3, 4], \
        "Function ID not valid. Expected 1-4, got %s" % \
        galaxy.rotationcurve_function

    # Select the right function
    if galaxy.rotationcurve_function == 1:
        value = rotationcurve_function_1(galaxy, radius)
    elif galaxy.rotationcurve_function == 2:
        value = rotationcurve_function_2(galaxy, radius)
    elif galaxy.rotationcurve_function == 3:
        value = rotationcurve_function_3(galaxy, radius)
    elif galaxy.rotationcurve_function == 4:
        value = rotationcurve_function_4(galaxy, radius)

    return value

def surfacedensity(galaxy, radius):
    """Master function for the face-on surface density

    Galaxy.surfacedensity_function =
    1: a[0] + a[1] * r + a[2] * r**2 (fixed parameters)
    2: a[0] + a[1] * r + a[2] * r**2 (free parameters)
    3: Interpolated value (fixed)
    4: Interpolated value (free)
    """

    radius = array(radius, dtype=float64)

    # Safety checks
    defaultchecks(galaxy, radius)
    assert galaxy.surfacedensity_function in [1, 2, 3, 4], \
        "Function ID not valid. Expected 1-4, got %s" % \
        galaxy.surfacedensity_function

    # Select the right function
    if galaxy.surfacedensity_function == 1:
        value = surfacedensity_function_1(galaxy, radius)
    elif galaxy.surfacedensity_function == 2:
        value = surfacedensity_function_2(galaxy, radius)
    elif galaxy.surfacedensity_function == 3:
        value = surfacedensity_function_3(galaxy, radius)
    elif galaxy.surfacedensity_function == 4:
        value = surfacedensity_function_4(galaxy, radius)

    return value

def inclination(galaxy, radius):
    """Master function for the face-on surface density

    Galaxy.inclination_function =
    1: a[0] + a[1] * r + a[2] * r**2 (fixed parameters)
    2: a[0] + a[1] * r + a[2] * r**2 (free parameters)
    3: Interpolated value (fixed)
    4: Interpolated value (free)
    """

    radius = array(radius, dtype=float64)

    # Safety checks
    defaultchecks(galaxy, radius)
    assert galaxy.inclination_function in [1, 2], \
        "Function ID not valid. Expected 1 or 2, got %s" % \
        galaxy.inclination_function

    # Select the right function
    if galaxy.inclination_function == 1:
        value = inclination_function_1(galaxy, radius)
    elif galaxy.inclination_function == 2:
        value = inclination_function_2(galaxy, radius)

    return value

def warp(galaxy, radius, theta):
    """ """

    
    radius = array(radius, dtype=float64)

    # Safety checks
    defaultchecks(galaxy, radius)
    assert galaxy.warp_function in [2, 3, 4], \
        "Function ID not valid. Expected 3 or 4, got %s" % \
        galaxy.warp_function

    
    if galaxy.warp_function in [3,4]:
        # Warp plane
        x = galaxy.warp_r + [galaxy.warp_r[-1]+1e-4, 1e21]
        y = galaxy.warp_z + [galaxy.warp_z[-1], galaxy.warp_z[-1]]

        f = interp1d(x, y)
        s = radius.shape
        z0 = f(radius.flatten())
        z0 = z0.reshape(s)


    elif galaxy.warp_function in [2]:
        
        z0 = zeros(radius.shape)

        # x0, a
        x0 = galaxy.warp_z[0]
        a = galaxy.warp_z[1]
        b = -a * x0

        z0[radius > x0] = a * radius[radius > x0] + b
        maximum = galaxy.height / 1.2
        z0[z0 > maximum] = maximum

        
        
    z = z0 * cos(theta + galaxy.warp_theta)
    return z

def PA(galaxy, radius):
    """Master function for the face-on surface density

    """

    radius = array(radius, dtype=float64)

    # Safety checks
    defaultchecks(galaxy, radius)
    assert galaxy.PA_function in [1, 2], \
        "Function ID not valid. Expected 1 or 2, got %s" % \
        galaxy.PA_function

    # Select the right function
    if galaxy.PA_function == 1:
        value = PA_function_1(galaxy, radius)
    elif galaxy.PA_function == 2:
        value = PA_function_2(galaxy, radius)

    return value

def halolag(galaxy, vrot, height):
   """Master function for the lagging halo

    Galaxy.halolag_function =
    1: v_rot - a * z (fixed parameters)
    2: v_rot - a * z (free parameters)

    v_rot < 0 will be reset to zero
    """
   vrot = array(vrot, dtype=float64)
   height = array(height, dtype=float64)

    # Safety checks
   defaultchecks(galaxy, vrot)
   defaultchecks(galaxy, height)
   assert galaxy.halolag_function in [1, 2], \
       "Function ID not valid. Expected 1-4, got %s" % galaxy.halolag_function

    # Select the right function
   if galaxy.halolag_function == 1:
       value = halolag_function_1(galaxy, vrot, height)
   elif galaxy.halolag_function == 2:
       value = halolag_function_2(galaxy, vrot, height)
    

   return value



def velocitydispersion(galaxy, radius):
    """Master function for the dispersion

    Galaxy.velocitydispersion_function =
    1: Global constant value (fixed)
    2: Global constant value (free)
    3: Interpolated value (fixed)
    4: Interpolated value (free)
    """

    radius = array(radius, dtype=float64)
    # Safety checks
    defaultchecks(galaxy, radius)
    assert galaxy.velocitydispersion_function in [1, 2, 3, 4], \
        "Function ID not valid. Expected 1-4, got %s" % \
        galaxy.velocitydispersion_function

    # Select the right function
    if galaxy.velocitydispersion_function == 1:
        value = velocitydispersion_function_1(galaxy, radius)
    elif galaxy.velocitydispersion_function == 2:
        value = velocitydispersion_function_2(galaxy, radius)
    elif galaxy.velocitydispersion_function == 3:
        value = velocitydispersion_function_3(galaxy, radius)
    elif galaxy.velocitydispersion_function == 4:
        value = velocitydispersion_function_4(galaxy, radius)

    return value


# ==========================================================

def defaultchecks(galaxy, radius):
    """Default safety checks that are run in every function"""

    assert isinstance(radius, ndarray), "r is not an array but of %s" % \
        type(radius)
    assert isinstance(galaxy, Galaxy), \
        "galaxy is not of type Galaxy but a %s" % type(galaxy)

    return

# ==========================================================

def velocitydispersion_function_1(galaxy, radius):
    """Velocity dispersion function: Constant value (1 fixed parameter)"""

    # Safety checks
    assert len(galaxy.velocitydispersion_free) == 0, \
        "Expected 0 free parameters, got %s" % \
        len(galaxy.velocitydispersion_free)
    assert len(galaxy.velocitydispersion_fixed) == 1, \
        "Expected 1 fixed parameter, got %s" % \
        len(galaxy.velocitydispersion_free)

    return galaxy.velocitydispersion_fixed[0] * ones(radius.shape)

def velocitydispersion_function_2(galaxy, radius):
    """Velocity dispersion function: constant value (1 free parameter)"""

    # Safety checks
    assert len(galaxy.velocitydispersion_free) == 1, \
        "Expected 1 free parameters, got %s" % \
        len(galaxy.velocitydispersion_free)
    assert len(galaxy.velocitydispersion_fixed) == 0, \
        "Expected 0 fixed parameter, got %s" % \
        len(galaxy.velocitydispersion_free)

    return galaxy.velocitydispersion_free[0] * ones(radius.shape)

def velocitydispersion_function_3(galaxy, radius):
    """Velocity dispersion function: 
    interpolation over parameter based (fixed parameters)"""

    # Safety checks
    assert galaxy.velocitydispersion_free == [], "Free parameter is not empty!"
    assert len(galaxy.velocitydispersion_fixed) == 2, \
        "Fixed parameter should consist of two arrays!"
    assert len(galaxy.velocitydispersion_fixed[0]) == \
        len(galaxy.velocitydispersion_fixed[1]), \
        "Expected the two arrays inside fixed to be of equal length! Instead"+ \
        " they are %s vs %s" % (len(galaxy.velocitydispersion_fixed[0]), \
                                   len(galaxy.velocitydispersion_fixed[1]))

    # Actual run
    [x,y] = galaxy.velocitydispersion_fixed 
    x = x + [x[-1]+1e-4, 1e21]
    y = y + [y[-1], y[-1]] 
    f = interp1d(x, y)
    s = radius.shape
    radius = radius.flatten()
    result = f(radius)
    result = result.reshape(s)
    return result

def velocitydispersion_function_4(galaxy, radius):
    """Velocity dispersion function: 
    interpolation over parameter based (free parameters)"""

    # Safety checks
    assert len(galaxy.velocitydispersion_free) == \
        len(galaxy.velocitydispersion_fixed), \
        "Expected the free and fixed parameters to be of equal length!" + \
        "Instead they are %s vs %s" % (len(galaxy.velocitydispersion_free), \
                                           len(galaxy.velocitydispersion_fixed))


    x = galaxy.velocitydispersion_fixed 
    x = list(x) + [x[-1]+1e-4, 1e21]
    y = galaxy.velocitydispersion_free
    y = list(y) + [1,1] 
    f = interp1d(x, y)
    s = radius.shape
    radius = radius.flatten()
    result = f(radius)
    result = result.reshape(s)
    return result

# ==========================================================

def flaring_function_1(galaxy, radius):
    """Flaring function: Constant value (3 fixed parameters)"""

    # Safety checks
    assert len(galaxy.flaring_free) == 0, \
        "Expected 0 free parameters, got %s" % len(galaxy.flaring_free)
    assert len(galaxy.flaring_fixed) == 3, \
        "Expected 3 fixed parameter, got %s" % len(galaxy.flaring_free)

    fixed = galaxy.flaring_fixed

    return abs(fixed[0]) + abs(fixed[1])*radius + abs(fixed[2])*radius**2

def flaring_function_2(galaxy, radius):
    """Flaring function: constant value (3 free parameters)"""

    # Safety checks
    assert len(galaxy.flaring_free) == 3, \
        "Expected 3 free parameters, got %s" % len(galaxy.flaring_free)
    assert len(galaxy.flaring_fixed) == 0, \
        "Expected 0 fixed parameter, got %s" % len(galaxy.flaring_free)

    free = galaxy.flaring_free

    return abs(free[0]) + abs(free[1])*radius + abs(free[2])*radius**2

def flaring_function_3(galaxy, radius):
    """Flaring function: interpolation over parameter based 
    (fixed parameters)"""

    # Safety checks
    assert galaxy.flaring_free == [], "Free parameter is not empty!"
    assert len(galaxy.flaring_fixed) == 2, \
        "Fixed parameter should consist of two arrays!"
    assert len(galaxy.flaring_fixed[0]) == len(galaxy.flaring_fixed[1]), \
        "Expected the two arrays inside fixed to be of equal length! " + \
        "Instead they are %s vs %s" % (len(galaxy.flaring_fixed[0]), \
                                           len(galaxy.flaring_fixed[1]))

    # Actual run
    [x,y] = galaxy.flaring_fixed 
    x = x + [x[-1]+1e-4,1e21]
    y = y + [2,2] 
    f = interp1d(x, y)
    s = radius.shape
    radius = radius.flatten()
    result = f(radius)
    result = result.reshape(s)
    result[result < 0.1] = 0.1
    return result

def flaring_function_4(galaxy, radius):
    """Flaring function: interpolation over parameter based (free parameters)"""

    # Safety checks
    assert len(galaxy.flaring_free) == len(galaxy.flaring_fixed), \
        "Expected the free and fixed parameters to be of equal length!" + \
        "Instead they are %s vs %s" % (len(galaxy.flaring_free), \
                                           len(galaxy.flaring_fixed))


    x = galaxy.flaring_fixed 
    x = list(x) + [x[-1]+1e-4, 1e21]
    y = galaxy.flaring_free
    y = list(y) + [2,2] 
    f = interp1d(x, y)
    s = radius.shape
    radius = radius.flatten()
    result = f(radius)
    result = result.reshape(s)
    result[result < 0.5] = 0.5
    return result


# ==========================================================

def surfacedensity_function_1(galaxy, radius):
    """Surfacedensity function: Constant value (3 fixed parameters)"""

    # Safety checks
    assert len(galaxy.surfacedensity_free) == 0, \
        "Expected 0 free parameters, got %s" % len(galaxy.surfacedensity_free)
    assert len(galaxy.surfacedensity_fixed) == 3, \
        "Expected 3 fixed parameter, got %s" % len(galaxy.surfacedensity_free)

    # Actual run
    fixed = galaxy.surfacedensity_fixed
    result = abs(fixed[0]) +fixed[1]*radius + fixed[2]*radius**2
    result[result < 0] = 0

    return result * 1e20

def surfacedensity_function_2(galaxy, radius):
    """Surfacedensity function: constant value (3 free parameters)"""

    # Safety checks
    assert len(galaxy.surfacedensity_free) == 3, \
        "Expected 3 free parameters, got %s" % len(galaxy.surfacedensity_free)
    assert len(galaxy.surfacedensity_fixed) == 0, \
        "Expected 0 fixed parameter, got %s" % len(galaxy.surfacedensity_free)

    # Actual run
    free = galaxy.surfacedensity_free
    result = abs(free[0]) + free[1]*radius + free[2]*radius**2
    result[result < 0] = 0

    return result * 1e20

def surfacedensity_function_3(galaxy, radius):
    """Surfacedensity function: interpolation over parameter based 
    (fixed parameters)"""

    # Safety checks
    assert galaxy.surfacedensity_free == [], "Free parameter is not empty!"
    assert len(galaxy.surfacedensity_fixed) == 2, \
        "Fixed parameter should consist of two arrays!"
    assert len(galaxy.surfacedensity_fixed[0]) == \
        len(galaxy.surfacedensity_fixed[1]), \
        "Expected the two arrays inside fixed to be of equal length! " + \
        "Instead they are %s vs %s" % (len(galaxy.surfacedensity_fixed[0]), \
                                           len(galaxy.surfacedensity_fixed[1]))

    # Actual run
    [x,y] = galaxy.surfacedensity_fixed 
    x = x + [x[-1]+1e-4, 1e21]
    y = y + [0, 0] 
    f = interp1d(x, y)
    s = radius.shape
    radius = radius.flatten()
    result = f(radius)
    result = result.reshape(s)
    result[result < 0] = 0
    return result * 1e20

def surfacedensity_function_4(galaxy, radius):
    """Surfacedensity function: interpolation over parameter based 
    (free parameters)"""

    # Safety checks
    assert len(galaxy.surfacedensity_free) == \
        len(galaxy.surfacedensity_fixed), \
        "Expected the free and fixed parameters to be of equal length!" + \
        "Instead they are %s vs %s" % (len(galaxy.surfacedensity_free), \
                                           len(galaxy.surfacedensity_fixed))


    x = galaxy.surfacedensity_fixed 
    x = list(x) + [x[-1]+1e-4, 1e21]
    y = galaxy.surfacedensity_free
    y = list(y) + [0,0] 
    f = interp1d(x, y)
    s = radius.shape
    radius = radius.flatten()
    result = f(radius)
    result = result.reshape(s)
    result[result < 0] = 0
    return result * 1e20

# ==========================================================


def rotationcurve_function_1(galaxy, radius):
    """Rotationcurve function: Constant value (3 fixed parameters)"""

    # Safety checks
    assert len(galaxy.rotationcurve_free) == 0, \
        "Expected 0 free parameters, got %s" % len(galaxy.rotationcurve_free)
    assert len(galaxy.rotationcurve_fixed) == 2, \
        "Expected 2 fixed parameter, got %s" % len(galaxy.rotationcurve_free)
    assert isinstance(galaxy.rotationcurve_fixed[0], float), \
        "Rotationcurve_fixed[0] is a %s and should have been a float" % \
        type(galaxy.rotationcurve_fixed[0])
    assert isinstance(galaxy.rotationcurve_fixed[1], float), \
        "Rotationcurve_fixed[0] is a %s and should have been a float" % \
        type(galaxy.rotationcurve_fixed[0])

    # Actual run
    fixed = galaxy.rotationcurve_fixed
    result = fixed[0] - fixed[0] / (radius / fixed[1]**2 + 1)
    result[result < 0] = 0

    return result

def rotationcurve_function_2(galaxy, radius):
    """Rotationcurve function: constant value (3 free parameters)"""

    # Safety checks
    assert len(galaxy.rotationcurve_free) == 2, \
        "Expected 2 free parameters, got %s" % len(galaxy.rotationcurve_free)
    assert len(galaxy.rotationcurve_fixed) == 0, \
        "Expected 0 fixed parameter, got %s" % len(galaxy.rotationcurve_free)
    assert isinstance(galaxy.rotationcurve_free[0], float), \
        "Rotationcurve_free[0] is a %s and should have been a float" % \
        type(galaxy.rotationcurve_fixed[0])
    assert isinstance(galaxy.rotationcurve_free[1], float), \
        "Rotationcurve_free[0] is a %s and should have been a float" % \
        type(galaxy.rotationcurve_fixed[0])


    # Actual run
    free = galaxy.rotationcurve_free
    result = free[0] - free[0] / (radius / free[1]**2 + 1)
    result[result < 0] = 0

    return result

def rotationcurve_function_3(galaxy, radius):
    """Rotationcurve function: interpolation over parameter based 
    (fixed parameters)"""

    # Safety checks
    assert galaxy.rotationcurve_free == [], \
        "Free parameter is not empty!"
    assert len(galaxy.rotationcurve_fixed) == 2, \
        "Fixed parameter should consist of two arrays!"
    assert len(galaxy.rotationcurve_fixed[0]) == \
        len(galaxy.rotationcurve_fixed[1]), \
        "Expected the two arrays inside fixed to be of equal length! " + \
        "Instead they are %s vs %s" % (len(galaxy.rotationcurve_fixed[0]), \
                                           len(galaxy.rotationcurve_fixed[1]))

    # Actual run
    [x,y] = galaxy.rotationcurve_fixed
    if x[0] > 0.0:
        x = [0] + list(x) + [x[-1]+1e-4, 1e21]
        y = [0] + list(y) + [0, 0] 
    else:
        x = list(x) + [x[-1]+1e-4, 1e21]
        y = list(y) + [0, 0] 
    f = interp1d(x, y)
    s = radius.shape
    radius = radius.flatten()
    result = f(radius)
    result = result.reshape(s)
    result[result < 0] = 0
    return result

def rotationcurve_function_4(galaxy, radius):
    """Rotationcurve function: interpolation over parameter based
    (free parameters)"""

    # Safety checks
    assert len(galaxy.rotationcurve_free) == len(galaxy.rotationcurve_fixed), \
        "Expected the free and fixed parameters to be of equal length!" + \
        "Instead they are %s vs %s" % (len(galaxy.rotationcurve_free), \
                                           len(galaxy.rotationcurve_fixed))


    x = galaxy.rotationcurve_fixed 
    y = galaxy.rotationcurve_free
    if x[0] > 0.0:
        x = [0] + list(x) + [x[-1]+1e-4, 1e21]
        y = [0] + list(y) + [0, 0] 
    else:
        x = list(x) + [x[-1]+1e-4, 1e21]
        y = list(y) + [0, 0] 
    f = interp1d(x, y)
    s = radius.shape
    radius = radius.flatten()
    result = f(radius)
    result = result.reshape(s)
    result[result < 0] = 0
    return result

# ==========================================================================

def flaring_fixed_to_free(galaxy):
    """Convert fixed parameters to free parameters"""
    
    if galaxy.flaring_function == 1:
        galaxy.flaring_function = 2
        temp = galaxy.flaring_fixed
        galaxy.flaring_fixed = temp[0]
        galaxy.flaring_free  = temp[1]

    elif galaxy.flaring_function == 3:
        galaxy.flaring_function = 4
        temp = galaxy.flaring_fixed
        galaxy.flaring_fixed = temp[0]
        galaxy.flaring_free  = temp[1]

    return galaxy

def flaring_free_to_fixed(galaxy):
    """Convert free parameters to fixed parameters"""
    
    if galaxy.flaring_function == 2:
        galaxy.flaring_function = 1
        galaxy.flaring_fixed = [galaxy.flaring_fixed, galaxy.flaring_free]
        galaxy.flaring_free  = []

    elif galaxy.flaring_function == 4:
        galaxy.flaring_function = 3
        galaxy.flaring_fixed = [galaxy.flaring_fixed, galaxy.flaring_free]
        galaxy.flaring_free  = []
    return galaxy


def rotationcurve_fixed_to_free(galaxy):
    """Convert fixed parameters to free parameters"""
    
    if galaxy.rotationcurve_function == 1:
        galaxy.rotationcurve_function = 2
        temp = galaxy.rotationcurve_fixed
        galaxy.rotationcurve_fixed = temp[0]
        galaxy.rotationcurve_free  = temp[1]

    elif galaxy.rotationcurve_function == 3:
        galaxy.rotationcurve_function = 4
        temp = galaxy.rotationcurve_fixed
        galaxy.rotationcurve_fixed = temp[0]
        galaxy.rotationcurve_free  = temp[1]

    return galaxy

def rotationcurve_free_to_fixed(galaxy):
    """Convert free parameters to fixed parameters"""
    
    if galaxy.rotationcurve_function == 2:
        galaxy.rotationcurve_function = 1
        galaxy.rotationcurve_fixed = [galaxy.rotationcurve_fixed, \
                                          galaxy.rotationcurve_free]
        galaxy.rotationcurve_free  = []

    elif galaxy.rotationcurve_function == 4:
        galaxy.rotationcurve_function = 3
        galaxy.rotationcurve_fixed = [galaxy.rotationcurve_fixed, \
                                          galaxy.rotationcurve_free]
        galaxy.rotationcurve_free  = []
    return galaxy


def surfacedensity_fixed_to_free(galaxy):
    """Convert fixed parameters to free parameters"""
    
    if galaxy.surfacedensity_function == 1:
        galaxy.surfacedensity_function = 2
        temp = galaxy.surfacedensity_fixed
        galaxy.surfacedensity_fixed = temp[0]
        galaxy.surfacedensity_free  = temp[1]

    elif galaxy.surfacedensity_function == 3:
        galaxy.surfacedensity_function = 4
        temp = galaxy.surfacedensity_fixed
        galaxy.surfacedensity_fixed = temp[0]
        galaxy.surfacedensity_free  = temp[1]

    return galaxy

def surfacedensity_free_to_fixed(galaxy):
    """Convert free parameters to fixed parameters"""
    
    if galaxy.surfacedensity_function == 2:
        galaxy.surfacedensity_function = 1
        galaxy.surfacedensity_fixed = [galaxy.surfacedensity_fixed, \
                                           galaxy.surfacedensity_free]
        galaxy.surfacedensity_free  = []

    elif galaxy.surfacedensity_function == 4:
        galaxy.surfacedensity_function = 3
        galaxy.surfacedensity_fixed = [galaxy.surfacedensity_fixed, \
                                           galaxy.surfacedensity_free]
        galaxy.surfacedensity_free  = []
    return galaxy


def velocitydispersion_fixed_to_free(galaxy):
    """Convert fixed parameters to free parameters"""
    
    if galaxy.velocitydispersion_function == 1:
        galaxy.velocitydispersion_function = 2
        temp = galaxy.velocitydispersion_fixed
        galaxy.velocitydispersion_fixed = temp[0]
        galaxy.velocitydispersion_free  = temp[1]

    elif galaxy.velocitydispersion_function == 3:
        galaxy.velocitydispersion_function = 4
        temp = galaxy.velocitydispersion_fixed
        galaxy.velocitydispersion_fixed = temp[0]
        galaxy.velocitydispersion_free  = temp[1]

    return galaxy

def velocitydispersion_free_to_fixed(galaxy):
    """Convert free parameters to fixed parameters"""
    
    if galaxy.velocitydispersion_function == 2:
        galaxy.velocitydispersion_function = 1
        galaxy.velocitydispersion_fixed = [galaxy.velocitydispersion_fixed, \
                                               galaxy.velocitydispersion_free]
        galaxy.velocitydispersion_free  = []

    elif galaxy.velocitydispersion_function == 4:
        galaxy.velocitydispersion_function = 3
        galaxy.velocitydispersion_fixed = [galaxy.velocitydispersion_fixed, \
                                               galaxy.velocitydispersion_free]
        galaxy.velocitydispersion_free  = []
    return galaxy


# ==========================================================================

def halolag_fixed_to_free(galaxy):
    """Convert fixed parameters to free parameters"""
    
    if galaxy.halolag_function == 1:
        galaxy.halolag_function  = 2
        galaxy.halolag_free      = galaxy.halolag_fixed                                   
        galaxy.halolag_fixed     = None

    return galaxy

def halolag_free_to_fixed(galaxy):
    """Convert free parameters to fixed parameters"""
    
    if galaxy.halolag_function == 2:
        galaxy.halolag_function = 1
        galaxy.halolag_fixed    = galaxy.halolag_free                                   
        galaxy.halolag_free     = None

    return galaxy

def halolag_function_1(galaxy, vrot, height):
    """Halolag function: Constant value (1 fixed parameters)"""

    assert isinstance(galaxy.halolag_fixed, float), \
        "Halolag_fixed is a %s and should have been a float" % \
        type(galaxy.halolag_fixed)

    vrot = vrot - abs(height) * galaxy.halolag_fixed
    vrot[vrot < 0] = 0
    
    return vrot

def halolag_function_2(galaxy, vrot, height):
    """Halolag function: constant value (1 free parameters)"""

    assert isinstance(galaxy.halolag_free, float), \
        "Halolag_free is a %s and should have been a float" % \
        type(galaxy.halolag_free)

    vrot = vrot - abs(height) * galaxy.halolag_free
    vrot[vrot < 0.0] = 0.0
    
    return vrot

# ================================================================================

def inclination_function_1(galaxy, radius):
    """Inclination function: Constant value (1 fixed parameters)"""

    return  galaxy.inclination_fixed

def inclination_function_2(galaxy, radius):
    """Inclination function: constant value (1 free parameters)"""


    return galaxy.inclination_free


# ================================================================================

def PA_function_1(galaxy, radius):
    """PA function: Constant value (1 fixed parameters)"""

    return galaxy.PA_fixed

def PA_function_2(galaxy, radius):
    """PA function: constant value (1 free parameters)"""

    return galaxy.PA_free
