"""Support function for fitting which provides the boundaries"""

from numpy import ones, zeros, arange, meshgrid, amax, amin
from numpy import sum as sum2

def get_scales(galaxy):
    """Get the scaling for each parameter"""

    # First we need the boundaries
    upper_bounds, lower_bounds, bounds = get_bounds(galaxy)
    del bounds

    # Difference between the two
    scales = []
    for upper, lower in zip(upper_bounds, lower_bounds):
        if upper == None or lower == None:
            scales.append(1)
        else:
            scales.append(upper - lower)

    return scales


def get_max_flaring(galaxy):
    """Support function to calculate the maximum flaring based on a 
       FWHM threshold in kpc"""
  
    kpc = 1000 * galaxy.distance * 4.8481368111E-6 * 3.0856776e+21 * galaxy.cell * 3.24077649E-22

    max_fwhm = 5.0
    
    value = max_fwhm / 2.3548 / kpc

    return value

def get_bounds(galaxy):
    """Get the boundaries associated with this galaxy"""
        
    upper  = []
    lower  = []
    bounds = []
        
    if galaxy.shift_x_free:
        upper = upper + [galaxy.shift_x + 2.0]
        lower = lower + [galaxy.shift_x - 2.0]

    if galaxy.shift_y_free:
        upper = upper + [galaxy.shift_y + 2.0]
        lower = lower + [galaxy.shift_y - 2.0]

    if galaxy.v_sys_free:
        upper = upper + [galaxy.v_sys_bounds[1]]
        lower = lower + [galaxy.v_sys_bounds[0]]


    if galaxy.rotationcurve_function == 2:
        lower = lower + [30, 0]
        upper = upper + [250, 10]
        
    if galaxy.rotationcurve_function == 4:
        temp = get_bounds_rotationcurve(galaxy)
        lower = lower + list(temp[0])
        upper = upper + list(temp[1])

    if galaxy.velocitydispersion_function == 2:
        lower = lower + [5.5]
        upper = upper + [15]

    if galaxy.velocitydispersion_function == 4:
        upper   = upper + list(ones(len(galaxy.velocitydispersion_y)) * 13)
        lower   = lower + list(ones(len(galaxy.velocitydispersion_y)) * \
                                   galaxy.v_cube_delta * 1.1)

    if galaxy.flaring_function == 2:
        lower = lower + [0.4, 0]
        upper = upper + [5, 0.05]

    if galaxy.flaring_function == 4:
        upper   = upper + list(ones(len(galaxy.flaring_y)) * get_max_flaring(galaxy))
        lower   = lower + list(ones(len(galaxy.flaring_y)) * 0.4)

    if galaxy.surfacedensity_function == 2:
        lower = lower + [0.1, -1, -1]
        upper = upper + [100, 0, 0]

    if galaxy.surfacedensity_function == 4:
	if galaxy.T_spin is None:
	        upper   = upper + list(ones(len(galaxy.surfacedensity_y)) * 20)
        	lower   = lower + list(zeros(len(galaxy.surfacedensity_y)))
	else:
		upper = upper + list(ones(len(galaxy.surfacedensity_y))*100)
		lower = lower + list(zeros(len(galaxy.surfacedensity_y)))
    if galaxy.halolag_function == 2:
        upper = upper + [5]
        lower = lower + [0]

    if galaxy.PA_function == 2:
        upper   = upper + [galaxy.PA_bounds[1]]
        lower   = lower + [galaxy.PA_bounds[0]]

    if galaxy.inclination_function == 2:
        upper   = upper + [galaxy.inclination_bounds[1]]
        lower   = lower + [galaxy.inclination_bounds[0]]

    if galaxy.warp_function == 4:
        upper = upper + [galaxy.warp_theta_bounds[1]] + [i[1] for i in galaxy.warp_z_bounds] + [i[1] for i in galaxy.warp_r_bounds]
        lower = lower + [galaxy.warp_theta_bounds[0]] + [i[0] for i in galaxy.warp_z_bounds] + [i[0] for i in galaxy.warp_r_bounds]

    if galaxy.warp_function == 2:
        assert len(galaxy.warp_z_bounds) == 2, "warp_z_bounds is longer than the expected 2!"
        upper = upper + [galaxy.warp_theta_bounds[1]] + [i[1] for i in galaxy.warp_z_bounds]
        lower = lower + [galaxy.warp_theta_bounds[0]] + [i[0] for i in galaxy.warp_z_bounds]

    if galaxy.uncertainty_free:
        upper = upper + [5.0]
        lower = lower + [0.0]

    bounds = [(lower[i], upper[i]) for i in arange(len(upper))]  

    return upper, lower, bounds

def get_bounds_rotationcurve(galaxy):
    """Assume that the boundaries lie within the fitting mask!"""

    # Check if we have a mask
    if galaxy.boundariesname == "None":
        bounds1 = zeros(len(galaxy.rotationcurve_x))
        bounds2 = ones(len(galaxy.rotationcurve_x)) * galaxy.v_cube_N \
            / 2 * galaxy.v_cube_delta 
        return bounds1, bounds2

    # Get the image
    data = galaxy.get_boundaries()[:, :, :]

    print galaxy.boundariesname

    # The next part corrects the data for the right-hand side fit
    #  if there is a half integer slice, you also get part of the left-hand
    #  side. This tends to mess up the estimates otherwise.
  ##  if galaxy.shift_y < -10 and floor(galaxy.shift_y) != galaxy.shift_y:
  ##      data = data[:,:,1:-1]

    # Define the axis
    axis_x = arange(data.shape[2]) - data.shape[2] // 2 - galaxy.shift_y 
    axis_v = arange(galaxy.v_cube_N) * galaxy.v_cube_delta + \
        galaxy.v_cube_min - galaxy.v_sys + galaxy.v_cube_delta/2
    


    # Create the PV
    data = sum2(data, axis=1)

    # Create the meshgrid
    plane_xx, plane_vv = meshgrid(axis_x, axis_v)
    plane_xa = abs(plane_xx)
    
    # Flip one side so the velocity is in the same direction on both sides
    plane_vv[plane_xx <= 0] = -1*plane_vv[plane_xx <= 0]
    del plane_xx

    # Flip in the other direction if PA=180
    if galaxy.PA_function == 2:
        if galaxy.PA_free > -90 and galaxy.PA_free < 90:
            plane_vv = -1 * plane_vv
    if galaxy.PA_function == 1:
        if galaxy.PA_fixed > -90 and galaxy.PA_fixed < 90:
            plane_vv = -1 * plane_vv



    # Get the axis from the rotation curve we want to fit
    if galaxy.rotationcurve_x[0] > 0:
        testset = [0] + list(galaxy.rotationcurve_x)
    else:
        testset = galaxy.rotationcurve_x

    

    # Test all
    bounds1, bounds2 = [], []
    for i in arange(1, len(testset)):
    
        
    
        # Abs
        mask = (plane_xa <= testset[i]) * (plane_xa >= testset[i-1])



        # Get the data for this mask
        data_temp = data.copy()
        data_temp[mask == False] = 0

        # Did we still have some data in here?
        if sum2(data_temp) > 0:

            mask = mask * (data_temp > 0)

            v_interest = abs(plane_vv.copy()[mask])
            """
            import pylab
            pylab.clf()
            p = plane_vv.copy()
            p[mask] = 0
            pylab.imshow(p       )
            pylab.colorbar()
            pylab.show()
            """
#            print amax([amin(v_interest), 0]), amax(v_interest)
            bounds1.append(amax([amin(v_interest), 0]))
            bounds2.append(amax(v_interest))

        else:
            bounds1.append(0)
            bounds2.append(amax(abs(plane_vv))/2)
        
    
    # Diagnostic plot
    """
    from numpy import array
    import pylab
    if galaxy.PA_free > -90 and galaxy.PA_free < 90:
        testset = -1*array(testset)
    pylab.imshow(data, extent=[axis_x[0]*galaxy.cell, galaxy.cell*axis_x[-1], axis_v[0], axis_v[-1]])
    pylab.plot(-1*array(testset[1:])*galaxy.cell, bounds2)
    pylab.plot(-1*array(testset[1:])*galaxy.cell, bounds1)
    pylab.plot(array(testset[1:])*galaxy.cell, -1*array(bounds2))
    pylab.plot(array(testset[1:])*galaxy.cell, -1*array(bounds1))
    pylab.colorbar()
    pylab.title("Boundaries in v_rot")
    pylab.show()
    raise SystemExit"""
    return bounds1, bounds2
    
