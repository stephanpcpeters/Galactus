"""Parameter parsing file. This file contains all code which deals
   with parsing a .ini file"""

from os.path import exists
from .io import say
from astropy.io import fits as pyfits
from . import iniparse
from numpy import *

class Galaxy:
    """Galaxy parameters class"""

    def __fancylist( listofnumbers, format="%0.2f"):
        """Format all numbers in a list, useful for printing"""
        print("\n",listofnumbers,"\n")
        return [format % i for i in listofnumbers]
    
    @property
    def centimeter_per_pixel(self):
        """Get the amount of centimeters in one pixel"""

        return 1000 * self.distance * 4.8481368111E-6 * 3.0856776e+21 * self.cell

    @property
    def meter_per_pixel(self):
        """Amount of meters in one pixel"""
        return self.centimeter_per_pixel / 100.

    @property
    def parsec_per_pixel(self):
        """Get the amount of parsec in one pixel"""

        return self.centimeter_per_pixel / 3.086e18

    @property
    def kiloparsec_per_pixel(self):
        """Get the amount of kiloparsec in one pixel"""

        return self.parsec_per_pixel / 1000.0

    @property
    def N_free_parameters(self):
        """Get the number of free parameters"""
        return len(self.get_free_params())


    def extract_comparison_model(self):
        """Only for testing purposes. This function extracts the
           input values from a different ini file"""

        # Load the comparison model
        config = iniparse.ConfigParser()
        config.read(self.comparison)
        
        # Rotation curve
        self.comparison_rotationcurve_function     = eval(config.get("physical","rotationcurve_function"))
        self.comparison_rotationcurve_y            = eval(config.get("physical","rotationcurve_y"))
        self.comparison_rotationcurve_x            = eval(config.get("physical","rotationcurve_x"))


        # Velocity dispersion
        self.comparison_velocitydispersion_function     = eval(config.get("physical","velocitydispersion_function"))
        self.comparison_velocitydispersion_y         = eval(config.get("physical","velocitydispersion_y"))
        self.comparison_velocitydispersion_x        = eval(config.get("physical","velocitydispersion_x"))


        # Central density
        self.comparison_surfacedensity_function     = eval(config.get("physical","surfacedensity_function"))
        self.comparison_surfacedensity_y         = eval(config.get("physical","surfacedensity_y"))
        self.comparison_surfacedensity_x        = eval(config.get("physical","surfacedensity_x"))


        # Flaring
        self.comparison_flaring_function     = eval(config.get("physical","flaring_function"))
        self.comparison_flaring_y         = eval(config.get("physical","flaring_y"))
        self.comparison_flaring_x        = eval(config.get("physical","flaring_x"))

        return

    
    def matchtocube(self):
        """Matches parameters to an existing datacube"""

        print("Matching to pre-specified cube")

        # Test to see if the image filename is given
        if not exists(self.image[0]):
            raise "Filename does not exist!"
            

        # Get the header from the file
        obj  = pyfits.open(self.image[0])[0]
        header = obj.header
        data = obj.data
        
        self.header = header

        # Resolution (arcsec / pixel)
        resolution_ra  = abs(float(header["CDELT1"]))
        resolution_dec = abs(float(header["CDELT2"]))
        if resolution_ra != resolution_dec:
            print("Error: Pixels are not square!")
            print("RA:  %s degree/pixel" % resolution_ra)
            print("DEC: %s degree/pixel" % resolution_dec)
            raise SystemExit
        else:
            self.cell = resolution_ra * 3600
            del resolution_ra, resolution_dec


        # Object name
        self.name = header["OBJECT"]
        
        # Error fitting progress
        self.error = 1e90



        # Velocity scale
        self.v_cube_min   = float(header["CRVAL3"]) / 1000.
        self.v_cube_delta = float(header["CDELT3"]) / 1000.
        self.v_cube_N     = int(header["NAXIS3"])

        # Radius of datacube
        self.width  = int(header["NAXIS1"])
        self.height = int(header["NAXIS2"])
        self.beam = [float(header["BMAJ"]) * 3600]
    
        

        # Convert to Kelvin
        bmaj   = float(header["BMAJ"])*3600
        bmin   = float(header["BMIN"])*3600
        if header["BUNIT"] == "JY/BEAM":
            data *= 606000/bmaj/bmin
        data[isnan(data)] = 0
        del bmaj, bmin

        
        # Deal with stokes and slice
        if len(data.shape) == 4:
            data = data[0, :, :, :]
        
        # Store a copy of this to memory
        self.referenceimage = [data.copy()]

        # Parse any other cubes
        if len(self.image) > 1:
            
            for i in self.image[1:]:
                
                if exists(i):

                    # Get the object
                    obj  = pyfits.open(i)[0]
                    header = obj.header
                    data = obj.data

                    # Convert to Kelvin
                    bmaj   = float(header["BMAJ"])*3600
                    bmin   = float(header["BMIN"])*3600
                    if header["BUNIT"] == "JY/BEAM":
                        data *= 606000/bmaj/bmin
                        data[isnan(data)] = 0
                    

                    # Assert that the cubes are targeting the same object
                    if (abs(float(header["CDELT1"])) * 3600) != self.cell:
                        print("ERROR: Pixel size between cubes does not match!", i)
                        raise SystemExit
                    if (abs(float(header["CDELT2"])) * 3600) != self.cell:
                        print("ERROR: Pixel size between cubes does not match!", i)
                        raise SystemExit
                    if self.v_cube_min != (float(header["CRVAL3"]) / 1000.):
                        print("ERROR: Minimum velocity does not match between cubes", i)
                        raise SystemExit
                    if self.v_cube_delta != (float(header["CDELT3"]) / 1000.):
                        print("ERROR: Channel width does not match between cubes", i)
                        raise SystemExit
                    if self.v_cube_N != int(header["NAXIS3"]):
                        print("ERROR: Channel numbers do not match between cubes", i)
                        raise SystemExit
                    if self.width != int(header["NAXIS1"]):
                        print("ERROR: Width of cubes varies", i)
                        raise SystemExit
                    if self.height != int(header["NAXIS2"]):
                        print("ERROR: Height of cubes varies", i)
                        raise SystemExit
                    if bmaj != bmin:
                        print("Beam is not circular in cube %s: %s x %s" % (i, bmaj, bmin))
                        raise SystemExit
                    

                    # Convert to Kelvin
                    self.beam.append(bmaj)

        
                    # Deal with stokes and slice
                    if len(data.shape) == 4:
                        data = data[0, :, :, :]
        
                    # Store a copy of this to memory
                    self.referenceimage.append(data.copy())

                else:
                    print("ERROR: Image cube %s not found" % i)
                    raise SystemExit


        return


    def get_boundaries(self):
        """Get the boundariesmask"""

        if self.boundariesname == "None":
            return ones(self.referenceimage[0].shape)

        if not self.mask_boundaries is None:
            return self.mask_boundaries

        mask = 1 * (isnan(pyfits.open(self.boundariesname)[0].data) == 0)
        
        self.mask_boundaries = mask

        return self.mask_boundaries.copy()



    def print_parameters(self):
        """Print the values of all parameters"""
         
        def text(listofnumbers):
            s = ""
            for i in listofnumbers:
                s += "%0.2f " % i
            return s[:-1]

        print("\n== PARAMETERS ==")
        print("name                       ",self.name)
        print("cell                       ",self.cell)
        print("image                      ",self.image)
        print("v_cube_min                 ",self.v_cube_min)
        print("v_cube_delta               ",self.v_cube_delta)
        print("v_cube_N                   ",self.v_cube_N)
        print("width                      ",self.width)
        print("height                     ",self.height)

        print("shift_x                    ",self.shift_x,"\t", self.shift_x_free)
        print("shift_y                    ",self.shift_y,"\t", self.shift_y_free)
        print("v_sys                      ",self.v_sys,"\t", self.v_sys_free)
        print("distance                   ",self.distance, "\t",self.distance_free)
        print("T_spin                     ",self.T_spin)


        print("rotationcurve_function     ",self.rotationcurve_function)
        print("rotationcurve_y         ",self.rotationcurve_y)
        print("rotationcurve_x        ",self.rotationcurve_x)

        print("flaring_function           ",self.flaring_function)
        print("flaring_y               ",self.flaring_y)
        print("flaring_x              ",self.flaring_x)

        print("surfacedensity_function    ",self.surfacedensity_function)
        print("surfacedensity_y        ",self.surfacedensity_y)
        print("surfacedensity_x       ",self.surfacedensity_x)

        print("velocitydispersion_function",self.velocitydispersion_function)
        print("velocitydispersion_y    ",self.velocitydispersion_y)
        print("velocitydispersion_x   ",self.velocitydispersion_x)


        print("inclination_function       ",self.inclination_function)
        print("inclination_free           ",self.inclination_free)
        print("inclination_fixed          ",self.inclination_fixed)


        print("PA_function                ",self.PA_function)
        print("PA_free                    ",self.PA_free)
        print("PA_fixed                   ",self.PA_fixed)

        print("halolag                    ",self.halolag_free)

        print("beam                       ",self.beam, "arcsec")
        print("dispersiontensor           ",self.dispersiontensor,"\t",self.dispersiontensor_free)
        print("accuracy level             ",self.accuracy)
        print("supersampling level        ",self.supersampling)




        print("================")
        return



    def requires_fitting(self):
        """Test all parameters and see if some can be fitted to the data"""

        if self.image == "":
            print("Missing reference image!")
            return False

        test = self.inclination_free or self.shift_x_free or self.shift_y_free or self.PA_free or self.v_sys_free or \
               self.distance_free or self.T_spin_free or self.dispersiontensor_free or \
               self.velocitydispersion_function in [2,4] or self.rotationcurve_function in [2,4] or\
               self.flaring_function in [2,4] or self.surfacedensity_function in [2,4]

        return test > 0

    def requires_interpolated_plots(self):
        """Test if the parameters say I need to plot some interpolated stuff"""
        
        test = self.output_radius_rotationcurve and self.output_radius_surfacedensity and self.output_radius_flaring and self.output_radius_velocitydispersion

        return test > 0

    def set_free_params(self, parameters):
        """Parses the list of free params and stores them in the appropriate values"""

        parameters = list(parameters)

        # Reverse the list. Required otherwise we'd start filling in from the back
        parameters.reverse()
        
        if self.shift_x_free:
            self.shift_x = parameters.pop()
      
        if self.shift_y_free:
            self.shift_y = parameters.pop()
              
        if self.v_sys_free:
            self.v_sys = parameters.pop()
              
        if self.distance_free:
            self.distance = parameters.pop()
      
        if self.rotationcurve_function in [2,4]:
            for i in range(len(self.rotationcurve_y)):
                self.rotationcurve_y[i] = parameters.pop()

        if self.velocitydispersion_function in [2,4]:
            for i in range(len(self.velocitydispersion_y)):
                self.velocitydispersion_y[i] = parameters.pop()

        if self.flaring_function in [2,4]:
            for i in range(len(self.flaring_y)):
                self.flaring_y[i] = parameters.pop()

        if self.surfacedensity_function in [2,4]:
            for i in range(len(self.surfacedensity_y)):
                self.surfacedensity_y[i] = parameters.pop()
        
        if self.dispersiontensor_free:
            for i in range(3):
                self.dispersiontensor[i] = parameters.pop()
        
        if self.halolag_function == 2:
            self.halolag_free = parameters.pop()

        if self.PA_function == 2:
            self.PA_free = parameters.pop()

        if self.inclination_function == 2:
            self.inclination_free = parameters.pop()

        if self.warp_function in [2,4]:
            self.warp_theta = parameters.pop()

            for i in range(len(self.warp_z)):
                self.warp_z[i] = parameters.pop()

            for i in range(len(self.warp_r)):
                self.warp_r[i] = parameters.pop()
        
        if self.uncertainty_free:
            self.uncertainty = parameters.pop()

        assert len(parameters) == 0, "Not all free parameters have been set!"
        return

    def get_free_params(self):
        """Returns a list of all free parameters. This is required for the numerical fitting"""

        # Placeholder
        builder = []


        if self.shift_x_free:
            builder.append(self.shift_x)

        if self.shift_y_free:
            builder.append(self.shift_y)
        
        if self.v_sys_free:
            builder.append(self.v_sys)
        
        if self.distance_free:
            builder.append(self.distance)

        if self.rotationcurve_function in [2,4]:
            builder = builder + self.rotationcurve_y

        if self.velocitydispersion_function in [2,4]:
            builder = builder + self.velocitydispersion_y

        if self.flaring_function in [2,4]:
            builder = builder + self.flaring_y

        if self.surfacedensity_function in [2,4]:
            builder = builder + self.surfacedensity_y

        if self.dispersiontensor_free:
            builder = builder + self.dispersiontensor

        if self.halolag_function == 2:
            builder = builder + [self.halolag_free]

        if self.PA_function == 2:
            builder.append(self.PA_free)

        if self.inclination_function == 2:
            builder.append(self.inclination_free)

        if self.warp_function == 4:
            builder.append(self.warp_theta)
            builder = builder + self.warp_z
            builder = builder + self.warp_r
            pass

        if self.warp_function == 2:
            assert len(self.warp_z) == 2, "warp_z should have a length of 2 variables in warp_function=2" 
            builder.append(self.warp_theta)
            builder = builder + self.warp_z
            builder = builder + self.warp_r

        if self.uncertainty_free:
            builder.append(self.uncertainty)

        return builder

    
    def get_free_names(self):
        """Returns a list of all free parameters names"""

        # Placeholder
        builder = []


        if self.shift_x_free:
            builder.append("shift_x")

        if self.shift_y_free:
            builder.append("shift_y")
        
        if self.v_sys_free:
            builder.append("v_sys")
        
        if self.distance_free:
            builder.append("distance")

        if self.rotationcurve_function in [2,4]:
            builder = builder + ["vrot_%02d" % i for i in range(len(self.rotationcurve_y))]

        if self.velocitydispersion_function in [2,4]:
            builder = builder + ["sigma_%02d" % i for i in range(len(self.velocitydispersion_y))]

        if self.flaring_function in [2,4]:
            builder = builder + ["flaring_%02d" % i for i in range(len(self.flaring_y))]

        if self.surfacedensity_function in [2,4]:
            builder = builder + ["surfacedensity_%02d" % i for i in range(len(self.surfacedensity_y))]

        if self.dispersiontensor_free:
            builder = builder + ["sigmatensor_0", "sigmatensor_1", "sigmatensor_2"]

        if self.halolag_function == 2:
            builder.append("halolag")

        if self.PA_function == 2:
            builder.append("PA")

        if self.inclination_function == 2:
            builder.append("inclination")

        if self.warp_function == 4:
            builder.append("warp_theta")
            builder = builder + ["warp_z_%02d" % i for i in range(len(self.warp_z))]
            builder = builder + ["warp_r_%02d" % i for i in range(len(self.warp_r))]

        if self.warp_function == 2:
            assert len(self.warp_z) == 2, "warp_z should have a length of 2 variables in warp_function=2" 
            builder.append("warp_theta")
            builder = builder + ["warp_z_%02d" % i for i in range(len(self.warp_z))]
            builder = builder + ["warp_r_%02d" % i for i in range(len(self.warp_r))]


        if self.uncertainty_free:
            builder.append("uncertainty")

        return builder


    def __parse_weird_list(self, a):
        """Removes [array(24.0), array(21.5)] and cleans it into [24.0, 21.5]"""
        
        return [float(i) for i in a]


    def save_ini(self,filename_out):
        """Saves the results back into an ini file."""
        
        # Read the original .ini file
        config = iniparse.ConfigParser()
        config.read(self.inifilename)

        # OUTPUT
        print(self.output_cube_intensity)
        config.set('output','cube_intensity', self.output_cube_intensity)
        config.set('output','cube_opacity',self.output_cube_opacity)
        config.set('output','cube_total',self.output_cube_total)
        config.set('output','cube_missing',self.output_cube_missing )
        config.set('output','cube_visible',self.output_cube_visible)
        config.set('output','moment3',self.output_moment3)
        config.set('output','moment2',self.output_moment2)
        config.set('output','moment1',self.output_moment1)
        config.set('output','moment0',self.output_moment0)
        config.set('output','integratedprofile',self.output_integratedprofile)
        config.set('output','radius_scale', self.output_radius_scale)
        config.set('output','radius_rotationcurve',self.output_radius_rotationcurve)
        config.set('output','radius_surfacedensity', self.output_radius_surfacedensity)
        config.set('output','radius_flaring',self.output_radius_flaring)
        config.set('output','radius_velocitydispersion',self.output_radius_velocitydispersion)
        config.set('output','XV_map',self.output_XV_map)
        config.set('output','max_temperature_X',self.output_max_temperature_X)
        config.set('output','max_temperature_XY',self.output_max_temperature_XY)
    

        # INTEGRATOR
        config.set('integrator','intermediate_results', self.output_intermediates)
        config.set('integrator','clip',"%s" % self.clip)
        config.set('integrator','accuracy',"%s" % self.accuracy)
        config.set('integrator','supersampling',"%s" % self.supersampling)

        # CUBE
        config.set('cube','image',self.image)
        config.set('cube','comparison',self.comparison)
        config.set('cube','name',self.name)
        config.set('cube','mask',self.maskname)
        config.set('cube','boundaries',self.boundariesname)
        config.set('cube','halforwhole',self.halforwhole)
        config.set('cube','cell',"%s" % self.cell)
        config.set('cube','v_cube_min',"%s" % self.v_cube_min)
        config.set('cube','v_cube_N',"%s" % self.v_cube_N)
        config.set('cube','v_cube_delta',"%s" % self.v_cube_delta)
        config.set('cube','width', "%s" % self.width)
        config.set('cube','height',"%s" % self.height)
        if self.comparison != False:
            config.set('cube','comparison', "%s" % self.comparison)
        else:
            config.set('cube','comparison','')


        # PHYSICAL

        config.set('physical','noise',"%s" % repr(self.noise))

        config.set('physical','shift_x',"%s" % self.shift_x)
        config.set('physical','shift_y',"%s" % self.shift_y)
        config.set('physical','shift_x_free', self.shift_x_free)
        config.set('physical','shift_y_free', self.shift_y_free)


        config.set('physical','distance',"%s" % self.distance)
        config.set('physical','distance_free',self.distance_free)

        config.set('physical','v_sys',"%s" % self.v_sys)
        config.set('physical','v_sys_free',self.v_sys_free)
        config.set('physical','v_sys_bounds',repr(self.v_sys_bounds))
        config.set('physical','T_spin',"%s" % self.T_spin)


        config.set('physical','rotationcurve_function', "%s" % self.rotationcurve_function)
        config.set('physical','rotationcurve_y', "%s" % repr(self.__parse_weird_list(self.rotationcurve_y)))
        config.set('physical','rotationcurve_x',"%s" % repr(self.rotationcurve_x))
                
        config.set('physical','velocitydispersion_function', "%s" % self.velocitydispersion_function)
        config.set('physical','velocitydispersion_y', "%s" % repr(self.__parse_weird_list(self.velocitydispersion_y)))
        config.set('physical','velocitydispersion_x',"%s" % repr(self.velocitydispersion_x))

        config.set('physical','flaring_function', "%s" % self.flaring_function)
        config.set('physical','flaring_y', "%s" % repr(self.__parse_weird_list(self.flaring_y)))
        config.set('physical','flaring_x',"%s" % repr(self.flaring_x))

        config.set('physical','surfacedensity_function', "%s" % self.surfacedensity_function)
        config.set('physical','surfacedensity_y', "%s" % repr(self.__parse_weird_list(self.surfacedensity_y)))
        config.set('physical','surfacedensity_x',"%s" % repr(self.surfacedensity_x))
   
        config.set('physical','PA_function', "%s" % self.PA_function)
        config.set('physical','PA_free', "%s" % repr(self.PA_free))
        config.set('physical','PA_fixed',"%s" % repr(self.PA_fixed))
        config.set('physical','PA_bounds',"%s" % repr(self.PA_bounds))

        config.set('physical','warp_function',    "%s" % self.warp_function)
        config.set('physical','warp_theta',       "%s" % repr(self.warp_theta))
        config.set('physical','warp_theta_bounds',"%s" % repr(self.warp_theta_bounds))
        config.set('physical','warp_r',           "%s" % repr(self.warp_r))
        config.set('physical','warp_r_bounds',    "%s" % repr(self.warp_r_bounds))
        config.set('physical','warp_z',           "%s" % repr(self.warp_z))
        config.set('physical','warp_z_bounds',    "%s" % repr(self.warp_z_bounds))

        config.set('physical','inclination_function', "%s" % self.inclination_function)
        config.set('physical','inclination_free', "%s" % repr(self.inclination_free))
        config.set('physical','inclination_fixed',"%s" % repr(self.inclination_fixed))
        config.set('physical','inclination_bounds',"%s" % repr(self.inclination_bounds))

        config.set('physical','halolag_function', "%s" % self.halolag_function)
        config.set('physical','halolag_free', "%s" % repr(self.halolag_free))
        config.set('physical','halolag_fixed',"%s" % repr(self.halolag_fixed))


        config.set('physical','beam',"%s" % repr(self.beam))
        config.set('physical','dispersiontensor',"%s" % repr(self.dispersiontensor))
        config.set('physical','dispersiontensor_free',self.dispersiontensor_free)
        config.set('physical', 'uncertainty', self.uncertainty)
        config.set('physical', 'uncertainty_free', self.uncertainty_free)





        # Write to disk
        with open(filename_out, 'w') as configfile:
            config.write(configfile)

        return



            

    def parse_ini(self,filename):
        """Extract the parameters from an ini file"""

        # Test if the config file exists
        if not exists(filename):
            print("Ini file %s does not exist!" % filename)
            raise SystemExit
        
        # Create a config object from the ini
        config = iniparse.ConfigParser()
        config.read(filename)
        self.inifilename = filename


        # T_spin
        self.T_spin      = eval(config.get("physical","T_spin"))
        

        # Parse the cube settings
        try:
            image = eval(config.get("cube","image"))
        except: # No image name specified
            image = ""

        # Beam
        self.beam = eval(config.get("physical","beam"))

        # Check if we have to match to a cube
        if image != None:
            
            # Test if the image really exists
            if exists(image[0]):
                # if so, match parameters
                self.image = image
                self.matchtocube()
            else:
                # else give an error
                print("Image file %s does not exist!" % image[0])
                raise SystemExit
                
        # Otherwise just parse it from the ini file
        else:
            
            # Image
            self.image = ""

            # Name
            self.name = config.get("cube","name")
  
            # Cell (aka resolution)
            self.cell = config.getfloat("cube","cell")

            # Velocity parameters
            self.v_cube_min   = config.getfloat("cube","v_cube_min")
            self.v_cube_N     = int(config.getfloat("cube","v_cube_N"))
            self.v_cube_delta = config.getfloat("cube","v_cube_delta")

            # Radii
            self.width  = config.getint("cube","width")
            self.height = config.getint("cube","height")
          
            # Beam
            self.beam             = eval(config.get("physical","beam"))

        self.name = config.get("cube","name")
        self.maskname = config.get("cube","mask")
        self.boundariesname = config.get("cube","boundaries")


        val =  config.get("cube","halforwhole")
        if val == "half":
            self.halforwhole = "half"
        else:
            self.halforwhole = "whole"



        # Comparison model
        try:
            self.comparison = config.get("cube", "comparison")
            self.comparison_model = Galaxy()
            self.comparison_model.parse_ini(self.comparison)
            print("> Succesfully loaded comparison model")
        except:
            self.comparison = False
            self.comparison_model = None
            
        # Parse the rest of the parameters

        # Shifts
        self.shift_x        = config.getfloat("physical","shift_x")
        self.shift_y        = config.getfloat("physical","shift_y")
        self.shift_x_free   = config.getboolean("physical","shift_x_free")
        self.shift_y_free   = config.getboolean("physical","shift_y_free")



        # v_sys
        self.v_sys        = config.getfloat("physical","v_sys")
        self.v_sys_free   = config.getboolean("physical","v_sys_free")
        self.v_sys_bounds = eval(config.get("physical","v_sys_bounds"))


        # distance
        self.distance      = config.getfloat("physical","distance")
        self.distance_free = config.getboolean("physical","distance_free")

                
        
        # Clip paramater
        self.clip        = config.getfloat("integrator","clip")

        # Noise paramater
        self.noise = eval(config.get("physical","noise"))
        
        # Rotation curve
        self.rotationcurve_function = eval(config.get("physical","rotationcurve_function"))
        self.rotationcurve_y     = self.__parse_weird_list(eval(config.get("physical","rotationcurve_y")))
        self.rotationcurve_x    = eval(config.get("physical","rotationcurve_x"))


        # Rotation curve
        self.velocitydispersion_function = eval(config.get("physical","velocitydispersion_function"))
        self.velocitydispersion_y     = self.__parse_weird_list(eval(config.get("physical","velocitydispersion_y")))
        self.velocitydispersion_x    = eval(config.get("physical","velocitydispersion_x"))


        # Rotation curve
        self.surfacedensity_function = eval(config.get("physical","surfacedensity_function"))
        self.surfacedensity_y     = self.__parse_weird_list(eval(config.get("physical","surfacedensity_y")))
        self.surfacedensity_x    = eval(config.get("physical","surfacedensity_x"))


        # Rotation curve
        self.flaring_function = eval(config.get("physical","flaring_function"))
        self.flaring_y     = self.__parse_weird_list(eval(config.get("physical","flaring_y")))
        self.flaring_x    = eval(config.get("physical","flaring_x"))

        # Inclination
        self.inclination_function = eval(config.get("physical","inclination_function"))
        self.inclination_free     = eval(config.get("physical","inclination_free"))
        self.inclination_fixed    = eval(config.get("physical","inclination_fixed"))
        self.inclination_bounds   = eval(config.get("physical","inclination_bounds"))

        # PA
        self.PA_function = eval(config.get("physical","PA_function"))
        self.PA_free     = eval(config.get("physical","PA_free"))
        self.PA_fixed    = eval(config.get("physical","PA_fixed"))
        self.PA_bounds   = eval(config.get("physical","PA_bounds"))

        # Warp
        self.warp_function     = eval(config.get("physical","warp_function"))
        self.warp_theta        = eval(config.get("physical","warp_theta"))
        self.warp_theta_bounds = eval(config.get("physical","warp_theta_bounds"))
        self.warp_r            = eval(config.get("physical","warp_r"))
        self.warp_z            = eval(config.get("physical","warp_z"))
        self.warp_z_bounds     = eval(config.get("physical","warp_z_bounds"))
        self.warp_r_bounds     = eval(config.get("physical","warp_r_bounds"))


        # Rotation curve
        self.halolag_function = eval(config.get("physical","halolag_function"))
        self.halolag_free     = eval(config.get("physical","halolag_free"))
        self.halolag_fixed    = eval(config.get("physical","halolag_fixed"))

        # Dispersiontensor
        self.dispersiontensor        = eval(config.get("physical","dispersiontensor")) 
        self.dispersiontensor_free   = config.getboolean("physical","dispersiontensor_free")
               


        # Do we wish to plot intermediate results?
        self.output_intermediates  = config.getboolean("integrator","intermediate_results")

        # Accuracy
        #self.accuracy  = config.getfloat("integrator","accuracy")

        # Output products
        self.output_radius_rotationcurve      = config.getboolean("output","radius_rotationcurve")
        self.output_radius_surfacedensity     = config.getboolean("output","radius_surfacedensity")
        self.output_radius_flaring            = config.getboolean("output","radius_flaring")
        self.output_radius_velocitydispersion = config.getboolean("output","radius_velocitydispersion")
        self.output_integratedprofile         = config.getboolean("output","integratedprofile")
        self.output_XV_map                    = config.getboolean("output","XV_map")
        self.output_max_temperature_X         = config.getboolean("output","max_temperature_X")
        self.output_max_temperature_XY        = config.getboolean("output","max_temperature_XY")
        self.output_radius_scale              = config.get("output","radius_scale")
        self.output_moment0                   = config.getboolean("output","moment0")
        self.output_moment1                   = config.getboolean("output","moment1")
        self.output_moment2                   = config.getboolean("output","moment2")
        self.output_moment3                   = config.getboolean("output","moment3")
        self.output_cube_visible              = config.getboolean("output","cube_visible")
        self.output_cube_missing              = config.getboolean("output","cube_missing")
        self.output_cube_opacity              = config.getboolean("output","cube_opacity")
        self.output_cube_total                = config.getboolean("output","cube_total")
        self.output_cube_intensity            = config.getboolean("output","cube_intensity")

        # Masks
        self.mask_ZYX = None
        self.mask_VYX = None

        # Run a quick check on the validity of the parameters
        self.checkparameters()

        return

    def checkparameters(self):
        """Diagnostic check on the parameters"""

        bad = False
        
        # Check the right inclination_function
        if not (self.inclination_function == 1 or self.inclination_function == 2):
            say("ERROR: Expected inclination_function to be 1 or 2, instead got %s" % self.inclination_function, color="highlightedred")
            bad = True          
           
        # Check the right PA_function
        if not (self.PA_function == 1 or self.PA_function == 2):
            say("ERROR: Expected PA_function to be 1 or 2, instead got %s" % self.PA_function, color="highlightedred")
            bad = True

        if bad:
            print("\nPlease fix the above errors and retry.")
            raise SystemExit


        return


    def __init__(self, filename=None, accuracy=2, supersampling=2):
        
        # Set the supersampling first, otherwise you get problems with masks
        self.accuracy = accuracy
        self.supersampling = supersampling

        # If supplied with a filename (e.g. gal = galaxy(filename))
        # parse that file
        if not filename is None:
            self.parse_ini(filename)

        # Errors
        self.error_progression = [[],[]]
        self.best_error = None

        # Initial values
        self.maxr = None
        self.mask_fitting = None
        self.mask_VYX = None
        self.mask_ZYX = None
        self.padding = 15
        self.dofit = False

        self.mask_boundaries = None
        self.besterror   = None    # For fitting, what was the best fit so far?
        self.counter     = None    # How many iterations have we done?
        self.savecounter = None    # How long ago have we save the best case?


        # Uncertainty (for Bayesian fitting)
        self.uncertainty = 0.1
        self.uncertainty_free = True

        return
