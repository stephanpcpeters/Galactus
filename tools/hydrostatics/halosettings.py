"""Main settings file"""

from os.path import exists
import iniparse

def get_settings(filename):
	"""Load all relevant settings from the main file"""

	settings = {}
	filename = "tools/hydrostatics/" + filename
	assert exists(filename), "Main control file does not exist! " + filename


	# Create a config object from the ini
	config = iniparse.ConfigParser()
	config.read(filename)

	# Get the radii
	settings["r1"] = config.getfloat("radii", "r1")
	settings["r2"] = config.getfloat("radii", "r2")
	settings["N"] = config.getint("fitting", "N")

	# Get the name
	settings["name"] = config.get("main", "name")

	# Get the sampler filenames
	settings["sampler_left"] = config.get("sampler", "left")
	settings["sampler_right"] = config.get("sampler", "right")

	# Get the galaxies filenames
	settings["HI_left"] = config.get("HI", "left")
	settings["HI_right"] = config.get("HI", "right")

	# Get the stellar data filenames
	settings["stellar_left"] = config.get("stellar", "left")
	settings["stellar_right"] = config.get("stellar", "right")

	# Check that all files exist
	assert exists(settings['stellar_left']), "Left stellar object does not exists"
	assert exists(settings['stellar_right']), "Right stellar object does not exists"
	assert exists(settings['stellar_left']), "Left stellar object does not exists"
	assert exists(settings['stellar_right']), "Right stellar object does not exists"
	assert exists(settings['HI_left']), "Left HI object does not exists"
	assert exists(settings['HI_right']), "Right HI object does not exists"

	return settings

