"""Halo plotting routines"""

import pylab
from numpy import percentile, linspace, sqrt
from scipy.interpolate import interp1d


def get_percentiles(chain):
	"""Get the percentiles for a particular model"""

	p5  = percentile(chain,  50 - 99.73/2, axis=1)
	p95 = percentile(chain, 50 + 99.73/2, axis=1)
	p10 = percentile(chain, 50 - 95.45/2, axis=1)
	p90 = percentile(chain, 50 + 95.45/2, axis=1)
	p75 = percentile(chain, 50 - 68.27/2, axis=1)
	p25 = percentile(chain, 50 + 68.27/2, axis=1)

	return p5,p95,p10,p90,p75,p25

def plot_models(models, settings):
	"""Plot all models"""

	pylab.figure(1)
	pylab.title("Rotation")

	pylab.figure(2)
	pylab.title("Forces")

	r = models['r'] 

	# rotations
	pylab.figure(1)
	dr = (r.max() - r.min())/10.
	textpositions_x = linspace(r.min()+dr, r.max()-dr, 6)
	textpositions_y = []

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_SMBH"])
	pylab.fill_between(r, p5,  p95, color="#DD77AA", alpha=0.4)
	pylab.fill_between(r, p10, p90, color="#AA4477", alpha=0.4)
	pylab.fill_between(r, p25, p75, color="#771144", alpha=0.4)
	textpositions_y += [interp1d(r,p75)(textpositions_x[0])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_stellar"])
	pylab.fill_between(r, p5,  p95, color="#DDDD77", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#AAAA44", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#777711", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[1])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_halo"])
	pylab.fill_between(r, p5,  p95, color="#DD7777", alpha=0.4)
	pylab.fill_between(r, p10, p90, color="#AA4444", alpha=0.4)
	pylab.fill_between(r, p25, p75, color="#771111", alpha=0.4)
	textpositions_y += [interp1d(r,p75)(textpositions_x[2])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_total"])
	pylab.fill_between(r, p5,  p95, color="#99CCBB", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#44AA88", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#117755", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[3])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["v_HI"])
	pylab.fill_between(r, p5,  p95, color="#77AADD", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#4477AA", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#114477", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[4])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(sqrt(models["v_HI"]**2 + models["v_SMBH"]**2 + models["v_stellar"]**2 + models["v_halo"]**2))
	pylab.fill_between(r, p5,  p95, color="#C0C0C0", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#CCCCCC", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#666666", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[5])]
	texts = ['SMBH', 'Stellar',  'Halo', 'Observed','HI', 'Theoretical']

	for xi, yi, text in zip(textpositions_x, textpositions_y, texts):
		pylab.annotate(
	        text, 
	        xy = (xi, yi), xytext = (0,35),
	        textcoords = 'offset points', ha = 'center', va = 'top',
	        bbox = dict(boxstyle = 'round,pad=.1', fc='white', ec = 'white'),
	        arrowprops = dict(arrowstyle = '->', connectionstyle = 'arc3,rad=0'))








	pylab.xlabel("$r$ [pc]")
	pylab.ylabel("$v\_{rot}$ [km/s]")

	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-rotationcurve.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-rotationcurve.png" % settings["name"])



	# Forces
	pylab.figure(2)
	dr = (r.max() - r.min())/10.
	textpositions_x = linspace(r.min()+dr, r.max()-dr, 6)
	textpositions_y = []
	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_SMBH"])
	pylab.fill_between(r, p5,  p95, color="#DD77AA", alpha=0.4)
	pylab.fill_between(r, p10, p90, color="#AA4477", alpha=0.4)
	pylab.fill_between(r, p25, p75, color="#771144", alpha=0.4)
	textpositions_y += [interp1d(r,p75)(textpositions_x[0])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_stellar"])
	pylab.fill_between(r, p5,  p95, color="#DDDD77", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#AAAA44", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#777711", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[1])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_total"])
	pylab.fill_between(r, p5,  p95, color="#99CCBB", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#44AA88", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#117755", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[2])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_halo"])
	pylab.fill_between(r, p5,  p95, color="#DD7777", alpha=0.4)
	pylab.fill_between(r, p10, p90, color="#AA4444", alpha=0.4)
	pylab.fill_between(r, p25, p75, color="#771111", alpha=0.4)
	textpositions_y += [interp1d(r,p75)(textpositions_x[3])]

	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_HI"])
	pylab.fill_between(r, p5,  p95, color="#77AADD", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#4477AA", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#114477", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[4])]


	p5,p95,p10,p90,p75,p25 = get_percentiles(models["F_HI"] + models["F_SMBH"] + models["F_stellar"] + models["F_halo"])
	pylab.fill_between(r, p5,  p95, color="#C0C0C0", alpha=0.5)
	pylab.fill_between(r, p10, p90, color="#CCCCCC", alpha=0.5)
	pylab.fill_between(r, p25, p75, color="#666666", alpha=0.5)
	textpositions_y += [interp1d(r,p75)(textpositions_x[5])]


	texts = ['SMBH', 'Stellar', 'Observed', 'Halo', 'HI', 'Theoretical']

	for xi, yi, text in zip(textpositions_x, textpositions_y, texts):
		pylab.annotate(
	        text, 
	        xy = (xi, yi), xytext = (0,-15),
	        textcoords = 'offset points', ha = 'center', va = 'top',
	        bbox = dict(boxstyle = 'round,pad=.1', fc='white', ec = 'white'),
	        arrowprops = dict(arrowstyle = '->', connectionstyle = 'arc3,rad=0'))




	pylab.xlabel("$r$ [pc]")
	pylab.ylabel("$dF/dz$ [km/s]$^2$ / [parsec]$^2$")

	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-zgradient.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-zgradient.png" % settings["name"])


	# Plot the individual points
	pylab.figure(3)
	pylab.title("Q")
	pylab.hist(models["Q"], bins=16)
	pylab.xlabel("$q$")
	pylab.ylabel("$N$")
	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-histogram_Q.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-histogram_Q.png" % settings["name"])

	pylab.figure(4)
	pylab.title("central density")
	pylab.xlabel("$\\rho_0$")
	pylab.ylabel("$N$")
	pylab.hist(models["centraldensity"], bins=16)
	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-histogram_rho0.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-histogram_rho0.png" % settings["name"])

	pylab.figure(5)
	pylab.xlabel("$z_0$")
	pylab.ylabel("$N$")
	pylab.title("scalelength")
	pylab.hist(models["scalelength"], bins=16)
	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-histogram_z0.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-histogram_z0.png" % settings["name"])


	pylab.figure(6)
	pylab.xlabel("")
	pylab.ylabel("$N$")
	pylab.title("Error distribution")
	pylab.hist(models["funs"], bins=16)
	#pylab.axvline(settings['threshold'], color="red")
	pylab.tight_layout()
	pylab.savefig("tools/hydrostatics/output/%s-histogram_mass.pdf" % settings["name"])
	pylab.savefig("tools/hydrostatics/output/%s-histogram_mass.png" % settings["name"])


	pylab.show()
	return
