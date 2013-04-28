#!/usr/bin/python

"""Create a mask for a PV diagram"""

from sys import argv
import ds9
import pyfits
import numpy as np
from os.path import exists

def createPV(filename):
    """Create a PV diagram from a file"""

    # Get the data
    data = pyfits.open(filename)[0].data

    # Check for Stokes
    if len(data.shape) == 4:
        data = data[:,:,:,0]

    # Check for NAN (aka masked points)
    data[np.isnan(data)] = 0

    # Summate
    data = np.sum(data, axis=1)

    return data

def send_regionfile_to_ds9(filename, view):
    """Send an existing region file to DS9"""

    # Load the lines from file
    try:
        lines = eval(open(filename).read())
    except:
        print "Unable to load anything from old region file"
        return

    # Send to ds9
    for polygon in lines:

        # Create the string to send to DS9
        text = "polygon"
        for point in polygon:
            text = "%s %s %s" % (text, point[0]-0.5, point[1]-0.5)
        print text
        view.set("regions command { %s }" % text)
    return



def process_regionline(line):
    """Process the lines"""

    # Split the line into various numbers
    line = [np.floor(float(i)+0.5) for i in line.split(",")]

    # Split in pairs
    line = [(line[i], line[i+1]) for i in np.arange(0, len(line), 2)]

    return line

def process_regionslist(text):
    """Process the DS9 style regions list"""

    builder = []

    # Split the data in lines
    text = text.split("\n")
    
    # Check for the keywords
    for line in text:

        # Check if the item is a keyword..
        keyword = "polygon"
        if line[:len(keyword)] == keyword:
            
            result = process_regionline(line[len(keyword) +1 : -1])
            builder.append(result)
    return builder


def findbasename(filename):
    """Find the basename of a file 
    
    ../../galaxies/UGC7321-masked.fits > UGC7321-masked"""

    filename = filename.split("/")[-1].split(".")[0]

    assert filename != "", "Basename was empty"

    return filename

def processPVintoDS9(filename):
    """Create a PV diagram and load that into DS9"""

    # Get the basename
    name = findbasename(filename)
    out_name = "%s.PV" % name

    # Create the PV diagram
    PV = createPV(filename)

    # Send to DS9
    view = ds9.ds9()
    view.set_np2arr(PV)

    # Some DS9 commands
    view.set("zoom to fit")
    view.set("cmap rainbow")
    view.set("regions shape polygon")

    # Load possible old region files
    if exists(out_name):
        send_regionfile_to_ds9(out_name, view)

    # Wait 
    irrelevant = raw_input("Press [ENTER] to continue.. ")

    # Get the raw regions
    raw_regions = view.get("regions list")
    
    # Process the regions
    processed_regions = process_regionslist(raw_regions)

    # Store to file    
    f = open(out_name, "w")
    f.write(repr(processed_regions))
    f.close()

    # User output
    print "For file %s you defined %s polygons" % (filename, len(processed_regions))

    return


if __name__ == "__main__":
#    filename = "UGC7321-masked.fits"

    filename = argv[1]
    processPVintoDS9(filename)


