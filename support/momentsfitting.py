#!/usr/bin/python

import pyfits
import pylab
from numpy import *

def moment2(data, vaxis, masked=True):

    # Filter the data
    #if masked:
    #    data[isnan(data)] = 0
    #    data[data < 5] = 0


    # Mask for output
    mask = sum(data,axis=0) < 40

    # Create the moment 2
    T = data
    Tv = zeros(T.shape)
    for i, vi in enumerate(vaxis):
        Tv[i, :, :] = vi * T[i, :, :]
        
    Tva = sum(Tv, axis=0)
    Ta = sum(T, axis=0)
    M1 = Tva / Ta

    Tvm = zeros(T.shape)
    for i, vi in enumerate(vaxis):
        Tvm[i, :,:] = (-1*M1 + vi)**2 * T[i,:,:]
    Tvma = sum(Tvm, axis=0)
    M2 = Tvma / Ta
    M2 = sqrt(M2)


    # Mask the output
    if masked:
        M2[mask] = nan

    
    return M2
