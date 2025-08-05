import prody
import numpy as np

def z_binner(sel, binArray):
    pos = sel.getCoords()[:,-1]
    ind = sel.getIndices()
    inBin = np.argwhere((pos[:,np.newaxis] >=  binArray[np.newaxis,:-1]) & (pos[:,np.newaxis] < binArray[np.newaxis,1:]))
    return np.vstack((ind, inBin[:,1])).T
