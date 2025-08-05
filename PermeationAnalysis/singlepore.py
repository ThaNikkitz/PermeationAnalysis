from pore import Pore
from analysis.permeation_events import permeation_events_pore
import numpy as np
import prody

from time import sleep

import warnings

class SinglePore(Pore):

    def __init__(self, 
                 dcd=None, 
                 pdb=None, 
                 upper_check=None,
                 lower_check=None, 
                 sel='name OH2', 
                 ref='protein and name CA',
                 ):
        super().__init__(dcd, pdb, upper_check, lower_check, sel, ref)

    def run(self, wrap=True, dynamic=False):

        self.setup()

        self._calculations['pevents'] = np.zeros(len(self.dcd))
        flagsOld = np.zeros((len(self.sel), 2))

        # For use when a simulation is still running
        if dynamic:
            pass
            # for f, frame in enumerate(self.dcd):

        # For use when the simulation has already finished (or failed...)
        else:
            for f, frame in enumerate(self.dcd):
                prody.wrapAtoms(self.pdb, unitcell=frame.getUnitcell()[:3], center=prody.calcCenter(self.ref))
                frame.superpose()
                pos = self.sel.getCoords()[:,-1]
                self._results['pevents'][f] = permeation_events_pore(flagsOld, pos, self.upper_check, self.lower_check)