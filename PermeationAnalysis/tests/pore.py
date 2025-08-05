from abc import ABC, abstractmethod
import numpy as np
import prody
from time import sleep

import warnings # For checkpoints position check (lower > upper)

class Pore(ABC):
    """
    """

    def __init__(self, 
                 dcd=None, 
                 pdb=None, 
                 upper_check=None,
                 lower_check=None,
                 sel='name OH2', 
                 ref='protein and name CA'
                 ):
        
        self.dcd = dcd
        self.pdb = pdb
        self.sel = sel
        self.ref = ref
        self.upper_check = upper_check
        self.lower_check = lower_check
        self.calculations = dict()

    @property
    def dcd(self):
        return self._dcd

    @dcd.setter
    def dcd(self, dcd):
        #TODO: modify so it takes prody trajectory files as input as well
        if isinstance(dcd, list):
            if all([type(element) == str for element in dcd]):
                self._dcd = prody.Trajectory('trajectory')
                for file in dcd:
                    self._dcd.addFile(file)
            else:
                raise TypeError('The elements of the list must all be strings, i.e. paths to the .dcd files.')
            
        elif isinstance(dcd, str):
            self._dcd = prody.DCDFile(dcd)

        elif isinstance(dcd, (prody.DCDFile, prody.Trajectory)):
            self._dcd = dcd

        else:
            raise TypeError('Must be a string pointing to the .dcd file, or a prody DCD or Trajectory.')
        
    @property
    def pdb(self):
        return self._pdb
    
    @pdb.setter
    def pdb(self, pdb):
        if isinstance(pdb, str):
            self._pdb = prody.parsePDB(pdb)
        elif isinstance(pdb, (prody.AtomGroup, prody.Ensemble, prody.Atomic)):
            self._pdb = pdb
        else:
            raise TypeError('The input argument is neither a compatible ProDy pdb, nor a path to one such file')
    
    @property
    def upper_check(self):
        return self._upper_check
    
    @upper_check.setter
    def upper_check(self, upper_check):
        if isinstance(upper_check, (float, int, str)):
            self._upper_check = upper_check
        else:
            raise TypeError('The upper and lower checkpoints have to be either\
                             a Z position or an atomic selection')
        
    @property
    def lower_check(self):
        return self._lower_check
    
    @lower_check.setter
    def lower_check(self, lower_check):
        if isinstance(lower_check, (float, int, str)):
            self._lower_check = lower_check
        else:
            raise TypeError('The upper and lower checkpoints have to be either\
                             a Z position or an atomic selection')

    @property
    def sel(self):
        return self._sel
    
    @sel.setter
    def sel(self, sel):
        if isinstance(sel, str):
            self._sel = sel
        else:
            raise TypeError('The selection must be a string')
        
    @property
    def ref(self):
        return self._ref
    
    @ref.setter
    def ref(self, ref):
        if isinstance(ref, str):
            self._ref = ref
        else:
            raise TypeError('The reference selection has to be a string')

    def input_file(self, path):
        # Read parameters from a file instead of from input at instantiation
        with open(path, 'r') as file:
            for line in file:
                if len(line) > 1 and line[0] != '#':
                    dcd_dummy = list()
                    l = line.strip().split()
                    if l[0].lower().startswith('dcd'):
                        dcd_dummy.append(l[1])
                    elif l[0].lower().startswith('pdb'):
                        self.pdb = l[1]
                    elif l[0].lower().startswith('sel'):
                        self.sel = l[1:]
                    elif l[0].lower().startswith('ref'):
                        self.ref = l[1:]
                    elif l[0].lower().startswith('upper_dn'):
                        self.upper_check_dn = l[1:]
                    elif l[0].lower().startswith('lower_dn'):
                        self.lower_check_dn = l[1:]
                    elif l[0].lower().startswith('upper_p'):
                        self.upper_check_pevents = l[1:]
                    elif l[0].lower().startswith('lower_p'):
                        self.lower_check_pevents = l[1:]
                    elif l[0].lower().startswith('calculations'):
                        self.calculations = l[1:]
            self.dcd = dcd_dummy

    def setup(self):
        self.dcd.link(self.pdb)
        self.dcd.setCoords(self.pdb)
        self.sel = self.pdb.select(self.sel)

        if not len(self.sel.getIndices()) == 0:
            assert len(self.sel.getResindices()) == len(np.unique(self.sel.getResindices())),\
            'Only one atom per residue should be selected! Aborting...'
        
        if len(self.pdb.select(self.ref).getIndices()) <= 1:
            raise ValueError('The number of atoms for reference alignment should be greater than 1!')
        
        # Set reference for alignment after checking that it has more than 1 atom
        self.dcd.setAtoms(self.pdb.select(self.ref))

        if isinstance(self.upper_check, str):
            self.upper_check = lambda: prody.calcCenter(self.pdb.select(self.upper_check))
        else:
            # self.upper_check = lambda: self.upper_check
            pass

        if isinstance(self.lower_check, str):
            self.lower_check = lambda: prody.calcCenter(self.pdb.select(self.lower_check))
        else:
            # self.lower_check = lambda: self.lower_check
            pass

        if isinstance(self.lower_check, (int, float)) and isinstance(self.upper_check, (int, float)):
            if self.lower_check > self.upper_check:
                warnings.warn('The lower checkpoint shouldn\'t be at a higher Z coordinate\
                              than the upper checkpoint. Switching their values')
                dummy = self.lower_check
                self.lower_check = self.upper_check
                self.upper_check = dummy

    @abstractmethod
    def pf(self):
        pass

    @abstractmethod
    def permeation_events(self):
        pass
    
    @abstractmethod
    def count_profile(self):
        pass

    @abstractmethod
    def survival_time(self):
        pass

    @abstractmethod
    def add(self):
        # Add calculations to be performed all at once.
        pass
    
    @abstractmethod
    def run(self, wrap=True, dynamic=False):
        
        # For use when a simulation is still running
        if dynamic:
            for f, frame in enumerate(self.dcd):
                pass

        # For use when the simulation has already finished (or failed...)
        else:
            for f, frame in enumerate(self.dcd):
                pass

    def dump_to_file(self, filename='results.pkl', format='pkl', individual=False):
        pass
    
