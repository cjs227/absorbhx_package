"""
script for setting the sizing characteristics of the Reactor instance

> contains functions which return modified Reactor instance when used Reactor method. 
"""

import numpy as np 
import math

__all__ = [
    'size_parameters',
    'set_sizing',
    'set_size_indexed',
]

def size_parameters(
    self,
    r_i,
    r_o,
    delr,
    l,
    dell,
    w,
    w_ins,
):
    """
    inputs all of the parameters into the object 
    Returns None
    """
    self.r_i = r_i
    self.r_o = r_o 
    self.delr = delr 
    self.l = l 
    self.dell = dell 
    self.w = 2.54*0.1654*(r_o/2.54)**0.519 if w == -1 else w 
    self.w_ins = r_o if w_ins == -1 else w_ins 
    return
    

def set_sizing(
    self
):
    """
    sets the attributes of the object which depend on the sizing
    Returns None
    """

    # number of radial discretizations
    self.nr = int(round((self.r_o - self.r_i) / self.delr)) 

    # list of discretization radii, starting with inner radius and ending with the outside radius of the wall
    self.r = [self.r_i + self.delr * (i) for i in range(self.nr)]+[self.r_o] + [self.r_o + self.w] 

    # number of radial discretization in insulataion
    self.nins = int(round(self.w_ins / self.delr)) 

    # list of insulation discretization radii
    self.rins = [self.r_o + self.w + self.delr * (i) for i in range(self.nins)] + [self.r_o + self.w + self.w_ins] 

    # number of length discretizations
    self.nl = int(round(self.l / self.dell)) 

    # array of area on top/bottom of each discretization as a function of radial position
    self.axial_area = math.pi * np.array([[self.r[i+1]**2 - self.r[i]**2 for i in range(self.nr)]])
    self.axial_area_total = math.pi * (self.r[-2]**2 - self.r[0]**2)

    # array of the average radial area as a function of discretization
    self.radial_area = 2 * math.pi * self.dell * np.array([self.r[i] for i in range(self.nr+1)]) 

    # array of volume of discretization moving radially
    self.radial_volume = np.array([[math.pi*(self.r[i+1]**2 - self.r[i]**2) * self.dell for i in range(self.nr)]])

    # determine the overall amount of catalyst and absorbent depending on the type of reactor
    dens = self.dens
    if self.type == "SV": 
        self.m_cat_total = (math.pi * (self.r_o**2 - self.r_i**2) * self.l)/((dens['Abs'] + dens['Cat']/self.rat) / (dens['Cat'] * dens['Abs']))
        self.m_abs_total = (math.pi * (self.r_o**2 - self.r_i**2) * self.l)/((dens['Abs'] * self.rat + dens['Cat']) / (dens['Cat'] * dens['Abs']))
        self.m_inert_total = 0 
    elif self.type == "HB":
        self.m_cat_total = (math.pi * (self.r_o**2 - self.r_i**2) * self.l) * dens['Cat']
        self.m_abs_total = 0
        self.m_inert_total = 0 
    elif self.type == "Abs":
        self.m_cat_total = 0
        self.m_abs_total = (math.pi * (self.r_o**2 - self.r_i**2) * self.l) * dens['Abs']
        self.m_inert_total = 0
    elif self.type == "Gen":
        self.m_cat_total = 0
        self.m_abs_total = 0
        self.m_inert_total = (math.pi * (self.r_o**2 - self.r_i**2) * self.l) * dens['Inert']
    elif self.type == "Empty":
        self.m_cat_total = 0
        self.m_abs_total = 0
        self.m_inert_total = 0 
        return
    else: 
        print('Error with type of reactor')
        return

    # find the mass of stainless steel outer wall
    self.m_ss_total = self.dens['SS'] * (math.pi * self.l * ((self.r_o + self.w)**2 - self.r_o**2)) 

    # create lists for the mass of catalyst, absorbent and moles of gas in each radial discretization in grams or moles
    self.m_cat = [(self.m_cat_total / ((self.r_o**2 - self.r_i**2) * self.l)) * self.dell * (self.r[i+1]**2 - self.r[i]**2) for i in range(self.nr)]
    self.m_abs = [(self.m_abs_total / ((self.r_o**2 - self.r_i**2) * self.l)) * self.dell * (self.r[i+1]**2 - self.r[i]**2) for i in range(self.nr)]
    self.m_inert = [(self.m_inert_total / ((self.r_o**2 - self.r_i**2) * self.l)) * self.dell * (self.r[i+1]**2 - self.r[i]**2) for i in range(self.nr)]
    self.m_ins = [dens['Ins'] * math.pi * (self.rins[i+1]**2 - self.rins[i]**2) * self.dell for i in range(self.nins)]



def set_size_indexed(
    self
):
    """
    set the varaibles which are indexed with size (also dependent on the sizing)
    Returns None
    """

    # create array of concentration where rows, columns, and depth are axial position, radial position and component
    self.x = np.zeros((len(self.comps),self.nl, self.nr))
    for i,c in enumerate(self.comps):
        self.x[i,:,:] = self.x0[c] * np.ones((1, self.nl, self.nr))
        
    # initialize the cpg array in the object
    self.cpg = self._get_cpg()

    # create array of T with same dimensions as concentration, plus one radial component for SS wall
    self.T = self.T0 * np.ones((self.nl,self.nr+1)) 

    # if insulation is present, create an array for the temperature in the insulation
    if self.nins > 0: 
        self.T_ins = np.ones((self.nl,self.nins)) * np.array([self.T0 - i * (self.T0 - self.T_amb) / self.nins for i in range(self.nins)])
    else:  # otherwise temperature of insulation is empty array
        self.T_ins = []

    # create arrays of ro  and vm with same dimensions as concentration
    self.ro, self.vm = self._get_ro_vm()


    # create array of ammonia accumulation in absorbent with same dimensions as concentration
    # if synthesis reactor, start empty. if absorber, start full. 
    if self.accum0 == -1:
        if self.type == "SV" or self.type == "HB" or self.type == "Gen":
            self.accum = np.zeros((self.nl,self.nr)) #start empty for SV or HB or Gen
        elif self.type == "Abs":
            self.accum = np.ones((self.nl,self.nr)) #start full for absorber
    else:
        self.accum = self.accum0 * np.ones((self.nl,self.nr)) #otherwise, set absorbent state to that which was specified.


    # initialize attributes in the object for Reactor properties
    self.cond = np.zeros((2,self.nl+1,self.nr+2)) # conduction of heat
    self.conv = np.zeros((2,self.x.shape[1]+1,self.x.shape[2]+1)) # convection of heat
    self.rate_cat = np.zeros((self.x.shape[1],self.x.shape[2])) # rate of catalyst
    self.rate_abs = np.zeros((self.x.shape[1],self.x.shape[2])) # rate of absorbent
    self.h = np.zeros((self.x.shape[1],self.x.shape[2])) # enthalpy of reaction
    self.ha = np.zeros((self.x.shape[1],self.x.shape[2])) # enthalpy of absorption
    self.heat_move = np.zeros((2,self.nl+1,self.nr+1)) # heat movement
    self.cond_inner = []
    self.hw_outer = np.zeros((self.nl)) 