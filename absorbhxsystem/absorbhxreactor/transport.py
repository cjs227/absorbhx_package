"""
Functions for calculating the transport properties in the Reactor (_getk0, _getk, _getdi0, _getdi)
"""

import numpy as np 
import math 

from .util import _get_rey, _get_kg


__all__ = [
    '_getk0',
    '_getk',
    '_getdi0',
    '_getdi',
]


def _getk0(self): 
    """
    Get the static thermal conductivities of the discretizations in the reactor.

    Returns
    -------
    k : numpy array
        Thermal conductivities.J/min/cm/C
    """
    # This function implements Equation 28 in Model Equations in the Docs folder. 
    # if the thermal conductivity of the gas/solid mixture solution ('Sol') is specified, set the thermal conductivity equal to that
    if 'Sol' in self.k.keys() and self.k['Sol'] != -1 and self.type == 'Abs':
        k0 = self.k['Sol'] * np.ones((self.nl, self.nr))

    else:
        kg = _get_kg(self.comps, self.x, self. k) #thermal conductivity of the gas

        fract_cat = self.m_cat_total/(self.m_cat_total + self.m_abs_total + self.m_inert_total) #fraction catalyst
        fract_inert = self.m_inert_total/(self.m_cat_total + self.m_abs_total + self.m_inert_total)

        ks = (self.k['Inert']*fract_inert + self.k['Cat']*fract_cat + self.k['Abs']*(1 - fract_cat - fract_inert)) #thermal conductivity of solid

        #find the terms for thermal radiation
        rads = 1.952E-7 * (0.95/(2-0.95)) * ((self.T[:,:-1]+273)**3) * (4184/(60*(100**2))) #final term is to convert from kcal per m**2 per K per hour
        radv = 1.952E-7 * ((self.T[:,:-1]+273)**3) * (1/(1+ (self.eps/(2-2*self.eps))*((1-0.95)/0.95))) * (4184/(60*(100**2)))
        
        #calculate the array of thermal conductivity in the reactor using a literature correlation
        k0 = kg * (self.eps * (1+0.95*radv*self.d/kg) + (0.95*(1-self.eps)/((1/((1/0.08)+(rads*self.d/kg))) + (0.667*kg/ks))))
        
    return k0


def _getk(
        self,
        k0,
        u
    ):
    """
    Get the effective thermal conductivity.
    From the static conductivity of gases and solids and velocity. 

    Parameters
    ----------
    k0 : numpy array
        Static thermal conductivity
    u : numpy array
        Superficial velocity.

    Returns
    -------
    k : numpy array (2XnRXnL)
        Effective thermal conductivity.

    """
    #This function implements Equations 26-27 in Model Equations in the Docs folder. 

    #translate thermal conductivity into additional dimension
    k = k0 * np.ones((2,self.x.shape[1],self.x.shape[2])) 

    # den = (self.x0[0]*28+self.x0[1]*2+self.x0[2]*17)*(self.p/(83.14*(self.T0+273.15))) #density in g/cm**3 uses initial conditions X0 and T0 to calculate density
    # get the Reynolds number of each dsicretization
    rey = _get_rey(u, self.d, self.ro, 3E-5)

    #calculate the effective thermal conductivity in the radial (0) and axial (1) dimensions using literature correlation. 
    k[0,:,:] += (0.0025/(1+46*(self.d/(2*self.r_o))**2)) * rey[1,:,:] * (4184/(60*(100)))
    k[1,:,:] += (0.0025/(1+46*(self.d/(2*self.r_o))**2)) * rey[0,:,:] * (4184/(60*(100)))
    
    return k


def _getdi0(self): 
    """
    Gets diffusion coefficients inside the reactor. 
    Assumes they are gases for the correlation with presure and temperature. 

    Returns
    -------
    numpy array
        Diffusion coefficients in cm**2/min.

    """
    #This function implements Equation 25 in Model Equations in the Docs folder. 
    return (60*(self.diff*self.eps/self.tor) * (1/self.p) * ((self.T[:,:-1]+273.15)/300)**1.5) # remove the last column of temperature for the SS wall


def _getdi(
        self,
        di0,
        u
    ):
    """
    Get the effective diffusion coefficient radially and axially.
    Use the array of superficial velicity in bad radial and axial directions. 

    Parameters
    ----------
    di0 : numpy array (nRXnL)
        Static diffusion coefficient
    u : numpy array (2XnRXnL)
        Radial (dim = 0) and axial (dim = 1) superficial velocity (cm/min).

    Returns
    -------
    di : numpy array (2XnRXnL)
        Effective diffusion coeffcient radially (dim = 0) and axial (dim = 1).

    """
    #This function implements Equations 23-24 in Model Equations in the Docs folder. 

    #translate initial diffusion coefficient into additional dimensions (radial and axial effective diffusion)
    di = di0 * np.ones((2,self.x.shape[1],self.x.shape[2])) 
    #calculate effective diffusion coeffcient in each dimension
    di[0,:,:] += u[1,:,:] * self.d / (11*(1+19.4*(self.d/(2*self.r_o))**2))
    di[1,:,:] += u[0,:,:] * self.d / (11*(1+19.4*(self.d/(2*self.r_o))**2))
    return di
# -------------------------------------------------------------------------------------------------------