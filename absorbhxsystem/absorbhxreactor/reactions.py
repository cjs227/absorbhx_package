"""
functions for the catalytic rate and absorption rate equations
"""

import numpy as np 
import math 


__all__ = [
    '_getratecat',
    '_getrateabs',
]

def _getratecat(self): 
    """
    Gets rate of ammonia synthesis in each discretization.

    Returns
    -------
    numpy array.
        Ammonia production per discretization in mole/min.

    """   
    # This function implements Equations 29-30 in Model Equations in the Docs folder. 
    
    # initialize array. same size as radial and axial concentrations. 
    rate_cat = np.zeros((self.x.shape[1],self.x.shape[2])) 

    # get the indexes of the components for ammonia synthesis
    I = self.comps_I

    # only execute if catalyst is present
    if self.m_cat_total > 0:

        # check that the correct components are included for ammonia synthesis. 
        if any([c not in self.comps for c in ['N2','H2','NH3']]):
            print(f"ERROR with ammonia synthesis equation. Missing component a component.")
            return(rate_cat)

        # rate equation if the catalyst is ruthenium based
        if self.cat_typ == "Ru": 
            rate_cat = (
                np.array(self.m_cat)  
                * 2.9 * np.exp(-62139/(8.314*(self.T[:,:-1]+273.15))) 
                * self.p * self.x[I['N2'],:,:] 
                - np.array(self.m_cat) 
                * 3.13E12 * np.exp(-168342/(8.314*(self.T[:,:-1]+273.15))) 
                * (self.p*self.x[I['NH3'],:,:])**2 * (self.p*self.x[I['H2'],:,:])**(-3)
            )
        
        # rate equation if the catalyst is iron based. 
        elif self.cat_typ == "Fe": 
            if self.p > 5: # if under synthesis condition, use the synthesis rate expression
                k = 7790*np.exp(-6600/(8.314*(273.15+self.T[:,:-1]))) #rate constant
                ka = 0.027*np.exp(-27100/(8.314*(273.15+self.T[:,:-1]))); #rate constant
                kb = 2160*np.exp(-48000/(8.314*(273.15+self.T[:,:-1]))); #rate constant 
                keq = 2.03E-12*np.exp(101600/(8.314*(273.15+self.T[:,:-1]))); #equilibrium constant

                # calculate rate equation
                rate_cat = (
                    (60/1E6) * np.array(self.m_cat) 
                    * k * (self.p*self.x[I['N2'],:,:]-(((self.p*self.x[I['NH3'],:,:])**2)/(((self.p*self.x[I['H2'],:,:])**3)*keq))) 
                    * ((1+((self.p*self.x[I['NH3'],:,:])/(((self.p*self.x[I['H2'],:,:])**1.5)*ka))+(((self.p*self.x[I['H2'],:,:])**0.5)/kb))**(-2))  
                )  
            else: # else if under decomposition conditions at low pressure, set rate to zero
                pass

    return rate_cat

def _getrateabs(self): 
    """
    Gets rate of absorption in each discretization.

    Returns
    -------
    rate_abs: numpy array
        Rate of absorption in mol/min.

    """  
    # This function implements Equations 31 in Model Equations in the Docs folder. 

    rate_abs = np.zeros((self.x.shape[1],self.x.shape[2])) # initialize array

    # get the indexes of the components
    I = self.comps_I

    # only calculate absorption rate if absorbent is present
    if self.m_abs_total > 0:

        # check that the correct components are included for ammonia synthesis. 
        if any([c not in self.comps for c in ['NH3']]):
            print(f"ERROR with ammonia absorption equation. Missing component a component.")
            return(rate_abs)

        # find equilibrium pressure
        peq=0.00001*np.exp((-1*self.h_abs/(8.314*(self.T[:,:-1]+273))+(self.s_abs/8.314))); 

        #calculate rate of desorption, conditional on the ammonia pressure being less than equilibrium
        rate_abs_1 = (
            ( (self.p*self.x[I['NH3'],:,:]) < peq)  
            * 60 * np.array(self.m_abs) * (1/self.mm_abs) * self.kabs['kdes'] 
            * np.exp(-1*self.kabs['Eades']/(8.314*(self.T[:,:-1]+273.15)))  
            * np.log(self.p*self.x[I['NH3'],:,:]/peq) 
            * (self.accum[:,:])**(2/3)
        )
        
        #calculate the rate of absorption, conditional on the ammonia pressure being greater than equilibrium
        rate_abs_2 = (
            ( (self.p*self.x[I['NH3'],:,:]) > peq)  
            * 60 * np.array(self.m_abs) * (1/self.mm_abs) * self.kabs['kabs']  
            * np.exp(-1*self.kabs['Eaabs']/(8.314*(self.T[:,:-1]+273.15)))  
            * np.log(self.p*self.x[I['NH3'],:,:]/peq)  
            * (1-self.accum[:,:])**(2/3)
        )
        
        #find the combined rate, conditional on the amount of ammonia accumulated in the absorbent
        rate_abs = (
            rate_abs_1 *(self.accum[:,:] > 0.001)  
            + rate_abs_2 *(self.accum[:,:] < 0.999)
        )

    return rate_abs
# --------------------------------------------------------------------------------