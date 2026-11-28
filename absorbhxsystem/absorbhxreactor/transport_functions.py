"""
Function to calculate the movement of mass and heat
"""

import numpy as np 
import math
from .util import _get_rey, _get_pra, _get_kg

__all__ = [
    '_getgasmove',
    '_getcond',
    '_getconv',
    '_getdiff',
]


def _getgasmove(
        self,
        xp,
        Tp,
        conv,
        diff,
        gas_flow
        ):
    """
    Gets the total movement of gas by component and heat for each discretization in the reactor. 

    Returns
    -------
    gas_move, numpy array
    heat_move, numpy array

    """
    #This function implements Equations 6-11 in Model Equations in the Docs folder

    #initialize array for radial (R) and axial (l) gas movement. 3D due to 3 components [N2,H2,NH3]. Units of Mol per minute.
    gas_move = np.zeros((2,len(self.comps),self.nl+1,self.nr+1)) #one more radial component than number of discretizations
    
    #initialize array for radial (R) and axial (L) heat movement due to convection. Same as for gas_move. Joule per min
    heat_move = np.zeros((2,self.nl+1,self.nr+1)) 
    
    # fill in the arrays initialized earlier. (mole per minute and joule per minute). 
    # Depending on the direction of the gas convection, the composition of the gas being transported will be either a given discretization or the previous or later one.
    # This conditional calculation is implemented by summing each option and using conditional statements to select the correct case.
    
    if gas_flow == "Radial":
        gas_move[0,:,:-1,:] = (
            (xp[:,1:-1,:-1]*conv[0,:-1,:]+diff[0,:,:-1,:]) 
            * (conv[0,:-1,:] >=0) 
            + (xp[:,1:-1,1:]*conv[0,:-1,:]+diff[0,:,:-1,:]) 
            * (conv[0,:-1,:] <0)
        )

        heat_move[0,:-1,:] = (
            (conv[0,:-1,:] >=0) 
            * (
                np.sum(self.cp_array*xp[:,1:-1,:-1]*conv[0,:-1,:],0)
                * (Tp[1:-1,:-1]-self.T0)
                + np.sum(self.e*xp[:,1:-1,:-1]*conv[0,:-1,:],0)
            )
            + (conv[0,:-1,:] <0) 
            * (
                np.sum(self.cp_array*xp[:,1:-1,1:]*conv[0,:-1,:],0)
                * (Tp[1:-1,1:]-self.T0)
                + np.sum(self.e*xp[:,1:-1,1:]*conv[0,:-1,:],0)
            )
        )
        gas_move[1,:,:,:-1] = diff[1,:,:,:-1] #gas movement in the axial direction is only diffusion
    
    elif gas_flow == "Axial":
        gas_move[1,:,:,:-1] = (
            (xp[:,:-1,1:-1]*conv[1,:,:-1]+diff[1,:,:,:-1]) 
            * (conv[1,:,:-1] >= 0) 
            + (xp[:,1:,1:-1]*conv[1,:,:-1]+diff[1,:,:,:-1]) 
            * (conv[1,:,:-1] < 0)
        )
        heat_move[1,:,:-1] = (
            (conv[1,:,:-1] >= 0)
            * (
                np.sum(self.cp_array*xp[:,:-1,1:-1]*conv[1,:,:-1],0) 
                * (Tp[:-1,1:-1]-self.T0) 
                + np.sum(self.e*xp[:,:-1,1:-1]*conv[1,:,:-1],0)
            )
            + (conv[1,:,:-1] < 0) 
            * (
                np.sum(self.cp_array*xp[:,1:,1:-1]*conv[1,:,:-1],0) 
                * (Tp[1:,1:-1]-self.T0) 
                + np.sum(self.e*xp[:,1:,1:-1]*conv[1,:,:-1],0)
            )
        )

        gas_move[0,:,:-1,:] = diff[0,:,:-1,:] #gas movement in the radial direction is only diffusion

    return gas_move,heat_move
    

def _getcond(
        self,
        cond,
        heat_inner,
        heat_outer,
        T_inner,
        w_inner,
        k0,
        k,
        u,
        gas_flow
    ): 
    """
    Add the conduction on the radial edges to the array of conduction inside reactor.
    Generate CondIns. 

    Parameters
    ----------
    cond : numpy array
        Radial and axial conduction inside the reactor.
    heat_inner : numeric list
        Heat flux from inner wall in J/min/cm**2. 
    heat_outer : numeric list
        Heat flux from outer wall in J/min/cm**2. 
    T_inner : numeric list
        Temperature of inner wall in C. The default is [].
    k0 : numpy array (2XnRXnL)
        Static thermal conductivity
    u : numpy array (2XnRXnL)
        Superficial velocity
    gas_flow: str
        Axial or Radial

    Returns
    -------
    cond : numpy array
        Array of radial and axial conduction.
    condins : numpy array
        Array of radial conduction (no axial).

    """
    #This function implements Equations 19 - 22 in Model Equations in the Docs folder. 

    #initialize array for heat conduction in insultation, no axial conduction in insulation
    cond_ins = np.zeros((self.nl,self.nins+1)) # only one extra radial component (no outer wall around the insulation)
    if w_inner == -1:
        w = self.w
    else:
        w = w_inner

    # Reynolds number in terms of cm, min, and g. returned in shape of u. 
    rey = _get_rey(u, self.d, self.ro, self.mu)
    
    # Thermal conductivity of the gases based on the concentration
    kg = _get_kg(self.comps, self.x, self.k)

    #Prandlt number
    pra = _get_pra(self.comps, self.x, kg, self.cp, self.mm, self.mu)
    
    # -------- find the heat transfer coefficients to the inner and outer walls depending on the direction of gas flow
    if gas_flow == "Axial":
        #heat transfer coefficient to outer wall
        hw_outer = (
            (kg[:,-1]/self.d)
            * ((1.3+5*self.d/self.r_o) * (k0[:,-1]/kg[:,-1]) 
            + 0.19 * pra[:,-1]**0.333 * rey[1,:,-1]**0.75)
            ) 
        
        if self.r_i > 0: #if there exists an inner wall
            #heat transfer coefficient to inner wall
            hw_inner = (
                (kg[:,0]/self.d)
                * ((1.3+5*self.d/self.r_o)*(k0[:,0]/kg[:,0]) 
                + 0.19*pra[:,0]**0.333*rey[1,:,0]**0.75)
                )

            #total heat transfer coeffcient to inner wall, including the heat transfer across half a radial discretization
            hw_inner_total = 1 / ((1/hw_inner[:]) + (0.5 * self.delr / k[0,:,0])) 
    
    elif gas_flow == "Radial":
        #if gas flow is radial, use the reynold number of radial flow, even though this would be for heat transfer to a wall in the axial direction
        hw_outer = (
            (kg[:,-1]/self.d)
            * ((1.3+5*self.d/self.r_o) * (k0[:,-1]/kg[:,-1]) 
            + 0.19*pra[:,-1]**0.333*rey[0,:,-1]**0.75)
            ) 
        
        if self.r_i > 0: #if there exists an inner wall
            #heat transfer coefficient to inner wall
            hw_inner = (
                (kg[:,0]/self.d)
                * ((1.3+5*self.d/self.r_o)*(k0[:,0]/kg[:,0]) 
                + 0.19*pra[:,0]**0.333*rey[0,:,0]**0.75)
                ) 

            #total heat transfer coeffcient to inner wall, including the heat transfer across half a radial discretization
            hw_inner_total = 1 / ((1 / hw_inner[:]) + (0.5 * self.delr / k[0,:,0])) 

    #total heat transfer coeffcient to outer wall, including the heat transfer across half a radial discretization
    hw_outer_total = 1 / ((1 / hw_outer[:]) + (0.5 * self.delr / k[0,:,-1])) 
    # ------------------------------------------

    # rate of radial conduction to outer wall
    cond[0,:-1,-2] = (
        (1/((self.w*0.5/self.k['SS'])+(1/hw_outer_total[:])))
        * (self.T[:,-2]-self.T[:,-1])
        * 2*math.pi*(self.r_o)*self.dell 
    )
    
    # calculate rate of axial conduction in outer wall
    cond[1,1:-1,-2] = (
        (self.k['SS']/self.dell)
        * (self.T[:-1,-1]-self.T[1:,-1])
        * math.pi*(self.r[-1]**2-self.r[-2]**2) 
    )

    # ------------ add conduction terms based on the boundary conditions 
    ###### Inner heat conduction
    # if the inner heat flux is specified, add the heat conduction to the first column of Cond
    if len(heat_inner) > 0:
        # for each axial component except the last one (no radial counterpart) 
        for i in range(cond.shape[1]-1): 
            # [interpolate the heat conduction from HeatInner according to the number of axial discretization relative to the length of HeatInner]
            cond[0,i,0] = (2*math.pi*self.r_i*self.dell) * heat_inner[math.floor((len(heat_inner)/(cond.shape[1]-1))*(i+0.5))] 
    
    # else if inner temperature is specified, find the corresponding temperature on the internal wall and find the heat flux
    elif len(T_inner) > 0: 
        # initialize list of inner wall temperatures
        Tn = [0 for i in range(cond.shape[1]-1)] 
        # for each axial component except the last one (no radial counterpart)
        for i in range(cond.shape[1]-1): 
            # interpolate the inner wall temperature
            Tn[i] = T_inner[math.floor((len(T_inner)/(cond.shape[1]-1))*(i+0.5))] 
            # find the conduction from the inner wall 
            cond[0,i,0] = (2*math.pi*(self.r_i)*self.dell) * (1/((w*0.5/self.k['SS'])+(1/hw_inner_total[i]))) * (Tn[i] - self.T[i,0])  

    ###### Outer heat conduction
    # if outer heat is specified
    if len(heat_outer) > 0: 
        # for each axial component except the last one
        for i in range(cond.shape[1]-1): 
            # [interpolate the heat conduction from HeatOuter]
            cond[0,i,-1] = (
                2*math.pi*self.r[self.nr+1]*self.dell
                *heat_outer[math.floor((len(heat_outer)/(cond.shape[1]-1))*(i+0.5))]
                ) 
    
    # else if insulation is present, find the heat transport to the insulations. The first column on cond_ins is equal to the last column of cond
    elif self.w_ins > 0: 
        cond_ins[:,0] = (
            (2*math.pi*self.rins[0]*self.dell) 
            * (1/((self.w*0.5/self.k['SS']) + (self.delr*0.5/self.k['Ins']))) 
            * (self.T[:,-1] - self.T_ins[:,0])
            )
        cond[0,:-1,-1] = (
            (2*math.pi*self.rins[0]*self.dell) 
            * (1/((self.w*0.5/self.k['SS'])  +(self.delr*0.5/self.k['Ins']))) 
            * (self.T[:,-1] - self.T_ins[:,0])
            ) 
        
        # find the conduction for all of the interior points of the insultion
        for i in range(cond_ins.shape[1]-2): 
            cond_ins[:,i+1] = (
                (2*math.pi*self.rins[i+1]*self.dell) 
                * (self.k['Ins'] / self.delr)
                *(self.T_ins[:,i] - self.T_ins[:,i+1])
                )
        # conduction out of the insultation to external (default ambient) (ASSUMED NO BOUNDARY LAYER OF TRANSPORT THROUGH AIR. transport resistance is only through the insulation)
        cond_ins[:,-1] = (
            (2*math.pi*self.rins[-1]*self.dell ) 
            * (self.k['Ins'] / self.delr)
            * (self.T_ins[:,-1] - self.T_ext)
            )
    
    # if insulation not present, heat out of the outer wall is directly to external (default ambient). assumes boundary layer is the width of the wall. 
    else: 
        cond_ins[:,0] = (
            (2*math.pi*self.rins[0]*self.dell) 
            * (1/((self.w*0.5/self.k['SS']) + (self.w/(self.k['Ext'])))) 
            * (self.T[:,-1]  -self.T_ext)
            ) 
        cond[0,:-1,-1] = (
            (2*math.pi*self.rins[0]*self.dell) 
            * (1/((self.w*0.5/self.k['SS']) + (self.w/(self.k['Ext'])))) 
            * (self.T[:,-1] - self.T_ext)
            )
    # --------------------------------------------------
    
    return cond,cond_ins,hw_outer # conduction arrays in Joule per minute

def _getconv(
        self,
        gas_flow,
        bound_cond,
        imp_flow,
        rate_cat,
        rate_abs
    ): 
    """
    Gets radial OR axial convection (one array dimension will be zeros), based on the combined imposed flow and synthesis/absorption rate.

    Parameters
    ----------
    gas_flow : str
        Gas flow as either "Axial" or "Radial"
    bound_cond : str
        Boundary condition as either "Inside/Top" or "Outside/Bottom".
    imp_flow : numeric
        Imposed flow into the system at the boundary condition (mol/min).
    rate_cat : numpy array
        Rate of ammonia synthesis (mol/min).
    rate_abs : numpy array
        Rate of ammonia absorption (mol/min).

    Returns
    -------
    conv : numpy array
        Convection (mol/min).
    u : numpy array
        Superficial velocity (cm/min)

    """
    #This function implements Equations 12-13 in Model Equations in the Docs folder

    conv = np.zeros((2, self.x.shape[1] + 1, self.x.shape[2] + 1)) #initialize convection array
    u = np.zeros((2, self.x.shape[1], self.x.shape[2])) #initialize superficial velocity

    # if no catalytic rate or absorption rate, simply set convection to the imposed flow.
    if np.all(rate_cat == 0) and np.all(rate_abs == 0):
        if gas_flow == "Radial" and bound_cond == "Inside/Top":
            conv[0, :-1, :] = imp_flow * np.ones((self.x.shape[1],self.x.shape[2] +1)) * (1/self.nl)

        elif gas_flow == "Radial" and bound_cond == "Outside/Bottom":
            conv[0, :-1, :] = -1 * imp_flow * np.ones((self.x.shape[1],self.x.shape[2] +1)) * (1/self.nl)

        elif gas_flow == "Axial" and bound_cond == "Inside/Top": 
            conv[1, :, :-1] = imp_flow * np.ones((self.x.shape[1] + 1,self.x.shape[2])) * self.axial_area * (1/self.axial_area_total) 

        elif gas_flow == "Axial" and bound_cond == "Outside/Bottom":
            conv[1, :, :-1] = -1 * imp_flow * np.ones((self.x.shape[1] + 1,self.x.shape[2])) * self.axial_area * (1/self.axial_area_total)

    else: 
        # if radial convection with boundary set at inside
        if gas_flow == "Radial" and bound_cond == "Inside/Top": 
            # first column of convection is the imposed flow distributed over all the axial discretizations.
            conv[0,:-1,0] = imp_flow * np.ones((self.x.shape[1])) * (1/self.nl) 
            for j in range(self.x.shape[2]):
                # the next radial convection is the previous radial convection minus the rate of reaction and absorption
                conv[0,:-1,j+1] = conv[0,:-1,j] - rate_cat[:,j] - rate_abs[:,j] 

        # if radial convection with boundary set at outside
        elif gas_flow == "Radial" and bound_cond == "Outside/Bottom":
            # last column of convection is the imposed flow distributed over all the axial discretizations. (NEGATIVE BECAUSE IMPFLOW IS ALWAYS WRT INTO THE REACTOR) 
            conv[0,:-1,-1] = -1 * imp_flow * np.ones((self.x.shape[1])) * (1/self.nl) 
            for j in range(self.x.shape[2]):
                # the previous radial convection is the radial convection plus the rate of reaction and absorption
                conv[0,:-1,-j-2] = (
                    conv[0,:-1,-j-1] 
                    + rate_cat[:,-j-1] 
                    + rate_abs[:,-j-1]
                    ) 

        # if axial convection with boundary set at top
        elif gas_flow == "Axial" and bound_cond == "Inside/Top": 
            # first row of convection is the imposed flow.
            conv[1,0,:-1] = imp_flow * self.axial_area * (1/self.axial_area_total) 
            for i in range(self.x.shape[1]):
                # the next axial convection is the previous minus reaction and absorption.
                conv[1,i+1,:-1] = (
                    conv[1,i,:-1] 
                    - rate_cat[i,:] 
                    - rate_abs[i,:]
                    )  

        
        elif gas_flow == "Axial" and bound_cond == "Outside/Bottom":
            # last row of the convection is the imposed flow.
            conv[1,-1,:-1] = -1 * imp_flow * self.axial_area * (1/self.axial_area_total) 
            for i in range(self.x.shape[1]):
                # the previous axial convection is the axial convection plus reaction and absorption     
                conv[1,-i-2,:-1] = (
                    conv[1,-i-1,:-1] 
                    + rate_cat[-i-1,:] 
                    + rate_abs[-i-1,:]
                    ) 
    
    # radial superficial velocity
    u[0,:,:] = abs((conv[0,:-1,:-1]+conv[0,:-1,1:])/2) * self.vm / ((self.radial_area[:-1] + self.radial_area[1:]) / 2) 
    
    # axial superficial velocity
    u[1,:,:] = abs((conv[1,:-1,:-1]+conv[1,1:,:-1])/2) * self.vm / (self.axial_area)  
    
    return conv, u

def _getdiff(
        self,
        di,
        k
    ): 
    """
    Gets diffusive gas transport and heat conduction radially and axially.

    Parameters
    ----------
    diff : numpy array
        Diffusion coefficients for each discretization.
    k : numpy array
        Thermal conductivities for each discretization.

    Returns
    -------
    diff : numpy array
    cond : numpy array

    """    
    #This function implements Equations 15-18 in Model Equations in the Docs folder. 
    #diffusive transport is the product of:
    #diffusion coefficient
    #gas concentration
    #difference in mole fraction
    #surface area of transport surface
    #divided by the distance between disretization (ie the distance of transport)

    diff = np.zeros((2, len(self.comps), self.x.shape[1] + 1 , self.x.shape[2] + 1)) #initialize diffusion array
    cond = np.zeros((2, self.x.shape[1] + 1, self.x.shape[2] +2 )) #initialize conduction array with extra radial component for transfer outside of wall

    # only calculate diffusion if none of the gas mole fraction are equal to one (diffusion only applies in gas mixture)
    if all([x0_i != 1 for x0_i in self.x0.values()]): 
        #calculate radial diffusion 
        # this will create a vector which has one less radial iteration than number of discretizations
        diff[0,:,:-1,1:-1] = (
            ((di[0,:,1:]+di[0,:,:-1])/2)  
            * (1/self.vm[:,1:]) 
            * (self.x[:,:,:-1]-self.x[:,:,1:])  
            * self.radial_area[1:-1] 
            / self.delr
        )
        #calculate axial diffusion 
        # this will create a vector which has one less axial component than number of discretizations
        diff[1,:,1:-1,:-1] = (
            ((di[1,1:,:]+di[1,:-1,:])/2) 
            * (1/self.vm[1:,:]) 
            * (self.x[:,:-1,:]-self.x[:,1:,:]) 
            * self.axial_area 
            / self.dell
        )

    #similar for heat conduction
    #radial conduction
    cond[0,:-1,1:-2] = (
        ((k[0,:,1:]+k[0,:,:-1])/2) 
        * (self.T[:,:-2]-self.T[:,1:-1]) 
        * self.radial_area[1:-1] 
        / self.delr
    )
    #axial conduction
    cond[1,1:-1,:-2] = (
        ((k[1,1:,:]+k[1,:-1,:])/2) 
        * (self.T[:-1,:-1]-self.T[1:,:-1]) 
        * self.axial_area 
        / self.dell 
    ) 

    return diff,cond #return diffusion, conduction with interior and exterior wall values added later
# -----------------------------------------------------------------------------------------