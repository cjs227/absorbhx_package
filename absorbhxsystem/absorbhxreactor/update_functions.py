"""
Function for the final concentration and temperature updates
"""
import numpy as np
import math

__all__ = [
    '_get_xn',
    '_get_dele',
    '_get_delT',
    '_get_delT_ins',
    '_get_delT_wall',
]


def _get_xn(
        self,
        delt,
        gas_move,
        rate_cat,
        rate_abs
    ):
    """
    find the new concentration in teh Reactor
    Returns 3D array of concentration
    """
    gas_move_total = (
        gas_move[1,:,:-1,:-1] 
        - gas_move[1,:,1:,:-1] 
        + gas_move[0,:,:-1,:-1] 
        - gas_move[0,:,:-1,1:]
        )
    xn = (
        self.x 
        + delt 
        * (gas_move_total + (self.stoic_cat_array * rate_cat) + (self.stoic_abs_array * rate_abs) )
        / (self.eps * (1/self.vm) * self.radial_volume)
        ) 
    return xn



def _get_dele(
        self,
        delt, 
        cond, 
        heat_move,
        rate_cat,
        rate_abs, 
        h,
        h_abs
    ):
    """
    Gets the change in energy content in the Reactor discretizations.
    Returns 2D array of dele
    """
    cond_total = (
        cond[0,:-1,:-2] 
        - cond[0,:-1,1:-1] 
        + cond[1,:-1,:-2]
        - cond[1,1:,:-2]
        )
    heat_move_total = (
        heat_move[1,:-1,:-1]
        - heat_move[1,1:,:-1] 
        + heat_move[0,:-1,:-1]- heat_move[0,:-1,1:]
        )
    dele = delt * (
        cond_total 
        + heat_move_total 
        + rate_cat * h 
        + rate_abs * h_abs
        )
    return dele
    


def _get_delT(
        self,
        dele
    ):
    """
    find the change in temperature in the Reactor
    Returns 2D array of T
    """
    thermal_mass_solid = ((
        np.array([self.m_cat]) * self.cp['Cat'] 
        + np.array([self.m_abs]) * self.cp['Abs'] 
        + np.array([self.m_inert]) * self.cp['Inert']
        )
        *np.ones((self.nl,self.nr))
        )

    thermal_mass_fluid = (
        self.eps 
        * (1/self.vm) 
        * self.cpg 
        * self.radial_volume
        )
    delT = dele / (thermal_mass_solid + thermal_mass_fluid)
    return delT 



def _get_delT_ins(
    self,
    delt,
    cond_ins
    ):
    """
    find the change in insulation temperature
    Returns 2D array of T
    """
    thermal_mass_ins = (
        self.cp['Ins'] 
        * np.array([self.m_ins] ) 
        * np.ones((self.nl,self.nins))
        )
    return (cond_ins[:,:-1] - cond_ins[:,1:]) * delt / thermal_mass_ins



def _get_delT_wall(
    self,
    delt,
    cond
    ):
    """
    find the change in wall temperature
    Return 2D array of T
    """
    thermal_mass_wall = (
        math.pi
        * self.dens['SS']
        * self.cp['SS'] 
        * (self.r[-1]**2-self.r[-2]**2)
        * self.dell
        ) 

    cond_total = (
        cond[0,:-1,-2] 
        - cond[0,:-1,-1]
        + cond[1,:-1,-2] 
        - cond[1,1:,-2]
        )
    return cond_total * delt / thermal_mass_wall
        
# ----------------------------------------------------------------