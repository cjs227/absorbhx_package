"""
Create 4 Nov 2026 

Author: cjs227

>>>Collection of utility functions for the Reactor Class

"""
import numpy as np 
import math 

__all__ = [
    '_get_pvap',
    '_get_abs_temperature',
    '_get_cp',
    '_get_cpg',
    '_get_energy_content',
    '_get_ro_vm',
    '_get_rey',
    '_get_kg',
    '_get_pra',
    '_get_cond_inner',
    '_geth',
    '_gethabs',
    '_getxp',
    ]

def _get_pvap(T):
    return (10**(4.86886-(1113.928/(T+273.15-10.409))) ) #Equation from NIST. 


def _get_abs_temperature(pvap, h_abs, s_abs):
    """
    get the initial temperature of the Reactor based on the vapour pressure of ammonia
    """
    return ((1 / 8.314)*(-1 * h_abs / (np.log( pvap / 0.00001) - (s_abs / 8.314))) - 273.15)
    

def _get_cp(gas, T0):
    """
    get the heat capacity of the gas/fluid at the initial temperature of the Reactor.
    currently accepts 'N2','H2','NH3'
    """
    if gas == 'N2':
        if T0 < 500 -273.15:
            return 28.98641 +1.853978*((T0+273.15)/1000)-9.647459*((T0+273.15)/1000)**2+16.63537*((T0+273.15)/1000)**3+0.000117/(((T0+273.15)/1000)**2)
        else:
            return 19.50583 +19.88705*((T0+273.15)/1000)-8.598535*((T0+273.15)/1000)**2+1.369784*((T0+273.15)/1000)**3+0.527601/(((T0+273.15)/1000)**2)
    elif gas == 'H2': 
        return 33.066178 - 11.363417*((T0+273.15)/1000)+11.432816*((T0+273.15)/1000)**2-2.772874*((T0+273.15)/1000)**3-0.158558/(((T0+273.15)/1000)**2)
    elif gas == 'NH3':
        return 19.99563 + 49.77119*((T0+273.15)/1000)-15.37599*((T0+273.15)/1000)**2+1.921168*((T0+273.15)/1000)**3+0.189174/(((T0+273.15)/1000)**2)
    else:
        print(f"ERROR. Component {gas} heat capacity is not specified and does not have default .... set to Zero" )
        return 0
        

def _get_cpg(self):
    """
    generates array of heat cagacity of gas in reactor

    Parameters
    ----------
    X : mole fractions, optional
        numpy array or mole fractions. The default is [].

    Returns
    -------
    Heat capacity in J/mol/K.size as x

    """
    cpg = np.zeros((self.x.shape[1],self.x.shape[2]))
    for i,c in enumerate(self.comps):
        cpg += self.x[self.comps_I[c],:,:] * self.cp[c] 
    return cpg 


def _get_energy_content(comps, stoic, cp, T0, h):
    """
    get the energy content of each component in the gas/fluid at the inital Reactor temperature
    (by integrating the heat capacity from ambient to the initial temperature))
    """
    T_running = 25 #running temperature to be increased when executing the integration
    e = {
        c: 0 for c in comps
    }
    while T_running < T0:
        for c in comps:
            if c == 'N2':
                if T_running < 500 -273.15:
                    cp[c] = 28.98641 +1.853978*((T_running+273.15)/1000)-9.647459*((T_running+273.15)/1000)**2+16.63537*((T_running+273.15)/1000)**3+0.000117/(((T_running+273.15)/1000)**2)
                else:
                    cp[c] = 19.50583 +19.88705*((T_running+273.15)/1000)-8.598535*((T_running+273.15)/1000)**2+1.369784*((T_running+273.15)/1000)**3+0.527601/(((T_running+273.15)/1000)**2)
            elif c == 'H2':
                cp[c] = 33.066178 - 11.363417*((T_running+273.15)/1000)+11.432816*((T_running+273.15)/1000)**2-2.772874*((T_running+273.15)/1000)**3-0.158558/(((T_running+273.15)/1000)**2)
            elif c == 'NH3': 
                cp[c] = 19.99563 + 49.77119*((T_running+273.15)/1000)-15.37599*((T_running+273.15)/1000)**2+1.921168*((T_running+273.15)/1000)**3+0.189174/(((T_running+273.15)/1000)**2)
            
            e[c] += cp[c] # energy content per mass/mole increases by cp because T step is 1C

        h += -1 * np.sum([stoic[c] * cp[c] for c in comps])#  calculate the new enthalpy of catalytic reaction based on the heat capacity
    
        T_running += 1

    return np.concatenate(tuple([e[c]*np.ones((1,1,1)) for c in comps]),0), float(h)


def _get_ro_vm(self):
    """
    get the molar volume of the gases at a given temperature and pressure
    """
    if self.ro_0 != -1:
        vm = np.ones_like(self.T[:,:-1]) / (self.ro_0 * (1/ np.mean([self.mm[c] * self.x0[c] for c in self.comps])))
        ro = self.ro_0 * np.ones_like(self.T[:,:-1]) 
    else:
        mm_ave = np.zeros_like(self.T[:,:-1])
        for i,c in enumerate(self.comps):
            mm_ave += self.x[i,:,:] * self.mm[c]
        ro = mm_ave * (self.p / (83.14 * (self.T[:,:-1]+273)))
        vm = (83.14 * (self.T[:,:-1] + 273.15) / self.p)

    return ro, vm
        
def _get_rey(u, d, ro, mu):
    """
    get the Reynolds number. Return in shape of u. 
    """
    return u * d * ro / (mu * 60 * 1000/ (100))

def _get_kg(comps, x, k):
    """
    get the thermal conductivity of the gas/fluid mixture
    """
    kg = np.zeros((x.shape[1],x.shape[2]))
    for i,c in enumerate(comps):
        kg += x[i,:,:] * k[c] 
    return kg 

def _get_pra(comps, x, kg, cp, mm, mu):
    """
    get the Prandtl number
    """
    cp_conv = np.zeros((x.shape[1],x.shape[2]))
    for i,c in enumerate(comps):
        cp_conv += x[i,:,:] * cp[c] * (1/mm[c])
    return cp_conv * (mu * 60 * 1000 * (1/100)) / kg

def _get_cond_inner(ri,x,dell,cond):
    """
    get the conduction on the inner wall
    """
    cond_inner=[]
    if ri > 0: # if there is an inner wall
        for i in range(x.shape[1]):
            cond_inner += [cond[0,i,0]/(2*math.pi*ri*dell)]
    return cond_inner

# ----------Functions for updating thermodynamic properties ------
def _geth(self):
    """
    Gets the new enthalpy of reaction based on the new temperature

    Returns
    -------
    h

    """
    #This function implements Equation 33 in Model Equations in the Docs folder
    h = self.h_cat*np.ones((self.nl,self.nr)) - np.sum([self.cp[c] * self.stoic_cat[c] for c in self.comps]) * (self.T[:,:-1]-self.T0)
    return h

def _gethabs(self):
    #This function implements Equation 33 in Model Equations in the Docs folder
    #assumes that the heat capacity of the ammoniated and deammoniated absorbent are the same
    return self.h_abs*np.ones((self.nl,self.nr)) + (self.cp['NH3'])* (self.T[:,:-1]-self.T0)
# ------------------------------------------------------------------

def _getxp(
        self,
        gas_flow,
        bound_cond,
        imp_flow,
        gas_inlet,
        T_in
    ): 
    """
    Get X' and T', which add rows and columns to the end of the array for nonexistent discretizations. 

    Parameters
    ----------
    gas_flow : str
        Gas flow in the reactor as either "Axial" or "Radial". 
    bound_cond : str
        Boundary condition for flow either "Inside/Top" or "Outside/Bottom". 
    imp_flow : numeric
        Imposed gas flow at the boundary in mole/min. 
    gas_inlet : dictionary
        Composition of geas inlet. keys are components 
    T_in : numeric
        Temperature of gas inlet in C.

    Returns
    -------
    xp : numpy array
        Mole fractions with extra rows/columns.
    Tp : numpy array
        Temperture with extra rows/columns.

    """
    xp = np.zeros((len(self.comps),self.x.shape[1]+2,self.x.shape[2]+2)) # initialize as zeros
    Tp = np.zeros((self.x.shape[1]+2,self.x.shape[2]+2)) # initialize as zeros
    xp[:,1:-1,1:-1] = self.x # insert current mole fraction value of the reactor
    Tp[1:-1,1:-1] = self.T[:,:-1] # insert current temperatures in the reactor
    if gas_flow == "Axial": # if axial convection, set both top and bottom row to GasInlet concentration 
    #(note: the outlet is also set to the inlet gas flow for the case where imposed inlet flow < gas consumption)
        for c in self.comps:
            comp_I = self.comps_I[c] 
            xp[comp_I,0,1:-1] = gas_inlet[c]*np.ones((1,xp.shape[2]-2)) # first row of X' is the inlet mole fraction
            xp[comp_I,-1,1:-1] = gas_inlet[c]*np.ones((1,xp.shape[2]-2)) # last row of X' is the inlet mole fraction
        Tp[0,1:-1] = T_in*np.ones((1,xp.shape[2]-2)) # first row of T' is the inlet temperature 
        Tp[-1,1:-1] =T_in*np.ones((1,xp.shape[2]-2)) # last row of T' is the inlet temperature

    elif gas_flow == "Radial": # if radial convection
        for c in self.comps:
            comp_I = self.comps_I[c]
            xp[comp_I,1:-1,0] = gas_inlet[c]*np.ones((xp.shape[1]-2)) # first column of X' is the inlet mole fraction
            xp[comp_I,1:-1,-1] = gas_inlet[c]*np.ones((xp.shape[1]-2)) # last columen of X' is the inlet mole fraction
        Tp[1:-1,0] = T_in*np.ones((xp.shape[1]-2)) #first column of T' is the inlet temperature
        Tp[1:-1,-1] = T_in*np.ones((xp.shape[1]-2)) # last column of T' is the inlet temperature
    
    return xp,Tp