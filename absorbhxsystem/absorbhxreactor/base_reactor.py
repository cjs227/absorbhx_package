# -*- coding: utf-8 -*-
"""
Created on Tue Feb 11 11:26:17 2025
defines the class of reactor, and the functions performed on the reactor.
@author: cjs227
"""
import math
import numpy as np 
import pandas as pd
import copy

# import utility functions
from .util import *

# import sizing functions (useful for changing sizing)
from .reactor_sizing import size_parameters, set_sizing, set_size_indexed

# import reaction functions
from .reactions import _getratecat, _getrateabs 

# import transport parameter functions
from .transport_parameters import _getk, _getk0, _getdi0, _getdi

#import transport functions 
from .transport_functions import _getgasmove, _getcond, _getdiff, _getconv 

# import temperature and concentration update functions
from .update_functions import _get_delT, _get_dele, _get_delT_ins, _get_delT_wall, _get_xn

# import the default Reactor parameters
from .config_reactor import default_params 



class Reactor:
    # sizing methods
    _size_parameters = size_parameters 
    _set_sizing = set_sizing 
    _set_size_indexed = set_size_indexed

    # heat capacity, density and molar volume methods
    _get_cpg = _get_cpg 
    _get_ro_vm = _get_ro_vm

    # enthalpy function
    _geth = _geth 
    _gethabs = _gethabs

    # catalytic and absorption rate methods
    _getratecat = _getratecat
    _getrateabs = _getrateabs

    # transport parameter methods 
    _getk = _getk 
    _getk0 = _getk0 
    _getdi0 = _getdi0 
    _getdi = _getdi

    # transport functions
    _getconv = _getconv 
    _getdiff = _getdiff 
    _getcond = _getcond 
    _getgasmove = _getgasmove 

    # temperature and concentration update functions
    _getxp = _getxp
    _get_delT = _get_delT 
    _get_delT_ins = _get_delT_ins 
    _get_delT_wall = _get_delT_wall 
    _get_dele = _get_dele 
    _get_xn = _get_xn 
    
    """
    initialize Reactor class
    """
    def __init__(
        self,
        typ,
        r_i,
        r_o,
        delr,
        l,
        dell,
        p0,
        **kwargs
        ):
        """
        Initialize parameters of the reactor. 

        Parameters
        ----------
        typ : str
            Type of reactor "SV", "HB" or "Abs" , "Gen" or "Empty"
        r_i : numeric
            Inner radius of the reactor (cm)
        r_o : numeric
            Outer radius of the reactor (cm)
        delr : numeric
            Length-step in cm radially for discretization
        l : numeric
            Length of reactor in cm.
        dell : numeric
            Length-step in cm axially for discretization.
        p0 : numeric
            Initial pressure in bar. -1 if not specified.
        **kwargs: Reactor parameters
            See config file for default parameters
        
        Returns
        -------
        None.

        """
        
        from importlib.resources import files
        path = files('absorbhxsystem').joinpath('data/Absorbent_database.csv')

        # get the default parameters
        params = copy.deepcopy(default_params) 

        # update the parameters dictionary
        params.update(kwargs)

        # store the required input parameters in the object
        self.type = typ
        self.p0 = p0 
        self._size_parameters(
            r_i,
            r_o,
            delr,
            l,
            dell,
            params['w'],
            params['w_ins'],
        )

        # process the default parameters with updates
        for p, v in params.items():

            if p == 'comps':
                setattr(self, "comps_I", {
                    c:I for I,c in enumerate(v)
                    }
                )
                setattr(self, p, v)

            elif p == "stoic_cat":
                setattr(self, p + "_array", np.zeros((len(self.comps),1,1)))
                for i, c in enumerate(self.comps): # the comps parameter must be input before this param
                    self.stoic_cat_array[i,:,:] = v[c]
                setattr(self, p, v)

            elif p == "stoic_abs":
                setattr(self, p + "_array", np.zeros((len(self.comps),1,1)))
                for i, c in enumerate(self.comps): # the comps parameter must be input before this param
                    self.stoic_abs_array[i,:,:] = v[c]
                setattr(self, p, v)

            elif p == "T_ext":
                if v == -1: 
                    setattr(self, p, params['T_amb'])
                else:
                    setattr(self, p, v)

            elif p == 'abs_type': 
                if v != 'Empty':
                    df = pd.read_csv(path) #read dataframe from csv file of absorbent data
                    try: #try to find the absorbent in the dataframe
                        index = df.loc[df['Abs'] == v].index[0]
                        setattr(self, 'h_abs', int(df['delH'][index])) #enthalpy of absorption
                        h_abs = df['delH'][index]
                        setattr(self, 's_abs', float(df['delS'][index])) #entropy of absorption
                        setattr(self, 'mm_abs', df['MMAbs'][index] ) #molar mass of absorbent
                        setattr(self, 'num_abs', df['Num'][index]) #number of ammonia involved in the transition 
                    except: #else if absorbent is not in database
                        print(f"ERROR attempting to find {v} in absorbent database")
                        setattr(self, 'h_abs', 0)
                        setattr(self, 's_abs', 0)
                        setattr(self, 'mm_abs', 0) 
                        setattr(self, 'num_abs', 0)
                    setattr(self, p, v)
                else: 
                    setattr(self, 'h_abs', int(params['h_abs'])) 
                    setattr(self, 's_abs', float(params['s_abs'])) 
                    setattr(self, 'mm_abs', params['mm_abs']) 
                    setattr(self, 'num_abs', params['num_abs']) 
                    setattr(self, p, v)
                    if (self.type == 'Abs' or  self.type == 'SV')  and (params['h_abs'] == 0 or params['s_abs'] == 0 or params['mm_abs'] == 0 or params['num_abs'] == 0):
                        print("ERROR WITH THE ABSORBENT THERMODYNAMIC PROPERTIES")
            
            elif p == 'ro':
                setattr(self, 'ro_0', v)

            elif p in ['mm', 'x0','k','cp','T0','h_cat','cat_typ','T_amb','rat','mu','dens','diff','eps','tor','d','accum0','kabs']:
                setattr(self, p, v)

            elif p in ['w','w_ins','h_abs','s_abs','mm_abs','num_abs']:
                continue 

            else:
                print(f"ERROR. unrecognized parameter {p} given with value {v}.")

        # assert that all of the gas components are specified in the cp , k , mm and x0 dictionaries
        if any([c not in params['cp'].keys() for c in params['comps']]):
            print("Missing a component in the heat capacity .... quitting")
            return
        if any([c not in params['mm'].keys() for c in params['comps']]):
            print("Missing a component in the molar mass .... quitting")
            return
        if any([c not in params['k'].keys() for c in params['comps']]):
            print("Missing a component in the thermal conductivity .... quitting")
            return
        if any([c not in params['x0'].keys() for c in params['comps']]):
            print("Missing a component in the initial concentrations .... quitting")
            return

        if 'Inert' not in params['k']: 
            params['k']['Inert'] = default_params['k']['Inert']

        # set the sizing attributes
        self._set_sizing()

        #vapor pressure of ammonia based on ambient temperature. 
        self.pvap = _get_pvap(self.T_amb)

        # if the pressure is not specified, set internal pressure to the vapour pressure 
        if p0 == -1: 
            self.p0 = self.pvap
        else:
            self.p0 = p0
        self.p = self.p0 #set the actual pressure to the initial pressure (actual pressure used later to when changing conditions)
        
        # if the tempeature is not specified, set to the equilibrium temperature of the absorbent
        if params['T0'] == -1: 
            self.T0 = _get_abs_temperature(self.pvap, self.h_abs, self.s_abs)  # starting temperature at equilibrium T
        else:
            self.T0 = params['T0']
        
        # find the heat capacity of all of the components not specified
        cps = params['cp']
        for comp, cp_i in cps.items():
            cps[comp] = _get_cp(comp, self.T0) if cp_i == -1 else cp_i 
        self.cp = cps # store the new heat capacity in the object
        
        # also store heat capacities in array in order of the components
        self.cp_array = np.zeros((len(self.comps), 1, 1))
        for i,c in enumerate(self.comps):
            self.cp_array[i,:,:] = self.cp[c]

        
        # Find the energy content of each component in the gas/fluid at the initial temperature of the reactor
        # Find the new enthalpy of reaction at the initial temperature of the Reactor
        self.e, self.h_cat = _get_energy_content(
            self.comps, 
            self.stoic_cat, 
            self.cp, 
            self.T0, 
            params['h_cat']
            )

        # set the size indexed variables
        self._set_size_indexed()
# -------END of __init__ -------------------


# ----------------------            
    def initial(self):
        """
        Resets the reactor states to the intitial values. 

        Returns
        -------
        None.

        """
        # set concentrations to initial values
        self.x = np.zeros((len(self.comps), self.nl, self.nr))
        for i,c in enumerate(self.comps):
            self.x[i,:,:] = self.x0[c] * np.ones((1, self.nl, self.nr))
        
        # set temperature array to intial value
        self.T = self.T0 * np.ones((self.nl,self.nr+1)) 

        # if insulation is present, initialize that T array
        if self.nins > 0: 
            self.T_ins = (np.ones(
                (self.nl,self.nins))
                * np.array(
                    [self.T0-i * (self.T0-self.T_amb) / self.nins for i in range(self.nins)]
                )
            )
                
        # otherwise temperature of insulation is empty array
        else:  
            self.T_ins = []

        # return the array for absorbent accumulation to the initial value
        if self.accum0 == -1:
            if self.type == "SV" or self.type == "HB" or self.type == "Gen":
                self.accum = np.zeros((self.nl,self.nr)) #start empty for SV or HB
            elif self.type == "Abs":
                self.accum = np.ones((self.nl,self.nr)) #start full for absorber
        else:
            self.accum = self.accum0 * np.ones((self.nl,self.nr)) #otherwise, set absorbent state to that which was specified.

        # return array of conduction to zeros
        self.cond = np.zeros_like(self.cond) 

        # return array of convection to zeros
        self.conv = np.zeros_like(self.conv) 

        # return array of heat_move to zeros 
        self.heat_move = np.zeros_like(self.heat_move) 

        # return array of catalytic rate to zeros 
        self.rate_cat = np.zeros_like(self.rate_cat) 

        # return array of absorption rate to zeros 
        self.rate_abs = np.zeros_like(self.rate_abs) 

        # return array of hw to zeros
        self.hw_outer = np.zeros_like(self.hw_outer)

        # return array of k0 to zeros 
        self.k0 = np.zeros_like(self.k0) 

        # return array of keff to zeros
        self.keff = np.zeros_like(self.keff) 

        # return array of rey to zeros 
        self.rey = np.zeros_like(self.rey)  
# ---------------------------

# ------------------------    
    def update(self,
                delt =          0.0001,
                heat_inner =    [0],
                heat_outer =    [],
                T_inner =       [],
                gas_flow =      "Axial",
                bound_cond =    "Inside/Top", 
                imp_flow =      0, 
                gas_inlet =     {
                    'N2' : 0,
                    'H2' : 0,
                    'NH3' : 1,
                }, 
                T_in =          25, 
                w_inner =       -1 
                ):
        """
        Runs a discretization in time to update the state of the reactor. 

        Parameters
        ----------
        delt : numeric, optional
            Time-step for solving in min. The default is 0.0001.
        heat_inner : numeric list, optional
            Heat flux from inner wall in J/min/cm**2. The default is [0].
        heat_outer : numeric list, optional
            Heat flux from outer wall in J/min/cm**2. The default is [].
        T_inner : numeric list, optional
            Temperature of inner wall in C. The default is [].
        gas_flow : str, optional
            Gas flow in the reactor as either "Axial" or "Radial". The default is "Axial".
        bound_cond : str, optional
            Boundary condition for flow either "Inside/Top" or "Outside/Bottom". The default is "Inside/Top".
        imp_flow : numeric, optional
            Imposed gas flow at the boundary in mole/min. The default is 0.
        gas_inlet : dictionary of inlet compositions
            Composition of gas inlet.
        T_in : numeric, optional
            Temperature of gas inlet in C. The default is 25.
        w_inner: numeric, optional
            Width of inner wall in cm (not part of reactor). The default is -1.

        Returns
        -------

        """ 
        #This function implements Equations 1-5 in Model Equations in Docs
        #all flows (except imposed flow) are positive when coming into the discretization from the top (axially) and inside (radially).

        # ----- STATIC THERMAL AND MASS TRANSPORT ------------
        # get initial thermal conductivity in the reactor. returns array matching X (number of discretizations)
        k0 = self._getk0() 

        # get static diffusion coefficient in the reactor. returns array matching X (number of discretizations)
        di0 = self._getdi0() 
        # -----------------------------------------------------

        # ------ RATE EUQATIONS ------------------------------
        # get reaction rate in the reactor. returns array matching X (number of discretizations)
        rate_cat = self._getratecat() 

        # get absorption rate in the reactor. returns array matching X (number of discretizations)
        rate_abs = self._getrateabs()
        # ----------------------------------------------------

        # ------ UPDATED ENTHALPIES OF REACTION AND ABSORPTION -------
        h = self._geth() #catalytic enthalpy. size is same as x
        h_abs = self._gethabs() #absorption enthalpy. size is same as x
        # ----------------------------------------------------------

        # ------- CONVECTION AND EFFECTIVE MASS AND HEAT TRANSPORT ------
        # get the rate of gas convection radially and axially. 
        # First depth dimension is radial, second is axial. One will be zeros. Final radial row has no physical meaning. Final axial column has no physcial meaning. 
        conv,u = self._getconv(
            gas_flow,
            bound_cond,
            imp_flow,
            rate_cat,
            rate_abs,
        )

        # get the effective diffusion coefficient using convection
        di = self._getdi(
            di0,
            u
        )

        # get the effective thermal conductivity including convection 
        k = self._getk(
            k0,
            u,
        )
        # ----------------------------------------------------------------

        # ---------- DIFFUSIVE HEAT AND MASS TRANSPORT -------------------
        # get rate of gas diffusion radially and axially, and heat conduction radially and axially.
        # gas diffusion includes the transport into the first row and column of discretizations, and out of the last row and column of discretizations - which are all set to zero
        # heat conduction does not include heat transport across the edges (ie it is only heat transport within the reactor). Edge heat transport added later. 
        diff,cond = self._getdiff(
            di,
            k
        )
        # ----------------------------------------------------------------

        # get X' and T' which have addition row and column on each edge of array which is zero except where gas enters reactor
        xp,Tp = self._getxp(
            gas_flow,
            bound_cond,
            imp_flow,
            gas_inlet,
            T_in
        )

        # update the density of molar volume stored in the object
        self.ro, self.vm = self._get_ro_vm()

        # update the gaseous heat capacity stored in the object
        self.cpg = self._get_cpg()
        
        # ----------- TOTAL GAS AND HEAT MOVEMENT --------------------------
        #Get the total movement of gas and the movement of heat by convection in the reactor. 
        gas_move,heat_move = self._getgasmove(
            xp,
            Tp,
            conv,
            diff,
            gas_flow,
        )
        # --------------------------------------------------------
        
        # -------- ADD HEAT CONDUCTION BASED ON BOUNDARY CONDITIONS ---------------------------
        #  also return the conduction in the insulation 
        cond,cond_ins,hw_outer = self._getcond(
            cond,
            heat_inner,
            heat_outer,
            T_inner,
            w_inner,
            k0,
            k,
            u,
            gas_flow
        )
        # ---------------------------------------------------------------------------------
        
        # ---------- UPDATE THE CONCENTRATIONS AND TEMPERATURES ----------------------
        # update the concentrations in the reactor
        xn = self._get_xn(
            delt,
            gas_move, 
            rate_cat,
            rate_abs
        )

        # find the change in energy in each discretization
        dele = self._get_dele(
            delt, 
            cond, 
            heat_move,
            rate_cat,
            rate_abs, 
            h,
            h_abs
        )

        # find the new temperature of the discretizations. 
        self.T[:,:-1] += self._get_delT(
            dele
        )
        
        # find the new temperature of the insulation, based on the conduction in and out and the mass of insultation in each discretization
        self.T_ins += self._get_delT_ins(
            delt,
            cond_ins
        )
        
        # change the last column of the temperature array (wall temperature) based on the heat conduction in and out (and up and down) in the wall. 
        self.T[:,-1] += self._get_delT_wall(
            delt,
            cond
        )
        # ------------------------------------------------------------------------------------------


        # lastly, update the state of the absorbent (accumulation of ammonia)
        if self.m_abs_total >0:
            for i in range(self.x.shape[1]): #loading of ammonia in the absorbent (mole/mole-equivalent) 
                self.accum[i,:] += rate_abs[i,:]*delt/(self.num_abs*np.array(self.m_abs)/self.mm_abs)

        #update attributes
        setattr(self,'x',xn)
        setattr(self,'cond',cond)
        setattr(self,'conv',conv)
        setattr(self,'rate_cat',rate_cat)
        setattr(self,'rate_abs',rate_abs)
        setattr(self,'cond_inner',_get_cond_inner(self.r_i,self.x,self.dell,cond)) # conduction at the inner wall
        setattr(self,'heat_move',heat_move)
        setattr(self,'h',h)
        setattr(self,'ha',h_abs)
        setattr(self,'keff',k)
        setattr(self,'k0',k0)
        setattr(self,'u',u)
        setattr(self,'rey',_get_rey(u, self.d, self.ro, self.mu))
        setattr(self,'deff',di)
        setattr(self,'hw_outer',hw_outer)
    











