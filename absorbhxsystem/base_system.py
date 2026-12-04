# -*- coding: utf-8 -*-
"""
Created on Tue Feb 11 11:26:17 2025
defines the absorb-hx system class, its methods, as well as a series of subclasses. 
@author: cjs227
"""
import numpy as np
import tqdm
import copy 
import re 
from .absorbhxreactor.base_reactor import Reactor
from .config_system import time_variables, recordable_vars 


class System:
    time_variables = time_variables 

    def  __init__(
            self,
            name,
            description =   "",
            delt =          0.0001, # timestep in min
            typ1 =          "Empty", # type of Reactor 1 ('HB','Abs','SV','Gen')
            typ2 =          "Empty", # type of Reactor 2 ('HB','Abs','SV','Gen')
            r_i1 =          0, # inner radius Reactor 1 in cm
            r_o1 =          0, # outer radius of Reactor 1 in cm
            delr1 =         0.1, # step for Reactor 1
            r_i2 =          0,  # inner radius of Reactor 2 (normally determined based on inner radius of Reactor 2)
            r_o2 =          0, # outer radius of Reactor 2 in cm
            delr2 =         0.1,  # step for Reactor 2
            l =             0, # length in cm
            dell =          0.1, # step in length in cm
            p01 =           1, # pressure of Reactor 1 in bar
            p02 =           1, # pressure of Reactor 2 in bar
            T_amb =         25,  # ambient temperature in Celsius
            **kwargs
        ):
        """
        Initialize 2 reactor system. (Single reactor by typ2 = "Empty")
        Dictionaries of parameters for simulating the system over time not included as inputs, but are initialized empty. 
        """
        # process the parameters in kwargs into a separate dictionary for Reactor 1 and 2
        params1 = {}
        params2 = {}
        for p , v in kwargs.items():
            if p[-1] == '1':
                params1[p[:-1]] = v 
            elif p[-1] == '2':
                params2[p[:-1]] = v
            else:
                # only add an overall parameter if the reactor specific parameter doesn't already exist 
                if p not in params1:
                    params1[p] = v 
                if p not in params2:
                    params2[p] = v
        params1['T_amb'] = T_amb 
        params2['T_amb'] = T_amb 

        
        self.name = name
        self.description = description
        self.delt = delt
        self.t = 0
         
        #create two reactors based on the provided parameters

        # Case 1: for a system where the outer Reactor exists and the initial temperature is determined by default to equilibrium temperature of the absorbent, create dummy Reactor to find equilibrium temperature, then use in attributes
        # Reactor 2 inner radius based on Reactor 1 outer radius. 
        if typ2 != "Empty" and params1['T0'] == -1: 
            Reactor2_dummy =Reactor(
                typ2,
                r_i2,
                r_o2,
                delr2,
                l,
                dell,
                p02,
                **params2,
            )
            params1['T0'] = Reactor2_dummy.T0

            setattr(
                self,
                'Reactor1',
                Reactor(
                    typ1,
                    r_i1,
                    r_o1,
                    delr1,
                    l,
                    dell,
                    p01,
                    **params1,
                )
            )
            setattr(
                self,
                'Reactor2',
                Reactor(
                    typ2,
                    getattr(self.Reactor1,'r')[-1],
                    r_o2,
                    delr2,
                    l,
                    dell,
                    p02,
                    **params2,
                )
            )
        
        # Case 2: else for a system where the outer Reactor exists and the initial temperature is specified, set 2 Reactor attributes 
        elif typ2 != "Empty":
            setattr(
                self,
                'Reactor1',
                Reactor(
                    typ1,
                    r_i1,
                    r_o1,
                    delr1,
                    l,
                    dell,
                    p01,
                    **params1,
                )
            )

            setattr(
                self,
                'Reactor2',
                Reactor(
                    typ2,
                    getattr(self.Reactor1,'r')[-1], # inner radius from outer radius of inner reactor
                    r_o2,
                    delr2,
                    l,
                    dell,
                    p02,
                    **params2,
                )
            )
        
        # Case 3: else if attempting default initial temperature and is not absorber, print error
        elif params1['T0'] == -1 and typ1 != 'Abs':
            print("Error. Temperature needs to be specified for non-absorbent system")

        # Case 4: else if all parameters specified, create two Reactors attributes.
        else:
            setattr(
                self,
                'Reactor1',
                Reactor(
                    typ1,
                    r_i1,
                    r_o1,
                    delr1,
                    l,
                    dell,
                    p01,
                    **params1,
                )
            )
            setattr(
                self,
                'Reactor2',
                Reactor(
                    typ2,
                    r_i2,
                    r_o2,
                    delr2,
                    l,
                    dell,
                    p02,
                    **params2,
                )
            )
        
        # create empty simulation parameters related to the operation of the system. (TO BE UPDATED IN EACH CHILD)
        # by default, they are dictionary sequences relating times to the parameter
        # simulation parameters are updated when creating specific systems
        System.setsimulationparameters(self) 
    # ------End of __init__
        
    def updatesystem(self):
        """
        Update the state of the System by one time step.

        Returns
        -------
        None.

        """
        # get the keys for for Reactor 1 and 2 for each of the dictionaries describing the System parameters over time
        tHI1,tHO1,tTI1,tIF1,tGI1,tTIn1 = self.gett_keys(1) 
        tHI2,tHO2,tTI2,tIF2,tGI2,tTIn2 = self.gett_keys(2) 

        # check that the gas_inlet of each for each reactor contains all of the components
        if self.Reactor1.type != "Empty":
            assert(all([k in self.Reactor1.comps for k in self.gas_inlet1[tGI1].keys()]))
            assert(all([k in self.gas_inlet1[tGI1].keys() for k in self.Reactor1.comps]))
        
        if self.Reactor2.type != "Empty":
            assert(all([k in self.Reactor2.comps for k in self.gas_inlet2[tGI2].keys()]))
            assert(all([k in self.gas_inlet2[tGI2].keys() for k in self.Reactor2.comps]))

        # if it is only a single reactor, only update Reactor 1
        if self.Reactor2.type == "Empty": 
            self.Reactor1.update(
                self.delt,
                self.heat_inner1[tHI1],
                self.heat_outer1[tHO1],
                self.T_inner1[tTI1],
                self.gas_flow1, # does not change over time
                self.bound_cond1, # does not change over time
                self.imp_flow1[tIF1],
                self.gas_inlet1[tGI1],
                self.T_in1[tTIn1]
            )
        
        #if two Reactor system, TInner of Reactor 2 is given by Reactor 1 and the HeatOuter of Reactor 1 given by HeatInner of Reactor 2
        else: 
            #get the keys of Reactor 2
            # tHI2,tHO2,tTI2,tIF2,tGI2,tTIn2 = System.gett_keys(self,2) 

            self.Reactor2.update(
                self.delt,
                [],
                self.heat_outer2[tHO2],
                self.Reactor1.T[:,-1],
                self.gas_flow2,
                self.bound_cond2,
                self.imp_flow2[tIF2],
                self.gas_inlet2[tGI2],
                self.T_in2[tTIn2],
                self.Reactor1.w
            )
            self.Reactor1.update(
                self.delt,
                self.heat_inner1[tHI1],
                self.Reactor2.cond_inner,
                self.T_inner1[tTI1],
                self.gas_flow1,
                self.bound_cond1,
                self.imp_flow1[tIF1],
                self.gas_inlet1[tGI1],
                self.T_in1[tTIn1]
            )
        
        # add one timestep
        self.t += self.delt
        return
    # -----End of updatesystem------


    
    def teststability(self,iterate = 1000):
        """
        Tests the stability of the system by iterating I times and checking the system is stable. 

        Parameters
        ----------
        I : integer, optional
            Number of iterations to test stability. The default is 1000.

        Returns
        -------
        None.

        """
        print(f"Checking the System stability with timestep {self.delt} minutes for {iterate} Iterations")
        stable = False
        # while the stability has not been confirmed (presumed unstable) execute the loop 
        while not stable:
            
            # iteratively update the system
            for i in tqdm.tqdm(range(iterate),desc="Iterating..."):
                System.updatesystem(self)
                stable = System.checkstable(self)
                if not stable: # exit loop if unstable
                    break
            
            # if simulation terminated early and was unstable, try decreasing delt
            if not stable:
                if self.delt > 0.000001:
                    self.delt /= 10
                    print(f"\nStability failed. Try again with timestep of {self.delt} minutes")
                    self.Reactor1.initial()
                    if self.Reactor2.type != "Empty":
                        self.Reactor2.initial()
                    setattr(self,'t',0)
                    print("\nReactor(s) returned to initial states")
                else:
                    print(f"\nTimesteps too small. System too unstable. Quiting stability check at timestep {self.delt} minutes.")
                    break
            # if simulation finished, stability confirmed. Reset Reactors to initial states. 
            else:
                print(f"\nStability confirmed. Timestep set to {self.delt} minutes")
                self.Reactor1.initial()
                if self.Reactor2.type != "Empty":
                    self.Reactor2.initial()
                setattr(self,'t',0)
                print("\nReactor(s) returned to initial states")
        return


            
    def checkstable(self):
        """
        Checks that the system is currently stable by checking that the system variables are within bounds.  

        Returns
        -------
        stable. Boolean.

        """
        #assume to start that it is stable, then check that the important variables are in the correct range.
        stable = True  
        
        # check reactor1 temperature
        if np.any(np.less(self.Reactor1.T,-30)) or np.any(np.greater(self.Reactor1.T,800)) or np.any(np.isnan(self.Reactor1.T)):
            print("\nError. Temperature bounds exceeded in Reactor 1")
            stable = False
        # check reactor1 insulation temperature
        elif np.any(np.less(self.Reactor1.T_ins,-30)) or np.any(np.greater(self.Reactor1.T_ins,650)) or np.any(np.isnan(self.Reactor1.T_ins)):
            print("\nError. Insulation temperature bounds exceeded in Reactor 1")
            stable = False
        # check reactor1 concentrations
        elif np.any(np.less(self.Reactor1.x,0)) or np.any(np.greater(self.Reactor1.x,1.0001)) or np.any(np.isnan(self.Reactor1.x)):
            print("\nError. Exceeded concentration bounds in Reactor 1")
            stable = False
        # check reactor2 temperatures
        elif self.Reactor2.type != "Empty" and (np.any(np.less(self.Reactor2.T,25)) or np.any(np.greater(self.Reactor2.T,800)) or np.any(np.isnan(self.Reactor2.T))):
            print("\nError. Temperature bounds exceeded in Reactor 2")
            stable = False
        # check reactor2 insulation temperatures
        elif self.Reactor2.type != "Empty" and (np.any(np.less(self.Reactor2.T_ins,25)) or np.any(np.greater(self.Reactor2.T_ins,650)) or np.any(np.isnan(self.Reactor2.T_ins))):
            print("\nError. Temperature bounds exceeded in Reactor 2")
            stable = False
        # check reactor2 concentrations
        elif self.Reactor2.type != "Empty" and (np.any(np.less(self.Reactor1.x,0)) or np.any(np.greater(self.Reactor1.x,1.0001)) or np.any(np.isnan(self.Reactor2.x))):
            print("\nError. Exceeded concentration bounds in Reactor 2")
            stable = False
        return stable


        
    def resetsystem(self):
        """
        Resets t,Reactor1, Reactor2, and recording within the System.

        Returns
        -------
        None.

        """
        setattr(self,'t',0)
        self.Reactor1.initial()
        self.Reactor2.initial()
        setattr(self,'recording',{})



    def change_size(
        self,
        r_i1,
        r_o1,
        delr1,
        r_i2, 
        r_o2,
        delr2, 
        l,
        dell, 
        w1,
        w2,
        w_ins1,
        w_ins2,      
        ):
        """
        Changes the size of the reactors in the system while keeping all of the other parameters the same.
        Requires a full specification of all sizing variables for each Reactor (even if unchanged). 
        """
        if self.Reactor2.type != 'Empty':
            self.Reactor2._size_parameters(
                r_i2,
                r_o2,
                delr2,
                l,
                dell,
                w2,
                w_ins2,
            )
            self.Reactor2._set_sizing() 
            self.Reactor2._set_size_indexed() 
        self.Reactor1._size_parameters(
            r_i1,
            r_o1,
            delr1,
            l,
            dell,
            w1,
            w_ins1,
        )
        self.Reactor1._set_sizing()
        self.Reactor1._set_size_indexed()

        return



        
    def resettime(
        self,
        **kwargs
        ):
        """
        Return to the intial time and reset the recording. 
        Return kwargs variables to the provided values.
        """
        self.t = 0 # set time back to zero

        #remove the current recording of system variables
        if hasattr(self,'recording'):
            del self.recording 
        
        #iterate through the kwargs and assign to the object
        for key,val in kwargs.items(): 
            setattr(self,key,val)
    
    def save_state(
        self
        ):
        """
        Return dictionary of the time-variable state of the reactor 
        """
        state = {}
        state['t'] = getattr(self,'t')
        state['recording'] = getattr(self,'recording') if hasattr(self, 'recording') else {}
        for r in [1,2]:
            state[r] = {} 
            for v in self.time_variables:
                state[r][v] = getattr(getattr(self, f"Reactor{r}"), v).copy()
        return state
    
    def restore_state(
        self,
        state,
        ):
        """
        Restore a previous state to Reactors 1 and 2
        """
        setattr(self,'t',state['t'])
        setattr(self,'recording',state['recording'])
        for r in [1,2]:
            for v in self.time_variables:
                setattr(getattr(self, f"Reactor{r}"), v, state[r][v])

    def check_vars(self, r1, r2):
        """
        check the variables to record are valid. 
        """
        for i,r in enumerate([r1,r2]):
            for v in r:
                for p in recordable_vars.values():
                    match = re.match(p,v)
                    if match:
                        # if it is a concentration variable, check that the component matches
                        if match.re.groups > 0 and match.group(1) in ["Concentration","Average Concentration"]:
                            if match.group(2) not in getattr(getattr(self,f"Reactor{i+1}"),'comps'):
                                raise ValueError(f"Invalid concentration component {match.group(2)} in variable {v}")
                        # similarly for flow variable
                        if match.re.groups > 0 and match.group(1) in ["Average Flow"]:
                            if match.group(2) not in getattr(getattr(self,f"Reactor{i+1}"),'comps'):
                                raise ValueError(f"Invalid flow component {match.group(2)} in variable {v}")
                        break
                else:
                    raise ValueError(f"Invalid recording variable {v}.")

    
    def runsystem(
            self,
            time = 1,
            delt_record = 0.1,
            record1 = [],
            record2 =[],
            progress =True
        ):
        """
        Runs the system from its current state, updates and state, and records variables. 

        Parameters
        ----------
        time : numeric, optional
            Time for running the system in minutes. The default is 1.
        delt_record : numeric, optional
            Timestep for recording system variables. The default is 0.1.
        record1 : list of str, optional
            Variables to record in R1. The default is none [].
        record2 : list of str, optional
            Variables to record in R2. The default is none [].
        progress : Bolean
            trigger to include progress bar

        Returns
        -------
        None.

        """
        # check that all the variables to record are valid
        self.check_vars(record1, record2)

        i_record = 0
        # find the intended index step for recording variables
        deli_record = int(round(delt_record/self.delt,0))
        # check the record timestep is greater than true timestep
        if deli_record <= 0:
            print("Error. Record timestep smaller than system timestep")
            return
        
        # if requested a progress bar
        if progress == True:
            for I in tqdm.tqdm(range(int(round(time/self.delt,0))),desc="Iterating..."):
                
                # record the desired variables in the object
                if i_record == 0 or i_record%deli_record == 0 or i_record == int(round(time/self.delt,0))-1:
                    System.recordsystem(
                        self,
                        record1,
                        record2
                    ) 

                # update the System
                System.updatesystem(self) 
                
                #Check that the system is not unstable
                stable = System.checkstable(self) 
                
                # Exit if the system is unstable
                if not stable:
                    print("Error. System became unstable. Quiting system execution")
                    return 'Unstable'
                
                i_record += 1
            
            return 'Stable'
        else:
            for I in range(int(round(time/self.delt,0))):
                if i_record == 0 or i_record%deli_record == 0 or i_record == int(round(time/self.delt,0))-1:
                    System.recordsystem(
                        self,
                        record1,
                        record2
                    ) #record the desired variables in the object
                System.updatesystem(self) #update System
                stable = System.checkstable(self) #check that the system is not unstable
                if not stable:
                    print("Error. System became unstable. Quiting system execution")
                    return 'Unstable'
                i_record += 1
            return 'Stable'
        # ----------------------  END - runsystem

    def runsystem_safe(
        self,
        initial_time = 0.1,
        min_delt = None,
        **kwargs
    ):
        """
        Runs system, but automatically restarts with temporary lower delta t if it becomes unstable
        """
        original_delt = copy.copy(self.delt)
        original_time = kwargs.get('time',1)

        if min_delt is None:
            min_delt = original_delt / 1000 

        remaining_time = original_time 
        current_delt = original_delt 

        try: 
            while remaining_time > 0:

                # Save the last stable state
                saved_state = self.save_state()

                # First attempt: run all remaining time with original timestep
                self.delt = original_delt

                print(
                    f"Attempting remaining {remaining_time:.4f} minutes "
                    f"with original timestep {original_delt}"
                )   

                stable = self.runsystem(
                    **{**kwargs, 'time': remaining_time}
                )             

                if stable == 'Stable':
                    print("Simulation completed successfully.")
                    return 'Stable'

                # Determine the next increment
                increment = min(initial_time, remaining_time)

                # Original timestep failed: restore last stable state
                self.restore_state(saved_state)

                # Reduce timestep
                current_delt = original_delt

                while True:

                    current_delt /= 10

                    if current_delt < min_delt:
                        print(
                            f"Simulation failed. Minimum timestep "
                            f"of {min_delt} reached."
                        )
                        return 'Unstable'

                    print(
                        f"Retrying {increment:.4f} minutes "
                        f"with timestep {current_delt}"
                    )

                    # Always restore the same starting state
                    self.restore_state(saved_state)
                    self.delt = current_delt

                    stable = self.runsystem(
                        **{**kwargs, 'time': increment}
                    )

                    if stable == 'Stable':
                        break

                    print("Increment unstable. Reducing timestep further.")

                # Increment succeeded: advance simulation
                remaining_time -= increment

                print(
                    f"Increment successful. "
                    f"{remaining_time:.4f} minutes remaining."
                )

                # Return to outer loop, which retries original timestep                   
        
        finally:
            self.delt = original_delt 

        return 'Stable'



    
    def gett_keys(
        self,
        reactor
        ):
        """
        Get the time value for the keys in the dictionaries of system conditions. 

        Parameters
        ----------
        reactor : int (1 or 2)
            Reactor number.

        Returns
        -------
        tHI : int
            Time of HeatInner sequence.
        tHO : int
            Time of HeatOuter sequence.
        tTI : int
            Time of TInner sequence.
        tIF : int
            Time of ImpFlow sequence.
        tGI : int
            Time of GasInlet sequence.
        tTIn : int
            Time of TIn sequence.

        """
        tHI = max(np.array(list(getattr(self,'heat_inner'+str(reactor)).keys()))[(np.array(list(getattr(self,'heat_inner'+str(reactor)).keys()))<=self.t)])
        tHO = max(np.array(list(getattr(self,'heat_outer'+str(reactor)).keys()))[(np.array(list(getattr(self,'heat_outer'+str(reactor)).keys()))<=self.t)])
        tTI = max(np.array(list(getattr(self,'T_inner'+str(reactor)).keys()))[(np.array(list(getattr(self,'T_inner'+str(reactor)).keys()))<=self.t)])
        tIF = max(np.array(list(getattr(self,'imp_flow'+str(reactor)).keys()))[(np.array(list(getattr(self,'imp_flow'+str(reactor)).keys()))<=self.t)])
        tGF = max(np.array(list(getattr(self,'gas_inlet'+str(reactor)).keys()))[(np.array(list(getattr(self,'gas_inlet'+str(reactor)).keys()))<=self.t)])
        tTIn = max(np.array(list(getattr(self,'T_in'+str(reactor)).keys()))[(np.array(list(getattr(self,'T_in'+str(reactor)).keys()))<=self.t)])
        return tHI,tHO,tTI,tIF,tGF,tTIn


    def setsimulationparameters(
        self,
        heat_inner1 =   {0:[]},
        heat_inner2 =   {0:[]},
        heat_outer1 =   {0:[]},
        heat_outer2 =   {0:[]},
        T_inner1 =      {0:[]},
        T_inner2 =      {0:[]},
        imp_flow1 =     {0:[]},
        imp_flow2 =     {0:[]},
        gas_inlet1 =    {0:{
            'N2' : 0,
            'H2' : 0,
            'NH3' : 0,
        }},
        gas_inlet2 =    {0:{
            'N2' : 0,
            'H2' : 0,
            'NH3' : 0,
        }},
        T_in1 =         {0:[]},
        T_in2 =         {0:[]},
        gas_flow1 =     'Axial',
        gas_flow2 =     'Axial',
        bound_cond1 =   'Inside/Top',
        bound_cond2 =   'Inside/Top'
        ):
        """
        Set the parameters for the simulation. Time-dependent parameters for indexed in time (min) by dictionary keys. 
        Parameters
        ----------
        heat_inner1 : list, int, float, or dict
            Heat flux across inner boundary in Reactor1 in J per min per cubic cm.
        heat_inner2 : list, int, float, or dict
            Heat flux across inner boundary in Reactor2 in J per min per cubic cm.
        heat_outer1 : list, int, float, or dict
            Heat flux across outer boundary in Reactor1 in J per min per cubic cm.
        heat_outer2 : list, int, float, or dict
            Heat flux across outer boundary in Reactor2 in J per min per cubic cm.
        T_inner1 : list, int, float, or dict
            Tempeature on inner boundary of Reactor1 in C.
        T_inner2 : list, int, float, or dict
            Tempeature on inner boundary of Reactor2 in C.
        imp_flow1 : list, int, float, or dict
            Imposed flow on Reactor 1 at BoundCond in mol per min.
        imp_flow2 : list, int, float, or dict
            Imposed flow on Reactor 2 at BoundCond in mol per min.
        gas_inlet1 : list or dict
            Composition of gas inlet in Reactor 1 in [N2 H2 NH3].
        gas_inlet2 : list or dict
            Composition of gas inlet in Reactor 2 [N2 H2 NH3].
        T_in1 : float, int or dict
            Temperature of the Reactor 1 inlet gas in C.
        T_in2 : float, int or dict
            Temperature of the Reactor 2 inlet gas in C.
        gas_flow1 : str
            Direction of gas flow. Default "Axial"
        gas_flow2 : str
            Direction of gas flow. Default "Axial"
        bound_cond1 : str
            Boundary condition for gas flow. Default "Inside/Top"
        bound_cond2 : str
            Boundary condition for gas flow. Default "Inside/Top"

        Returns
        -------
        None.

        """
        if type(heat_inner1) == list:
            self.heat_inner1 ={0:heat_inner1}
        elif type(heat_inner1) == float or type(heat_inner1) == int:
            self.heat_inner1 = {0:[heat_inner1]}
        elif type(heat_inner1) == dict: 
            self.heat_inner1 = heat_inner1
        else:
            print("heat_inner1 not compatible data type")

        if type(heat_inner2) == list:
            self.heat_inner2 ={0:heat_inner2}
        elif type(heat_inner2) == float or type(heat_inner2) == int:
            self.heat_inner2 = {0:[heat_inner2]}
        elif type(heat_inner2) == dict: 
            self.heat_inner2 =heat_inner2
        else:
            print("heat_inner2 not compatible data type")

        if type(heat_outer1) == list:
            self.heat_outer1 ={0:heat_outer1}
        elif type(heat_outer1) == float or type(heat_outer1) == int:
            self.heat_outer1 = {0:[heat_outer1]}
        elif type(heat_outer1) == dict: 
            self.heat_outer1 = heat_outer1
        else:
            print("heat_outer1 not compatible data type") 

        if type(heat_outer2) == list:
            self.heat_outer2 ={0:heat_outer2}
        elif type(heat_outer2) == float or type(heat_outer2) == int:
            self.heat_outer2 = {0:[heat_outer2]}
        elif type(heat_outer2) == dict: 
            self.heat_outer2 = heat_outer2
        else:
            print("heat_outer2 not compatible data type") 

        if type(T_inner1) == list:
            self.T_inner1 ={0:T_inner1}
        elif type(T_inner1) == float or type(T_inner1) == int:
            self.T_inner1 = {0:[T_inner1]}
        elif type(T_inner1) == dict: 
            self.T_inner1 = T_inner1
        else: 
            print("T_inner1 not compatible data type") 

        if type(T_inner2) == list:
            self.T_inner2 ={0:T_inner2}
        elif type(T_inner2) == float or type(T_inner2) == int:
            self.T_inner2 = {0:[T_inner2]}
        elif type(T_inner2) == dict: 
            self.T_inner2 = T_inner2
        else: 
            print("T_inner2 not compatible data type")   

        if type(imp_flow1) == float or type(imp_flow1) == int:
            self.imp_flow1 = {0:imp_flow1}
        elif type(imp_flow1) == dict: 
            self.imp_flow1 = imp_flow1
        elif type(imp_flow1) == list:
            self.imp_flow1 = {0:imp_flow1[0]}
        else:
            print('imp_flow1 not compatible data type')  

        if type(imp_flow2) == float or type(imp_flow2) == int:
            self.imp_flow2 = {0:imp_flow2}
        elif type(imp_flow2) == dict: 
            self.imp_flow2 = imp_flow2
        elif type(imp_flow2) == list:
            self.imp_flow2 = {0:imp_flow2[0]}
        else:
            print('imp_flow2 not compatible data type')    

        if type(gas_inlet1) == list:
            print("gas_inlet1 not compatible data type")
        elif all(isinstance(value, float) for value in gas_inlet1.values()) or all(isinstance(value, int) for value in gas_inlet1.values()):
            self.gas_inlet1 = {0:gas_inlet1}
        elif all(isinstance(value, dict) for value in gas_inlet1.values()):
            self.gas_inlet1 = gas_inlet1
        else:
            print("gas_inlet1 not compatible data type")

        if type(gas_inlet2) == list:
            print("gas_inlet2 not compatible data type")
        elif all(isinstance(value, float) for value in gas_inlet2.values()) or all(isinstance(value, int) for value in gas_inlet2.values()):
            self.gas_inlet2 = {0:gas_inlet2}
        elif all(isinstance(value, dict) for value in gas_inlet2.values()):
            self.gas_inlet2 = gas_inlet2
        else:
            print("gas_inlet2 not compatible data type")

        if type(T_in1) == float or type(T_in1) == int:
            if T_in1 == -1:
                self.T_in1 = {0:getattr(self.Reactor1,'T0')}
            else:
                self.T_in1 = {0:T_in1}
        elif type(T_in1) == dict: 
            if T_in1[0] == -1:
                self.T_in1 = {0:getattr(self.Reactor1,'T0')}
            else:
                self.T_in1 = T_in1
        else:
            print("T_in1 not compatible data type")

        if type(T_in2) == float or type(T_in2) == int:
            if T_in2 == -1:
                self.T_in2 = {0:getattr(self.Reactor2,'T0')}
            else:
                self.T_in2 = {0:T_in2}
        elif type(T_in2) == dict:
            if T_in2[0] == -1:
                self.T_in2 = {0:getattr(self.Reactor2,'T0')}
            else:
                self.T_in2 = T_in2
        else:
            print("T_in2 not compatible data type") 

        if gas_flow1 == 'Axial' or gas_flow1 == 'Radial':
            self.gas_flow1 = gas_flow1
        else:
            print("gas_flow1 not compatible")
        if gas_flow2 == 'Axial' or gas_flow2 == 'Radial':
            self.gas_flow2 = gas_flow2
        else:
            print("gas_flow2 not compatible")
            
        if bound_cond1 == "Inside/Top" or bound_cond1 == "Outside/Bottom":
            self.bound_cond1 = bound_cond1
        else:
            print("bound_cond1 not compatible data type")
        if bound_cond2 == "Inside/Top" or bound_cond2 == "Outside/Bottom":
            self.bound_cond2 = bound_cond2
        else:
            print("bound_cond2 not compatible data type")

    # ----------------------------
    def save(
        self,
        name
        ):
        """
        Saves the system as a pkl file. 

        Returns
        -------
        None.

        """
        import pickle
        with open(name+'.pkl','wb') as file:
            pickle.dump(self,file)
    # ---------------------------
    
    #--------------------------
    def load(name):
        """
        Load a absorbhxsystem object of a given name in a pickle file. 

        Returns
        -------
        absorbhxsystem object

        """
        import pickle
        with open(name+'.pkl','rb') as file:
            return pickle.load(file)
    # --------------------------

    # -----------------------------------
    def saverecording(
        self,
        name ='_'
        ):
        """
        Saves the current recording into a pandas dataframe named 'name'

        Parameters
        ----------
        name : str, optional
            Name of saved recording. The default is '_'.

        Returns
        -------
        None.

        """
        import pandas as pd
        setattr(
            self,
            name,
            pd.DataFrame(self.recording)
        )
    # -----------------------------------


    # -----------------------------------
    def printrecording(
        self,
        name,
        filename
        ):
        """
        Print the saved recording to Excel.

        Parameters
        ----------
        name : str
            Attribute saved recording name.
        filename : str
            Name of CSV file.

        Returns
        -------
        None.

        """
        import pandas as pd
        att = dir(self) # attributes of the System
        r1_attr = dir(self.Reactor1) # attributes of Reactor1
        r2_attr = dir(self.Reactor2) # attributes of Reactor2
        param = {} # initialize parameter dictionary

        # --------- Organize all of the Reactor and System attributes -------------

        # iterate through the Reactor 1 attributes
        for r1_A in r1_attr: 
            if r1_A[0:2] != '__': # ignore methods
                
                # if attribute is anything but dictionary, save as list in parameter dictionary
                if type(getattr(self.Reactor1,r1_A)) == list or type(getattr(self.Reactor1,r1_A)) == float or type(getattr(self.Reactor1,r1_A)) == int or type(getattr(self.Reactor1,r1_A)) == str:
                    param['Reactor1_'+r1_A] = [getattr(self.Reactor1,r1_A)] 
                
                # if attribute is dictionary
                elif type(getattr(self.Reactor1,r1_A)) == dict: 
                    # iterate through the keys of the dictionary
                    for k,v in getattr(self.Reactor1,r1_A).items(): 
                        param['Reactor1_'+r1_A+'_'+str(k)] = [v] # add to the parameter dictionary
        
        # iterate through the Reactor 2 attributes
        for r2_A in r2_attr: 
            if r2_A[0:2] != '__': #irgnore methods
                
                # if attribute is anything but dictionary, save as list in parameter dictionary
                if type(getattr(self.Reactor2,r2_A)) == list or type(getattr(self.Reactor2,r2_A)) == float or type(getattr(self.Reactor2,r2_A)) == int or type(getattr(self.Reactor2,r2_A)) == str:
                    param['Reactor2_'+r2_A] = [getattr(self.Reactor2,r2_A)] 

                # if attribute is dictionary
                elif type(getattr(self.Reactor2,r2_A)) == dict: 
                    # iterate through the keys of the dictionary
                    for k,v in getattr(self.Reactor2,r2_A).items(): 
                        param['Reactor2_'+r2_A+'_'+str(k)] = [v] #add to the parameter dictionary
        
        # iterate through the System attributes
        for a in att: 
            if a[0:2] != '__': #ignore methods
                # for attributes that aren't dictionaries, add to the parameter dictionary
                if type(getattr(self,a)) == list or type(getattr(self,a)) == float or type(getattr(self,a)) == int or type(getattr(self,a)) == str:
                    param[a] = [getattr(self,a)] 

        param_time = {} #initialize dicitonary for parameters which change over time
        max_len = 0 #used to keep track of the longest dictionary. All other dictionaries must be converted to the same length
        
        # iterate through System attributes again
        for a in att: 
            if a[0:2] !='__': #ignore methods
                # for all dictionaries except recording dictionary
                if type(getattr(self,a)) == dict and a[0:3] != 'rec': 
                    #initialize list in dictionary for the time values
                    param_time[a.split('_')[-1]+'_time'] = [] 
                    #initialize list in dictionary for the value values
                    param_time[a.split('_')[-1]+'_value'] = [] 
                    
                    #iterate through the keys (times) in the dictionary
                    for k,v in getattr(self,a).items(): 
                        param_time[a.split('_')[-1]+'_time'] += [k] #add time 
                        param_time[a.split('_')[-1]+'_value'] += [v] #add value
                    max_len = max(max_len,len(param_time[a.split('_')[-1]+'_value'])) #record the maximum length
        
        # for each list in the time dependent dictionary, increase the length of the list untill it it the same length as the longest list
        for k,v in param_time.items():
            while len(param_time[k]) < max_len: 
                param_time[k] += [[]]
        
        # create Dataframe of the parameters
        param_df = pd.DataFrame(param) 
        # create Dataframe of the parameters which change over time
        param_time_df = pd.DataFrame(param_time) 
        # ---------------------------------------------------------------------

        # ------------ Organize all of the simulation variables ---------------
                   
        vars_wpoints = [] #initialize list for point variables
        vars_wlists = [] #intialize list for list variables

        # iterate through the saved recording (called by name) in the object
        for n,contents in getattr(self,name).items(): 
            if type(contents[0]) != list:
                vars_wpoints += [n] #add to point variables list
            else:
                vars_wlists += [n] #add to list variables list

        # intialize dictionary of spatially dependent results (lists)
        results_spatial = {} 
        # iterate through the list variables
        for v in vars_wlists:  
            # intialize entry as dictionary
            results_spatial[v] = {} 
            # add time to the dictionary keys and extract time from recording
            results_spatial[v]['time'] = getattr(self,name)['time'].tolist() 
            # get data for the variable and convert to list
            data = getattr(self,name)[v].tolist() 
            
            # for each of the columns
            for c in range(len(data[0])): 
                # initialize list
                results_spatial[v][str(c)] = [] 
                # iterate through each row
                for r in range(len(data)): 
                    # fill list with data
                    results_spatial[v][str(c)] += [data[r][c]] 

        # initialize spatially dependent results dictionary
        results_spatial_df = {} 
        # add each of the spatially dependent results to the dictionary as a Dataframe
        for v in vars_wlists: 
            results_spatial_df[v] = pd.DataFrame(results_spatial[v])
        # --------------------------------------------------------------------


        # write the Dataframes to an excel file
        with pd.ExcelWriter(filename) as writer: 
            param_df.transpose().to_excel(writer,sheet_name='Parameters')
            param_time_df.to_excel(writer,sheet_name ='Time Parameters')
            getattr(self,name).to_excel(writer,sheet_name = 'Results',columns=vars_wpoints)
            # spatially dependent results to separate sheet for each variable
            for k,df in results_spatial_df.items():
                if len(k) >= 31:
                    pieced = k.split(' ')
                    for i,p in enumerate(k.split(' ')):
                        pieced[i] = p[0:7]
                    k = " ".join(pieced)
                df.to_excel(writer,sheet_name=k)
        
    # -------------- END  of printrecording -------------------
         
    
    def recordsystem(
            self,
            record1=[],
            record2=[]
        ):
        """
        Record a timepoint to the Record dictionary.

        Parameters
        ----------
        record1 : list of str, optional
            Variables to be saved from Reactor 1. The default is [].
        record2 : list of str, optional
            Variables to be save from Reactor 2. The default is [].
        See config_system.py for variable options.        

        Returns
        -------
        None.

        """
        # if does not have recording dictionary, create one
        if hasattr(self,'recording'):
            pass
        else:
            self.recording = {}
        
        if 'time' in self.recording:
            pass
        else:
            self.recording['time'] = []

        # add new time
        self.recording['time'] += [self.t] 

        # iterate through the two reactor
        for reactor in ['1','2']:
            # select the list of variables to record 
            if reactor == '1':
                record = record1
            elif reactor == '2':
                record = record2
            
            # iterate through the recorded variables
            for v in record:
                tHI,tHO,tTI,tIF,tGI,tTIn = self.gett_keys(int(reactor))

                # initialize variable recording if does not exist
                if v+'_R'+reactor in self.recording:
                    pass
                else:
                    self.recording[v+'_R'+reactor] = []
                
                # recording CONCENTRATIONS in mole fraction
                if v[0:4] == 'Conc' or v[0:9] == 'Average C': 
                    
                    # find the concentration array index for the desired component
                    comp = v.split(' ')[-3] 
                    comps_I = getattr(getattr(self, 'Reactor' + reactor), "comps_I")
                    comp_I = comps_I[comp]

                    # concentration profile down the reactor
                    if v.split(' ')[-2] == 'Axial':

                        # find the radial discretization number 
                        nr = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nr))
                        if nr >= 1:
                            nr -= 1

                        if v.split(' ')[0] == 'Concentration':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,:,nr].tolist()]
                        elif v.split(' ')[0] == 'Average':
                            self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,:,nr])]
                    
                    # concentration profile radially
                    elif v.split(' ')[-2] == 'Radial':
                        
                        # find the axial discretization number 
                        nl = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nl))
                        if nl >= 1:
                            nl -= 1

                        if v.split(' ')[0] == 'Concentration':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,nl,:].tolist()]
                        elif v.split(' ')[0] == 'Average':
                            r = getattr(getattr(self,'Reactor'+reactor),'r')
                            weight = np.array([r[i+1]**2-r[i]**2 for i in range(getattr(getattr(self,'Reactor'+reactor),'nr'))])
                            self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,nl,:]*(weight/(r[-2]**2-r[0]**2)))]
                    

                # record TEMPERATURES in celsius    
                elif v[0:4] == 'Temp' or v[0:9] == 'Average T': #recording temperatures in celsius
                    
                    if v.split(' ')[-2] == 'Axial':
                        # find the radial discretization of the profile
                        nr = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nr))
                        if nr >= 1:
                            nr -= 1

                        if v.split(' ')[0] == 'Temperature':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'T')[:,nr].tolist()]
                        elif v.split(' ')[0] == 'Average':
                            self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'T')[:,nr])]
                    
                    elif v.split(' ')[-2] == 'Radial':
                        # find the axial discretization of the profile
                        nl = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nl))
                        if nl >= 1:
                            nl -= 1

                        if v.split(' ')[0] == 'Temperature':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'T')[nl,:].tolist()]
                        elif v.split(' ')[0] == 'Average':
                            r = getattr(getattr(self,'Reactor'+reactor),'r')
                            weight = np.array([r[i+1]**2-r[i]**2 for i in range(getattr(getattr(self,'Reactor'+reactor),'nr'))])
                            self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'T')[nl,:-1]*(weight/(r[-2]**2-r[0]**2)))] #weighted by the volume in the discretization
                    
                    #case of Average Temperature
                    else: 
                        r = getattr(getattr(self,'Reactor'+reactor),'r')
                        weight = np.array([r[i+1]**2-r[i]**2 for i in range(getattr(getattr(self,'Reactor'+reactor),'nr'))])
                        self.recording[v+'_R'+reactor] += [np.mean(np.array([np.sum(getattr(getattr(self,'Reactor'+reactor),'T')[nl,:-1]*(weight/(r[-2]**2-r[0]**2))) for nl in range(getattr(self,'Reactor'+reactor).nl)]))] #weighted by the volume in the discretization
                        
                
                # record AVERAGE REACTOR OF ABSORPTION RATE  in mole/min/mass    
                elif v[0:10] == 'Average Re' or v[0:10] == 'Average Ab': 
                    
                    if v.split(' ')[-2] == 'Axial':
                        # find radial discretization of axial profile
                        nr = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nr))
                        if nr >= 1:
                            nr -= 1
                        
                        # reaction rate
                        if v.split(' ')[1] == 'Reaction':
                            if getattr(getattr(self,'Reactor'+reactor),'m_cat_total') == 0:
                                self.recording[v+'_R'+reactor] += ['Error']
                            else:
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'rate_cat')[:,nr])/getattr(getattr(self,'Reactor'+reactor),'m_cat')[nr]]
                        # absorption rate
                        elif v.split(' ')[1] == 'Absorption':
                            if getattr(getattr(self,'Reactor'+reactor),'m_abs_total') == 0:
                                self.recording[v+'_R'+reactor] += ['Error']
                            else:
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'rate_abs')[:,nr])/getattr(getattr(self,'Reactor'+reactor),'m_abs')[nr]]
                    
                    elif v.split(' ')[-2] == 'Radial':
                        # find axial discretization of radial profile
                        nl = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nl))
                        if nl >= 1:
                            nl -= 1
                        
                        # reaction rate
                        if v.split(' ')[1] == 'Reaction':
                            if getattr(getattr(self,'Reactor'+reactor),'m_cat_total') == 0:
                                self.recording[v+'_R'+reactor] += ['Error']
                            else:
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'rate_cat')[nl,:]/np.array(getattr(getattr(self,'Reactor'+reactor),'m_cat')))]
                        # absorption rate
                        elif v.split(' ')[1] == 'Absorption':
                            if getattr(getattr(self,'Reactor'+reactor),'m_abs_total') == 0:
                                self.recording[v+'_R'+reactor] += ['Error']
                            else:
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'rate_abs')[nl,:]/np.array(getattr(getattr(self,'Reactor'+reactor),'m_abs')))]
                
                
                # record CONDUCTION ON INNNER OR OUTER BOUNDARIES in Joule per min
                elif v[0:4] == 'Cond' or v[0:7] == 'Total C': 
                    
                    # inner boundary 
                    if v.split(' ')[-1] == 'Inside':
                        if v[0:5] == 'Total':
                            self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'cond')[0,:-1,0])]
                        elif v[0:4] == 'Cond':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'cond')[0,:-1,0].tolist()]
                    
                    # outer boundary
                    elif v.split(' ')[-1] == "Outside":
                        if v[0:5] == 'Total':
                            self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'cond')[0,:-1,-1])]
                        elif v[0:4] == 'Cond':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'cond')[0,:-1,-1].tolist()]
                
                
                # record TOTAL REACTION OR ABSORPTION  in mole per min
                elif v[0:8] == 'Total Re' or v[0:8] == 'Total Ab': 
                    # total reaction rate
                    if v.split(' ')[-1] == 'Reaction':
                        self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'rate_cat'))]
                    # total absorption rate
                    elif v.split(' ')[-1] == 'Absorption':
                        self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'rate_abs'))]
                

                # record TOTAL HEAT LOAD OF REACTOR  in Joule per min
                elif v[0:7] == 'Total H': 
                    self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'rate_cat')*getattr(getattr(self,'Reactor'+reactor),'h')) + np.sum(getattr(getattr(self,'Reactor'+reactor),'rate_abs')*getattr(getattr(self,'Reactor'+reactor),'ha'))]
                

                # record FRACTION ACCUMULATION OF AMMONIA IN ABSORBENT 
                elif v[0:5] == 'Accum' or v[0:10] == 'Average Ac': 
                    # if absorbent doesn't exist, give error
                    if getattr(getattr(self,'Reactor'+reactor),'m_abs_total') == 0:
                        self.recording[v+'_R'+reactor] += ['Error']
                    # else if absorbent exists
                    else:
                        if v.split(' ')[-2] == 'Axial':
                            # find radial discretization of axial profile
                            nr = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nr))
                            if nr >= 1:
                                nr -= 1
                            
                            if v.split(' ')[0] == 'Accum':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'accum')[:,nr].tolist()]
                            elif v.split(' ')[0] == 'Average':
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'accum')[:,nr])]
                        
                        elif v.split(' ')[-2] == 'Radial':
                            # find axial discretization of radial profile
                            nl = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nl))
                            if nl >= 1:
                                nl -= 1
                            
                            if v.split(' ')[0] == 'Accum':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'accum')[nl,:].tolist()]
                            elif v.split(' ')[0] == 'Average':
                                self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'accum')[nl,:]*(np.array(getattr(getattr(self,'Reactor'+reactor),'m_abs'))/np.sum(np.array(getattr(getattr(self,'Reactor'+reactor),'m_abs')))))]
                
                # record TOTAL ACCUMULATION IN THE ABSORBENT 
                elif v[0:8] == 'Total Ac': #record the total accumulation in the absorbent
                    if getattr(getattr(self,'Reactor'+reactor),'m_abs_total') == 0:
                        self.recording[v+'_R'+reactor] += ['Error']
                    else:
                        self.recording[v+'_R'+reactor] += [np.sum(np.array([np.sum(getattr(getattr(self,'Reactor'+reactor),'accum')[i,:]*(np.array(getattr(getattr(self,'Reactor'+reactor),'m_abs'))/getattr(getattr(self,'Reactor'+reactor),'m_abs_total'))) for i in range(getattr(getattr(self,'Reactor'+reactor),'nl'))]))]
                
                # record TOTAL ENERGY STORAGE IN ABSORBENT (in kWh)
                elif v[0:6] == 'Energy': 
                    if getattr(getattr(self,'Reactor'+reactor),'m_abs_total') == 0:
                        self.recording[v+'_R'+reactor] += ['Error']
                    else:
                        self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'h_abs')* (1/3600)*np.sum(np.array([np.sum((1-getattr(getattr(self,'Reactor'+reactor),'accum')[i,:])*(np.array(getattr(getattr(self,'Reactor'+reactor),'m_abs'))/getattr(getattr(self,'Reactor'+reactor),'mm_abs'))) for i in range(getattr(getattr(self,'Reactor'+reactor),'nl'))]))]


                # record TOTAL HEAT FLOW radial or axial 
                elif v[0:3] == 'Net': 
                    if getattr(self,'gas_flow'+reactor) == 'Axial':
                        self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'heat_move')[1,0,:])-np.sum(getattr(getattr(self,'Reactor'+reactor),'heat_move')[1,-1,:])]
                    elif getattr(self,'gas_flow'+reactor) == 'Radial':
                        self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'heat_move')[0,:,0])-np.sum(getattr(getattr(self,'Reactor'+reactor),'heat_move')[0,:,-1])]
                

                # record INLET OR OUTLET FLOWS  in mole per min 
                elif v[0:9] == 'Average F': 

                    # find the concentration array index for the desired component
                    comp = v.split(' ')[-2] 
                    comps_I = getattr(getattr(self, 'Reactor' + reactor), "comps_I")
                    comp_I = comps_I[comp]

                    # case of recording flow in with imposed flow not equal to 0
                    if v.split(' ')[-1] == 'In' and getattr(self,'imp_flow'+reactor)[tIF] != 0:
                        
                        # case of imposed flow being greater than zero (i.e. flow in is a setpoint)
                        if getattr(self,'imp_flow'+reactor)[tIF] > 0:
                            self.recording[v+'_R'+reactor] += [getattr(self,'imp_flow'+reactor)[tIF] * getattr(self,'gas_inlet'+reactor)[tGI][comp]]
                        
                        # case of imposed flow is less than zero (i.e. not a setpoint)
                        elif getattr(self,'imp_flow'+reactor)[tIF] < 0:
                            
                            # set the discretization index and multiplier to ensure the sign of the flow is positive
                            if getattr(self,'bound_cond'+reactor) == "Inside/Top":
                                ind = -1 
                                mult = -1 
                            elif getattr(self,'bound_cond'+reactor) == "Outside/Bottom":
                                ind = 0
                                mult = 1

                            # if gas flow is axial, take the axial disretization
                            if getattr(self,'gas_flow'+reactor) == "Axial":
                                self.recording[v+'_R'+reactor] += [np.sum((mult * getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,ind,:]))]
                            # if gas flow is radial, take the radial distretization
                            elif getattr(self,'gas_flow'+reactor) == 'Radial':
                                self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,:,ind]))]

                    # case of recording flow OUT with imposed flow not equal to 0
                    elif v.split(' ')[-1] == 'Out' and getattr(self,'imp_flow'+reactor)[tIF] != 0:

                        # case of imposed flow at the top which is greater than zero or at the bottom which is less than zero 
                        # in both cases the desired discretization in the final one
                        if (getattr(self,'bound_cond'+reactor) == "Inside/Top" and getattr(self,'imp_flow'+reactor)[tIF] > 0) or (getattr(self,'bound_cond'+reactor) == "Outside/Bottom" and getattr(self,'imp_flow'+reactor)[tIF] < 0):
                            ind = -1 
                            mult = 1
                        # case of imposed flow at the top which is less than zero or at the bottom which is greater than zero
                        # in both cases the desired discretization in the first one
                        elif (getattr(self,'bound_cond'+reactor) == "Inside/Top" and getattr(self,'imp_flow'+reactor)[tIF] < 0) or (getattr(self,'bound_cond'+reactor) == "Outside/Bottom" and getattr(self,'imp_flow'+reactor)[tIF] > 0):
                            ind = 0
                            mult = -1
                        
                        # for axial flow
                        if getattr(self,'gas_flow'+reactor) == "Axial":
                            self.recording[v+'_R'+reactor] += [np.sum((mult * getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,ind,:]))]
                        
                        # for radial flow
                        elif getattr(self,'gas_flow'+reactor) == 'Radial':
                            self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,:,ind]))]
                            
                    # case where imposed flow is equal to zero 
                    elif getattr(self,'imp_flow'+reactor)[tIF] == 0:
                        # if set at top, desired discretization is the final one
                        if getattr(self,'bound_cond'+reactor) == "Inside/Top":
                            ind = -1 
                            mult = 1
                        # if set at the bottom, desired discretization is the first one
                        elif getattr(self,'bound_cond'+reactor) == "Outside/Bottom":
                            ind = 0
                            mult = -1
                        
                        # for radial flow
                        if getattr(self,'gas_flow'+reactor) == 'Radial':
                            flow = getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind]
                            
                            # case of flow in at first or last discretization
                            if (np.mean(flow) >= 0 and ind == 0) or (np.mean(flow) < 0 and ind == -1):
                                
                                # if looking for flow in
                                if v.split(' ')[-1] == 'In':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,:,ind]))]
                                    
                                # if looking instead for flow out, this is zero
                                elif v.split(' ')[-1] == 'Out':
                                    self.recording[v+'_R'+reactor] += [0]

                            # case of flow out at first of last discretization
                            elif (np.mean(flow) < 0 and ind == 0) or (np.mean(flow) >= 0 and ind == -1):

                                # if looking for flow out
                                if v.split(' ')[-1] == 'Out':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,:,ind]))]
                                
                                # if looking for flow in, zero
                                elif v.split(' ')[-1] == 'In':
                                    self.recording[v+'_R'+reactor] += [0]
                        
                        # for axial flow, the same
                        elif getattr(self,'gas_flow'+reactor) == 'Axial':
                            flow = getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1]

                            if (np.mean(flow) >= 0 and ind == 0) or (np.mean(flow) < 0 and ind == -1):

                                if v.split(' ')[-1] == 'In':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,ind,:]))]
                                    
                                elif v.split(' ')[-1] == 'Out':
                                    self.recording[v+'_R'+reactor] += [0]

                            elif (np.mean(flow) < 0 and ind == 0) or (np.mean(flow) >= 0 and ind == -1):
                                if v.split(' ')[-1] == 'Out':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[comp_I,ind,:]))]
                                    
                                elif v.split(' ')[-1] == 'In':
                                    self.recording[v+'_R'+reactor] += [0]
    # -------- End of recordsystem -------------------------
                
                
            

        
