# -*- coding: utf-8 -*-
"""
Created on Tue Feb 11 11:26:17 2025
defines the class of reactor, and the functions performed on the reactor.
@author: cjs227
"""
import math
import numpy as np

class Reactor:
    """
    reactor class
    """
    def __init__(self,typ,ri,ro,delr,l,dell,p0,h_abs,s_abs,mm_abs,num_abs,abs_type = 'Empty',h_cat=45900,
                 T0=-1,x0=[0,0,1],rat=1,T_amb=25,cat_typ = "Fe",
                 k={'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024},
                 dens={'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025},
                 cp={'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8},
                 diff=0.5,eps=0.4,tor=3,d=0.5,w=-1,w_ins=-1,accum0 = -1,
                 kabs={'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000}):
        """
        Initialize parameters of the reactor. 

        Parameters
        ----------
        typ : str
            Type of reactor "SV", "HB" or "Abs" or "Empty"
        ri : numeric
            Inner radius of the reactor (cm)
        ro : numeric
            Outer radius of the reactor (cm)
        delr : numeric
            Length-step in cm radially for discretization
        l : numeric
            Length of reactor in cm.
        dell : numeric
            Length-step in cm axially for discretization.
        p0 : numeric
            Initial pressure in bar. -1 if not specified.
        h_abs : numeric
            Enthalpy of absorption in J/mol.
        s_abs : numeric
            Entropy of absorption in J/mol.
        mm_abs : numeric
            Molar mass of absorbent in g/mol.
        num_abs : numeric
            Number of ammonia involved in the absorption transition.
        abs_type : str
            Type of absorbent, of the form like 'MnCl2(0-1)'. To be used to get data from database, otherwise 'Empty'.
        h_cat : numeric, optional
            Enthalpy of catalysis. The default is 46000 J/mol.
        T0 : numeric, optional
            Initial temperature in the reactor. The default is -1.
        x0 : numeric list length 3, optional
            Initial mole fractions N2, H2, NH3. The default is [0,0,1].
        rat : numeric, optional
            Ratio of catalyst to absorbent. The default is 1.
        T_amb : numeric, optional
            Ambient temperature. The default is 25.
        cat_typ : str, optional
            Type of catalyst either "Ru" or "Fe". The default is "Fe". 
        k : dict, optional
            Thermal conductivities in J/min/cm/K. The default is {'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024}.
        dens : dict, optional
            Densities in g/cm**3. The default is {'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025}.
        cp : dict, optional
            Heat capacities in J/g/K for solids, J/mol/K for gases. The default is {'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8}.
        diff : numeric, optional
            Diffusion coefficient in cm**2/s (converted later). The default is 0.5.
        eps : numeric, optional
            Void fraction. The default is 0.4.
        tor : numeric, optional
            Tortuosity. The default is 3.
        d : numeric, optional
            Particle diameter in cm. The default is 0.1.
        w : numeric, optional
            Wall thickness in cm. The default is -1 (defined in code).
        w_ins : numeric, optional
            Width of insulation in cm. The default is -1 (defined in code).
        accum0 : numeric, optional
            Initial accumulation in the absorbent [0,1]. The default is -1 (defined in code).
        kabs: dict, optional
            Rate constants for absorption. The default is {'kabs':1E6 [1/s],'Eaabs':60000 [J/mol],'kdes':1E6 [1/s],'Eades':60000 [J/mol]}

        Returns
        -------
        None.

        """
        import pandas as pd
        from importlib.resources import files
        # store parameters in the object
        self.type = typ
        self.cat_typ = cat_typ
        self.ri = ri
        self.ro = ro
        self.delr = delr
        self.l = l
        self.dell = dell
        self.abs_type = abs_type
        path = files('absorbhxsystem').joinpath('data/Absorbent_database.csv')
        # if absorbent is specified, lookup its parameters in the database
        if abs_type != 'Empty':
            df = pd.read_csv(path) #read dataframe from csv file of absorbent data
            try: #try to find the absorbent in the dataframe
                index = df.loc[df['Abs'] == abs_type].index[0]
                self.h_abs = int(df['delH'][index]) #enthalpy of absorption
                h_abs = df['delH'][index]
                self.s_abs = df['delS'][index] #entropy of absorption
                self.mm_abs = df['MMAbs'][index] #molar mass of absorbent
                self.num_abs = df['Num'][index] #number of ammonia involved in the transition
            except: #else if absorbent is not in database
                print(f"ERROR attempting to find {abs_type} in absorbent database")
                self.h_abs = 1 
                self.s_abs = 1
                self.mm_abs = 1 
                self.num_abs = 1
        else: #else if absorbent type is Empty, and therefore the parameters for the absorbent are specified. 
            self.h_abs = h_abs 
            self.s_abs = s_abs
            self.mm_abs = mm_abs
            self.num_abs = num_abs
        # store parameters in the object
        self.x0 = x0 #intial gas concentration
        self.rat = rat #ratio of catalyst to absorbent
        self.T_amb = T_amb #ambient temperature
        self.k = k #dictionary of thermal conductivity
        self.dens = dens #dictionary of density
        self.diff = diff #diffusion coefficient
        self.eps = eps #void fraction
        self.tor = tor #tortuosity
        self.d = d #particle diameter
        self.accum0 = accum0 #initial accumulation of ammonia in the absorbent
        self.kabs = kabs #dictionary of kinetic parameters of absorbent
        if w == -1: #if w is not specified, use the equation to find wall thickness based on outer radius
            self.w = 2.54*0.1654*(ro/2.54)**0.519;
        else: 
            self.w = w
        if w_ins == -1: #if wIns is not specified, set to the outer radius
            self.w_ins = ro
        else:
            self.w_ins = w_ins
        self.nr = int(round((ro-ri)/delr)) #number of radial discretizations
        self.r = [ri+delr*(i) for i in range(self.nr)]+[ro]+[ro+self.w] #list of discretization radii, starting with inner radius and ending with the outside radius of the wall
        self.nins = int(round(self.w_ins/delr)) #number of radial discretization in insulataion
        self.rins = [ro+self.w+delr*(i) for i in range(self.nins)]+[ro+self.w+self.w_ins] #list of insulation discretization radii
        self.nl = int(round(l/dell)) #nuber of length discretizations
        self.pvap = 10**(4.86886-(1113.928/(T_amb+273.15-10.409))) #vapor pressure of ammonia based on ambient temperature. Equation from NIST. 
        if p0 == -1: #if the pressure is not specified, set internal pressure to the vapour pressure
            self.p0 = self.pvap
        else:
            self.p0 = p0
        self.p = self.p0 #set the actual pressure to the initial pressure (actual pressure used later to when changing conditions)
        if T0 == -1: #if the tempeature is not specified, set to the equilibrium temperature of the absorbent
            self.T0 = ((1/8.314)*(-1*self.h_abs/(np.log(self.pvap/0.00001)-(self.s_abs/8.314)))-273.15) # starting temperature at equilibrium T
        else:
            self.T0 = T0
        if cp['N2'] == -1: # if the nitrogen heat capacity is not specified, find the heat capacity at the initial temperature of the Reactor
            if self.T0 < 500 - 273.15:
                cp['N2'] = 28.98641 +1.853978*((self.T0+273.15)/1000)-9.647459*((self.T0+273.15)/1000)**2+16.63537*((self.T0+273.15)/1000)**3+0.000117/(((self.T0+273.15)/1000)**2)
            else:
                cp['N2'] = 19.50583 +19.88705*((self.T0+273.15)/1000)-8.598535*((self.T0+273.15)/1000)**2+1.369784*((self.T0+273.15)/1000)**3+0.527601/(((self.T0+273.15)/1000)**2)
        if cp['H2'] == -1:
            cp['H2'] = 33.066178 - 11.363417*((self.T0+273.15)/1000)+11.432816*((self.T0+273.15)/1000)**2-2.772874*((self.T0+273.15)/1000)**3-0.158558/(((self.T0+273.15)/1000)**2)
        if cp['NH3'] == -1:
            cp['NH3'] = 19.99563 + 49.77119*((self.T0+273.15)/1000)-15.37599*((self.T0+273.15)/1000)**2+1.921168*((self.T0+273.15)/1000)**3+0.189174/(((self.T0+273.15)/1000)**2)
        self.cp = cp #store the new heat capacity in the object
        # Calculate the thermal energy content of nitrogen, hydrogen and ammonia at the initial temperature of the reactor
        # (by integrating the heat capacity from ambient to the initial temperature)
        T_running = 24 #running temperature to be increased when executing the integration
        e_N2 = 0 # energy content of nitrogen
        e_H2 = 0 # energy content of hydrogen
        e_NH3 = 0 # energy content of ammonia
        while T_running<self.T0:
            T_running += 1
            if T_running < 500 - 273.15:
                cp_N2 = 28.98641 +1.853978*((T_running+273.15)/1000)-9.647459*((T_running+273.15)/1000)**2+16.63537*((T_running+273.15)/1000)**3+0.000117/(((T_running+273.15)/1000)**2)
            else:
                cp_N2 = 19.50583 +19.88705*((T_running+273.15)/1000)-8.598535*((T_running+273.15)/1000)**2+1.369784*((T_running+273.15)/1000)**3+0.527601/(((T_running+273.15)/1000)**2)
            cp_H2 = 33.066178 - 11.363417*((T_running+273.15)/1000)+11.432816*((T_running+273.15)/1000)**2-2.772874*((T_running+273.15)/1000)**3-0.158558/(((T_running+273.15)/1000)**2)
            cp_NH3 = 19.99563 + 49.77119*((T_running+273.15)/1000)-15.37599*((T_running+273.15)/1000)**2+1.921168*((T_running+273.15)/1000)**3+0.189174/(((T_running+273.15)/1000)**2)
            h_cat += (cp_NH3-1.5*cp_H2-0.5*cp_N2)*-1 # calculate the new enhtlapy of reactor based on the heat capacity
            e_N2 += cp_N2
            e_H2 += cp_H2
            e_NH3 += cp_NH3
        #store an array of energy content in the object (Equation 32 in Docs)
        self.e = np.array([[[e_N2]],[[e_H2]],[[e_NH3]]]) #thermal energy content of each molecule at the initial temperature of the system (J/mol)
        # enthalpy of reaction at the initial temperature of the reactor
        self.h_cat = h_cat
        if typ == "SV": #determine the overall amount of catalyst and absorbent depending on the type of reactor
            self.m_cat_total = (math.pi*(ro**2-ri**2)*l)/((dens['Abs']+dens['Cat']/rat)/(dens['Cat']*dens['Abs']))
            self.m_abs_total = (math.pi*(ro**2-ri**2)*l)/((dens['Abs']*rat+dens['Cat'])/(dens['Cat']*dens['Abs']))
        elif typ == "HB":
            self.m_cat_total = (math.pi*(ro**2-ri**2)*l)*dens['Cat']
            self.m_abs_total = 0
        elif typ == "Abs":
            self.m_cat_total = 0
            self.m_abs_total = (math.pi*(ro**2-ri**2)*l)*dens['Abs']
        elif typ == "Empty":
            self.m_cat_total = 0
            self.m_abs_total = 0
            return
        else: 
            print('Error with type of reactor')
            return
        self.m_ss_total = self.dens['SS']*(math.pi*self.l*((self.ro+self.w)**2 - self.ro**2)) #find the mass of stainless steel outer wall
        # create array of concentration where rows, columns, and depth are axial position, radial position and N2/H2/NH3 respectively.
        self.x0 = x0
        self.x = np.concatenate((x0[0]*np.ones((1,self.nl,self.nr)),
                                 x0[1]*np.ones((1,self.nl,self.nr)),
                                 x0[2]*np.ones((1,self.nl,self.nr))),0) 
        # create array of T with same dimensions as concentration, plus one radial component for SS wall
        self.T = self.T0*np.ones((self.nl,self.nr+1)) 
        if self.nins > 0: #if insulation is present, create an array for the temperature in the insulation
            self.T_ins = np.ones((self.nl,self.nins))*np.array([self.T0-i*(self.T0-self.T_amb)/self.nins for i in range(self.nins)])
        else:  #otherwise temperature of insulation is empty array
            self.T_ins = []
        # create array of ammonia accumulation in absorbent with same dimensions as concentration
        # if synthesis reactor, start empty. if absorber, start full. 
        if accum0 == -1:
            if typ == "SV" or typ == "HB":
                self.accum = np.zeros((self.nl,self.nr)) #start empty for SV or HB
            elif typ == "Abs":
                self.accum = np.ones((self.nl,self.nr)) #start full for absorber
        else:
            self.accum = accum0 * np.ones((self.nl,self.nr)) #otherwise, set absorbent state to that which was specified.
        # create lists for the mass of catalyst, absorbent and moles of gas in each radial discretization in grams or moles
        self.m_cat = [(self.m_cat_total/((self.ro**2-self.ri**2)*self.l))*self.dell*(self.r[i+1]**2 - self.r[i]**2) for i in range(self.nr)]
        self.m_abs = [(self.m_abs_total/((self.ro**2-self.ri**2)*self.l))*self.dell*(self.r[i+1]**2 - self.r[i]**2) for i in range(self.nr)]
        self.moles = [(self.eps*self.p0/(83.14*(self.T0+273.15)))*math.pi*self.dell*(self.r[i+1]**2 - self.r[i]**2) for i in range(self.nr)]
        self.m_ins = [self.dens['Ins']*math.pi*(self.rins[i+1]**2 - self.rins[i]**2)*self.dell for i in range(self.nins)]
        # initialize attributes in the object for Reactor properties
        self.cond = np.zeros((2,self.nl+1,self.nr+2)) # conduction of heat
        self.conv = np.zeros((2,self.x.shape[1]+1,self.x.shape[2]+1)) # convection of heat
        self.rate_cat = np.zeros((self.x.shape[1],self.x.shape[2])) # rate of catalyst
        self.rate_abs = np.zeros((self.x.shape[1],self.x.shape[2])) # rate of absorbent
        self.h = np.zeros((self.x.shape[1],self.x.shape[2])) # enthalpy of reaction
        self.ha = np.zeros((self.x.shape[1],self.x.shape[2])) # enthalpy of absorption
        self.heat_move = np.zeros((2,self.nl+1,self.nr+1)) # heat movement
              
    def initial(self):
        """
        Resets the reactor states to the intitial values. 

        Returns
        -------
        None.

        """
        # set concetrations to initial values
        self.x = np.concatenate((self.x0[0]*np.ones((1,self.nl,self.nr)),
                                 self.x0[1]*np.ones((1,self.nl,self.nr)),
                                 self.x0[2]*np.ones((1,self.nl,self.nr))),0) 
        # set temperature array to intial value
        self.T = self.T0*np.ones((self.nl,self.nr+1)) 
        if self.nins > 0: #if insulation is present, initialize that T array
            self.T_ins = np.ones((self.nl,self.nins))*np.array([self.T0-i*(self.T0-self.T_amb)/self.nins for i in range(self.nins)])
        else:  #otherwise temperature of insulation is empty array
            self.T_ins = []
        # return the array for absorbent accumulation to the initial value
        if self.accum0 == -1:
            if self.type == "SV" or self.type == "HB":
                self.accum = np.zeros((self.nl,self.nr)) #start empty for SV or HB
            elif self.type == "Abs":
                self.accum = np.ones((self.nl,self.nr)) #start full for absorber
        else:
            self.accum = self.accum0 * np.ones((self.nl,self.nr)) #otherwise, set absorbent state to that which was specified.
    
    def update(self,delt = 0.0001,heat_inner = [0],heat_outer = [],T_inner=[],gas_flow="Axial",bound_cond = "Inside/Top", imp_flow = 0, gas_inlet = [0,0,1], T_in = 25,w_inner=-1):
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
        gas_inlet : numeric list length 3, optional
            Composition of [N2,H2,NH3] gas inlet. The default is [0,0,1].
        T_in : numeric, optional
            Temperature of gas inlet in C. The default is 25.
        w_inner: numeric, optional
            Width of inner wall in cm (not part of reactor). The default is -1.

        Returns
        -------

        """ 
        #This function implements Equations 1-5 in Model Equations in Docs
        #all flows (except imposed flow) are positive when coming into the discretization from the top (axially) and inside (radially).
        #intialize array for heat conduction. first dimension is radial vs axial component, second is axial position, third is radial position
        #axially, there is one more conduction than discretization. same for radial conduction, with an additional term for the conduction from the outer wall.
        #(note: the final row of radial conduction and the final 2 columns of axial conduction do not have physcial meaning)
        cond = np.zeros((2,self.nl+1,self.nr+2)) 
        #get initial thermal conductivity in the reactor. returns array matching X (number of discretizations)
        k0 = Reactor._getk0(self) 
        #get static diffusion coefficient in the reactor. returns array matching X (number of discretizations)
        di0 = Reactor._getdi0(self) 
        #get reaction rate in the reactor. returns array matching X (number of discretizations)
        rate_cat = Reactor._getratecat(self) 
        #get absorption rate in the reactor. returns array matching X (number of discretizations)
        rate_abs = Reactor._getrateabs(self) 
        #change in H as a result of temperature
        h = Reactor._geth(self) #catalytic enthalpy
        h_abs = Reactor._gethabs(self) #absorption enthalpy
        #get the rate of gas convection radially and axially. First depth dimension is radial, second is axial. One will be zeros. Final radial row has no physical meaning. Final axial column has no physcial meaning. 
        conv,u = Reactor._getconv(self,gas_flow,bound_cond,imp_flow,rate_cat,rate_abs)
        #get the effective diffusion coefficient using convection
        di = Reactor._getdi(self,di0,u)
        #get the effective thermal conductivity including convection and the Reynolds number
        k,rey = Reactor._getk(self,k0,u)
        #get rate of gas diffusion radially and axially, and heat conduction radially and axially.
        #gas diffusion includes the transport into the first row and column of discretizations, and out of the last row and column of discretizations - which are all set to zero
        #heat conduction does not include heat transport across the edges (ie it is only heat transport within the reactor). Edge heat transport added later. 
        diff,cond = Reactor._getdiff(self,di,k)  
        # create array of heat gas heat capacities (to be used later). 
        cp = np.array([[[self.cp['N2']]],[[self.cp['H2']]],[[self.cp['NH3']]]]) 
        # get X' and T' which are the mole fraction and T inside the reactor, but with an additional row/column on each side which is zero, except for on the side where gas is entering the system
        xp,Tp = Reactor._getxp(self,gas_flow,bound_cond,imp_flow,gas_inlet,T_in) 
        
        #Get the total movement of gas and the movement of heat by convection in the reactor. 
        gas_move,heat_move = Reactor._getgasmove(self,xp,Tp,conv,diff,cp,gas_flow)
        
        # add the heat conduction at the radially boundaries based on the specified boundary conditions      
        cond,cond_ins,hw_outer = Reactor._getcond(self,cond,heat_inner,heat_outer,T_inner,w_inner,k0,k,u,gas_flow) 
        
        stoic = np.array([[[-0.5]],[[-1.5]],[[1]]]) # stoichiometry for synthesis reaction (used later).
        stoic_abs = np.array([[[0]],[[0]],[[-1]]]) # stoichiometry for absorption (used later). 
        
        # finally, update the temperatures and concentrations in the reactor, starting with new concentrations
        xn = self.x+delt*(gas_move[1,:,:-1,:-1]-gas_move[1,:,1:,:-1]+gas_move[0,:,:-1,:-1]-gas_move[0,:,:-1,1:]+stoic*rate_cat+stoic_abs*rate_abs)/((self.eps*self.p/(83.14*(self.T[:,:-1]+273.15)))*np.array([[math.pi*(self.r[i+1]**2 - self.r[i]**2)*self.dell for i in range(self.nr)]]))
        # then, find the change in energy in each discretization
        dele = delt*(cond[0,:-1,:-2] - cond[0,:-1,1:-1] + cond[1,:-1,:-2]- cond[1,1:,:-2] + heat_move[1,:-1,:-1]-heat_move[1,1:,:-1]+heat_move[0,:-1,:-1]-heat_move[0,:-1,1:] + rate_cat*h + rate_abs*h_abs)
        # find the new gas heat capacities in the reactor
        cpgn = Reactor._getcpg(self,xn)
        # then, find the new temperature of the discretization. Assume gas concentration has not change significantly due to temperature change.
        # new energy in the discretization divided by the sum of the gas thermal mass, catalyst thermal mass and absorbent thermal mass)
        self.T[:,:-1] += dele/((np.array([self.m_cat])*self.cp['Cat']+ np.array([self.m_abs])*self.cp['Abs'])*np.ones((self.nl,self.nr)) +(self.eps*self.p/(83.14*(self.T[:,:-1]+273.15)))*cpgn*np.array([[math.pi*(self.r[i+1]**2 - self.r[i]**2)*self.dell for i in range(self.nr)]]))
        #then find the new temperature of the insulation, based on the conduction in and out and the mass of insultation in each discretization
        self.T_ins += (cond_ins[:,:-1]-cond_ins[:,1:])*delt /(self.cp['Ins']*np.array([self.m_ins])*np.ones((self.nl,self.nins))) 
        #change the last column of the temperature array (wall temperature) based on the heat conduction in and out (and up and down) in the wall. 
        self.T[:,-1] = self.T[:,-1] + (cond[0,:-1,-2]-cond[0,:-1,-1]+cond[1,:-1,-2]-cond[1,1:,-2])*delt/(math.pi*self.dens['SS']*self.cp['SS']*(self.r[-1]**2-self.r[-2]**2)*self.dell)
        # lastly, update the state of the absorbent (accumulation of ammonia)
        if self.m_abs_total >0:
            for i in range(self.x.shape[1]): #loading of ammonia in the absorbent (mole/mole-equivalent) 
                self.accum[i,:] += rate_abs[i,:]*delt/(self.num_abs*np.array(self.m_abs)/self.mm_abs)
        #find the total conduction on the inner wall
        cond_inner=[]
        if self.ri > 0:
            for i in range(self.x.shape[1]):
                cond_inner += [cond[0,i,0]/(2*math.pi*self.ri*self.dell)]
        
        #update attributes
        setattr(self,'x',xn)
        setattr(self,'cond',cond)
        setattr(self,'conv',conv)
        setattr(self,'rate_cat',rate_cat)
        setattr(self,'rate_abs',rate_abs)
        setattr(self,'cond_inner',cond_inner)
        setattr(self,'heat_move',heat_move)
        setattr(self,'h',h)
        setattr(self,'ha',h_abs)
        setattr(self,'keff',k)
        setattr(self,'k0',k0)
        setattr(self,'u',u)
        setattr(self,'rey',rey)
        setattr(self,'deff',di)
        setattr(self,'hw_outer',hw_outer)
    
    def _geth(self):
        """
        Gets the new enthalpy of reaction based on the new temperature

        Returns
        -------
        h

        """
        #This function implements Equation 33 in Model Equations in the Docs folder
        h = self.h_cat*np.ones((self.nl,self.nr)) - (self.cp['NH3']-1.5*self.cp['H2']-0.5*self.cp['N2']) * (self.T[:,:-1]-self.T0)
        return h
    
    def _gethabs(self):
        #This function implements Equation 33 in Model Equations in the Docs folder
        #assumes that the heat capacity of the ammoniated and deammoniated absorbent are the same
        return self.h_abs*np.ones((self.nl,self.nr)) + (self.cp['NH3'])* (self.T[:,:-1]-self.T0)
    
    def _getgasmove(self,xp,Tp,conv,diff,cp,gas_flow):
        """
        Gets the total movement of gas by component and heat for each discretization in the reactor. 

        Returns
        -------
        gas_move, numpy array
        heat_move, numpy array

        """
        #This function implements Equations 6-11 in Model Equations in the Docs folder
        #initialize array for radial (R) and axial (l) gas movement. 3D due to 3 components [N2,H2,NH3]. Units of Mol per minute.
        gas_move = np.zeros((2,3,self.nl+1,self.nr+1)) #one more radial component than number of discretizations
        #initialize array for radial (R) and axial (L) heat movement due to convection. Same as for gas_move. Joule per min
        heat_move = np.zeros((2,self.nl+1,self.nr+1)) 
        # fill in the arrays initialized earlier. (mole per minute and joule per minute). 
        # Depending on the direction of the gas convection, the composition of the gas being transported will be either a given discretization or the previous or later one.
        # This conditional calculation is implemented by summing each option and using conditional statements to select the correct case.
        if gas_flow == "Radial":
            gas_move[0,:,:-1,:] = (xp[:,1:-1,:-1]*conv[0,:-1,:]+diff[0,:,:-1,:])*(conv[0,:-1,:] >=0) + (xp[:,1:-1,1:]*conv[0,:-1,:]+diff[0,:,:-1,:])*(conv[0,:-1,:] <0)
            heat_move[0,:-1,:] = (np.sum(cp*xp[:,1:-1,:-1]*conv[0,:-1,:],0)*(Tp[1:-1,:-1]-self.T0)+np.sum(self.e*xp[:,1:-1,:-1]*conv[0,:-1,:],0))*(conv[0,:-1,:] >=0) + (np.sum(cp*xp[:,1:-1,1:]*conv[0,:-1,:],0)*(Tp[1:-1,1:]-self.T0)+np.sum(self.e*xp[:,1:-1,1:]*conv[0,:-1,:],0))*(conv[0,:-1,:] <0)
            gas_move[1,:,:,:-1] = diff[1,:,:,:-1] #gas movement in the axial direction is only diffusion
        elif gas_flow == "Axial":
            gas_move[1,:,:,:-1] = (xp[:,:-1,1:-1]*conv[1,:,:-1]+diff[1,:,:,:-1])*(conv[1,:,:-1] >= 0) + (xp[:,1:,1:-1]*conv[1,:,:-1]+diff[1,:,:,:-1])*(conv[1,:,:-1] < 0)
            heat_move[1,:,:-1] = (np.sum(cp*xp[:,:-1,1:-1]*conv[1,:,:-1],0)*(Tp[:-1,1:-1]-self.T0)+np.sum(self.e*xp[:,:-1,1:-1]*conv[1,:,:-1],0))*(conv[1,:,:-1] >= 0) + (np.sum(cp*xp[:,1:,1:-1]*conv[1,:,:-1],0)*(Tp[1:,1:-1]-self.T0)+np.sum(self.e*xp[:,1:,1:-1]*conv[1,:,:-1],0))*(conv[1,:,:-1] < 0)
            gas_move[0,:,:-1,:] = diff[0,:,:-1,:] #gas movement in the radial direction is only diffusion
        return gas_move,heat_move
        
    
    def _getcond(self,cond,heat_inner,heat_outer,T_inner,w_inner,k0,k,u,gas_flow): 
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
        ro = (self.x0[0]*28+self.x0[1]*2+self.x0[2]*17)*(self.p/(83.14*(self.T0+273))) #density in g/cm**3 uses initial conditions X0 and T0 to calculate density
        rey = u*self.d*ro/(2E-5*60*1000/(100)) #Reynolds number in terms of cm, min, and g
        #Prandlt number
        pra = (self.x[0,:,:]*self.cp['N2']*(1/28)+self.x[1,:,:]*self.cp['H2']*(1/2) + self.x[2,:,:]*self.cp['NH3']*(1/17))*(2E-5*60*1000/(100))/(self.x[0,:,:]*self.k['N2'] + self.x[1,:,:]*self.k['H2'] + self.x[2,:,:]*self.k['NH3'])
        #thermal conductivity of the gas
        kg = self.x[0,:,:]*self.k['N2'] + self.x[1,:,:]*self.k['H2'] + self.x[2,:,:]*self.k['NH3']
        #find the heat trasnfer coefficients to the inner and outer walls depending on the direction of gas flow
        if gas_flow == "Axial":
            hw_outer = (kg[:,-1]/self.d)*((1.3+5*self.d/self.ro)*(k0[:,-1]/kg[:,-1]) + 0.19*pra[:,-1]**0.333*rey[1,:,-1]**0.75) #heat transfer coefficient to outer wall
            if self.ri > 0: #if there exists an inner wall
                hw_inner = (kg[:,0]/self.d)*((1.3+5*self.d/self.ro)*(k0[:,0]/kg[:,0]) + 0.19*pra[:,0]**0.333*rey[1,:,0]**0.75) #heat transfer coefficient to inner wall
                hw_inner_total = 1/((1/hw_inner[:])+(0.5*self.delr/k[0,:,0])) #total heat transfer coeffcient to inner wall, including the heat transfer across half a radial discretization
        elif gas_flow == "Radial":
            hw_outer = (kg[:,-1]/self.d)*((1.3+5*self.d/self.ro)*(k0[:,-1]/kg[:,-1]) + 0.19*pra[:,-1]**0.333*rey[0,:,-1]**0.75) #if gas flow is radial, use the reynold number of radial flow, even though this would be for heat transfer to a wall in the axial direction
            if self.ri > 0: #if there exists an inner wall
                hw_inner = (kg[:,0]/self.d)*((1.3+5*self.d/self.ro)*(k0[:,0]/kg[:,0]) + 0.19*pra[:,0]**0.333*rey[0,:,0]**0.75) #heat transfer coefficient to inner wall
                hw_inner_total = 1/((1/hw_inner[:])+(0.5*self.delr/k[0,:,0])) #total heat transfer coeffcient to inner wall, including the heat transfer across half a radial discretization
        hw_outer_total = 1/((1/hw_outer[:])+(0.5*self.delr/k[0,:,-1])) #total heat transfer coeffcient to outer wall, including the heat transfer across half a radial discretization
        
        # calculate rate of conduction to the outer wall
        cond[0,:-1,-2] = (1/((self.w*0.5/self.k['SS'])+(1/hw_outer_total[:])))*(self.T[:,-2]-self.T[:,-1])*2*math.pi*(self.ro)*self.dell 
        # calculate rate of axial conduction in outer wall
        cond[1,1:-1,-2] = (self.k['SS']/self.dell)*(self.T[:-1,-1]-self.T[1:,-1])*math.pi*(self.r[-1]**2-self.r[-2]**2) 
        if len(heat_inner) > 0:#if the inner heat flux is specified, add the heat conduction to the first column of Cond
            for i in range(cond.shape[1]-1): # for each axial component except the last one (no radial counterpart) 
                cond[0,i,0] = 2*math.pi*self.ri*self.dell*heat_inner[math.floor((len(heat_inner)/(cond.shape[1]-1))*(i+0.5))] #interpolate the heat conduction from HeatInner according to the number of axial discretization relative to the length of HeatInner
        elif len(T_inner) > 0: #if inner temperature is specified, find the corresponding temperature on the internal wall and find the heat flux
            Tn = [0 for i in range(cond.shape[1]-1)] # initialize list of inner wall temperatures
            for i in range(cond.shape[1]-1): # for each axial component except the last one (no radial counterpart)
                Tn[i] = T_inner[math.floor((len(T_inner)/(cond.shape[1]-1))*(i+0.5))] # interpolate the inner wall temperature
                # find the conduction from the inner wall 
                cond[0,i,0] = (1/((w*0.5/self.k['SS'])+(1/hw_inner_total[i])))*(Tn[i] - self.T[i,0])*2*math.pi*(self.ri)*self.dell 
        # then, get the heat conduction on the outside
        if len(heat_outer) > 0: #If outer heat is specified
            for i in range(cond.shape[1]-1): # for each axial component except the last one
                cond[0,i,-1] = 2*math.pi*self.r[self.nr+1]*self.dell*heat_outer[math.floor((len(heat_outer)/(cond.shape[1]-1))*(i+0.5))] # interpolate the heat conduction from HeatOuter
        elif self.w_ins > 0: # If insulation is present, find the heat transport to the insulations. The first column on CondIns is equal to the last column of Cond
            cond_ins[:,0] = (1/((self.w*0.5/self.k['SS'])+(self.delr*0.5/self.k['Ins']))) * (self.T[:,-1]-self.T_ins[:,0])*2*math.pi*self.rins[0]*self.dell
            cond[0,:-1,-1] = (1/((self.w*0.5/self.k['SS'])+(self.delr*0.5/self.k['Ins']))) * (self.T[:,-1]-self.T_ins[:,0])*2*math.pi*self.rins[0]*self.dell
            for i in range(cond_ins.shape[1]-2): #also find the conduction for all of the interior points of the insultion
                cond_ins[:,i+1] = (self.k['Ins']/self.delr)*(self.T_ins[:,i]-self.T_ins[:,i+1])*2*math.pi*self.rins[i+1]*self.dell
            cond_ins[:,-1] = (self.k['Ins']/self.delr)*(self.T_ins[:,-1]-self.T_amb)*2*math.pi*self.rins[-1]*self.dell # conduction out of the insultation to ambient (ASSUMED NO BOUNDARY LAYER OF TRANSPORT THROUGH AIR)
        else: # if insulation not present, heat out of the outer wall is directly to ambient. assumes boundary layer is the width of the wall. conductivity air is 0.04 W/m-k
            cond_ins[:,0] = (1/((self.w*0.5/self.k['SS'])+(self.w/(0.04*(1/100)*60)))) * (self.T[:,-1]-self.T_amb)*2*math.pi*self.rins[0]*self.dell #
            cond[0,:-1,-1] = (1/((self.w*0.5/self.k['SS'])+(self.w/(0.04*(1/100)*60)))) * (self.T[:,-1]-self.T_amb)*2*math.pi*self.rins[0]*self.dell
        return cond,cond_ins,hw_outer #conduction arrays in Joule per minute
    
    def _getxp(self,gas_flow,bound_cond,imp_flow,gas_inlet,T_in): 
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
        gas_inlet : numeric list length 3
            Composition of [N2,H2,NH3] gas inlet. 
        T_in : numeric
            Temperature of gas inlet in C.

        Returns
        -------
        xp : numpy array
            Mole fractions with extra rows/columns.
        Tp : numpy array
            Temperture with extra rows/columns.

        """
        xp = np.zeros((3,self.x.shape[1]+2,self.x.shape[2]+2)) # initialize as zeros
        Tp = np.zeros((self.x.shape[1]+2,self.x.shape[2]+2)) # initialize as zeros
        xp[:,1:-1,1:-1] = self.x # insert current mole fraction value of the reactor
        Tp[1:-1,1:-1] = self.T[:,:-1] # insert current temperatures in the reactor
        if gas_flow == "Axial": # if axial convection, set both top and bottom row to GasInlet concentration 
        #(note: the outlet is also set to the inlet gas flow for the case where imposed inlet flow < gas consumption)
            xp[0,0,1:-1] = gas_inlet[0]*np.ones((1,xp.shape[2]-2)) # first row of X' is the inlet mole fraction
            xp[1,0,1:-1] = gas_inlet[1]*np.ones((1,xp.shape[2]-2))
            xp[2,0,1:-1] = gas_inlet[2]*np.ones((1,xp.shape[2]-2))
            Tp[0,1:-1] = T_in*np.ones((1,xp.shape[2]-2)) # first row of T' is the inlet temperature 
            xp[0,-1,1:-1] = gas_inlet[0]*np.ones((1,xp.shape[2]-2)) # last row of X' is the inlet mole fraction
            xp[1,-1,1:-1] = gas_inlet[1]*np.ones((1,xp.shape[2]-2))
            xp[2,-1,1:-1] = gas_inlet[2]*np.ones((1,xp.shape[2]-2)) 
            Tp[-1,1:-1] =T_in*np.ones((1,xp.shape[2]-2)) # last row of T' is the inlet temperature
        elif gas_flow == "Radial": # if radial convection
            xp[0,1:-1,0] = gas_inlet[0]*np.ones((xp.shape[1]-2)) # first column of X' is the inlet mole fraction
            xp[1,1:-1,0] = gas_inlet[1]*np.ones((xp.shape[1]-2))
            xp[2,1:-1,0] = gas_inlet[2]*np.ones((xp.shape[1]-2))
            Tp[1:-1,0] = T_in*np.ones((xp.shape[1]-2)) #first column of T' is the inlet temperature
            xp[0,1:-1,-1] = gas_inlet[0]*np.ones((xp.shape[1]-2)) # last columen of X' is the inlet mole fraction
            xp[1,1:-1,-1] = gas_inlet[1]*np.ones((xp.shape[1]-2))
            xp[2,1:-1,-1] = gas_inlet[2]*np.ones((xp.shape[1]-2))
            Tp[1:-1,-1] = T_in*np.ones((xp.shape[1]-2)) # last column of T' is the inlet temperature
        return xp,Tp
    
    def _getk0(self): 
        """
        Get the thermal conductivities of the discretizations in the reactor.

        Returns
        -------
        k : numpy array
            Thermal conductivities.J/min/cm/C
        """
        #This function implements Equation 28 in Model Equations in the Docs folder. 
        if self.k['Sol'] == -1 or self.type != 'Abs':
            kg = self.x[0,:,:]*self.k['N2'] + self.x[1,:,:]*self.k['H2'] + self.x[2,:,:]*self.k['NH3'] #thermal conductivity of the gas
            fract = self.m_cat_total/(self.m_cat_total+self.m_abs_total) #fraction catalyst
            ks = (self.k['Cat']*fract+self.k['Abs']*(1-fract)) #thermal conductivity of solid
            #find the terms for thermal radiation
            rads = 1.952E-7 * (0.95/(2-0.95)) * ((self.T[:,:-1]+273)**3) * (4184/(60*(100**2))) #final term is to convert from kcal per m**2 per K per hour
            radv = 1.952E-7 * ((self.T[:,:-1]+273)**3) * (1/(1+ (self.eps/(2-2*self.eps))*((1-0.95)/0.95))) * (4184/(60*(100**2)))
            #calculate the array of thermal conductivity in the reactor using a literature correlation
            k0 = kg * (self.eps * (1+0.95*radv*self.d/kg) + (0.95*(1-self.eps)/((1/((1/0.08)+(rads*self.d/kg))) + (0.667*kg/ks))))
        elif self.k['Sol'] >0: #if the thermal conductivity of the gas/solid mixture (solution ('Sol')) is specified, step the thermal conductivity equal to that
            k0 = self.k['Sol'] * np.ones((self.nl, self.nr))
        return k0
    
    def _getk(self,k0,u):
        """
        Get the effective thermal conductivity.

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
        k = k0 * np.ones((2,self.x.shape[1],self.x.shape[2])) #translate thermal conductivity into additional dimension
        den = (self.x0[0]*28+self.x0[1]*2+self.x0[2]*17)*(self.p/(83.14*(self.T0+273.15))) #density in g/cm**3 uses initial conditions X0 and T0 to calculate density
        rey = u*self.d*den/(3E-5*60*1000/(100)) #Reynolds number in terms of cm, min, and g, using the superficial velocity array u
        #calculate the effective thermal conductivity in the radial (0) and axial (1) dimensions using literature correlation. 
        k[0,:,:] += (0.0025/(1+46*(self.d/(2*self.ro))**2)) * rey[1,:,:] * (4184/(60*(100)))
        k[1,:,:] += (0.0025/(1+46*(self.d/(2*self.ro))**2)) * rey[0,:,:] * (4184/(60*(100)))
        return k, rey
    
    def _getdi0(self): 
        """
        Gets diffusion coefficients inside the reactor.

        Returns
        -------
        numpy array
            Diffusion coefficients in cm**2/min.

        """
        #This function implements Equation 25 in Model Equations in the Docs folder. 
        return (60*(self.diff*self.eps/self.tor) * (1/self.p) * ((self.T[:,:-1]+273.15)/300)**1.5) # remove the last column of temperature for the SS wall
        
    def _getdi(self,di0,u):
        """
        Get the effective diffusion coefficient radially and axially.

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
        di = di0 * np.ones((2,self.x.shape[1],self.x.shape[2])) #translate initial diffusion coefficient into additional dimensions
        #calculate effective diffusion coeffcient in each dimension
        di[0,:,:] += u[1,:,:] * self.d / (11*(1+19.4*(self.d/(2*self.ro))**2))
        di[1,:,:] += u[0,:,:] * self.d / (11*(1+19.4*(self.d/(2*self.ro))**2))
        return di
    
    def _getcpg(self,x=[]): 
        """
        Gets heat capacities of gas in reactor. 

        Parameters
        ----------
        X : mole fractions, optional
            numpy array or mole fractions. The default is [].

        Returns
        -------
        Heat capacity in J/mol/K.

        """
        if len(x) == 0: #if the concentration array is not specified, use the objects gas concentration variable
            return(self.x[0,:,:]*self.cp['N2'] + self.x[1,:,:]*self.cp['H2'] + self.x[2,:,:]*self.cp['NH3'])
        else:
            return(x[0,:,:]*self.cp['N2'] + x[1,:,:]*self.cp['H2'] + x[2,:,:]*self.cp['NH3'])

    def _getratecat(self): 
        """
        Gets rate of ammonia synthesis in each discretization.

        Returns
        -------
        numpy array.
            Ammonia production per discretization in mole/min.

        """   
        #This function implements Equations 29-30 in Model Equations in the Docs folder. 
        rate_cat = np.zeros((self.x.shape[1],self.x.shape[2])) # initialize array
        if self.m_cat_total > 0:
            if self.cat_typ == "Ru": # if ruthenium catalyst, use ruthenium calalyst rate expression
                rate_cat = np.array(self.m_cat)*2.9*np.exp(-62139/(8.314*(self.T[:,:-1]+273.15)))*self.p*self.x[0,:,:]-np.array(self.m_cat)*3.13E12*np.exp(-168342/(8.314*(self.T[:,:-1]+273.15)))*(self.p*self.x[2,:,:])**2*(self.p*self.x[1,:,:])**(-3)
            elif self.cat_typ == "Fe": # if Fe catalyst, use Fe catalyst rate expressure. 
                if self.p > 5: # if under synthesis condition, use the synthesis rate expression
                    k = 7790*np.exp(-6600/(8.314*(273.15+self.T[:,:-1]))) #rate constant
                    ka = 0.027*np.exp(-27100/(8.314*(273.15+self.T[:,:-1]))); #rate constant
                    kb = 2160*np.exp(-48000/(8.314*(273.15+self.T[:,:-1]))); #rate constant 
                    keq = 2.03E-12*np.exp(101600/(8.314*(273.15+self.T[:,:-1]))); #equilibrium constant
                    rate_cat=(60/1E6)*np.array(self.m_cat)*k*(self.p*self.x[0,:,:]-(((self.p*self.x[2,:,:])**2)/(((self.p*self.x[1,:,:])**3)*keq)))*((1+((self.p*self.x[2,:,:])/(((self.p*self.x[1,:,:])**1.5)*ka))+(((self.p*self.x[1,:,:])**0.5)/kb))**(-2));    
                else: # else if under decomposition conditions at low pressure, set rate to zero
                    pass
        return(rate_cat)
    
    def _getrateabs(self): 
        """
        Gets rate of absorption in each discretization.

        Returns
        -------
        rate_abs: numpy array
            Rate of absorption in mol/min.

        """  
        #This function implements Equations 31 in Model Equations in the Docs folder. 
        rate_abs = np.zeros((self.x.shape[1],self.x.shape[2])) # initialize array
        if self.m_abs_total > 0:
            peq=0.00001*np.exp((-1*self.h_abs/(8.314*(self.T[:,:-1]+273))+(self.s_abs/8.314))); # find equilibrium pressure
            #calculate rate of desorption, conditional on the ammonia pressure being less than equilibrium
            rate_abs_1 = ((self.p*self.x[2,:,:])<peq)*60*np.array(self.m_abs)*(1/self.mm_abs)*self.kabs['kdes']*np.exp(-1*self.kabs['Eades']/(8.314*(self.T[:,:-1]+273.15)))*np.log(self.p*self.x[2,:,:]/peq)*(self.accum[:,:])**(2/3)
            #calculate the rate of absorption, conditional on the ammonia pressure being greater than equilibrium
            rate_abs_2 = ((self.p*self.x[2,:,:])>peq) * 60*np.array(self.m_abs)*(1/self.mm_abs)*self.kabs['kabs']*np.exp(-1*self.kabs['Eaabs']/(8.314*(self.T[:,:-1]+273.15)))*np.log(self.p*self.x[2,:,:]/peq)*(1-self.accum[:,:])**(2/3)
            #find the combined rate, conditional on the amount of ammonia accumulated in the absorbent
            rate_abs = rate_abs_1 *(self.accum[:,:]>0.001) + rate_abs_2 *(self.accum[:,:]<0.999)
        return rate_abs

    def _getdiff(self,di,k): 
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
        diff = np.zeros((2,3,self.x.shape[1]+1,self.x.shape[2]+1)) #initialize diffusion array
        cond = np.zeros((2,self.x.shape[1]+1,self.x.shape[2]+2)) #initialize conduction array with extra radial component for transfer outside of wall
        if all(self.x0[v] != 1 for v in range(3)): #only calculate diffusion if none of the gas mole fraction are equal to one (diffusion only applies in gas mixture)
            #calculate radial diffusion 
            diff[0,:,:-1,1:-1] = ((di[0,:,1:]+di[0,:,:-1])/2)*(self.p/(83.14*(self.T[:,1:-1]+273.15)))*(self.x[:,:,:-1]-self.x[:,:,1:])*2*math.pi*np.array([self.r[1:-2]])*self.dell/(self.delr) # this will create a vector which has one less radial iteration than number of discretizations
            #calculate axial diffusion
            diff[1,:,1:-1,:-1] = ((di[1,1:,:]+di[1,:-1,:])/2)*(self.p/(83.14*(self.T[1:,:-1]+273.15)))*(self.x[:,:-1,:]-self.x[:,1:,:])*math.pi*(np.array([self.r[1:-1]])**2-np.array([self.r[0:-2]])**2)/self.dell # this will create a vector which has one less axial component than number of discretizations
        #similar for heat conduction
        #radial conduction
        cond[0,:-1,1:-2] = ((k[0,:,1:]+k[0,:,:-1])/2)*(self.T[:,:-2]-self.T[:,1:-1])*2*math.pi*np.array([self.r[1:-2]])*self.dell/self.delr
        #axial conduction
        cond[1,1:-1,:-2] = ((k[1,1:,:]+k[1,:-1,:])/2)*(self.T[:-1,:-1]-self.T[1:,:-1])*math.pi*(np.array([self.r[1:-1]])**2-np.array([self.r[0:-2]])**2)/self.dell
        return diff,cond #return diffusion, interior and exterior wall values for conduction added later

    def _getconv(self,gas_flow,bound_cond,imp_flow,rate_cat,rate_abs): 
        """
        Gets radial OR axial convection (one will be zeros), based on the combined imposed flow and synthesis/absorption rate.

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
        conv = np.zeros((2,self.x.shape[1]+1,self.x.shape[2]+1)) #initialize convection array
        u = np.zeros((2,self.x.shape[1],self.x.shape[2])) #initialize superficial velocity
        if gas_flow == "Radial" and bound_cond == "Inside/Top": # if radial convection with boundary set at inside
            conv[0,:-1,0] = imp_flow*np.ones((self.x.shape[1]))*(1/self.nl) # first column of convection is the imposed flow distributed over all the axial discretizations.
            for j in range(self.x.shape[2]):
                conv[0,:-1,j+1] = conv[0,:-1,j]-rate_cat[:,j]-rate_abs[:,j] # the next radial convection is the previous radial convection minus the rate of reaction and absorption
        elif gas_flow == "Radial" and bound_cond == "Outside/Bottom": # if radial convection with boundary set at outside
            conv[0,:-1,-1] = -1*imp_flow*np.ones((self.x.shape[1]))*(1/self.nl) # last column of convection is the imposed flow distributed over all the axial discretizations. (NEGATIVE BECAUSE IMPFLOW IS ALWAYS WRT INTO THE REACTOR)
            for j in range(self.x.shape[2]):
                conv[0,:-1,-j-2] = conv[0,:-1,-j-1]+rate_cat[:,-j-1]+rate_abs[:,-j-1] # the previous radial convection is the radial convection plus the rate of reaction and absorption
        elif gas_flow == "Axial" and bound_cond == "Inside/Top": # if axial convection with boundary set at top
            conv[1,0,:-1] = imp_flow*np.array([[self.r[i+1]**2-self.r[i]**2 for i in range(self.nr)]])*(1/(self.r[-2]**2-self.r[0]**2)) # first row of convection is the imposed flow.
            for i in range(self.x.shape[1]):
                conv[1,i+1,:-1] = conv[1,i,:-1]-rate_cat[i,:]-rate_abs[i,:] # the next axial convection is the previous minus reaction and absorption. 
        elif gas_flow == "Axial" and bound_cond == "Outside/Bottom":
            conv[1,-1,:-1] = -1*imp_flow*np.array([[self.r[i+1]**2-self.r[i]**2 for i in range(self.nr)]])*(1/(self.r[-2]**2-self.r[0]**2)) # last row of the convection is the imposed flow.
            for i in range(self.x.shape[1]):
                conv[1,-i-2,:-1] = conv[1,-i-1,:-1]+rate_cat[-i-1,:]+rate_abs[-i-1,:] # the previous axial convection is the axial convection plus reaction and absorption     
        #radial superficial velocity
        u[0,:,:] = abs((conv[0,:-1,:-1]+conv[0,:-1,1:])/2) * (83.14*(self.T[:,:-1]+273.15)/self.p) / np.array([((self.r[i+1]+self.r[i])/2)*2*math.pi*self.dell for i in range(self.nr)]) 
        #axial superficial velocity
        u[1,:,:] = abs((conv[1,:-1,:-1]+conv[1,1:,:-1])/2) * (83.14*(self.T[:,:-1]+273.15)/self.p) / np.array([((self.r[i+1]**2-self.r[i]**2))*math.pi for i in range(self.nr)]) 
        return conv, u



