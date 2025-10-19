# -*- coding: utf-8 -*-
"""
Created on Tue Feb 11 11:26:17 2025
defines the absorb-hx system class, its methods, as well as a series of subclasses. 
@author: cjs227
"""
import numpy as np
import tqdm
from .absorbhxreactor.base_reactor import Reactor

class System:
    def  __init__(self,name,description="",delt = 0.0001,typ1 = "Empty",typ2 = "Empty",ri1 = 0,ro1 = 0,delr1 = 0.1,w1 = -1,w_ins1 = -1,d1 = 0.5, 
                  ri2 = 0, ro2 = 0, delr2 = 0.1,w2 = -1, w_ins2 = 0,d2 = 0.5,l = 0,dell = 0.1,p01 = 1,p02 = 1,
                  h_abs1 =0,s_abs1 = 0,mm_abs1 = 0,num_abs1 = 0,abs_type1 = 'Empty',accum01 = -1,h_abs2 = 0, s_abs2 = 0,mm_abs2 = 0,num_abs2=0,abs_type2 = 'Empty',accum02 = -1,
                  T01 = -1,T02 = -1, x01 = [0,0,0], x02 = [0,0,0],cat_typ1 = "Fe",cat_typ2 = "Fe", h_cat=45900,rat1 = 1,rat2 = 1,
                  T_amb=25,k={'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024},
                  dens={'Cat':0.5,'Abs':0.5,'SS':8,'Ins':0.025},
                  cp={'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8},
                  diff=0.5,eps=0.4,tor=3,
                  kabs1={'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000},
                  kabs2={'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000}):
        """
        Initialize 2 reactor system. (Single reactor by typ2 = "Empty")
        Dictionaries of parameters for simlating the system over time not included as inputs, but are initialized empty. 
        """
        self.name = name
        self.description = description
        self.delt = delt
        self.t = 0
        #create empty parameters related to the operation of the system. (TO BE UPDATED IN EACH CHILD)
        #by default, they are dictionary sequences relating times to the parameter
        System.setsimulationparameters(self) #set default parameters
        #create two reactors based on the provided parameters
        if typ2 != "Empty" and T01 == -1:
            #for the gas of absorber surrounding HB or SV, create an initial dummy reactor to determine the initial temperature of the system, then create Reactor2 using the outer radius of Reactor 1.
            Reactor2_dummy =Reactor(typ2,ri2,ro2,delr2,l,dell,p02,h_abs2,s_abs2,mm_abs2,num_abs2,abs_type2,h_cat,T02,x02,rat2,T_amb,cat_typ2,k,dens,cp,diff,eps,tor,d2,w2,w_ins2,accum02,kabs2)
            setattr(self,'Reactor1',Reactor(typ1,ri1,ro1,delr1,l,dell,p01,h_abs1,s_abs1,mm_abs1,num_abs1,abs_type1,h_cat,Reactor2_dummy.T0,x01,rat1,T_amb,cat_typ1,k,dens,cp,diff,eps,tor,d1,w1,w_ins1,accum01,kabs1))
            setattr(self,'Reactor2',Reactor(typ2,getattr(self.Reactor1,'r')[-1],ro2,delr2,l,dell,p02,h_abs2,s_abs2,mm_abs2,num_abs2,abs_type2,h_cat,T02,x02,rat2,T_amb,cat_typ2,k,dens,cp,diff,eps,tor,d2,w2,w_ins2,accum02,kabs2))
        elif typ2 != "Empty":
            setattr(self,'Reactor1',Reactor(typ1,ri1,ro1,delr1,l,dell,p01,h_abs1,s_abs1,mm_abs1,num_abs1,abs_type1,h_cat,T01,x01,rat1,T_amb,cat_typ1,k,dens,cp,diff,eps,tor,d1,w1,w_ins1,accum01,kabs1))
            setattr(self,'Reactor2',Reactor(typ2,getattr(self.Reactor1,'r')[-1],ro2,delr2,l,dell,p02,h_abs2,s_abs2,mm_abs2,num_abs2,abs_type2,h_cat,T02,x02,rat2,T_amb,cat_typ2,k,dens,cp,diff,eps,tor,d2,w2,w_ins2,accum02,kabs2))
        elif T01 == -1 and typ1 != 'Abs':
            print("Error. Temperature needs to be specified for non-absorbent system")
        else:
            setattr(self,'Reactor1',Reactor(typ1,ri1,ro1,delr1,l,dell,p01,h_abs1,s_abs1,mm_abs1,num_abs1,abs_type1,h_cat,T01,x01,rat1,T_amb,cat_typ1,k,dens,cp,diff,eps,tor,d1,w1,w_ins1,accum01,kabs1)) 
            setattr(self,'Reactor2',Reactor(typ2,ri2,ro2,delr2,l,dell,p02,h_abs2,s_abs2,mm_abs2,num_abs2,abs_type2,h_cat,T02,x02,rat2,T_amb,cat_typ2,k,dens,cp,diff,eps,tor,d2,w2,w_ins2,accum02,kabs2))
        
    def updatesystem(self):
        """
        Update the state of the System by one time step.

        Returns
        -------
        None.

        """
        tHI1,tHO1,tTI1,tIF1,tGI1,tTIn1 = System.gett_keys(self,1) #get the keys for for Reactor 1 for each of the dictionaries describing the System parameters
        if self.Reactor2.type == "Empty": #if it is only a single reactor, only update Reactor 1
            self.Reactor1.update(self.delt,self.heat_inner1[tHI1],self.heat_outer1[tHO1],self.T_inner1[tTI1],self.gas_flow1,self.bound_cond1,self.imp_flow1[tIF1],self.gas_inlet1[tGI1],self.T_in1[tTIn1])
        else: #if two Reactor system, TInner of Reactor 2 is given by Reactor 1 and the HeatOuter of Reactor 1 given by HeatInner of Reactor 2
            tHI2,tHO2,tTI2,tIF2,tGI2,tTIn2 = System.gett_keys(self,2) #get the keys of Reactor 1
            self.Reactor2.update(self.delt,[],self.heat_outer2[tHO2],self.Reactor1.T[:,-1],self.gas_flow2,self.bound_cond2,self.imp_flow2[tIF2],self.gas_inlet2[tGI2],self.T_in2[tTIn2],self.Reactor1.w)
            self.Reactor1.update(self.delt,self.heat_inner1[tHI1],self.Reactor2.cond_inner,self.T_inner1[tTI1],self.gas_flow1,self.bound_cond1,self.imp_flow1[tIF1],self.gas_inlet1[tGI1],self.T_in1[tTIn1])
        self.t += self.delt
    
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
        while not stable:
            for i in tqdm.tqdm(range(iterate),desc="Iterating..."):
                System.updatesystem(self)
                stable = System.checkstable(self)
                if not stable:
                    break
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
            else:
                print(f"\nStability confirmed. Timestep set to {self.delt} minutes")
                self.Reactor1.initial()
                if self.Reactor2.type != "Empty":
                    self.Reactor2.initial()
                setattr(self,'t',0)
                print("\nReactor(s) returned to initial states")
            
    def checkstable(self):
        """
        Checks that the system is currently stable by checking that the system variables are within bounds.  

        Returns
        -------
        stable. Boolean.

        """
        stable = True #assume to start that it is stable, then check that the important variables are in the correct range. 
        if np.any(np.less(self.Reactor1.T,-30)) or np.any(np.greater(self.Reactor1.T,800)) or np.any(np.isnan(self.Reactor1.T)):
            print("\nError. Temperature bounds exceeded in Reactor 1")
            stable = False
        elif np.any(np.less(self.Reactor1.T_ins,-30)) or np.any(np.greater(self.Reactor1.T_ins,650)) or np.any(np.isnan(self.Reactor1.T_ins)):
            print("\nError. Insulation temperature bounds exceeded in Reactor 1")
            stable = False
        elif np.any(np.less(self.Reactor1.x,0)) or np.any(np.greater(self.Reactor1.x,1.0001)) or np.any(np.isnan(self.Reactor1.x)):
            print("\nError. Exceeded concentration bounds in Reactor 1")
            stable = False
        elif self.Reactor2.type != "Empty" and (np.any(np.less(self.Reactor2.T,25)) or np.any(np.greater(self.Reactor2.T,800)) or np.any(np.isnan(self.Reactor2.T))):
            print("\nError. Temperature bounds exceeded in Reactor 2")
            stable = False
        elif self.Reactor2.type != "Empty" and (np.any(np.less(self.Reactor2.T_ins,25)) or np.any(np.greater(self.Reactor2.T_ins,650)) or np.any(np.isnan(self.Reactor2.T_ins))):
            print("\nError. Temperature bounds exceeded in Reactor 2")
            stable = False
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
        
    def resettime(self,**kwargs):
        self.t = 0 # set time back to zero
        if hasattr(self,'recording'):
            del self.recording #remove the current recording of system variables
        for key,val in kwargs.items(): #iterate through the kwargs and assign to the object
            setattr(self,key,val)
    
    def runsystem(self,time = 1,delt_record = 0.1,record1 = [],record2 =[],progress =True):
        """
        Runs the system from its current state, updates and state, and records variables. 

        Parameters
        ----------
        time : numeric, optional
            Time for running the system in minutes. The default is 1.
        delt_record : numeric, optional
            Timestep for recording system variables. The default is 0.1.
        record1 : list of str, optional
            Variables to record in R1. The default is [].
        record2 : list of str, optional
            Variables to record in R2. The default is [].

        Returns
        -------
        None.

        """
        i_record = 0
        deli_record = round(delt_record/self.delt,0)
        if deli_record <= 0:
            print("Error. Record timestep smaller than system timestep")
            return
        if progress == True:
            for I in tqdm.tqdm(range(int(round(time/self.delt,0))),desc="Iterating..."):
                if i_record == 0 or i_record%deli_record == 0 or i_record == int(round(time/self.delt,0))-1:
                    System.recordsystem(self,record1,record2) #record the desired variables in the object
                System.updatesystem(self) #update System
                stable = System.checkstable(self) #check that the system is not unstable
                if not stable:
                    print("Error. System became unstable. Quiting system execution")
                    return 'Error'
                i_record += 1
            return ''
        else:
            for I in range(int(round(time/self.delt,0))):
                if i_record == 0 or i_record%deli_record == 0 or i_record == int(round(time/self.delt,0))-1:
                    System.recordsystem(self,record1,record2) #record the desired variables in the object
                System.updatesystem(self) #update System
                stable = System.checkstable(self) #check that the system is not unstable
                if not stable:
                    print("Error. System became unstable. Quiting system execution")
                    return 'Error'
                i_record += 1
            return ''
    
    def saverecording(self,name ='_'):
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
        setattr(self,name,pd.DataFrame(self.recording))
        
    def printrecording(self,name,filename):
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
        att = dir(self) #attributes of the System
        r1_attr = dir(self.Reactor1) #attributes of Reactor1
        r2_attr = dir(self.Reactor2) #attributes of Reactor2
        param = {} #initialize parameter dictionary
        for r1_A in r1_attr: #iterate through the Reactor 1 attributes
            if r1_A[0:2] != '__': #ignore methods
                if type(getattr(self.Reactor1,r1_A)) == list or type(getattr(self.Reactor1,r1_A)) == float or type(getattr(self.Reactor1,r1_A)) == int or type(getattr(self.Reactor1,r1_A)) == str:
                    param['Reactor1_'+r1_A] = [getattr(self.Reactor1,r1_A)] #if attribute is anything but dictionary, save as list in parameter dictionary
                elif type(getattr(self.Reactor1,r1_A)) == dict: #if attribute is dictionary
                    for k,v in getattr(self.Reactor1,r1_A).items(): #iterate through the keys of the dictionary
                        param['Reactor1_'+r1_A+'_'+str(k)] = [v] #add to the parameter dictionary
        for r2_A in r2_attr: # iterate through the Reactor 2 attributes
            if r2_A[0:2] != '__': #irgnore methods
                if type(getattr(self.Reactor2,r2_A)) == list or type(getattr(self.Reactor2,r2_A)) == float or type(getattr(self.Reactor2,r2_A)) == int or type(getattr(self.Reactor2,r2_A)) == str:
                    param['Reactor2_'+r2_A] = [getattr(self.Reactor2,r2_A)] #if attribute is anything but dictionary, save as list in parameter dictionary
                elif type(getattr(self.Reactor2,r2_A)) == dict: #if attribute is dictionary
                    for k,v in getattr(self.Reactor2,r2_A).items(): #iterate through the keys of the dictionary
                        param['Reactor2_'+r2_A+'_'+str(k)] = [v] #add to the parameter dictionary
        for a in att: #iterate through the System attributes
            if a[0:2] != '__': #ignore methods
                if type(getattr(self,a)) == list or type(getattr(self,a)) == float or type(getattr(self,a)) == int or type(getattr(self,a)) == str:
                    param[a] = [getattr(self,a)] #for attributes that aren't dictionaries, add to the parameter dictionary
        param_time = {} #initialize dicitonary for parameters which change over time
        max_len = 0 #used to keep track of the longest dictionary. All other dictionaries must be converted to the same length
        for a in att: #iterate through System attributes
            if a[0:2] !='__': #ignore methods
                if type(getattr(self,a)) == dict and a[0:3] != 'rec': #ignore recording dictionary
                    param_time[a.split('_')[-1]+'_time'] = [] #initialize list in dictionary for the time values
                    param_time[a.split('_')[-1]+'_value'] = [] #initialize list in dictionary for the value values
                    for k,v in getattr(self,a).items(): #iterate through the keys (times) in the dictionary
                        param_time[a.split('_')[-1]+'_time'] += [k] #add time 
                        param_time[a.split('_')[-1]+'_value'] += [v] #add value
                    max_len = max(max_len,len(param_time[a.split('_')[-1]+'_value'])) #record the maximum length
        for k,v in param_time.items():
            while len(param_time[k]) < max_len: #increase the length of the list untill it it the same length as the longest list
                param_time[k] += [[]]
        param_df = pd.DataFrame(param) #create Dataframe of the parameters
        param_time_df = pd.DataFrame(param_time) #create Dataframe of the parameters which change over time
                   
        vars_wpoints = [] #initialize list for point variables
        vars_wlists = [] #intialize list for list variables
        for n,contents in getattr(self,name).items(): #iterate through the saved recording (called by name) in the object
            if type(contents[0]) != list:
                vars_wpoints += [n] #add to point variables list
            else:
                vars_wlists += [n] #add to list variables list
        results_spatial = {} #intialize dictionary of spatially dependent results
        for v in vars_wlists:  #iterate through the list variables
            results_spatial[v] = {} #intialize dictionary entry as dictionary
            results_spatial[v]['time'] = getattr(self,name)['time'].tolist() #add time to the dictionary keys and extract time from recording
            data = getattr(self,name)[v].tolist() #get data for the variable and convert to list
            for c in range(len(data[0])): #for each of the columns
                results_spatial[v][str(c)] = [] #initialize list
                for r in range(len(data)): #iterate through each row
                    results_spatial[v][str(c)] += [data[r][c]] #fill list with data
        results_spatial_df = {} #initialize spatially dependent results dictionary
        for v in vars_wlists: #add each of the spatially dependent results to the dictionary as a Dataframe
            results_spatial_df[v] = pd.DataFrame(results_spatial[v])
        with pd.ExcelWriter(filename) as writer: #write the Dataframes to an excel file
            param_df.transpose().to_excel(writer,sheet_name='Parameters')
            param_time_df.to_excel(writer,sheet_name ='Time Parameters')
            getattr(self,name).to_excel(writer,sheet_name = 'Results',columns=vars_wpoints)
            for k,df in results_spatial_df.items():
                if len(k) >= 31:
                    pieced = k.split(' ')
                    for i,p in enumerate(k.split(' ')):
                        pieced[i] = p[0:7]
                    k = " ".join(pieced)
                df.to_excel(writer,sheet_name=k)
         
    
    def recordsystem(self,record1=[],record2=[]):
        """
        Record a timepoint to the Record dictionary.

        Parameters
        ----------
        record1 : list of str, optional
            Variables to be saved from Reactor 1. The default is [].
        record2 : list of str, optional
            Variables to be save from Reactor 2. The default is [].
        Variable options:
        Concentration N2/H2/NH3 Axial/Radial XX%
        Average Concentration N2/H2/NH3 Axial/Radial XX%
        Average Flow N2/H2/NH3 In/Out
        Temperature Axial/Radial XX% (includes wall)
        Average Temperature Axial/Radial XX% (excludes wall)
        Average Temperature
        Conduction Inside/Outside
        Total Conduction Inside/Outside
        Net Heat Flow
        Average Reaction/Absorption Axial/Radial XX%
        Total Reaction/Absorption
        Total Heat Load
        Accum Axial/Radial XX%
        Average Accum Axial/Radial XX%
        Total Accum
        

        Returns
        -------
        None.

        """
        if hasattr(self,'recording'):
            pass
        else:
            self.recording = {}
        if 'time' in self.recording:
            pass
        else:
            self.recording['time'] = []
        self.recording['time'] += [self.t]    
        for reactor in ['1','2']:
            if reactor == '1':
                record = record1
            elif reactor == '2':
                record = record2
            for v in record:
                tHI,tHO,tTI,tIF,tGI,tTIn = System.gett_keys(self,int(reactor))
                if v+'_R'+reactor in self.recording:
                    pass
                else:
                    self.recording[v+'_R'+reactor] = []
                if v[0:4] == 'Conc' or v[0:9] == 'Average C': #recording concentrations in mole fraction
                    if v.split(' ')[-2] == 'Axial':
                        nr = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nr))
                        if nr >= 1:
                            nr -= 1
                        if v.split(' ')[0] == 'Concentration':
                            if v.split(' ')[-3] == 'N2':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'x')[0,:,nr].tolist()]
                            elif v.split(' ')[-3] == 'H2':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'x')[1,:,nr].tolist()]
                            elif v.split(' ')[-3] == 'NH3':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'x')[2,:,nr].tolist()]
                        elif v.split(' ')[0] == 'Average':
                            if v.split(' ')[-3] == 'N2':
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'x')[0,:,nr])]
                            elif v.split(' ')[-3] == 'H2':
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'x')[1,:,nr])]
                            elif v.split(' ')[-3] == 'NH3':
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'x')[2,:,nr])]
                    elif v.split(' ')[-2] == 'Radial':
                        nl = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nl))
                        if nl >= 1:
                            nl -= 1
                        if v.split(' ')[0] == 'Concentration':
                            if v.split(' ')[-3] == 'N2':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'x')[0,nl,:].tolist()]
                            elif v.split(' ')[-3] == 'H2':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'x')[1,nl,:].tolist()]
                            elif v.split(' ')[-3] == 'NH3':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'x')[2,nl,:].tolist()]
                        elif v.split(' ')[0] == 'Average':
                            r = getattr(getattr(self,'Reactor'+reactor),'r')
                            weight = np.array([r[i+1]**2-r[i]**2 for i in range(getattr(getattr(self,'Reactor'+reactor),'nr'))])
                            if v.split(' ')[-3] == 'N2':
                                self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'x')[0,nl,:]*(weight/(r[-2]**2-r[0]**2)))]
                            elif v.split(' ')[-3] == 'H2':
                                self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'x')[1,nl,:]*(weight/(r[-2]**2-r[0]**2)))]
                            elif v.split(' ')[-3] == 'NH3':
                                self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'x')[2,nl,:]*(weight/(r[-2]**2-r[0]**2)))]
                    
                elif v[0:4] == 'Temp' or v[0:9] == 'Average T': #recording temperatures in celsius
                    if v.split(' ')[-2] == 'Axial':
                        nr = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nr))
                        if nr >= 1:
                            nr -= 1
                        if v.split(' ')[0] == 'Temperature':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'T')[:,nr].tolist()]
                        elif v.split(' ')[0] == 'Average':
                            self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'T')[:,nr])]
                    elif v.split(' ')[-2] == 'Radial':
                        nl = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nl))
                        if nl >= 1:
                            nl -= 1
                        if v.split(' ')[0] == 'Temperature':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'T')[nl,:].tolist()]
                        elif v.split(' ')[0] == 'Average':
                            r = getattr(getattr(self,'Reactor'+reactor),'r')
                            weight = np.array([r[i+1]**2-r[i]**2 for i in range(getattr(getattr(self,'Reactor'+reactor),'nr'))])
                            self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'T')[nl,:-1]*(weight/(r[-2]**2-r[0]**2)))] #weighted by the volume in the discretization
                    else: #case of Average Temperature
                        r = getattr(getattr(self,'Reactor'+reactor),'r')
                        weight = np.array([r[i+1]**2-r[i]**2 for i in range(getattr(getattr(self,'Reactor'+reactor),'nr'))])
                        self.recording[v+'_R'+reactor] += [np.mean(np.array([np.sum(getattr(getattr(self,'Reactor'+reactor),'T')[nl,:-1]*(weight/(r[-2]**2-r[0]**2))) for nl in range(getattr(self,'Reactor'+reactor).nl)]))] #weighted by the volume in the discretization
                        
                    
                elif v[0:10] == 'Average Re' or v[0:10] == 'Average Ab': #record average reaction rate or absorption rate in mole per min per mass catalyst/absorbent
                    if v.split(' ')[-2] == 'Axial':
                        nr = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nr))
                        if nr >= 1:
                            nr -= 1
                        if v.split(' ')[1] == 'Reaction':
                            if getattr(getattr(self,'Reactor'+reactor),'m_cat_total') == 0:
                                self.recording[v+'_R'+reactor] += ['Error']
                            else:
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'rate_cat')[:,nr])/getattr(getattr(self,'Reactor'+reactor),'m_cat')[nr]]
                        elif v.split(' ')[1] == 'Absorption':
                            if getattr(getattr(self,'Reactor'+reactor),'m_abs_total') == 0:
                                self.recording[v+'_R'+reactor] += ['Error']
                            else:
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'rate_abs')[:,nr])/getattr(getattr(self,'Reactor'+reactor),'m_abs')[nr]]
                    elif v.split(' ')[-2] == 'Radial':
                        nl = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nl))
                        if nl >= 1:
                            nl -= 1
                        if v.split(' ')[1] == 'Reaction':
                            if getattr(getattr(self,'Reactor'+reactor),'m_cat_total') == 0:
                                self.recording[v+'_R'+reactor] += ['Error']
                            else:
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'rate_cat')[nl,:]/np.array(getattr(getattr(self,'Reactor'+reactor),'m_cat')))]
                        elif v.split(' ')[1] == 'Absorption':
                            if getattr(getattr(self,'Reactor'+reactor),'m_abs_total') == 0:
                                self.recording[v+'_R'+reactor] += ['Error']
                            else:
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'rate_abs')[nl,:]/np.array(getattr(getattr(self,'Reactor'+reactor),'m_abs')))]
                
                elif v[0:4] == 'Cond' or v[0:7] == 'Total C': #record conduction on inner or outer boundaries in Joule per min
                    if v.split(' ')[-1] == 'Inside':
                        if v[0:5] == 'Total':
                            self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'cond')[0,:-1,0])]
                        elif v[0:4] == 'Cond':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'cond')[0,:-1,0].tolist()]
                    elif v.split(' ')[-1] == "Outside":
                        if v[0:5] == 'Total':
                            self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'cond')[0,:-1,-1])]
                        elif v[0:4] == 'Cond':
                            self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'cond')[0,:-1,-1].tolist()]
                
                elif v[0:8] == 'Total Re' or v[0:8] == 'Total Ab': #record total reaction or absorption in mole per minute
                    if v.split(' ')[-1] == 'Reaction':
                        self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'rate_cat'))]
                    elif v.split(' ')[-1] == 'Absorption':
                        self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'rate_abs'))]
                
                elif v[0:7] == 'Total H': #record the total heat load of the reactor in Joule per minute
                    self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'rate_cat')*getattr(getattr(self,'Reactor'+reactor),'h')) + np.sum(getattr(getattr(self,'Reactor'+reactor),'rate_abs')*getattr(getattr(self,'Reactor'+reactor),'ha'))]
                
                elif v[0:5] == 'Accum' or v[0:10] == 'Average Ac': #record the fraction accumulation of ammonia in the absorbent
                    if getattr(getattr(self,'Reactor'+reactor),'m_abs_total') == 0:
                        self.recording[v+'_R'+reactor] += ['Error']
                    else:
                        if v.split(' ')[-2] == 'Axial':
                            nr = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nr))
                            if nr >= 1:
                                nr -= 1
                            if v.split(' ')[0] == 'Accum':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'accum')[:,nr].tolist()]
                            elif v.split(' ')[0] == 'Average':
                                self.recording[v+'_R'+reactor] += [np.mean(getattr(getattr(self,'Reactor'+reactor),'accum')[:,nr])]
                        elif v.split(' ')[-2] == 'Radial':
                            nl = int(round((float(v.split(' ')[-1].split('%')[0])/100) * getattr(self,'Reactor'+reactor).nl))
                            if nl >= 1:
                                nl -= 1
                            if v.split(' ')[0] == 'Accum':
                                self.recording[v+'_R'+reactor] += [getattr(getattr(self,'Reactor'+reactor),'accum')[nl,:].tolist()]
                            elif v.split(' ')[0] == 'Average':
                                self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'accum')[nl,:]*(np.array(getattr(getattr(self,'Reactor'+reactor),'m_abs'))/np.sum(np.array(getattr(getattr(self,'Reactor'+reactor),'m_abs')))))]
                
                elif v[0:8] == 'Total Ac': #record the total accumulation in the absorbent
                    if getattr(getattr(self,'Reactor'+reactor),'m_abs_total') == 0:
                        self.recording[v+'_R'+reactor] += ['Error']
                    else:
                        self.recording[v+'_R'+reactor] += [np.sum(np.array([np.sum(getattr(getattr(self,'Reactor'+reactor),'accum')[i,:]*(np.array(getattr(getattr(self,'Reactor'+reactor),'m_abs'))/getattr(getattr(self,'Reactor'+reactor),'m_abs_total'))) for i in range(getattr(getattr(self,'Reactor'+reactor),'nl'))]))]
                
                elif v[0:3] == 'Net': #record heat flow
                    if getattr(self,'gas_flow'+reactor) == 'Axial':
                        self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'heat_move')[1,0,:])-np.sum(getattr(getattr(self,'Reactor'+reactor),'heat_move')[1,-1,:])]
                    elif getattr(self,'gas_flow'+reactor) == 'Radial':
                        self.recording[v+'_R'+reactor] += [np.sum(getattr(getattr(self,'Reactor'+reactor),'heat_move')[0,:,0])-np.sum(getattr(getattr(self,'Reactor'+reactor),'heat_move')[0,:,-1])]
                
                elif v[0:9] == 'Average F': #record inlet and outlet flows in mole per min
                    if v.split(' ')[-1] == 'In' and getattr(self,'imp_flow'+reactor)[tIF] != 0:
                        if getattr(self,'imp_flow'+reactor)[tIF] > 0:
                            if v.split(' ')[-2] == 'N2':
                                self.recording[v+'_R'+reactor] += [getattr(self,'imp_flow'+reactor)[tIF] * getattr(self,'gas_inlet'+reactor)[tGI][0]]
                            elif v.split(' ')[-2] == 'H2':
                                self.recording[v+'_R'+reactor] += [getattr(self,'imp_flow'+reactor)[tIF] * getattr(self,'gas_inlet'+reactor)[tGI][1]]
                            elif v.split(' ')[-2] == 'NH3':
                                self.recording[v+'_R'+reactor] += [getattr(self,'imp_flow'+reactor)[tIF] * getattr(self,'gas_inlet'+reactor)[tGI][2]]
                        elif getattr(self,'imp_flow'+reactor)[tIF] < 0:
                            if getattr(self,'bound_cond'+reactor) == "Inside/Top":
                                ind = -1 
                                mult = -1 
                            elif getattr(self,'bound_cond'+reactor) == "Outside/Bottom":
                                ind = 0
                                mult = 1
                            if getattr(self,'gas_flow'+reactor) == "Axial":
                                if v.split(' ')[-2] == 'N2':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult * getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[0,ind,:]))]
                                elif v.split(' ')[-2] == 'H2':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[1,ind,:]))]
                                elif v.split(' ')[-2] == 'NH3':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[2,ind,:]))]
                            elif getattr(self,'gas_flow'+reactor) == 'Radial':
                                if v.split(' ')[-2] == 'N2':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[0,:,ind]))]
                                elif v.split(' ')[-2] == 'H2':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[1,:,ind]))]
                                elif v.split(' ')[-2] == 'NH3':
                                    self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[2,:,ind]))]
                    elif v.split(' ')[-1] == 'Out' and getattr(self,'imp_flow'+reactor)[tIF] != 0:
                        if (getattr(self,'bound_cond'+reactor) == "Inside/Top" and getattr(self,'imp_flow'+reactor)[tIF] > 0) or (getattr(self,'bound_cond'+reactor) == "Outside/Bottom" and getattr(self,'imp_flow'+reactor)[tIF] < 0):
                            ind = -1 
                            mult = 1
                        elif (getattr(self,'bound_cond'+reactor) == "Inside/Top" and getattr(self,'imp_flow'+reactor)[tIF] < 0) or (getattr(self,'bound_cond'+reactor) == "Outside/Bottom" and getattr(self,'imp_flow'+reactor)[tIF] > 0):
                            ind = 0
                            mult = -1
                        if getattr(self,'gas_flow'+reactor) == "Axial":
                            if v.split(' ')[-2] == 'N2':
                                self.recording[v+'_R'+reactor] += [np.sum((mult * getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[0,ind,:]))]
                            elif v.split(' ')[-2] == 'H2':
                                self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[1,ind,:]))]
                            elif v.split(' ')[-2] == 'NH3':
                                self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[2,ind,:]))]
                        elif getattr(self,'gas_flow'+reactor) == 'Radial':
                            if v.split(' ')[-2] == 'N2':
                                self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[0,:,ind]))]
                            elif v.split(' ')[-2] == 'H2':
                                self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[1,:,ind]))]
                            elif v.split(' ')[-2] == 'NH3':
                                self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[2,:,ind]))]
                    elif getattr(self,'imp_flow'+reactor)[tIF] == 0:
                        if getattr(self,'bound_cond'+reactor) == "Inside/Top":
                            ind = -1 
                            mult = 1
                        elif getattr(self,'bound_cond'+reactor) == "Outside/Bottom":
                            ind = 0
                            mult = -1
                        if getattr(self,'gas_flow'+reactor) == 'Radial':
                            flow = getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind]
                            if (np.mean(flow) >= 0 and ind == 0) or (np.mean(flow) < 0 and ind == -1):
                                if v.split(' ')[-1] == 'In':
                                    if v.split(' ')[-2] == 'N2':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[0,:,ind]))]
                                    elif v.split(' ')[-2] == 'H2':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[1,:,ind]))]
                                    elif v.split(' ')[-2] == 'NH3':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[2,:,ind]))]
                                elif v.split(' ')[-1] == 'Out':
                                    self.recording[v+'_R'+reactor] += [0]
                            elif (np.mean(flow) < 0 and ind == 0) or (np.mean(flow) >= 0 and ind == -1):
                                if v.split(' ')[-1] == 'Out':
                                    if v.split(' ')[-2] == 'N2':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[0,:,ind]))]
                                    elif v.split(' ')[-2] == 'H2':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[1,:,ind]))]
                                    elif v.split(' ')[-2] == 'NH3':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[0,:-1,ind] *getattr(getattr(self,'Reactor'+reactor),'x')[2,:,ind]))]
                                elif v.split(' ')[-1] == 'In':
                                    self.recording[v+'_R'+reactor] += [0]
                        elif getattr(self,'gas_flow'+reactor) == 'Axial':
                            flow = getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1]
                            if (np.mean(flow) >= 0 and ind == 0) or (np.mean(flow) < 0 and ind == -1):
                                if v.split(' ')[-1] == 'In':
                                    if v.split(' ')[-2] == 'N2':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[0,ind,:]))]
                                    elif v.split(' ')[-2] == 'H2':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[1,ind,:]))]
                                    elif v.split(' ')[-2] == 'NH3':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[2,ind,:]))]
                                elif v.split(' ')[-1] == 'Out':
                                    self.recording[v+'_R'+reactor] += [0]
                            elif (np.mean(flow) < 0 and ind == 0) or (np.mean(flow) >= 0 and ind == -1):
                                if v.split(' ')[-1] == 'Out':
                                    if v.split(' ')[-2] == 'N2':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[0,ind,:]))]
                                    elif v.split(' ')[-2] == 'H2':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[1,ind,:]))]
                                    elif v.split(' ')[-2] == 'NH3':
                                        self.recording[v+'_R'+reactor] += [np.sum((mult *getattr(getattr(self,'Reactor'+reactor),'conv')[1,ind,:-1] *getattr(getattr(self,'Reactor'+reactor),'x')[2,ind,:]))]
                                elif v.split(' ')[-1] == 'In':
                                    self.recording[v+'_R'+reactor] += [0]
                
                
            
    def gett_keys(self,reactor):
        """
        Get the time value for the keys in the dictionaries of system conditions. 

        Parameters
        ----------
        R : int (1 or 2)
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
        
    def setsimulationparameters(self,heat_inner1={0:[]},
                                heat_inner2={0:[]},
                                heat_outer1={0:[]},
                                heat_outer2={0:[]},
                                T_inner1={0:[]},
                                T_inner2={0:[]},
                                imp_flow1={0:[]},
                                imp_flow2={0:[]},
                                gas_inlet1={0:[0,0,0]},
                                gas_inlet2={0:[0,0,0]},
                                T_in1={0:[]},
                                T_in2={0:[]},
                                gas_flow1='Axial',
                                gas_flow2='Axial',
                                bound_cond1='Inside/Top',
                                bound_cond2='Inside/Top'):
        """
        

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
            self.gas_inlet1 = {0:gas_inlet1}
        elif type(gas_inlet1) == dict: 
            self.gas_inlet1 = gas_inlet1
        else:
            print("gas_inlet1 not compatible data type")
        if type(gas_inlet2) == list:
            self.gas_inlet2 = {0:gas_inlet2}
        elif type(gas_inlet2) == dict: 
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

    def save(self,name):
        """
        Saves the system as a pkl file. 

        Returns
        -------
        None.

        """
        import pickle
        with open(name+'.pkl','wb') as file:
            pickle.dump(self,file)
    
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