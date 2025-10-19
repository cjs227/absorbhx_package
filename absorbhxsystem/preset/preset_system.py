# -*- coding: utf-8 -*-
"""
Created on Sat Feb 22 17:50:40 2025

@author: cjs227
"""
from ..base_system import System

class SingleVesselwAbsorber(System):
    def __init__(self,name,description="",delt = 0.0001,ri = 0,ro = 10,ro2=15,delr1 = 0.2,delr2 = 0.1,w1 = -1,w2 = -1,w_ins=-1,d1 = 0.5,d2 = 0.5,
                 l = 30,dell = 0.4,p01 = 50,T01 = -1,x01 = [0.245,0.735,0.02],p02 = -1,T02 = -1, x02 = [0,0,1],T_amb = 25,cat_typ='Fe',rat = 1,h_cat = 45900,
                 heat_inner = {0:[]},heat_outer = {0:[]},T_inner ={0:[]},gas_flow1 = "Radial",bound_cond1 = "Outside/Bottom",imp_flow1 = {0:0},gas_inlet1={0:[0.25,0.75,0]},T_in1 = {0:-1},
                 gas_flow2 = "Radial", bound_cond2 = "Inside/Top",imp_flow2={0:0},gas_inlet2 = {0:[0,0,1]},T_in2 = {0:30},
                 h_abs1 = 0, s_abs1 = 0, mm_abs1 = 0, num_abs1 = 0, abs_type1 = 'MnCl2(0-1)',accum01 = 0,
                 h_abs2 = 0, s_abs2 = 0, mm_abs2 = 0, num_abs2 = 0, abs_type2 = 'MnCl2(1-2)',accum02 = 1,
                 k={'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024},
                 dens={'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025},
                 cp={'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8},
                 diff=0.5,eps=0.4,tor=3,
                 kabs1={'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000},
                 kabs2={'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000}):
        """
        Initialize Single-Vessel system with absorbent annulus

        Parameters
        ----------
        name : str
            name of system.
        description : str, optional
            Info about system. The default is "".
        delt : numeric, optional
            Timestep in min for iterating the system. The default is 0.0001.
        ri : numeric, optional
            Inner radius of HB in cm. The default is 0.
        ro : numeric, optional
            Outer radius of HB in cm. The default is 10.
        ro2 : numeric, optional
            Outer radius of Absorber in cm. The defulat is 15.
        delr1 : numeric, optional
            Size of radial step in Reactor 1. The default is 0.2.
        delr2 : numeric, optional
            Size of radial step in Reactor 2. The default is 0.1.
        w1 : numeric, optional
            Wall width of Reactor 1 in cm. The default is -1 (det. in code).
        w2 : numeric, optional
            Wall width of Reactor 2 in cm. The default is -1 (det. in code).
        w_ins : numeric, optional
            Insulation thickness. The default is -1 (det. in code).
        d1 : numeric, optional
            Particle diameter Reactor 1. The default is 0.5.
        d2 : numeric, optional
            Particle diameter Reactor 2. The default is 0.5.
        l : numeric, optional
            Length of reactor. The default is 30.
        dell : numeric, optional
            Axial length step. The default is 0.4.
        p01 : numeric, optional
            Inital pressure in bar. The default is 200. 
        T01 : numeric, optional
            Initial temperature in C. The default is -1. 
        x01 : numeric list, optional
            Initial concentration. The default is [0.245,0.735,0.02].
        p02 : numeric, optional
            Inital pressure in bar. The default is -1. 
        T02 : numeric, optional
            Initial temperature in C. The default is -1. 
        x01 : numeric list, optional
            Initial concentration. The default is [0,0,1].
        T_amb : numeric, optional
            Ambient temperature. The default is 25.
        cat_typ : str, optional
            Haber-Bosch catalst. The default is "Fe"
        heat_inner : dict, optional
            Inner heat flux f(time). The default is {0:[]}.
        heat_outer : dict, optional
            Outer heat flux f(time). The default is {0:[]}.
        T_inner : dict, optional
            Inner temperature f(time). The default is {0:[]}.
        gas_flow1 : str, optional
            Type of gas flow. The default is "Axial".
        bound_cond1 : str, optional
            Type of boundary condition. The default is "Inside/Top".
        imp_flow1 : dict, optional
            Imposed gas flow in mol/min. The default is {0:50}.
        gas_inlet1 : dict, optional
            Gas inlet conc f(time). The default is {0:[0.245,0.735,0.02]}.
        T_in1 : dict, optional
            Inlet gas T f(time). The default is {0:-1}. (det. by T0)
        gas_flow2 : str, optional
            Type of gas flow. The default is "Radial".
        bound_cond2 : str, optional
            Type of boundary condition. The default is "Outside/Bottom".
        imp_flow1 : dict, optional
            Imposed gas flow in mol/min. The default is {0:0}.
        gas_inlet2 : dict, optional
            Gas inlet conc f(time). The default is {0:[0,0,1]}.
        T_in2 : dict, optional
            Inlet gas T f(time). The default is {0:30}.
        h_abs1 : numeric, optional
            Enthalpy of absorption in SV. Default is 0.
        s_abs1 : numeric, optional
            Entropy of absorption in SV. Default is 0.
        mm_abs1 : numeric, optional
            Molar mass of absorbent in SV. Default is 0. 
        abs_type1: str, optional
            Identity of absorbent in SV. Default is 'MnCl2(0-1)'
        accum01: numeric, optional
            Initial mole fraction capacity in SV. Default 0. 
        h_abs2 : numeric, optional
            Enthalpy of absorption in Abs. Default is 0.
        s_abs2 : numeric, optional
            Entropy of absorption in Abs. Default is 0.
        mm_abs2 : numeric, optional
            Molar mass of absorbent in Abs. Default is 0. 
        abs_type2: str, optional
            Identity of absorbent in Abs. Default is 'MnCl2(1-2)'
        accum02: numeric, optional
            Initial mole fraction capacity in Abs. Default 1. 
        k : dict, optional
            Thermal conductivities. The default is {'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024}.
        dens : dict, optional
            Densities. The default is {'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025}.
        cp : dict, optional
            Heat capacities. The default is {'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8}.
        diff : numeric, optional
            Diffusion coefficient. The default is 0.5.
        eps : numeric, optional
            Void fraction. The default is 0.4.
        tor : numeric, optional
            Tortuosity. The default is 3.
        kabs1 : dict, optional
            Kinetic parameters for absorption/desorption in SV. The default is {'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000}.
        kabs2 : dict, optional
            Kinetic parameters for absorption/desorption in Abs. The default is {'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000}.

        Returns
        -------
        None.

        """
        super().__init__(name=name,description=description,delt=delt,typ1='SV',typ2 = 'Abs',ri1=ri,Rro1=ro,ro2 = ro2,delr1 = delr1,delr2 = delr2,w1 = w1,w2 = w2,wIns1 = 0,w_ins2 = w_ins,d1 = d1,d2 = d2,
                         l=l,dell=dell,p01=p01,T01=T01,x01=x01,p02=p02,T02=T02,x02=x02,T_amb = T_amb,cat_typ1 = cat_typ,rat1 = rat,h_cat = h_cat,
                         h_abs1 = h_abs1,s_abs1=s_abs1,mm_abs1 = mm_abs1,num_abs1 = num_abs1,abs_type1 = abs_type1,accum01=accum01,
                         h_abs2 = h_abs2,s_abs2=s_abs2,mm_abs2 = mm_abs2,num_abs2 = num_abs2,abs_type2 = abs_type2,accum02=accum02,
                         k=k,
                         dens=dens,
                         cp=cp,
                         diff=diff,eps=eps,tor=tor,
                         kabs1 = kabs1,
                         kabs2 = kabs2)
        super().setsimulationparameters(heat_inner1=heat_inner,heat_outer2=heat_outer,T_inner1=T_inner,imp_flow1=imp_flow1,imp_flow2=imp_flow2,gas_inlet1=gas_inlet1,gas_inlet2=gas_inlet2,T_in1=T_in1,T_in2=T_in2,gas_flow1=gas_flow1,gas_flow2=gas_flow2,bound_cond1=bound_cond1,bound_cond2=bound_cond2)

class HaberBoschwAbsorber(System):
    def __init__(self,name,description="",delt = 0.0001,ri = 0,ro = 10,ro2=15,delr1 = 0.2,delr2 = 0.1,w1 = -1,w2 = -1,w_ins=-1,d1 = 0.5,d2 = 0.1,
                 l = 30,dell = 0.4,p01 = 200,T01 = -1,x01 = [0.245,0.735,0.02],p02 = -1,T02 = -1, x02 = [0,0,1],T_amb = 25,cat_typ='Fe',
                 heat_inner = {0:[]},heat_outer = {0:[]},T_inner ={0:[]},gas_flow1 = "Axial",bound_cond1 = "Inside/Top",imp_flow1 = {0:50},gas_inlet1={0:[0.245,0.735,0.02]},T_in1 = {0:-1},
                 gas_flow2 = "Radial", bound_cond2 = "Inside/Top",imp_flow2={0:0},gas_inlet2 = {0:[0,0,1]},T_in2 = {0:30},
                 h_abs = 0, s_abs = 0, mm_abs = 0, num_abs = 0, abs_type = 'MnCl2(1-2)',accum0 = 1,
                 k={'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024},
                 dens={'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025},
                 cp={'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8},
                 diff=0.5,eps=0.4,tor=3,
                 kabs={'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000}):
        """
        Initialize the Haber Bosch reactor with absorbent annulus

        """
        super().__init__(name=name,description=description,delt=delt,typ1='HB',typ2 = 'Abs',ri1=ri,ro1=ro,ro2 = ro2,delr1 = delr1,delr2 = delr2,w1 = w1,w2 = w2,w_ins1 = 0,w_ins2 = w_ins,d1 = d1,d2 = d2,
                         l=l,dell=dell,p01=p01,T01=T01,x01=x01,p02=p02,T02=T02,x02=x02,T_amb = T_amb,cat_typ1 = cat_typ,
                         h_abs2 = h_abs,s_abs2=s_abs,mm_abs2 = mm_abs,num_abs2 = num_abs,abs_type2 = abs_type,accum02=accum0,
                         k=k,
                         dens=dens,
                         cp=cp,
                         diff=diff,eps=eps,tor=tor,
                         kabs2 = kabs)
        super().setsimulationparameters(heat_inner1=heat_inner,heat_outer2=heat_outer,T_inner1=T_inner,imp_flow1=imp_flow1,imp_flow2=imp_flow2,gas_inlet1=gas_inlet1,gas_inlet2=gas_inlet2,T_in1=T_in1,T_in2=T_in2,gas_flow1=gas_flow1,gas_flow2=gas_flow2,bound_cond1=bound_cond1,bound_cond2=bound_cond2)

class FlowAbsorber(System):
    def __init__(self,name,description="",delt = 0.0001,ri = 0,ro = 10,delr = 0.2,w = -1,w_ins=-1,d = 0.5,
                 l = 30,dell = 0.4,p0 = 4,T0 = 350,x0 = [0.9999,0,0.0001],T_amb = 25,
                 heat_inner = {0:[]},heat_outer = {0:[]},T_inner ={0:[]},gas_flow = "Axial",bound_cond = "Inside/Top",imp_flow = {0:10},gas_inlet={0:[0.5,0,0.5]},T_in = {0:-1},
                 h_abs = 0, s_abs = 0, mm_abs = 0, num_abs = 0, abs_type = 'MnCl2(0-1)',accum0 = 0,
                 k={'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024},
                 dens={'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025},
                 cp={'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8},
                 diff=0.5,eps=0.4,tor=3,
                 kabs={'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000}):
        """
        Initialize flow absorber system

        """
        super().__init__(name=name,description=description,delt=delt,typ1='Abs',ri1=ri,ro1=ro,delr1 = delr,w1 = w,w_ins1 = w_ins,d1 = d,
                         l=l,dell=dell,p01=p0,T01=T0,x01=x0,T_amb = T_amb,
                         h_abs1 = h_abs,s_abs1=s_abs,mm_abs1 = mm_abs,num_abs1 = num_abs,abs_type1 = abs_type,accum01=accum0,
                         k=k,
                         dens=dens,
                         cp=cp,
                         diff=diff,eps=eps,tor=tor,
                         kabs1 = kabs)
        super().setsimulationparameters(heat_inner1=heat_inner,heat_outer1=heat_outer,T_inner1=T_inner,imp_flow1=imp_flow,gas_inlet1=gas_inlet,T_in1=T_in,gas_flow1=gas_flow,bound_cond1=bound_cond)


class HeatAbsorber(System):
    def __init__(self,name,description="",delt = 0.0001,ri = 1,ro = 10,delr = 0.2,w = -1,w_ins=-1,d = 0.5,
                 l = 30,dell = 0.4,p0 = -1,T0 = -1,x0 = [0,0,1],T_amb = 25,
                 heat_inner = {0:[1000]},heat_outer = {0:[]},T_inner ={0:[]},gas_flow = "Axial",bound_cond = "Inside/Top",imp_flow = {0:0},gas_inlet={0:[0,0,1]},T_in = {0:30},
                 h_abs = 0, s_abs = 0, mm_abs = 0, num_abs = 0, abs_type = 'MnCl2(1-2)',accum0 = 1,
                 k={'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024},
                 dens={'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025},
                 cp={'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8},
                 diff=0.5,eps=0.4,tor=3,
                 kabs={'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000}):
        """
        Initialize Absorber for heat storage

        """
        super().__init__(name=name,description=description,delt=delt,typ1='Abs',ri1=ri,ro1=ro,delr1 = delr,w1 = w,w_ins1 = w_ins,d1 = d,
                         l=l,dell=dell,p01=p0,T01=T0,x01=x0,T_amb = T_amb,
                         h_abs1 = h_abs,s_abs1=s_abs,mm_abs1 = mm_abs,num_abs1 = num_abs, abs_type1 = abs_type,accum01=accum0,
                         k=k,
                         dens=dens,
                         cp=cp,
                         diff=diff,eps=eps,tor=tor,
                         kabs1 = kabs)
        super().setsimulationparameters(heat_inner1=heat_inner,heat_outer1=heat_outer,T_inner1=T_inner,imp_flow1=imp_flow,gas_inlet1=gas_inlet,T_in1=T_in,gas_flow1=gas_flow,bound_cond1=bound_cond)


class SingleVessel(System):
    def __init__(self,name,description="",delt = 0.0001,ri = 0,ro = 10,delr = 0.2,w = -1,w_ins=-1,d = 0.5,
                 l = 30,dell = 0.4,p0 = 50,T0 = 340,h_cat = 45900,x0 = [0.245,0.735,0.02],cat_typ = 'Fe',T_amb = 25,rat = 1,
                 heat_inner = {0:[]},heat_outer = {0:[]},T_inner ={0:[]},gas_flow = "Radial",bound_cond = "Outside/Bottom",imp_flow = {0:0},gas_inlet={0:[0.25,0.75,0.0]},T_in = {0:30},
                 h_abs = 0, s_abs = 0, mm_abs = 0, num_abs = 0, abs_type = 'MnCl2(0-1)',accum0 = 0,
                 k={'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024},
                 dens={'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025},
                 cp={'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8},
                 diff=0.5,eps=0.4,tor=3,
                 kabs={'kabs':1E5,'Eaabs':60000,'kdes':1E5,'Eades':60000}):
        """
        Initialize Single-Vessel system

        """
        super().__init__(name=name,description=description,delt=delt,typ1='SV',ri1=ri,ro1=ro,delr1 = delr,w1 = w,w_ins1 = w_ins,d1 = d,
                         l=l,dell=dell,p01=p0,T01=T0,h_cat=h_cat,x01=x0,cat_typ1=cat_typ,T_amb = T_amb,rat1 = rat,
                         h_abs1 = h_abs,s_abs1=s_abs,mm_abs1 = mm_abs,num_abs1 = num_abs, abs_type1 = abs_type,accum01=accum0,
                         k=k,
                         dens=dens,
                         cp=cp,
                         diff=diff,eps=eps,tor=tor,
                         kabs1 = kabs)
        super().setsimulationparameters(heat_inner1=heat_inner,heat_outer1=heat_outer,T_inner1=T_inner,imp_flow1=imp_flow,gas_inlet1=gas_inlet,T_in1=T_in,gas_flow1=gas_flow,bound_cond1=bound_cond)

class HaberBosch(System):
    def __init__(self,name,description="",delt = 0.0001,ri = 0,ro = 10,delr = 0.2,w = -1,w_ins = -1,d = 0.5, 
                  l = 30,dell = 0.4,p0 = 200,T0 = 400,h_cat = 45900,x0 = [0.245,0.735,0.02],cat_typ = "Fe",T_amb=25,
                  heat_inner = {0:[]},heat_outer = {0:[]},T_inner ={0:[]},gas_flow = "Axial",bound_cond = "Inside/Top",imp_flow = {0:50},gas_inlet={0:[0.245,0.735,0.02]},T_in = {0:-1},
                  k={'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024},
                  dens={'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025},
                  cp={'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8},
                  diff=0.5,eps=0.4,tor=3):
        """
        Initialize a Haber Bosch system.

        Parameters
        ----------
        name : str
            name of system.
        description : str, optional
            Info about system. The default is "".
        delt : numeric, optional
            Timestep in min for iterating the system. The default is 0.0001.
        ri : numeric, optional
            Inner radius in cm. The default is 0.
        ro : numeric, optional
            Outer radius in cm. The default is 10.
        delr : numeric, optional
            Size of radial step. The default is 0.2.
        w : numeric, optional
            Wall width in cm. The default is -1 (det. in code).
        w_ins : numeric, optional
            Insulation thickness. The default is -1 (det. in code).
        d : numeric, optional
            Particle diameter. The default is 0.5.
        l : numeric, optional
            Length of reactor. The default is 30.
        dell : numeric, optional
            Axial length step. The default is 0.4.
        p0 : numeric, optional
            Inital pressure in bar. The default is 200.
        T0 : numeric, optional
            Initial temperature in C. The default is 400.
        h_cat : numeric, optional
            Enthalpy of synthesis. The default is 45900.
        x0 : numeric list, optional
            Initial concentration. The default is [0.245,0.735,0.02].
        cat_typ : str, optional
            Type of catalyst "Ru" or "Fe". The default is "Fe".
        T_amb : numeric, optional
            Ambient temperature. The default is 25.
        heat_inner : dict, optional
            Inner heat flux f(time). The default is {0:[]}.
        heat_outer : dict, optional
            Outer heat flux f(time). The default is {0:[]}.
        T_inner : dict, optional
            Inner temperature f(time). The default is {0:[]}.
        gas_flow : str, optional
            Type of gas flow. The default is "Axial".
        bound_cond : str, optional
            Type of boundary condition. The default is "Bottom/Outside".
        imp_flow : dict, optional
            Imposed gas flow in mol/min. The default is {0:50}.
        gas_inlet : dict, optional
            Gas inlet conc f(time). The default is {0:[0.245,0.735,0.02]}.
        T_in : dict, optional
            Inlet gas T f(time). The default is {0:-1}. (det by T0)
        k : dict, optional
            Thermal conductivities. The default is {'Sol':-1,'Cat':6,'Abs':0.3,'N2':0.03,'H2':0.18,'NH3':0.042,'SS':9,'Ins':0.024}.
        dens : dict, optional
            Densities. The default is {'Cat':1,'Abs':0.5,'SS':8,'Ins':0.025}.
        cp : dict, optional
            Heat capacities. The default is {'Cat':0.5,'Abs':1,'N2':-1,'H2':-1,'NH3':-1,'SS':0.5,'Ins':0.8}. -1 means determined in code.
        diff : numeric, optional
            Diffusion coefficient. The default is 0.5.
        eps : numeric, optional
            Void fraction. The default is 0.4.
        tor : numeric, optional
            Tortuosity. The default is 3.

        Returns
        -------
        None.

        """
        super().__init__(name=name,description=description,delt = delt,typ1 = 'HB',ri1 = ri,ro1 = ro,delr1 = delr,w1 = w,w_ins1 = w_ins,d1 = d, 
                      l = l,dell = dell,p01 = p0,T01 = T0,h_cat = h_cat,x01 = x0,cat_typ1 = cat_typ,T_amb=T_amb,
                      k=k,
                      dens=dens,
                      cp=cp,
                      diff=diff,eps=eps,tor=tor)
        super().setsimulationparameters(heat_inner1=heat_inner,heat_outer1=heat_outer,T_inner1=T_inner,imp_flow1=imp_flow,gas_inlet1=gas_inlet,T_in1=T_in,gas_flow1=gas_flow,bound_cond1=bound_cond)
        
