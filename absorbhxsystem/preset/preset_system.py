# -*- coding: utf-8 -*-
"""
Created on Sat Feb 22 17:50:40 2025

@author: cjs227
"""
from ..base_system import System

class HeatExchangeAbsorber(System):
    def __init__(
            self,
            name,
            description =   "",
            
            # basic parameters for the System
            delt =          0.0001,
            r_i =           0,
            r_o =           2,
            delr1 =         0.1,
            r_o2 =          5,
            delr2 =         0.1,
            l =             100,
            dell =          0.5,
            p01 =           20,
            p02 =           -1,
            T_amb =         25,

            # Simulation parameters for the System
            heat_inner =    {0:[]},
            heat_outer =    {0:[]},
            T_inner =       {0:[]},
            gas_flow1 =     "Axial",
            bound_cond1 =   "Inside/Top",
            imp_flow1 =     {0:50},
            gas_inlet1=     {0:{
                'fluid' : 1,
            }},
            T_in1 =         {0:-1},
            gas_flow2 =     "Radial",
            bound_cond2 =   "Inside/Top",
            imp_flow2 =     {0:0},
            gas_inlet2 =    {0:{
                'NH3' : 1,
            }},
            T_in2 =         {0:30},

            **kwargs 
        ):
        """
        Initialize Heat-Exchange system of heat transfer from inert inner reactor to absorbent annulus

        """
        # update the parameters in kwargs with defaults
        if 'abs_type' in kwargs:
            kwargs['abs_type2'] = kwargs['abs_type']
        if 'w_ins' in kwargs:
            kwargs['w_ins2'] = kwargs['w_ins']
        kwargs.setdefault('abs_type2', 'MnCl2(1-2)')
        kwargs.setdefault('accum02', 1)
        kwargs.setdefault('comps1', ['fluid'])
        kwargs.setdefault('comps2', ['NH3'])
        kwargs.setdefault('x01', {
            'fluid' : 1
        })
        kwargs.setdefault('x02', {
            'NH3' : 1,
        })
        kwargs.setdefault('stoic_cat1',{
            'fluid' : 0
        })
        kwargs.setdefault('stoic_abs1',{
            'fluid' : 0
        })
        kwargs.setdefault('stoic_cat2',{
            'NH3' : 0
        })
        kwargs.setdefault('stoic_abs2',{
            'NH3' : -1
        })
        kwargs.setdefault('dens', {
            'Inert' :       1,
            'Abs' :         0.5,
            'SS' :          8,
            'Ins' :         0.025,            
        })
        kwargs.setdefault('k', {
            'fluid':        0.036,
            'Inert' :       6,
            'Sol' :         0.6,
            'NH3' :         0.042,
            'SS' :          9,
            'Ins' :         0.024,
            'Ext' :         0.024
        })
        kwargs.setdefault('mm1', {
            'fluid' : 18,
        })
        kwargs.setdefault('mm2', {
            'NH3' : 17,
        })
        kwargs.setdefault('T0', -1)
        kwargs.setdefault('w_ins1', 0)
        kwargs.setdefault('w_ins2', -1) 
        kwargs.setdefault('d1', 0.5) 
        kwargs.setdefault('d2', 0.1)
        kwargs.setdefault('ro1', 0.007)

        # call the parent initialization function 
        super().__init__(
            name =          name,
            description =   description,
            delt =          delt,
            typ1 =          'Gen',
            typ2 =          'Abs',
            r_i1 =          r_i,
            r_o1 =          r_o,
            delr1 =         delr1,
            r_o2 =          r_o2,
            delr2 =         delr2,
            l =             l,
            dell =          dell,
            p01 =           p01,
            p02 =           p02,
            T_amb =         T_amb, 
            **kwargs
        )

        # set the simulation parameters
        super().setsimulationparameters(
            heat_inner1 =   heat_inner,
            heat_outer2 =   heat_outer,
            T_inner1 =      T_inner,
            imp_flow1 =     imp_flow1,
            imp_flow2 =     imp_flow2,
            gas_inlet1 =    gas_inlet1,
            gas_inlet2 =    gas_inlet2,
            T_in1 =         T_in1,
            T_in2 =         T_in2,
            gas_flow1 =     gas_flow1,
            gas_flow2 =     gas_flow2,
            bound_cond1 =   bound_cond1,
            bound_cond2 =   bound_cond2
        )


class SingleVesselwAbsorber(System):
    def __init__(
            self,
            name,
            description =   "",

            # basic parameters of the system
            delt =          0.0001,
            r_i =           0,
            r_o =           10,
            delr1 =         0.2,
            r_o2 =          15,
            delr2 =         0.1,
            l =             30,
            dell =          0.4,
            p01 =           50,
            p02 =           -1,
            T_amb =         25,

            # simulation parameters of the system
            heat_inner =    {0:[]},
            heat_outer =    {0:[]},
            T_inner =       {0:[]},
            gas_flow1 =     "Radial",
            bound_cond1 =   "Outside/Bottom",
            imp_flow1 =     {0:0},
            gas_inlet1 =    {0:{
                'N2' : 0.25,
                'H2' : 0.75,
                'NH3' : 0,
            }},
            T_in1 =         {0:-1},
            gas_flow2 =     "Radial",
            bound_cond2 =   "Inside/Top",
            imp_flow2 =     {0:0},
            gas_inlet2 =    {0:{
                'N2' : 0,
                'H2' : 0,
                'NH3' : 1,
            }},
            T_in2 =         {0:25},

            **kwargs
        ):
        """
        Initialize Single-Vessel system with catalytic ammonia synthesis and absorption separation in a single vessel

        """

        # update the input parameters dictionary with specific default values
        kwargs.setdefault('abs_type1', 'MnCl2(0-1)')
        kwargs.setdefault('abs_type2', 'MnCl2(1-2)')
        kwargs.setdefault('accum01', 0)
        kwargs.setdefault('accum02', 1)
        kwargs.setdefault('comps', ['N2','H2','NH3'])
        kwargs.setdefault('x01', {
            'N2' : 0.245,
            'H2' : 0.735,
            'NH3' : 0.02,
        })
        kwargs.setdefault('x02', {
            'N2' : 0,
            'H2' : 0,
            'NH3' : 1,
        })
        kwargs.setdefault('T0', -1)
        kwargs.setdefault('w_ins1', 0)
        kwargs.setdefault('w_ins2', -1)   

        # call the parent System initialization
        super().__init__(
            name =          name,
            description =   description,
            delt =          delt,
            typ1 =          'SV',
            typ2 =          'Abs',
            r_i1 =          r_i,
            r_o1 =          r_o,
            delr1 =         delr1,
            r_o2 =          r_o2,
            delr2 =         delr2,
            l =             l,
            dell =          dell,
            p01 =           p01,
            p02 =           p02,
            T_amb =         T_amb,
            **kwargs,
        )

        # set the simulation parameters
        super().setsimulationparameters(
            heat_inner1 =   heat_inner,
            heat_outer2 =   heat_outer,
            T_inner1 =      T_inner,
            imp_flow1 =     imp_flow1,
            imp_flow2 =     imp_flow2,
            gas_inlet1 =    gas_inlet1,
            gas_inlet2 =    gas_inlet2,
            T_in1 =         T_in1,
            T_in2 =         T_in2,
            gas_flow1 =     gas_flow1,
            gas_flow2 =     gas_flow2,
            bound_cond1 =   bound_cond1,
            bound_cond2 =   bound_cond2
        )



class HaberBoschwAbsorber(System):
    def __init__(
            self,
            name,
            description =   "",

            # basic parameters of the System
            delt =          0.0001,
            r_i =           0,
            r_o =           10,
            delr1 =         0.2,
            r_o2 =          15,
            delr2 =         0.1,
            l =             30,
            dell =          0.4,
            p01 =           200,
            p02 =           -1,
            T_amb =         25,

            # simulation parameters of the System
            heat_inner =    {0:[]},
            heat_outer =    {0:[]},
            T_inner =       {0:[]},
            gas_flow1 =     "Axial",
            bound_cond1 =   "Inside/Top",
            imp_flow1 =     {0:50},
            gas_inlet1 =    {0:{
                'N2' : 0.245,
                'H2' : 0.735,
                'NH3' : 0.02,
            }},
            T_in1 =         {0:-1},
            gas_flow2 =     "Radial",
            bound_cond2 =   "Inside/Top",
            imp_flow2 =     {0:0},
            gas_inlet2 =    {0:{
                'N2' : 0,
                'H2' : 0,
                'NH3' : 1,
            }},
            T_in2 =         {0:30},

            **kwargs 
        ):
        """
        Initialize a catalytic Haber Bosch reactor with absorbent annulus

        """

        # update the parameters in kwargs
        if 'abs_type' in kwargs:
            kwargs['abs_type2'] = kwargs['abs_type']
        kwargs.setdefault('abs_type2', 'MnCl2(1-2)')
        kwargs.setdefault('abs_type1','Empty')
        kwargs.setdefault('accum02', 1)
        kwargs.setdefault('comps', ['N2','H2','NH3'])
        kwargs.setdefault('x01', {
            'N2' : 0.245,
            'H2' : 0.735,
            'NH3' : 0.02,
        })
        kwargs.setdefault('x02', {
            'N2' : 0,
            'H2' : 0,
            'NH3' : 1,
        })
        kwargs.setdefault('T0', -1)
        if 'w_ins' in kwargs:
            kwargs['w_ins2'] = kwargs['w_ins']
        kwargs.setdefault('w_ins1', 0)
        kwargs.setdefault('w_ins2', -1) 
        kwargs.setdefault('d1', 0.5) 
        kwargs.setdefault('d2', 0.1)

        # call the parent initialization function 
        super().__init__(
            name =          name,
            description =   description,
            delt =          delt,
            typ1 =          'HB',
            typ2 =          'Abs',
            r_i1 =          r_i,
            r_o1 =          r_o,
            delr1 =         delr1,
            r_o2 =          r_o2,
            delr2 =         delr2,
            l =             l,
            dell =          dell,
            p01 =           p01,
            p02 =           p02,
            T_amb =         T_amb, 
            **kwargs
        )

        # set the simulation parameters
        super().setsimulationparameters(
            heat_inner1 =   heat_inner,
            heat_outer2 =   heat_outer,
            T_inner1 =      T_inner,
            imp_flow1 =     imp_flow1,
            imp_flow2 =     imp_flow2,
            gas_inlet1 =    gas_inlet1,
            gas_inlet2 =    gas_inlet2,
            T_in1 =         T_in1,
            T_in2 =         T_in2,
            gas_flow1 =     gas_flow1,
            gas_flow2 =     gas_flow2,
            bound_cond1 =   bound_cond1,
            bound_cond2 =   bound_cond2
        )

class FlowAbsorber(System):
    def __init__(
            self,
            name,
            description =   "",

            # basic parameters of the System
            delt =          0.0001,
            r_i =           0,
            r_o =           10,
            delr =          0.2,
            l =             30,
            dell =          0.4,
            p0 =            4,
            T_amb =         25,

            # simulation parameters of the System 
            heat_inner =    {0:[]},
            heat_outer =    {0:[]},
            T_inner =       {0:[]}, 
            gas_flow =      "Axial",
            bound_cond =    "Inside/Top",
            imp_flow =      {0:10},
            gas_inlet =     {0:{
                'N2' : 0.5,
                'NH3' : 0.5,
            }},
            T_in =          {0:-1},

            **kwargs,
        ):
        """
        Initialize flow absorber system (i.e. ammonia separation system)

        """
        # update the kwargs with default values
        kwargs.setdefault('abs_type','MnCl2(0-1)')
        kwargs.setdefault('accum0', 0)
        kwargs.setdefault('comps', ['N2','NH3'])
        kwargs.setdefault('x0', {
            'N2' : 0.9999,
            'NH3' : 0.0001,
        })
        kwargs.setdefault('T0', 350)
        kwargs.setdefault('w_ins', -1)

        # call the parent initialization function 
        super().__init__(
            name =          name,
            description =   description,
            delt =          delt,
            typ1 =          'Abs',
            r_i1 =          r_i,
            r_o1 =          r_o,
            delr1 =         delr,
            w1 =            w,
            w_ins1 =        w_ins,
            d1 =            d,
            l =             l,
            dell =          dell,
            p01 =           p0,
            T_amb =         T_amb,
            **kwargs
        ) 
        # set the simulation parameters 
        super().setsimulationparameters(
            heat_inner1 =   heat_inner,
            heat_outer1 =   heat_outer,
            T_inner1 =      T_inner,
            imp_flow1 =     imp_flow,
            gas_inlet1 =    gas_inlet,
            T_in1 =         T_in,
            gas_flow1 =     gas_flow,
            bound_cond1 =   bound_cond
        )


class HeatAbsorber(System):
    def __init__(
            self,
            name,
            description =   "",

            # basic parameters of the System
            delt =          0.0001,
            r_i =           1,
            r_o =           10,
            delr =          0.2,
            l =             30,
            dell =          0.4,
            p0 =            -1,
            T_amb =         25, 

            # simulation parameters of the System
            heat_inner =    {0:[1000]},
            heat_outer =    {0:[]},
            T_inner =       {0:[]},
            gas_flow =      "Axial",
            bound_cond =    "Inside/Top",
            imp_flow =      {0:0},
            gas_inlet =     {0:{
                'NH3' : 1
            }},
            T_in =          {0:30},
            **kwargs,
        ):
        """
        Initialize Absorber for heat storage

        """

        # update the kwargs with default values
        kwargs.setdefault('abs_type','MnCl2(1-2)')
        kwargs.setdefault('accum0', 1)
        kwargs.setdefault('comps', ['NH3'])
        kwargs.setdefault('x0', {
            'NH3' : 1,
        })
        kwargs.setdefault('T0', -1)

        # call the parent initialization function
        super().__init__(
            name =          name,
            description =   description,
            delt =          delt,
            typ1 =          'Abs',
            r_i1 =          r_i,
            r_o1 =          r_o,
            delr1 =         delr,
            l =             l,
            dell =          dell,
            p01 =           p0,
            T_amb =         T_amb,
            **kwargs
        )
        # set the simulation parameters
        super().setsimulationparameters(
            heat_inner1 =   heat_inner,
            heat_outer1 =   heat_outer,
            T_inner1 =      T_inner,
            imp_flow1 =     imp_flow,
            gas_inlet1 =    gas_inlet,
            T_in1 =         T_in,
            gas_flow1 =     gas_flow,
            bound_cond1 =   bound_cond
        )



class SingleVessel(System):
    def __init__(
            self,
            name,
            description =   "",

            # basic parameters of the System
            delt =          0.0001,
            r_i =           0,
            r_o =           10,
            delr =          0.2,
            l =             30,
            dell =          0.4,
            p0 =            50,
            T_amb =         25,

            # simulation parameters of the System   
            heat_inner =    {0:[]},
            heat_outer =    {0:[]},
            T_inner =       {0:[]},
            gas_flow =      "Radial",
            bound_cond =    "Outside/Bottom",
            imp_flow =      {0:0},
            gas_inlet =     {0:{
                'N2': 0.25,
                'H2': 0.75,
                'NH3': 0.0,
            }},
            T_in =          {0:30},

            **kwargs
        ):
        """
        Initialize Single-Vessel system

        """

        # update the kwargs with default values
        kwargs.setdefault('abs_type','MnCl2(0-1)')
        kwargs.setdefault('accum0', 0)
        kwargs.setdefault('comps', ['N2','H2','NH3'])
        kwargs.setdefault('x0', {
            'N2' : 0.245,
            'H2' : 0.735,
            'NH3' : 0.02,
        })
        kwargs.setdefault('T0', 340)
        
        # call the parent initialization function
        super().__init__(
            name =          name,
            description =   description,
            delt =          delt,
            typ1 =          'SV',
            r_i1 =          r_i,
            r_o1 =          r_o,
            delr1 =         delr,
            l =             l,
            dell =          dell,
            p01 =           p0,
            T_amb =         T_amb
            **kwargs
        )
        # set the simulation parameters
        super().setsimulationparameters(
            heat_inner1 =   heat_inner,
            heat_outer1 =   heat_outer,
            T_inner1 =      T_inner,
            imp_flow1 =     imp_flow,
            gas_inlet1 =    gas_inlet,
            T_in1 =         T_in,
            gas_flow1 =     gas_flow,
            bound_cond1 =   bound_cond
        )

class HaberBosch(System):
    def __init__(
            self,
            name,
            description =   "",

            # basic parameters of the System
            delt =          0.0001,
            r_i =           0,
            r_o =           10,
            delr =          0.2, 
            l =             30,
            dell =          0.4,
            p0 =            200,
            T_amb =         25,

            # simulation parameters of the System
            heat_inner =    {0:[]},
            heat_outer =    {0:[]},
            T_inner =       {0:[]},
            gas_flow =      "Axial",
            bound_cond =    "Inside/Top",
            imp_flow =      {0:50},
            gas_inlet =     {0:{
                'N2' : 0.245,
                'H2': 0.735,
                'NH3' : 0.02,
            }},
            T_in =          {0:-1},

            **kwargs
        ):
        """
        Initialize a Haber Bosch system.

        """

        # update the kwargs with default values
        kwargs.setdefault('comps', ['N2','H2','NH3'])
        kwargs.setdefault('x0', {
            'N2' : 0.245,
            'H2' : 0.735,
            'NH3' : 0.02,
        })
        kwargs.setdefault('T0', 400)        

        # call the parent initialization function
        super().__init__(
            name =          name,
            description =   description,
            delt =          delt,
            typ1 =          'HB',
            r_i1 =          r_i,
            r_o1 =          r_o,
            delr1 =         delr, 
            l =             l,
            dell =          dell,
            p01 =           p0,
            T_amb =         T_amb,
            **kwargs
        )
        # set the simulation parameters
        super().setsimulationparameters(
            heat_inner1 =   heat_inner,
            heat_outer1 =   heat_outer,
            T_inner1 =      T_inner,
            imp_flow1 =     imp_flow,
            gas_inlet1 =    gas_inlet,
            T_in1 =         T_in,
            gas_flow1 =     gas_flow,
            bound_cond1 =   bound_cond
        )
        
