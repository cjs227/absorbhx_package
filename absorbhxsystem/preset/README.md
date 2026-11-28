# Preset Absorb-HX System

The **preset_system** module has the 6 typical `Reactor` configurations we consider. They all use the `System` parent class, but with different default parameters. System specific functions can be added later.  

## Information:

Listed below are the 7 `System` presets with the accompanying parameters.  
Other available kwarg parameter arguments can be found in the Reactor Class. 
In Systems with more than one Reactor. kwarg parameters can be specified as e.g. 'key1' and 'key2'

`HaberBosch` : single `Reactor` with only catalyst (default Fe)
- **name** :            str name
- **description** :     str, description of system
- **delt** :            numeric, size of timestep in min. Default 0.0001.
- **ri** :              Inner radius in cm. Default 0.
- **ro** :              Outer radius in cm. Default 10.
- **delr** :            Radial discretization step. Default 0.2.
- **l** :               reactor length in cm. Default 30.
- **dell** :            Axial discretization step. Default is 0.4.
- **p0** :              Initial pressure in bar. Default is 200. 
- **T_amb** :           ambient temperature in C. Default 25.
- **heat_inner** :      dictionary of heat flux profile along inner boundary in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **heat_outer** :      dictionary of heat flux profile along outer boundary in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **T_inner** :         dictionary of temperaure along inner boundary in C as a functon of time (keys are time). Default {0:[]}.
- **gas_flow** :        str of gas flow direction either "Radial" or "Axial". Default "Axial".
- **bound_cond** :      str of gas flow boundary condition either "Inside/Top" or "Outside/Bottom". Default "Inside/Top".
- **imp_flow** :        dictionary of imposed flow in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:50}
- **gas_inlet** :       dictionary of mole fraction of gas inlet over time (keys are time). Default {0:{'N2: 0.245, 'H2' : 0.735, 'NH3' : 0.02}}.
- **T_in** :            dictionary of the inlet gas temperature over time (keys are time). Default {0:-1} (determined based on initial temperature). 
- **kwargs**

`SingleVessel` : single `Reactor` with mixed catalyst and absorbent. (default MnCl2(0-1) at 340C)
- **name** :            str name
- **description** :     str, description of system
- **delt** :            numeric, size of timestep in min. Default 0.0001.
- **ri** :              Inner radius in cm. Default 0.
- **ro** :              Outer radius in cm. Default 10.
- **delr** :            Radial discretization step. Default 0.2.
- **l** :               reactor length in cm. Default 30.
- **dell** :            Axial discretization step. Default is 0.4.
- **p0** :              Initial pressure in bar. Default is 50.
- **T_amb** :           ambient temperature in C. Default 25.
- **heat_inner** :      dictionary of heat flux profile along inner boundary in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **heat_outer** :      dictionary of heat flux profile along outer boundary in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **T_inner** :         dictionary of temperaure along inner boundary in C as a functon of time (keys are time). Default {0:[]}.
- **gas_flow** :        str of gas flow direction either "Radial" or "Axial". Default "Radial".
- **bound_cond** :      str of gas flow boundary condition either "Inside/Top" or "Outside/Bottom". Default "Outside/Bottom".
- **imp_flow** :        dictionary of imposed flow in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:0}
- **gas_inlet** :       dictionary of mole fraction of gas inlet over time (keys are time). Default {0:{'N2: 0.25, 'H2' : 0.75, 'NH3' : 0}}.
- **T_in** :            dictionary of the inlet gas temperature over time (keys are time). Default {0:30}.
- **kwargs**

`HeatAbsorber` : single `Reactor` absorbent and pure ammonia composition. (default MnCl2(1-2))
- **name** :            str name
- **description** :     str, description of system
- **delt** :            numeric, size of timestep in min. Default 0.0001.
- **ri** :              Inner radius in cm. Default 1.
- **ro** :              Outer radius in cm. Default 10.
- **delr** :            Radial discretization step. Default 0.2.
- **l** :               reactor length in cm. Default 30.
- **dell** :            Axial discretization step. Default is 0.4.
- **p0** :              Initial pressure in bar. Default is -1. (det. by ammonia vapour pressure)
- **T_amb**:            ambient temperature in Celsius. default 25.
- **heat_inner** :      dictionary of heat flux profile along inner boundary in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[1000]}.
- **heat_outer** :      dictionary of heat flux profile along outer boundary in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **T_inner** :         dictionary of temperaure along inner boundary in C as a functon of time (keys are time). Default {0:[]}.
- **gas_flow** :        str of gas flow direction either "Radial" or "Axial". Default "Axial".
- **bound_cond** :      str of gas flow boundary condition either "Inside/Top" or "Outside/Bottom". Default "Inside/Top".
- **imp_flow** :        dictionary of imposed flow in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:0}
- **gas_inlet** :       dictionary of mole fraction of gas inlet over time (keys are time). Default {0:{'N2: 0, 'H2' : 0, 'NH3' : 1}}.
- **T_in** :            dictionary of the inlet gas temperature over time (keys are time). Default {0:30}.
- **kwargs**

`FlowAbsorber` : single `Reactor` absorbent and mixed gas composition. (default MnCl2(0-1)) 
- **name** :            str name
- **description** :     str, description of system
- **delt** :            numeric, size of timestep in min. Default 0.0001.
- **ri** :              Inner radius in cm. Default 0.
- **ro** :              Outer radius in cm. Default 10.
- **delr** :            Radial discretization step. Default 0.2.
- **l** :               reactor length in cm. Default 30.
- **dell** :            Axial discretization step. Default is 0.4.
- **p0** :              Initial pressure in bar. Default is 4.  
- **T_amb** :           ambient temperature in C. Default 25.
- **heat_inner** :      dictionary of heat flux profile along inner boundary in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **heat_outer** :      dictionary of heat flux profile along outer boundary in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **T_inner** :         dictionary of temperaure along inner boundary in C as a functon of time (keys are time). Default {0:[]}.
- **gas_flow** :        str of gas flow direction either "Radial" or "Axial". Default "Axial".
- **bound_cond** :      str of gas flow boundary condition either "Inside/Top" or "Outside/Bottom". Default "Inside/Top".
- **imp_flow** :        dictionary of imposed flow in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:10}
- **gas_inlet** :       dictionary of mole fraction of gas inlet over time (keys are time). Default {0:{'N2: 0.5, 'H2' : 0, 'NH3' : 0.5}}.
- **T_in** :            dictionary of the inlet gas temperature over time (keys are time). Default {0:-1} (same as initial temperature).
- **kwargs** 

`HaberBoschwAbsorber` : two `Reactor`. First is HB, second is Abs. 
- **name** :            str name
- **description** :     str, description of system
- **delt** :            numeric, size of timestep in min. Default 0.0001.
- **ri** :              Inner radius of HB in cm. Default 0.
- **ro** :              Outer radius of HB in cm. Default 10.
- **delr1** :           Radial discretization step in HB. Default 0.2.
- **ro2** :             Outer radial of Abs in cm. Default 15. 
- **delr2** :           Radial discretization step in Abs. Default 0.1.
- **l** :               reactor length in cm. Default 30.
- **dell** :            Axial discretization step. Default is 0.4.
- **p01** :             Initial pressure in HB in bar. Default is 200.
- **p02** :             Initial pressure in Abs in bar. Default is -1 (det by vapour pressure)
- **T_amb** :           ambient temperature in C. Default 25.
- **heat_inner** :      dictionary of heat flux profile along inner boundary of HB in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **heat_outer** :      dictionary of heat flux profile along outer boundary pf Abs in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **T_inner** :         dictionary of temperaure along inner boundary of HB in C as a functon of time (keys are time). Default {0:[]}.
- **gas_flow1** :       str of gas flow direction in HB either "Radial" or "Axial". Default "Axial".
- **gas_flow2** :       str of gas flow direction in Abs either "Radial" or "Axial". Default "Radial".
- **bound_cond1** :     str of gas flow boundary condition in HB either "Inside/Top" or "Outside/Bottom". Default "Inside/Top".
- **bound_cond2** :     str of gas flow boundary condition in Abs either "Inside/Top" or "Outside/Bottom". Default "Inside/Top".
- **imp_flow1** :       dictionary of imposed flow in HB in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:50}
- **gas_inlet1** :      dictionary of mole fraction of gas inlet in HB over time (keys are time). Default {0:{'N2' : 0.245, 'H2' : 0.735, 'NH3' : 0.02}}. 
- **T_in1** : dictionary of the HB inlet gas temperature over time (keys are time). Default {0:-1}.  
- **imp_flow2** :       dictionary of imposed flow in Abs in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:0}
- **gas_inlet2** :      dictionary of mole fraction of gas inlet in Abs over time (keys are time). Default {0:{'N2' : 0, 'H2' : 0, 'NH3' : 1}}.
- **T_in2** :           dictionary of the Abs inlet gas temperature over time (keys are time). Default {0:30}.
- **kwargs**

`SingleVesselwAbsorber` : two `Reactor`. First is SV, second is Abs. 
- **name** :            str name
- **description** :     str, description of system
- **delt** :            numeric, size of timestep in min. Default 0.0001.
- **ri** :              Inner radius of SV in cm. Default 0.
- **ro** :              Outer radius of SV in cm. Default 10.
- **delr1** :           Radial discretization step in SV. Default 0.2.
- **ro2** :             Outer radial of Abs in cm. Default 15. 
- **delr2** :           Radial discretization step in Ans. Default 0.1.
- **l** :               reactor length in cm. Default 30.
- **dell** :            Axial discretization step. Default is 0.4.
- **p01** :             Initial pressure in SV in bar. Default is 50.
- **p02** :             Initial pressure in Abs in bar. Default is -1 (det by vapour pressure)
- **T_amb** :           ambient temperature in C. Default 25.
- **heat_inner** :      dictionary of heat flux profile along inner boundary of SV in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **heat_outer** :      dictionary of heat flux profile along outer boundary pf Abs in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **T_inner** :         dictionary of temperaure along inner boundary of SV in C as a functon of time (keys are time). Default {0:[]}.
- **gas_flow1** :       str of gas flow direction in HB either "Radial" or "Axial". Default "Radial".
- **bound_cond1** :     str of gas flow boundary condition in HB either "Inside/Top" or "Outside/Bottom". Default "Outside/Bottom".
- **imp_flow1** :       dictionary of imposed flow in SV in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:0}
- **gas_inlet1** :      dictionary of mole fraction of gas inlet in SV over time (keys are time). Default {0:{'N2' : 0.25, 'H2': 0.75 , 'NH3' : 0}}.
- **T_in1** :           dictionary of the SV inlet gas temperature over time (keys are time). Default {0:-1}.
- **gas_flow2** :       str of gas flow direction in Abs either "Radial" or "Axial". Default "Radial".
- **bound_cond2** :     str of gas flow boundary condition in Abs either "Inside/Top" or "Outside/Bottom". Default "Inside/Top".
- **imp_flow2** :       dictionary of imposed flow in Abs in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:0}
- **gas_inlet2** :      dictionary of mole fraction of gas inlet in Abs over time (keys are time). Default {0:{'N2':0,'H2':0,'NH3':1}}.
- **T_in2** :           dictionary of the Abs inlet gas temperature over time (keys are time). Default {0:30}.
' **kwargs**

`HeatExchangeAbsorber` : two `Reactor` system with inner reactor on inert material and heat transfer fluid. Outer reactor is Abs.  
- **name** :            str name
- **description** :     str, description of system
- **delt** :            numeric, size of timestep in min. Default 0.0001.
- **ri** :              Inner radius of inner reactor in cm. Default 0.
- **ro** :              Outer radius of inner reactor in cm. Default 2.
- **delr1** :           Radial discretization step in inner reactor. Default 0.1.
- **ro2** :             Outer radial of Abs in cm. Default 5. 
- **delr2** :           Radial discretization step in Abs. Default 0.1.
- **l** :               reactor length in cm. Default 100.
- **dell** :            Axial discretization step. Default is 0.5.
- **p01** :             Initial pressure in inner reactor in bar. Default is 20.
- **p02** :             Initial pressure in Abs in bar. Default is -1 (det by vapour pressure)
- **T_amb** :           ambient temperature in C. Default 25.
- **heat_inner** :      dictionary of heat flux profile along inner boundary of inner reactor in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **heat_outer** :      dictionary of heat flux profile along outer boundary pf Abs in Joule per cm**2 per min as a functon of time (keys are time). Default {0:[]}.
- **T_inner** :         dictionary of temperaure along inner boundary of inner reactor in C as a functon of time (keys are time). Default {0:[]}.
- **gas_flow1** :       str of gas flow direction in HB either "Radial" or "Axial". Default "Axial".
- **bound_cond1** :     str of gas flow boundary condition in HB either "Inside/Top" or "Outside/Bottom". Default "Inside/Top".
- **imp_flow1** :       dictionary of imposed flow in inner reactor in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:50}
- **gas_inlet1** :      dictionary of mole fraction of gas inlet in inner reactor over time (keys are time). Default {0:{'fluid' : 1}}.
- **T_in1** :           dictionary of the inner reactor inlet gas temperature over time (keys are time). Default {0:-1}.
- **gas_flow2** :       str of gas flow direction in Abs either "Radial" or "Axial". Default "Radial".
- **bound_cond2** :     str of gas flow boundary condition in Abs either "Inside/Top" or "Outside/Bottom". Default "Inside/Top".
- **imp_flow2** :       dictionary of imposed flow in Abs in mole per min at boundary condition over time. Positive flow is into system (keys are time). Default {0:0}
- **gas_inlet2** :      dictionary of mole fraction of gas inlet in Abs over time (keys are time). Default {0:{'NH3':1}}.
- **T_in2** :           dictionary of the Abs inlet gas temperature over time (keys are time). Default {0:30}.
' **kwargs**