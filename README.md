# AbsorbHX Package

The **AbsorbHX Package** is a Python package designed to simulate a heat storage system using absorbents, termed Absorb-HX, as well as catalytic reactors (e.g. Haber-Bosch) and integrated reactors (e.g. Single-Vessel). 

## Version Information:

v0.0.post3 : version used in the publication "Absorption-based heat storage for electrification of dynamic power-to-chemicals processes" DOI: 10.1016/j.cej.2026.177382 

v1.0.0 : updated package with more generalized functionality and more readable structure. 

## Information:

This building block of this package is the `Reactor` class, which encompasses catalytic, absorbent, integrated and inert reactors. The information on the `Reactor` class can be found in its module. 

The `Reactor` class is used to build the `System` class which is constructed of two reactors. `Reactor` 1 and 2 are the inner and outer reactors, respectively. 

The `System` additionally has attributes which describe the parameters for simulating the `Reactors` including: 
inner wall heat flux 
outer heat flux 
inner wall temperature 
gas flow direction 
gas flow boundary condition location 
imposed flow on the system 
composition of gas inlet
temperature of gas inlet. 
The parameters are described with **dictionaries** which have keys of **time** [integer in min] and values of **parameter**.

The `System` methods are:
- `updatesystem` : updates the state of the two reactors by one timestep
- `teststability` : updates the system for a given number of iterations **I**, and checks that the system is stable. If unstable, decreases the timestep by X10 and repeats.
- `checkstable` : checks the stability of the system based on the temperatures and concentrations in the reactors.  
- `resetsystem` : returns the reactors to their initial conditions
- `change_size`: changes the size parameters and size indexed variables of the Reactors. Requires all sizing variables as arguments, even if unchanged. 
- `resettime` : deletes the recording and sets kwargs to attributes of System
- `runsystem` : runs the system for a given time, with system/reactor attributes recorded every **delt_record** time. The attributes to record are in the **record1** and **record2** lists. The availables attributes to record are:
    - "Concentration CC Axial/Radial XX%" [Axial or Radial slice of component CC at XX% position]
    - "Average Concentration CC Axial/Radial XX%" [Axial or Radial slice of component CC at XX% position]
    - "Average Flow CC In/Out" [average flow of component CC]
    - "Temperature Axial/Radial XX%" [Axial or Radial slice at XX% position]
    - "Average Temperature Axial/Radial XX%" [Axial or Radial slice at XX% position]
    - "Average Temperature"
    - "Conduction Inside/Outside"
    - "Total Conduction Inside/Outside"
    - "Net Heat Flow"
    - "Average Reaction/Absorption Axial/Radial XX%" [Axial or Radial slice at XX% position]
    - "Total Reaction/Absorption"
    - "Total Heat Load"
    - "Accum Axial/Radial XX%" [Axial or Radial slice at XX% position]
    - "Average Accum Axial/Radial XX%" [Axial or Radial slice at XX% position]
    - "Total Accum"
    - 'Energy Stored"
- `recordsystem` : records the desired parameters in the attribute `record`
- `saverecording` : transfer the attribute `record` into a new attribute of **name** which is a DataFrame
- `printrecording` : prints the recording **name** to an excel workbook **filename**. The independent system parameters are in the first two sheets, the dependent variables that do not have an axial/radial dimension are presented together in the next sheet. Dependent variables with an axial/radial dimension are presented in individual sheets. 
- `gett_keys` : gets the keys for the each of the dictionaries describing system parameters based on the current time of the system. 
- `setsimulationparameters` : sets the parameters for simulating the reactors 
- `save` : saves the System object in a pickle file to the current folder under name.pkl.
- `load` : loads an existing System object from a pickle file with the filename name.pkl.

There are six preset sub-system types: 
- `HaberBosch` : Haber-Bosch `Reactor` with optional insulation. Can be iron or Ru catalyst
- `SingleVessel` : Single-Vessel `Reactor` with optional insulation. Can be iron or Ru catalyst. Absorbent can be selected from a predefined list or added manually from the ethalpy and entropy. 
- `HeatAbsorber` : Absorber `Reactor` with optional insulation. Reactor is under pure ammonia. Absorbent can be selected from a predefined list or added manually from the ethalpy and entropy. 
- `FlowAbsorber` : Absorber `Reactor` wiht option insulation. Reactor is under flow of ammonia in nitrogen or hydrogen. Absorbent can be selected from a predefined list or added manually from the ethalpy and entropy. 
- `HaberBoschwAbsorber` : Haber-Bosch reactor surrounded by Absorber `Reactor` under pure ammonia. Can be iron or Ru catalyst. Absorbent can be selected from a predefined list or added manually from the ethalpy and entropy.
- `SingleVesselwAbsorber` : Single-Vessel `Reactor` surrounded by Absorber `Reactor` under pure ammonia. Can be iron or Ru catalyst. Both absorbents can be selected from a predefined list or added manually from the ethalpy and entropy.
- `HeatExchangeAbsorber` : Empty general `Reactor` (filled with inert) surrounded by Absorber `Reactor` under pure ammonia. Intended to simulate the transfer of heat from a fluid in the generarl reactor to the absorbent. 

Further information on preset system parameters and defaults can be found in subsystem module.
  

## Installation 

Ensure you have Python 3.9 or higher and git has been installed. You can install the package and its dependencies from source with:

```bash
pip install -e .
```

## Usage

Example: Importing into python, initializing a HaberBosch System of radius 25cm, length of 200 cm, radial step of 1 cm, and length step of 2 cm with inlet flow of 10000 mole per min. 


```python
import absorbhxsystem as ahx
HB = ahx.HaberBosch(
    name = 'test',
    ro = 25,
    l = 200, 
    delr = 1, 
    dell = 2, 
    imp_flow = {0:10000}
    )

```
Test Stability over 500 iterations (it should be stable at delt = 0.0001 min). 

```python
HB.teststability(iterate=500)

```

Run the system for 0.5 min while recording every 0.002 min the outlet flow of ammonia, inlet flow ammonia, total production, and axial temperature profile at ~12.5cm radius.
[Note: it will not have reached a steady state in this time]
Save the recorded varaibles. 
Print recorded variables to Excel. 

```python
HB.runsystem(
    time = 0.5,
    delt_record = 0.002, 
    record1 = [
        "Average Flow NH3 Out",
        "Average Flow NH3 In",
        "Total Reaction",
        "Temperature Axial 50%"
        ]
        )
HB.saverecording(name = 'savedrecording')
HB.printrecording(name = 'savedrecording',filename = 'printtest.xlsx')

```

Additional example: create a HeatAbsorber System of inner radius 0.5cm, outer radius 1.5 cm, radial step of 0.05cm, length of 1cm and insulation thickness of 1cm.
Test the ability of the absorber to maintain temperature again heat losses.

```python
import absorbhxsystem as ahx
HA = ahx.HeatAbsorber(
    name = 'test',
    delt = 0.0001,                  #timestep
    ri = 0.5,                       #inner radius
    ro = 1.5,                       #outer radius
    delr = 0.05,                    #step size
    l = 1,                          #length
    dell = 1,                       #step size
    p0 = -1,                        #default based on equilibrium
    T_amb = 25,
                      
    heat_inner = {0:[0]},           #no heat from inner wall
    heat_outer = {0:[]},            #outer wall heat transfer not specified
    T_inner = {0:[]},               # inner wall temperature not specified
    gas_flow = 'Radial',            #gas flow direction
    bound_cond = 'Inside/Top',      #edge boundary condition
    imp_flow = {0:0},               #imposed flow at boundary condition
    gas_inlet={0:{'NH3': 1}},       #gas inlet composition
    T_in = {0:25},                  #inlet gas temperature
                      
    T0 = -1,                        #default based on equilibrium
    x0 = {'NH3': 1},                #initial gas concentrations
    d = 0.1,                        #particle diamter, used for wall heat transfer 
    w = 0.2,                        #wall thickness
    w_ins = 1,                      #insulation thickness
    abs_type = 'MnCl2(1-2)',        #absorbent used
    accum0 = 0,                     #initial absorbent state
    k = {
        'Sol':1*60/100,             # 1 W/m-K bulk thermal conductivity of the composite absorbent
        'Cat':6,
        'Abs':0.3,
        'N2':0.03,
        'H2':0.18,
        'NH3':0.042,
        'SS':9,
        'Ins':0.024,
        'Ext': 0.024
        },                          #thermal conductivities in J/min/cm. Because 'Sol' is specified, it is the bulk thermal conductivity of the material.
    )

# run the system for 60 mintues, recording every 0.5 minutes
HA.runsystem(
    time = 60, 
    delt_record = 0.5, 
    record1 = [
        'Average Flow NH3 In',
        'Temperature Radial 0%',
        'Average Temperature Radial 0%',
        'Total Conduction Outside',
        'Total Absorption',
        'Accum Radial 0%',
        ]
        )


HA.saverecording(name = 'absorbent_heat_test') #save the recording to the object
HA.printrecording(name = 'absorbent_heat_test',filename = 'absorbent_heat_test.xlsx') #put the recording into an excel file

#repeat the same but without absorption (kinetics constant = 0)
HA2 = ahx.HeatAbsorber(
    name = 'test',
    delt = 0.0001,                  #timestep
    ri = 0.5,                       #inner radius
    ro = 1.5,                       #outer radius
    delr = 0.05,                    #step size
    l = 1,                          #length
    dell = 1,                       #step size
    p0 = -1,                        #default based on equilibrium
    T_amb = 25,                     #ambient temperature, determines equilibrium
    heat_inner = {0:[0]},           #no heat from inner wall
    heat_outer = {0:[]},            #outer wall heat transfer not specified
    T_inner = {0:[]},               # inner wall temperature not specified
    gas_flow = 'Radial',            #gas flow direction
    bound_cond = 'Inside/Top',      #edge boundary condition
    imp_flow = {0:0},               #imposed flow at boundary condition
    gas_inlet={0:{'NH3': 1}},       #gas inlet composition
    T_in = {0:25},                  #inlet gas temperature
    
    T0 = -1,                        #default based on equilibrium
    x0 = {'NH3': 1},                #initial gas concentrations
    d = 0.1,                        #particle diamter, used for wall heat transfer 
    w = 0.2,                        #wall thickness
    w_ins = 1,                      #insulation thickness
    abs_type = 'MnCl2(1-2)',        #absorbent used
    accum0 = 0,                     #initial absorbent state
    k = {
        'Sol':1*60/100,             # 1 W/m-K bulk thermal conductivity of the composite absorbent
        'Cat':6,
        'Abs':0.3,
        'N2':0.03,
        'H2':0.18,
        'NH3':0.042,
        'SS':9,
        'Ins':0.024,
        'Ext': 0.024
        },                          #thermal conductivities in J/min/cm. Because 'Sol' is specified, it is the bulk thermal conductivity of the material.
    kabs={
        'kabs':0,
        'Eaabs':60000,
        'kdes':0,
        'Eades':60000
        },                          #kinetic constants and activation energy of absorption/desorption in 1/s and J/mole
    )
HA2.runsystem(
    time = 60, 
    delt_record = 0.5,
    record1 = [
        'Average Flow NH3 In',
        'Temperature Radial 0%',
        'Average Temperature Radial 0%',
        'Total Conduction Outside',
        'Total Absorption',
        'Accum Radial 0%',
        'Average Accum Radial 0%'
        ]
        )
HA2.saverecording(name = 'control')
HA2.printrecording(name = 'control',filename = 'absorbent_heat_control.xlsx')
```

## Contributing

Fork the repository.

## License

This is licensed under the MIT License. 
