# Absorb-HX Reactor

The **absorbhxreactor** is a module that constructs the `Reactor` and applies all of the mass/energy balances to update the state of the `Reactor`.

## Information:

The methods contained within the `Reactor` class, organized by the file written in.
(functions imported and assigned as methods to the Reactor class) 

base_reactor.py:
- `__init__` : initialization function for the reactor. 
- `initial` : returns reactor to initial state. 
- `update` : updates the state of the reactor by a single time step using parameters of the simulation. 

reactions.py:
- `_getratecat` : returns array of the rate of ammonia production in the reactor. 
- `_getrateabs` : returns array of the rate of ammonia absorption in the reactor. 

transport_parameters.py:
- `_getk0` : returns static thermal conductivity in the reactor. 
- `_getk` : returns the effective dynamic thermal conductivity in the reactor and the Reynolds number. 
- `_getdi0` : returns the static mass diffusion in the reactor. 
- `_getdi` : returns the dynamic mass diffusion in the reactor. 

transport_function.py:
- `_getgasmove` : returns array for the movement of gas (both diffusion and convection) and heat (only convection) across each discretization boundary radially and axially. 
- `_getcond` : returns array of heat conduction by adding conduction at the boundaries to the array to conduction within the reactor. Also returns array for conduction in the insulation and the heat transfer coefficient to the outer wall.  
- `_getdiff` : returns arrays of mass and heat diffusion in the reactor (internal transport only).
- `_getconv` : returns array of gas convection radially and axially in the reactor (one is zero) based on the boundary condition, imposed flow, and rate of synthesis/absorption. Returns array of superficial gas velocity.

update_functions.py:
- `_get_xn` : returns array of new concentrations in the reactor. 
- `_get_dele` : returns array of change in energy content of the discretization in the reactor. 
- `_get_delT` : returns array of change in temperature of the discretizations in the reactor. 
- `_get_delT_ins` : returns array of change of temperature of the insulation discretizations. 
- `_get_delT_wall` : returns array of change of temperature of the wall discretizations. 

util.py:
(various utility functions used within the class and methods)
- `_geth` : gets the enthalpy of reaction at the temperature of the discretization, relative to the initial reactor temperature. 
- `_gethabs`: gets the enthalpy of absorption at the temperature of the discretization, relative to initial absorber temperature.
- `_getxp` : returns arrays of mole fraction and temperature in the reactor with extra non-existent discretization along the edges for inlet gas convection. 
- `_get_pvap` : returns the vapor pressure of ammonia in bar at the ambient temperature. 
- `_get_abs_temperature` : return the equilibrium temperature of the absorbent at the specified pressure. 
- `_get_cp` : returns the heat capacity of the gas at a specified temperature. current accepts 'N2','H2','NH3'. 
- `_get_cpg` : returns array of heat capacity of the gas in the reactor. 
- `_get_energy_content` : returns an array of the energy content of the components at the initial reactor temperature. also returns the new enthalpy of reaction. 
- `_get_ro_vm` : returns array of the density and molar volume in the reactor. based on ideal gas unless ro is initially provided. 
- `_get_rey` : returns array of the Reynolds number in the reactor. 
- `_get_kg` : returns array of the thermal conductivity of the gases in the reactor. 
- `_get_pra` : returns array of the Pradtl number of the gases in the reactor. 
- `_get_cond_inner` : returns list of the conduction on the inner wall of the reactor. used to pass to the inner reactor as the external heat loss. 

Further information on the equations used can be found in the docs folder. 
