# Absorb-HX Reactor

The **absorbhxreactor** is a module that constructs the `Reactor` and applies all of the mass/energy balances to update the state of the `Reactor`.

## Information:

The methods contained within the `Reactor` class. 
- `initial` : returns reactor to initial state. 
- `update` : updates the state of the reactor by a single time step using parameters of the simulation. 
- `_geth` : gets the enthalpy of reaction at the temperature of the discretization, relative to the initial reactor temperature. 
- `_gethabs`: gets the enthalpy of absorption at the temperature of the discretization, relative to initial absorber temperature.
- `_getgasmove` : returns array for the movement of gas (both diffusion and convection) and heat (only convection) across each discretization boundary radially and axially. 
- `_getcond` : returns array of heat conduction by adding conduction at the boundaries to the array to conduction within the reactor. Also returns array for conduction in the insulation and the heat transfer coefficient to the outer wall.  
- `_getdiff` : returns arrays of mass and heat diffusion in the reactor (internal transport only).
- `_getconv` : returns array of gas convection radially and axially in the reactor (one is zero) based on the boundary condition, imposed flow, and rate of synthesis/absorption. Returns array of superficial gas velocity.
- `getratecat` : returns array of the rate of ammonia production in the reactor. 
- `_getrateabs` : returns array of the rate of ammonia absorption in the reactor. 
- `_getxp` : returns arrays of mole fraction and temperature in the reactor with extra non-existent discretization along the edges for inlet gas convection. 
- `_getk0` : returns static thermal conductivity in the reactor. 
- `_getk` : returns the effective dynamic thermal conductivity in the reactor and the Reynolds number. 
- `_getdi0` : returns the static mass diffusion in the reactor. 
- `_getdi` : returns the dynamic mass diffusion in the reactor. 
- `_getcpg` : returns array of heat capacity of the gas in the reactor. 

Further information on the equations used can be found in the docs folder. 
