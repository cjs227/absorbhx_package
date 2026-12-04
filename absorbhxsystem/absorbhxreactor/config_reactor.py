"""
Default parameters for a Reactor
"""

default_params = {
    'w' :             -1,                       # wall thickness in cm. default of -1: defined in the code based on outer radius
    'w_ins' :         -1,                       # insulation thickness in cm. default of -1: same as outer radius of Reactor 
    'h_abs' :         0,                        # enthalpy of the absorbent in J per mol. default is 0 (undefined)
    's_abs' :         0,                        # entropy of the absorbent in J per mol per K. default is 0 (undefined) 
    'mm_abs' :        0,                        # molar mass of the absorbent in g per mole. default is 0 (undefined) 
    'num_abs' :       0,                        # number of ammonia in the absorption reaction. default is 0. (undefined)
    'abs_type' :      'Empty',                  # absorbent type. default is empty (undefined). e.g. MnCl2(1-2). used to fill other thermo. parameters from lookup table
    'h_cat' :         45900,                    # enthalpy of catalytic reaction under standand temperature in J per mol NH3. default is 45900. 
    'T0' :            -1,                       # initial temperature of the Reactor. default is -1: determined based on the equilibrium temperature of the absorbent. 
    'comps' :         ['N2','H2','NH3'],        # components in the system. default is ['N2','H2','NH3'] as for typical ammonia systems. can be anything, but must correspond to keys of other dictionaries. 
    'stoic_cat' : {                             # stoiciometry of the catalytic reaction for each component. default is ammonia synthesis. 
        'N2' :      -0.5,
        'H2' :      -1.5,
        'NH3' :     1,
    },                                          # stoiciometry of the absorption reaction for each component. default is ammonia absorption.
    'stoic_abs' : {
        'N2' :      0, 
        'H2' :      0,
        'NH3' :     -1,
    },
    'x0' : {                                    # initial composition in the Reactor in terms of the mole fractions of components. default is pure ammonia.
        'N2' :      0,
        'H2' :      0,
        'NH3' :     1,
    },                                          # molar mass of the components in g per mole. default is ammonia system. 
    'mm' : {
        'N2' :      28,
        'H2' :      2,
        'NH3' :     17,
    }, 
    'rat' :           1,                        # ratio of catalyst to absorbent. default is 1. 
    'T_amb' :         25,                       # ambient temperature in Celsius. default is 25. used to calculate the vapor pressure of ammonia. 
    'T_ext' :         -1,                       # external temperature in Celsius. default is -1: use the same as ambient temperature. 
    'cat_typ' :       "Fe",                     # type of catalyst being used. default is "Fe". can be "Fe" or "Ru"
    'k' : {                                     # thermal conductivity of the components in J per mol per cm per K. 
        'Sol' :     -1,                         # used to represent a solid 'solution' in the composite absorbent. used as the overall thermal conductivity when a value is provide (i.e. it is not -1)
        'Inert' :   6,
        'Cat' :     6,
        'Abs' :     0.3,
        'N2' :      0.03,
        'H2' :      0.18,
        'NH3' :     0.042,
        'SS' :      9,
        'Ins' :     0.024,
        'Ext' :     0.024,                      # default thermal conductivity of air. 0.04 W/m-K * 60 / 100 to get J per min per cm per K
    },
    'ro' :            -1,                       # density of the fluid in g per cm^3. default is -1: use the ideal gas law and the molar mass of components. 
    'mu' :            2E-5,                     # viscosity of the fluid in Pa - seconds. default is 2E-5. 
    'dens' : {                                  # bulk density of the components in g per cm^3. used to determine amount in each discretization and thermal mass. 
        'Inert' :   1,
        'Cat' :     1,
        'Abs' :     0.5,
        'SS' :      8,
        'Ins' :     0.025
    },
    'cp' : {                                    # heat capacity of the components in J per g per K for solids and J per mol per K for gases. 
        'Inert' :   0.5,
        'Cat' :     0.5,
        'Abs' :     1,
        'N2' :      -1,
        'H2' :      -1,
        'NH3' :     -1,
        'SS' :      0.5,
        'Ins' :     0.8
    },
    'diff' :          0.5,                      # diffusion coefficient under standard conditions in cm^2 per second. default is 0.5. 
    'eps' :           0.4,                      # void fraction in Reactor. default is 0.4. 
    'tor' :           3,                        # tortuosity in the Reactor. default is 3. 
    'd' :             0.5,                      # diameter of the particles in cm. default is 0.5. 
    'accum0'  :       -1,                       # initial fraction accumulation ammonia in the absorbent. default is -1: determine based on the type of Reactor. 
    'kabs' : {                                  # kinetic constants for the absorbent in 1/s and J per mol. 
        'kabs':     1E5,
        'Eaabs':    60000,
        'kdes':     1E5,
        'Eades':    60000
    }
}
