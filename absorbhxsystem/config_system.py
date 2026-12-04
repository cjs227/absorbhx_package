"""
Configuration parameters for the System
"""

time_variables = [
    'T',
    'T_ins',
    'cond',
    'conv',
    'accum',
    'heat_move',
    'cond_inner',
    'hw_outer',
    'x',
]

recordable_vars= {
    'Ave. T':           r"^Average Temperature$",
    'Heat Flow':        r"^Net Heat Flow$",
    'Heat Load':        r"^Total Heat Load$",
    'Total Accumulation':r"^Total Accum$",
    'Energy Stored':    r"^Energy Stored$",
    'Concentration':    r"^(Concentration|Average Concentration) ([A-Za-z0-9]+) (Axial|Radial) (100|[0-9]{1,2})%$",
    'Flow':             r"^(Average Flow|) ([A-Za-z0-9]+) (In|Out)$",
    'Temperature':      r"^(Temperature|Average Temperature) (Axial|Radial) (100|[0-9]{1,2})%$",
    'Conduction':       r"^(Conduction|Total Conduction) (Inside|Outside)$",
    'Reaction':         r"^Average (Reaction|Absorption) (Axial|Radial) (100|[0-9]{1,2})%$",
    'Total Reaction':   r"^Total (Reaction|Absorption)$",
    'Accumulation':     r"^(Accum|Average Accum) (Axial|Radial) (100|[0-9]{1,2})%$",
}
