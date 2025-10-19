# -*- coding: utf-8 -*-
"""
Created on Sat Feb 22 18:48:20 2025

@author: cjs227
"""

# absorbhx_system/__init__.py

# Import main System class
from .base_system import System

#Import Reactor Class
from .absorbhxreactor.base_reactor import Reactor

#Import all preset Systems
from .preset.preset_system import *

#Import version information
from .version import __version__

#Print package version
print(f"Absorb-HX System package version : {__version__}")