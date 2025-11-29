"""
GravLens Analysis Package

A modular Python package for gravitational lensing morphology analysis in the COSMOS field.
Provides utilities for catalog preprocessing, morphology calculations, redshift matching,
and training sample generation.

Author: Rahul M Karthik
"""

__version__ = "0.1.0"
__author__ = "Rahul M Karthik"

# Import key modules for easy access
from . import catalog
from . import morphology
from . import redshift
from . import preprocessing
from . import visualization

__all__ = [
    "catalog",
    "morphology",
    "redshift",
    "preprocessing",
    "visualization",
]
