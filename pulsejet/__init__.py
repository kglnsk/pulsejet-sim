"""Pulsejet working-cycle simulator.

Implementation of the thermogasdynamic pulsejet model of:
  * Khrulev & Muntyan (2026), "Mathematical model and computer program
    development for online modeling of pulse jet engine working cycle,
    parameters, and characteristics", Drone Syst. Appl. 14:1-32
    (dx.doi.org/10.1139/dsa-2025-0027)   -- the full engine model;
  * Khrulev (2023), "Determination of gas parameters in resonant pipes ...
    using the piston analogy method", EEJET 5/7(125):50-59  -- the piston
    analogy pipe model and its 1-D finite-difference cross-check.

See NOTES.md for the equation map and the list of detected misprints.
"""
from .config import (EngineConfig, Geometry, Fuel, Valve, Inlet,
                     Operating, ModelOptions)
from .engine import simulate, build_params, Result
from . import presets, onedim, gas

__all__ = ["EngineConfig", "Geometry", "Fuel", "Valve", "Inlet",
           "Operating", "ModelOptions", "simulate", "build_params",
           "Result", "presets", "onedim", "gas"]
