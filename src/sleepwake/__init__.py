"""Phillips & Robinson (2007) sleep-wake model.

Submodules:
  parameters  units (HOUR, DAY), the ModelParameters dataclass and NOMINAL (Table 2)
  model       sigmoid, SleepWakeModel, ExternalDriveModel, SimulationResult, parameter_sweep
  profiles    drive profiles of time: constant, sinusoidal and sawtooth
  pharmacology  oral drug profile scaled by EC50 and Hill blockade
  analysis    steady state analysis of the VLPO-MA switch (folds, D0 and D_F, K_v1, K_v2)

Units: time in s, voltages in mV, firing rates in 1/s, somnogen H in nM.
Plotting helpers live in sleepwake.plotting and are not imported here.
"""
from .parameters import HOUR, DAY, ModelParameters, NOMINAL
from .model import (
    sigmoid,
    SimulationResult,
    SleepWakeModel,
    ExternalDriveModel,
    Model2008,
    OrexinAntagonistModel,
    parameter_sweep,
)
from .profiles import constant_profile, sinusoidal_profile, sawtooth_profile
from .pharmacology import oral_dose_profile, hill_blockade
from .analysis import (
    f_v,
    asymptote_wake,
    asymptote_sleep,
    turning_points,
    fold_drives,
    D0_and_DF,
    K_v1,
    K_v2,
    coupling_from_K1,
    s_curve,
    tipping_points,
    tipping_map,
    critical_A,
)

__all__ = [
    "HOUR", "DAY", "ModelParameters", "NOMINAL",
    "sigmoid", "SimulationResult", "SleepWakeModel", "ExternalDriveModel", "parameter_sweep",
    "Model2008", "OrexinAntagonistModel", "oral_dose_profile", "hill_blockade",
    "constant_profile", "sinusoidal_profile", "sawtooth_profile",
    "f_v", "asymptote_wake", "asymptote_sleep", "turning_points", "fold_drives",
    "D0_and_DF", "K_v1", "K_v2", "coupling_from_K1", "s_curve", "tipping_points", "tipping_map", "critical_A",
]
