"""Phillips & Robinson sleep-wake model (2007 paper, and the 2008 paper with sleep deprivation).

Submodules:
  parameters  units (HOUR, DAY), the ModelParameters dataclass, NOMINAL (2007 Table 2) and PARAMS_2008 (2008 Table 1)
  model       sigmoid, SleepWakeModel (2007), Model2008, HyperarousalModel, AlarmModel, ExternalDriveModel, SimulationResult, parameter_sweep
  profiles    drive profiles of time: constant, sinusoidal and sawtooth
  pharmacology  oral drug profile scaled by EC50 and Hill blockade
  analysis    steady state analysis of the VLPO-MA switch (folds, D0 and D_F, K_v1, K_v2)
  protocols   sleep deprivation and recovery (held_awake, sleep_deprivation, recovery_sleep),
              switch_on (start from a settled reference, then run another model)

Units: time in s, voltages in mV, firing rates in 1/s, somnogen H in nM.
Plotting helpers live in sleepwake.plotting and are not imported here.
"""
from .parameters import HOUR, DAY, ModelParameters, NOMINAL, PARAMS_2008
from .model import (
    sigmoid,
    SimulationResult,
    SleepWakeModel,
    ExternalDriveModel,
    Model2008,
    OrexinAntagonistModel,
    HyperarousalModel,
    AlarmModel,
    natural_wake_hour,
    daily_window,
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
from .protocols import waking_values, held_awake, sleep_deprivation, recovery_sleep, switch_on, switch_state

__all__ = [
    "HOUR", "DAY", "ModelParameters", "NOMINAL", "PARAMS_2008",
    "Model2008", "OrexinAntagonistModel", "HyperarousalModel", "AlarmModel", "natural_wake_hour", "daily_window", "oral_dose_profile", "hill_blockade",
    "sigmoid", "SimulationResult", "SleepWakeModel", "ExternalDriveModel", "parameter_sweep",
    "constant_profile", "sinusoidal_profile", "sawtooth_profile",
    "f_v", "asymptote_wake", "asymptote_sleep", "turning_points", "fold_drives",
    "D0_and_DF", "K_v1", "K_v2", "coupling_from_K1", "s_curve", "tipping_points", "tipping_map", "critical_A",
    "waking_values", "held_awake", "sleep_deprivation", "recovery_sleep", "switch_on", "switch_state",
]
