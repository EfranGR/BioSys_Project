"""Insomnia models of Step 5 and a wrapper that adds the orexin antagonist to any of them.

EveningStepModel, AdaptiveMuRampModel and DAlarmModel are copied from the Step 5
notebook (s5_insomnia_models.ipynb), with the same equations and default values,
so that the Step 6b notebook can import them. Nothing in the rest of the package
is changed.

DrugModel is new: it lowers the MA input of any model by the blocked orexin part,
A(t) = A_model(t) - a_orx E(t), exactly as OrexinAntagonistModel does for the
healthy model (project plan, eq 10).
"""
import numpy as np

from .parameters import DAY, HOUR, PARAMS_2008
from .model import Model2008, daily_window
from .pharmacology import hill_blockade


class EveningStepModel(Model2008):
    """Step A between a daytime value and an evening/night value (18:00-06:00)."""

    def __init__(self, night_A, day_A=1.0, params=PARAMS_2008, **solver_options):
        super().__init__(params=params, **solver_options)
        self.night_A = float(night_A)
        self.day_A = float(day_A)

    def ach_input(self, t):
        clock = np.mod(np.asarray(t, dtype=float), self.params.period) / HOUR
        is_night = (clock >= 18.0) | (clock < 6.0)
        values = np.where(is_night, self.night_A, self.day_A)
        return float(values) if np.ndim(values) == 0 else values


class AdaptiveMuRampModel(Model2008):
    """A rises linearly from the healthy value to end_A, and mu follows the mean A inversely.

    The mean A is an exponential average with time constant adaptation_hours,
    and mu_eff(t) = mu_0 * A_0 / mean_A(t). The ramp starts at start_hour (s of
    the simulation clock divided by HOUR) and lasts ramp_days.
    """

    def __init__(self, end_A=2.0, ramp_days=3.0, adaptation_hours=24.0,
                 start_hour=12.0, params=PARAMS_2008, **solver_options):
        super().__init__(params=params, **solver_options)
        self.end_A = float(end_A)
        self.ramp_duration = float(ramp_days) * DAY
        self.adaptation_tau = float(adaptation_hours) * HOUR
        self.start_time = float(start_hour) * HOUR
        if self.ramp_duration <= 0 or self.adaptation_tau <= 0:
            raise ValueError("ramp_days and adaptation_hours must be positive")

    def ach_input(self, t):
        elapsed = np.maximum(np.asarray(t, dtype=float) - self.start_time, 0.0)
        fraction = np.clip(elapsed / self.ramp_duration, 0.0, 1.0)
        values = self.params.A + (self.end_A - self.params.A) * fraction
        return float(values) if np.ndim(values) == 0 else values

    def average_A(self, t):
        # Exact solution of tau * d(mean_A)/dt = A(t) - mean_A for the linear ramp,
        # starting at the healthy A when the mechanism switches on.
        elapsed = np.maximum(np.asarray(t, dtype=float) - self.start_time, 0.0)
        slope = (self.end_A - self.params.A) / self.ramp_duration
        during = self.params.A + slope * (
            elapsed - self.adaptation_tau * (1.0 - np.exp(-elapsed / self.adaptation_tau))
        )
        average_at_end = self.params.A + slope * (
            self.ramp_duration - self.adaptation_tau * (1.0 - np.exp(-self.ramp_duration / self.adaptation_tau))
        )
        after = self.end_A + (average_at_end - self.end_A) * np.exp(
            -(elapsed - self.ramp_duration) / self.adaptation_tau
        )
        values = np.where(elapsed <= self.ramp_duration, during, after)
        return float(values) if np.ndim(values) == 0 else values

    def effective_mu(self, t):
        return self.params.mu * self.params.A / self.average_A(t)

    def dH(self, t, V_v, V_m, H):
        p = self.params
        return (-H + self.effective_mu(t) * self.firing_rate(V_m)) / p.chi


class DAlarmModel(Model2008):
    """Wrap a model with a daily negative pulse in the VLPO drive D at the alarm time."""

    def __init__(self, base, alarm_hour=7.0, delta_D=-3.0, width_hours=0.25, edge_hours=0.03):
        super().__init__(params=base.params, rtol=base.rtol, atol=base.atol,
                         max_step=base.max_step, mxstep=base.mxstep)
        self.base = base
        self.alarm_hour = float(alarm_hour)
        self.delta_D = float(delta_D)
        self.width_hours = float(width_hours)
        self.edge_hours = float(edge_hours)

    def alarm_drive(self, t):
        return self.delta_D * daily_window(
            t, self.alarm_hour, self.alarm_hour + self.width_hours,
            self.edge_hours, self.params.period
        )

    def drive(self, t, H):
        return self.base.drive(t, H) + self.alarm_drive(t)

    def ach_input(self, t):
        return self.base.ach_input(t)

    def dV_v(self, t, V_v, V_m, H):
        return self.base.dV_v(t, V_v, V_m, H) + self.alarm_drive(t) / self.params.tau_v

    def dV_m(self, t, V_v, V_m, H):
        return self.base.dV_m(t, V_v, V_m, H)

    def dH(self, t, V_v, V_m, H):
        return self.base.dH(t, V_v, V_m, H)


class DrugModel(Model2008):
    """Any sleep-wake model plus one oral dose of the orexin antagonist.

    The drug removes part of the MA input of the wrapped model:
        A(t) = A_model(t) - a_orx * E(t),   E = c^n / (1 + c^n),
    where c(t) comes from oral_dose_profile (already scaled by EC50). The drive,
    the circadian signal and the somnogen equation of the wrapped model are kept,
    so the drug combines with every insomnia mechanism. To add the alarm too,
    wrap the result: DAlarmModel(DrugModel(model, ...)).
    """

    def __init__(self, base, concentration_function, hill, a_orx=0.78):
        super().__init__(params=base.params, rtol=base.rtol, atol=base.atol,
                         max_step=base.max_step, mxstep=base.mxstep)
        if not callable(concentration_function):
            raise TypeError("concentration_function must be callable")
        if not np.isfinite(a_orx) or a_orx < 0:
            raise ValueError("a_orx must be finite and non-negative")
        hill_blockade(0.0, hill)  # checks that the Hill exponent is valid
        self.base = base
        self.concentration_function = concentration_function
        self.hill = hill
        self.a_orx = a_orx

    def blockade(self, t):
        """Fraction of orexin receptors blocked, E(t), between 0 and 1."""
        return hill_blockade(self.concentration_function(t), self.hill)

    def drug_input(self, t):
        """Change of the MA input caused by the drug (mV, never positive)."""
        return -self.a_orx * self.blockade(t)

    def drive(self, t, H):
        return self.base.drive(t, H)

    def ach_input(self, t):
        return self.base.ach_input(t) + self.drug_input(t)

    def dV_v(self, t, V_v, V_m, H):
        return self.base.dV_v(t, V_v, V_m, H)

    def dV_m(self, t, V_v, V_m, H):
        return self.base.dV_m(t, V_v, V_m, H) + self.drug_input(t) / self.params.tau_m

    def dH(self, t, V_v, V_m, H):
        return self.base.dH(t, V_v, V_m, H)
