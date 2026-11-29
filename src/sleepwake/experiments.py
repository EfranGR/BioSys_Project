"""Matched insomnia models, the bedtime protocol and the single-dose outcomes (Steps 5 to 7).

One protocol is used for calibration, sensitivity analysis and dosing:

* tau_v = tau_m = 20 s (Phillips & Robinson 2008, Sec. 6.2);
* outside the time in bed the model is held awake, V_m fixed at the subject's own mean
  waking voltage and V_v at rest for it, while H keeps evolving;
* lights off at 22:30 for the 2008 values, 9 h in bed, then held awake again;
* WARMUP_NIGHTS drug-free nights, the dose on the next night, then one more night;
* latency = time from lights off until the switch settles asleep (speed < 0.1 mV/min);
  a night without sleep counts as the whole time in bed.

mu is fixed in the main results. CoupledDrugModel is the sensitivity case in which mu
follows a slow average of the drug-induced change of A.
"""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

from .parameters import HOUR, DAY, NOMINAL, PARAMS_2008, ModelParameters
from .model import Model2008, daily_window
from .insomnia import DrugModel
from .pharmacology import oral_dose_profile, hill_blockade
from .analysis import fold_drives, critical_A
from .latency import settle_transition, quasi_steady_V_v, LATENCY_TAU

TIB = 9.0 * HOUR            # time in bed
LIGHTS_OFF_2008 = 22.5      # clock hour of lights off with the 2008 values
WARMUP_NIGHTS = 10
A_ORX_FRACTION = 0.6        # orexin part of the healthy A (0.78 of 1.3 mV, Fulcher et al. 2014)
LABEL_OFFSET_H = -0.5       # dose 30 min before lights off
SUBJECT_KINDS = ("healthy", "weak pressure", "hyperarousal")

# The 2007 values written in the 2008 form of the circadian signal:
# -6.3 * (1 + cos)/2 = -3.15 * (1 + cos), with the circadian peak moved to 16:00.
PARAMS_2007_CLOCK = NOMINAL.with_changes(nu_vc=-3.15, C_0=1.0, alpha=16 * HOUR)
PARAMETER_SETS = {"2008": PARAMS_2008, "2007": PARAMS_2007_CLOCK}


class EveningArousalModel(Model2008):
    """Extra MA input in the evening and at night only (hyperarousal).

    A(t) = A_0 + delta_A * G(t) * 3.5 / (4.5 + cos[w(t - alpha)]), with G the 18:00-06:00
    window. For the 2008 values this is exactly HyperarousalModel; the weight is written
    out so that it also exists for the 2007 values, where C_min = C_0 - 1 is zero.
    """

    def __init__(self, delta_A, params=PARAMS_2008, **solver_options):
        super().__init__(params=params, **solver_options)
        self.delta_A = float(delta_A)

    def with_params(self, **changes):
        return type(self)(self.delta_A, self.params.with_changes(**changes), rtol=self.rtol,
                          atol=self.atol, max_step=self.max_step, mxstep=self.mxstep)

    def ach_input(self, t):
        p = self.params
        weight = 3.5 / (4.5 + np.cos(2.0 * np.pi * (t - p.alpha) / p.period))
        gate = daily_window(t, 18.0, 6.0, 0.25, p.period)
        return p.A + self.delta_A * gate * weight


class CoupledDrugModel(DrugModel):
    """DrugModel in which mu rises when the drug lowers A (sensitivity case).

    mu_eff = mu * (A_0 / (A_0 + d))^k, where d is the exponential average (time constant
    tau_hours) of the change of A caused by the drug. Without drug d = 0 and mu_eff = mu,
    so every subject is unchanged when untreated.
    """

    state_names = ("V_v", "V_m", "H", "drug_average")

    def __init__(self, base, concentration_function, hill, a_orx, k=1.0, tau_hours=24.0):
        super().__init__(base, concentration_function, hill, a_orx)
        self.k = float(k)
        self.average_tau = float(tau_hours) * HOUR

    def effective_mu(self, average):
        return self.params.mu * (self.params.A / (self.params.A + average)) ** self.k

    def derivatives(self, t, state):
        V_v, V_m, H, average = state
        dH = (-H + self.effective_mu(average) * self.firing_rate(V_m)) / self.params.chi
        return [self.dV_v(t, V_v, V_m, H), self.dV_m(t, V_v, V_m, H), dH,
                (self.drug_input(t) - average) / self.average_tau]


@dataclass
class Subject:
    """A drug-free model, its held waking V_m and its state at the lights-on before the dose night."""

    kind: str
    model: Model2008
    V_m_hold: float
    lights_off_h: float
    H_lights_on: float      # H at the last drug-free lights on (s = t_lights_on)
    t_lights_on: float


@dataclass
class Night:
    latency_min: float      # TIB if the model never settles asleep
    sleep_h: float          # time asleep during the time in bed
    onset: float            # first time V_m < V_v (s), nan if never
    wake: float             # last wake-up in bed (s), lights on if still asleep
    t: np.ndarray
    V_m: np.ndarray
    slept: bool
    H_end: float
    average_end: float = 0.0


def drug_free_model(kind, value=None, params=PARAMS_2008, tau=LATENCY_TAU):
    """healthy; weak pressure (value = factor on nu_vh); hyperarousal (value = delta_A in mV)."""
    params = params.with_changes(tau_v=tau, tau_m=tau)
    if kind == "healthy":
        return Model2008(params)
    if kind == "weak pressure":
        return Model2008(params.with_changes(nu_vh=value * params.nu_vh))
    if kind == "hyperarousal":
        return EveningArousalModel(value, params)
    raise ValueError(f"unknown subject kind {kind!r}")


def free_running(model, days=2):
    """Settled free-running days, starting at midnight."""
    return model.simulate(days * DAY, model.settle(15), dt_out=60.0)


def _hold(model, V_m_hold, t_from, t_to, H, average=0.0):
    """H (and the drug average of the coupled model) after holding V_m from t_from to t_to."""
    p = model.params
    if not isinstance(model, CoupledDrugModel):
        H_inf = p.mu * float(model.firing_rate(V_m_hold))
        return H_inf + (H - H_inf) * np.exp(-(t_to - t_from) / p.chi), 0.0
    Q = float(model.firing_rate(V_m_hold))
    t = np.arange(t_from, t_to, 300.0)
    t = np.append(t, t_to)
    for a, b in zip(t[:-1], t[1:]):          # both equations are linear: exact steps
        middle = 0.5 * (a + b)
        drug = float(model.drug_input(middle))
        new_average = drug + (average - drug) * np.exp(-(b - a) / model.average_tau)
        H_inf = float(model.effective_mu(0.5 * (average + new_average))) * Q
        H = H_inf + (H - H_inf) * np.exp(-(b - a) / p.chi)
        average = new_average
    return H, average


def night(model, V_m_hold, t_lights_off, H, average=0.0, dt_out=5.0):
    """One night in bed, released from the held waking state at lights off."""
    V_v = quasi_steady_V_v(model, t_lights_off, H, V_m_hold)
    state = [V_v, V_m_hold, H] + ([average] if isinstance(model, CoupledDrugModel) else [])
    res = model.simulate(TIB, state, t_start=t_lights_off, dt_out=dt_out)
    _, t_B, _ = settle_transition(model, res.t, res.V_v, res.V_m, res.H, t_lights_off)
    asleep = res.V_m < res.V_v
    onset = float(res.t[np.argmax(asleep)]) if asleep.any() else np.nan
    wakes = res.wake_times()
    if asleep[-1] or not asleep.any():
        wake = float(res.t[-1])
    else:
        wake = float(wakes[-1])
    return Night(
        latency_min=TIB / 60.0 if t_B is None else (t_B - t_lights_off) / 60.0,
        sleep_h=float(np.mean(asleep) * TIB / HOUR),
        onset=onset, wake=wake, t=res.t, V_m=res.V_m, slept=bool(asleep.any()),
        H_end=float(res.H[-1]),
        average_end=float(res.variable("drug_average")[-1]) if isinstance(model, CoupledDrugModel) else 0.0,
    )


def make_subject(kind, value=None, params=PARAMS_2008, tau=LATENCY_TAU,
                 lights_off_h=LIGHTS_OFF_2008, warmup_nights=WARMUP_NIGHTS):
    """Build a subject and run its drug-free warm-up with the bedtime protocol."""
    return subject_from_model(kind, drug_free_model(kind, value, params, tau), lights_off_h, warmup_nights)


def subject_from_model(kind, model, lights_off_h=LIGHTS_OFF_2008, warmup_nights=WARMUP_NIGHTS):
    """Warm-up with the bedtime protocol for any drug-free model with a fixed mu.

    The model must already have tau_v = tau_m set (20 s for latency). Models whose mu
    changes with time (AdaptiveMuRampModel) are not supported, because the held-awake
    stretches use the closed-form H with params.mu.
    """
    free = free_running(model)
    awake = free.is_awake()
    V_m_hold = float(free.V_m[awake].mean())
    lights_on = (lights_off_h * HOUR + TIB) % DAY
    H = float(np.interp(lights_on, free.t, free.H))
    t_on = lights_on - DAY if lights_on > lights_off_h * HOUR else lights_on
    for k in range(warmup_nights):
        t_off = k * DAY + lights_off_h * HOUR
        H_off, _ = _hold(model, V_m_hold, t_on, t_off, H)
        H = night(model, V_m_hold, t_off, H_off, dt_out=60.0).H_end
        t_on = t_off + TIB
    return Subject(kind, model, V_m_hold, lights_off_h, H, t_on)


def s5_models(tau=LATENCY_TAU):
    """The insomnia models of Steps 5 and 6b, with tau_v = tau_m = tau, as {number: (name, group, model)}.

    Models 5 and 9 of S6b (A rising to 2.0 mV with mu = mu_0 A_0 / mean A) are left out:
    once A has settled they are exactly model 4, which is what a steady protocol sees.
    """
    from .model import HyperarousalModel
    from .insomnia import EveningStepModel
    p = PARAMS_2008.with_changes(tau_v=tau, tau_m=tau)
    return {
        1: ("nu_vh x 0.8", "homeostatic", Model2008(p.with_changes(nu_vh=0.8 * p.nu_vh))),
        2: ("mu x 0.8", "homeostatic", Model2008(p.with_changes(mu=0.8 * p.mu))),
        3: ("A = 1.6, mu A fixed", "combined", Model2008(p.with_changes(A=1.6, mu=p.mu * p.A / 1.6))),
        4: ("A = 2.0, mu A fixed", "combined", Model2008(p.with_changes(A=2.0, mu=p.mu * p.A / 2.0))),
        6: ("A night/day 1.6/1.0", "evening hyperarousal", EveningStepModel(night_A=1.6, day_A=1.0, params=p)),
        7: ("A night/day 2.0/1.0", "evening hyperarousal", EveningStepModel(night_A=2.0, day_A=1.0, params=p)),
        8: ("evening delta_A = 0.7", "evening hyperarousal", HyperarousalModel(delta_A=0.7, params=p)),
    }


def lights_off_for(params, tau=LATENCY_TAU):
    """Lights-off clock hour for a parameter set.

    22:30 for the 2008 values, which is 15 min before the healthy free-running sleep
    onset. Other parameter sets get the same 15 min before their own healthy onset.
    """
    free = free_running(drug_free_model("healthy", params=params, tau=tau))
    onset = float(free.sleep_onsets()[-1] / HOUR % 24.0)
    if params == PARAMS_2008:
        return LIGHTS_OFF_2008
    return (round((onset - 0.25) * 4) / 4) % 24.0


MATCH_BRACKETS = {"weak pressure": (1.0, 0.75), "hyperarousal": (0.0, 1.2)}


def match_subject(kind, target_latency_min, params=PARAMS_2008, tau=LATENCY_TAU,
                  lights_off_h=LIGHTS_OFF_2008, tol_min=0.05, max_steps=30):
    """Bisect the one insomnia parameter until the drug-free latency equals the target.

    Returns (value, subject). The bracket runs from the healthy value to the strongest
    deficit allowed (MATCH_BRACKETS); a ValueError says if the target is outside it.
    """
    def build(value):
        subject = make_subject(kind, value, params, tau, lights_off_h)
        return subject, two_nights(subject, subject.model, n_nights=1)[0].latency_min

    low, high = MATCH_BRACKETS[kind]          # latency grows from low to high
    latency_low, latency_high = build(low)[1], build(high)[1]
    if not latency_low <= target_latency_min <= latency_high:
        raise ValueError(f"{kind}: target {target_latency_min:.1f} min is outside "
                         f"{latency_low:.1f} to {latency_high:.1f} min")
    for _ in range(max_steps):
        value = 0.5 * (low + high)
        subject, latency = build(value)
        if abs(latency - target_latency_min) < tol_min:
            break
        low, high = (value, high) if latency < target_latency_min else (low, value)
    return value, subject


def dose_night_start(subject):
    """Lights-off time (s) of the night on which the dose is studied."""
    k = np.floor(subject.t_lights_on / DAY) + 1
    t_off = (k - 1) * DAY + subject.lights_off_h * HOUR
    while t_off <= subject.t_lights_on:
        t_off += DAY
    return float(t_off)


def two_nights(subject, model, n_nights=2):
    """The studied night and the following ones, starting from the subject's warm-up state."""
    t_on, H, average = subject.t_lights_on, subject.H_lights_on, 0.0
    t_off = dose_night_start(subject)
    nights = []
    for _ in range(n_nights):
        H_off, average = _hold(model, subject.V_m_hold, t_on, t_off, H, average)
        result = night(model, subject.V_m_hold, t_off, H_off, average)
        nights.append(result)
        H, average = result.H_end, result.average_end
        t_on, t_off = t_off + TIB, t_off + DAY
    return nights


def default_a_orx(subject):
    """Orexin part of A: the same fraction of the healthy A for every subject."""
    return A_ORX_FRACTION * subject.model.params.A


def dosed_model(subject, dose, offset_h, ec50, hill, a_orx=None, coupled=False, n_doses=1):
    """The subject's model with one dose (or one per night) at offset_h from lights off."""
    a_orx = default_a_orx(subject) if a_orx is None else a_orx
    first = dose_night_start(subject) + offset_h * HOUR
    profiles = [oral_dose_profile(dose, first + k * DAY, ec50) for k in range(n_doses)]

    def concentration(t):
        return sum(profile(t) for profile in profiles)

    cls = CoupledDrugModel if coupled else DrugModel
    return cls(subject.model, concentration, hill, a_orx)


@lru_cache(maxsize=None)
def _fold_into_sleep(params: ModelParameters, A):
    folds = fold_drives(Model2008(params.with_changes(A=A)))
    return np.nan if folds is None else float(folds[1])


@lru_cache(maxsize=None)
def a_critical(params: ModelParameters):
    return float(critical_A(Model2008(params.with_changes(tau_v=10.0, tau_m=10.0))))


def predicted_onset_change(subject, drug_model, control):
    """Plan eq (11): dD_fold / (dD/dt), in minutes (negative = earlier).

    dD_fold is read from the tipping-point map at the A in force at the untreated onset,
    dD/dt is the slope of the drive at lights off while the model is still held awake.
    """
    if not control.slept:
        return np.nan
    model = subject.model
    t_off = dose_night_start(subject)
    H_off, _ = _hold(model, subject.V_m_hold, subject.t_lights_on, t_off, subject.H_lights_on)
    h = 600.0
    drive = [model.drive(t, _hold(model, subject.V_m_hold, t_off, t, H_off)[0]) for t in (t_off - h, t_off + h)]
    slope = (drive[1] - drive[0]) / (2 * h)
    A_untreated = round(float(model.ach_input(control.onset)), 4)
    A_treated = round(float(drug_model.ach_input(control.onset)), 4)
    change = _fold_into_sleep(model.params, A_treated) - _fold_into_sleep(model.params, A_untreated)
    return float(change / slope / 60.0)


def latency_change(subject, control_latency_min, ec50, hill=1.0, a_orx=None, dose=20.0,
                   offset_h=LABEL_OFFSET_H):
    """Latency with drug minus without (min) on the dose night; the calibration outcome."""
    model = dosed_model(subject, dose, offset_h, ec50, hill, a_orx)
    return two_nights(subject, model, n_nights=1)[0].latency_min - control_latency_min


def ec50_for_change(subject, control_latency_min, target_change_min, hill=1.0, a_orx=None,
                    dose=20.0, bracket=(0.5, 1.0e5)):
    """EC50 (effective mg) at which the latency change equals the target (negative, min).

    The effect weakens steadily as EC50 grows, so there is at most one solution; nan if
    the target cannot be reached inside the bracket (for example when a_orx is too small).
    """
    def miss(log_ec50):
        return latency_change(subject, control_latency_min, np.exp(log_ec50), hill, a_orx, dose) - target_change_min

    low, high = np.log(bracket[0]), np.log(bracket[1])
    if not (miss(low) < 0.0 < miss(high)):
        return np.nan
    return float(np.exp(brentq(miss, low, high, xtol=1e-3)))


def dose_outcomes(subject, dose, offset_h, ec50, hill, a_orx=None, coupled=False, control=None):
    """All outcomes of Table 6 of the plan for one dose, drug minus the same nights without it."""
    control = two_nights(subject, subject.model) if control is None else control
    model = dosed_model(subject, dose, offset_h, ec50, hill, a_orx, coupled)
    treated = two_nights(subject, model)
    t_dose = dose_night_start(subject) + offset_h * HOUR
    t = np.arange(t_dose, t_dose + 3 * DAY, 60.0)
    A = model.ach_input(t) * np.ones_like(t)
    A_crit = a_critical(subject.model.params)
    first, second = treated
    return {
        "latency_control_min": control[0].latency_min,
        "latency_drug_min": first.latency_min,
        "latency_change_min": first.latency_min - control[0].latency_min,
        "predicted_change_min": predicted_onset_change(subject, model, control[0]),
        "sleep_control_h": control[0].sleep_h,
        "sleep_change_min": 60.0 * (first.sleep_h - control[0].sleep_h),
        "wake_change_min": (first.wake - control[0].wake) / 60.0,
        "next_latency_change_min": second.latency_min - control[1].latency_min,
        "next_sleep_change_min": 60.0 * (second.sleep_h - control[1].sleep_h),
        "E_8h": float(hill_blockade(model.concentration_function(t_dose + 8 * HOUR), hill)),
        "lowest_A": float(A.min()),
        "margin_to_cusp": float(A.min() - A_crit),
        "hours_below_A_crit": float(np.sum(A < A_crit) * 60.0 / HOUR),
    }
