"""Sleep deprivation and recovery protocols (Phillips & Robinson 2008, sections 2.2 and 4).

These work on any SleepWakeModel, so the 2007 and the 2008 parameter sets can be
compared with the same code. Times are in s unless the name says hours.
"""
import numpy as np

from .parameters import DAY, HOUR
from .model import SimulationResult


def waking_values(model, baseline=None):
    """(V_v, V_m) used to hold the model awake: their mean over the normal wake period."""
    if baseline is None:
        baseline = model.run(DAY)
    awake = baseline.is_awake()
    return baseline.V_v[awake].mean(), baseline.V_m[awake].mean()


def held_awake(model, H_start, duration, hold, t_start=0.0, dt_out=60.0):
    """Keep the model awake for `duration`: V_v and V_m are frozen at `hold` = (V_v, V_m).

    This is the paper's way of modelling deprivation (dV_v/dt = dV_m/dt = 0). With Q_m
    constant, eq (6) of the 2008 paper has the exact solution
    H(t) = mu Q_m + (H_start - mu Q_m) exp(-t / chi), eq (7). Returns a SimulationResult.
    """
    p = model.params
    V_v, V_m = hold
    t = np.arange(0.0, duration + dt_out / 2, dt_out)
    H_max = p.mu * model.firing_rate(V_m)  # level H saturates to if wake never ends
    H = H_max + (H_start - H_max) * np.exp(-t / p.chi)
    states = np.array([np.full_like(t, V_v), np.full_like(t, V_m), H])
    return SimulationResult(model, t_start + t, states)


def sleep_deprivation(model, hours_awake, days_before=1, days_after=3, hold=None, dt_out=60.0):
    """Normal sleep, then `hours_awake` of forced wake starting at a normal waking time, then recovery.

    Returns one SimulationResult for the whole protocol. Its attribute `deprivation`
    is (start, end) of the forced wake in s.
    """
    baseline = model.run(DAY, dt_out=dt_out)
    if hold is None:
        hold = waking_values(model, baseline)
    t_wake = baseline.wake_times()[0] + days_before * DAY

    before = model.simulate(t_wake, baseline.states[:, 0], dt_out=dt_out)
    held = held_awake(model, before.H[-1], hours_awake * HOUR, hold, t_start=before.t[-1], dt_out=dt_out)
    after = model.simulate(days_after * DAY, held.final_state(), t_start=held.t[-1], dt_out=dt_out)

    parts = (before, held, after)
    result = SimulationResult(
        model,
        np.concatenate([part.t if i == 0 else part.t[1:] for i, part in enumerate(parts)]),
        np.concatenate([part.states if i == 0 else part.states[:, 1:] for i, part in enumerate(parts)], axis=1),
    )
    result.deprivation = (held.t[0], held.t[-1])
    return result


def recovery_sleep(model, hours_awake, nights=3, hold=None, dt_out=60.0):
    """Length in hours of each of the first `nights` sleep episodes of recovery.

    The model is kept awake for `hours_awake` counted from a normal waking time, and
    recovery then starts at the normal bedtime (as in Figs 6-8 of the 2008 paper), so
    that deprivations of different length are compared at the same circadian phase.
    """
    baseline = model.run(DAY, dt_out=dt_out)
    if hold is None:
        hold = waking_values(model, baseline)
    H_wake = baseline.H[np.searchsorted(baseline.t, baseline.wake_times()[0])]
    held = held_awake(model, H_wake, hours_awake * HOUR, hold, dt_out=dt_out)
    bedtime = baseline.sleep_onsets()[0]

    recovery = model.simulate((nights + 1) * DAY, held.final_state(), t_start=bedtime, dt_out=dt_out)
    onsets, wakes = recovery.sleep_onsets()[:nights], recovery.wake_times()[:nights]
    return (wakes - onsets) / HOUR


def switch_on(reference, model, days, switch_hour=12.0, settle_days=15, dt_out=60.0):
    """Start on the settled cycle of `reference`, then run `model` from there for `days`.

    Shows the transient rather than only the steady state: e.g. a healthy sleeper
    whose insomnia mechanism (and alarm) is switched on at clock time switch_hour
    of day 0, and how the cycle and the sleep debt evolve until the new periodic
    solution is reached. The default noon switch happens while awake, so no sleep
    episode is cut in half, and nightly_sleep_hours() bins (noon to noon) start
    exactly at the switch.

    Returns the SimulationResult of `model` only, from t = switch_hour (s) on.
    """
    state = switch_state(reference, switch_hour, settle_days)
    return model.simulate(days * DAY, state, t_start=switch_hour * HOUR, dt_out=dt_out)


def switch_state(reference, switch_hour=12.0, settle_days=15):
    """State of the settled `reference` at clock time switch_hour of day 0 (start of switch_on)."""
    state = reference.settle(settle_days)
    if switch_hour > 0:
        state = reference.simulate(switch_hour * HOUR, state, dt_out=switch_hour * HOUR).final_state()
    return state
