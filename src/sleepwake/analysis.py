"""Steady state analysis of the fast VLPO-MA switch (section 3.1 of the paper).

D is treated as a fixed parameter here. This is fine because it changes much
more slowly than V_v and V_m (adiabatic approximation). Voltages and D are in mV.
"""
import numpy as np


def f_v(model, V_v, D):
    """f_v(V_v) = tau_v dV_v/dt in mV, eq (5).

    Obtained by setting dV_m/dt = 0 and substituting V_m into the V_v
    equation, so steady states are the roots of f_v.
    """
    p = model.params
    V_m = p.nu_mv * model.firing_rate(V_v) + p.A
    return -V_v + D + p.nu_vm * model.firing_rate(V_m)


def asymptote_wake(model, V_v, D):
    """Limit of f_v for V_v -> -inf (VLPO silent), eq (6)."""
    p = model.params
    return -V_v + D + p.nu_vm * model.firing_rate(p.A)


def asymptote_sleep(model, V_v, D):
    """Limit of f_v for V_v -> +inf (VLPO firing at Q_max), eq (7)."""
    p = model.params
    return -V_v + D + p.nu_vm * model.firing_rate(p.nu_mv * p.Q_max + p.A)


def turning_points(model, v_range=(-30.0, 20.0), points=200001):
    """Local minimum and maximum of f_v on a grid over v_range (mV).

    D only shifts f_v up and down, so D = 0 is used. Returns
    [(V_min, f_min), (V_max, f_max)], empty if the switch is not bistable.
    """
    V = np.linspace(*v_range, points)
    f = f_v(model, V, 0.0)
    slope_change = np.where(np.diff(np.sign(np.diff(f))) != 0)[0] + 1
    return [(V[i], f[i]) for i in slope_change]


def fold_drives(model):
    """Values of D (mV) at the two saddle-node bifurcations, D0 - D_F and D0 + D_F.

    Below the lower one only wake exists, above the upper one only sleep.
    Returns None if the switch is monostable (no hysteresis).
    """
    points = turning_points(model)
    if len(points) != 2:
        return None  # monostable, no hysteresis
    (_, f_min), (_, f_max) = points
    return -f_max, -f_min


def D0_and_DF(model):
    """Return (D0, D_F) in mV: the centre of the bistable region and its half width.

    Returns None if the switch is monostable.
    """
    folds = fold_drives(model)
    if folds is None:
        return None
    lower, upper = folds
    return 0.5 * (lower + upper), 0.5 * (upper - lower)


def K_v1(model, D):
    """Approximate wake root of f_v in mV, eq (8)."""
    p = model.params
    return D + p.nu_vm * model.firing_rate(p.A)


def K_v2(model, D):
    """Approximate sleep root of f_v in mV, eq (9)."""
    p = model.params
    return D + p.nu_vm * model.firing_rate(p.nu_mv * p.Q_max + p.A)


def coupling_from_K1(model, K1):
    """Coupling b (mV s) that gives the wake root K1 (mV), from eq (13).

    Assumes the symmetry nu_vm = nu_mv = b, so b = (K1 - a) / S(a) with a = A.
    Used to get the narrower loop (K1 = -7.5 mV) of Figure 3.
    """
    a = model.params.A
    return (K1 - a) / model.firing_rate(a)
