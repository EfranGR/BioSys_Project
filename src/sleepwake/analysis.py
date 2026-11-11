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


# ------------------------------------------- Step 3: tipping points in the (A, D) plane

def s_curve(model, V_v=np.arange(-20.0, 10.0 + 1e-9, 0.1)):
    """Steps 1-2 of the plan: resting states for fixed A, without root finding.

    Choose V_v (default -20 to 10 mV in steps of 0.1 mV), then with the
    derivatives set to zero, eq (6):  V_m = nu_mv S(V_v) + A,  D = V_v - nu_vm S(V_m).
    Returns arrays (V_v, V_m, D): each position is one resting state.
    """
    p = model.params
    V_m = p.nu_mv * model.firing_rate(V_v) + p.A
    D = V_v - p.nu_vm * model.firing_rate(V_m)
    return V_v, V_m, D


def tipping_points(model):
    """Step 3: read the tipping points off the S-curve, returns (D_wake, D_sleep) in mV.

    Going down the list D rises, turns back, then rises again. The local maximum
    of D is the tipping point into sleep, the local minimum the one into wake.
    Returns None if D never turns back (no bistability, A below the cusp).
    """
    _, _, D = s_curve(model)
    turns = np.where(np.diff(np.sign(np.diff(D))) != 0)[0] + 1  # where D changes from rising to falling or back
    if len(turns) != 2:
        return None
    i_max, i_min = turns
    return D[i_min], D[i_max]


def tipping_map(model, A_values):
    """Step 4: tipping points for each A (mV), returns arrays (D_wake, D_sleep).

    NaN where the switch is not bistable.
    """
    points = [tipping_points(model.with_params(A=a)) or (np.nan, np.nan) for a in A_values]
    D_wake, D_sleep = np.array(points).T
    return D_wake, D_sleep


def critical_A(model, low=0.0, high=1.5, tol=1e-4):
    """Step 4: A_crit (mV), the cusp where the two curves meet (bisection on A)."""
    while high - low > tol:
        middle = 0.5 * (low + high)
        if tipping_points(model.with_params(A=middle)) is None:
            low = middle  # no switch at 'middle': the cusp is to the right
        else:
            high = middle  # switch exists at 'middle': the cusp is to the left
    return high
