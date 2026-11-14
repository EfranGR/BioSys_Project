"""Steady state analysis of the fast VLPO-MA switch (section 3.1 of the paper).

D is treated as a fixed parameter here. This is fine because it changes much
more slowly than V_v and V_m (adiabatic approximation). Voltages and D are in mV.
"""
import numpy as np
from .parameters import HOUR, DAY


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


# -------------------------------------------
# Step 5: Sleep-cycle analysis after warm-up
# -------------------------------------------


def _format_clock_time(t, clock_offset_hours=0.0):
    """Convert simulation time in seconds to HH:MM."""
    hours = (t / HOUR + clock_offset_hours) % 24.0
    total_minutes = int(round(hours * 60)) % (24 * 60)

    hh = total_minutes // 60
    mm = total_minutes % 60

    return f"{hh:02d}:{mm:02d}"


def _sleep_intervals(t, Vm, sleep_threshold=-5.0):
    """
    Detect complete sleep intervals using Vm < sleep_threshold.

    Only actual threshold crossings are used.
    Incomplete intervals at the simulation boundaries are ignored.
    """
    asleep = Vm < sleep_threshold
    intervals = []

    sleep_start = None

    for i in range(len(t) - 1):

        if not asleep[i] and asleep[i + 1]:
            # Actual Wake -> Sleep transition
            fraction = (
                (sleep_threshold - Vm[i])
                / (Vm[i + 1] - Vm[i])
            )

            sleep_start = (
                t[i] + fraction * (t[i + 1] - t[i])
            )

        elif asleep[i] and not asleep[i + 1]:
            # Actual Sleep -> Wake transition
            fraction = (
                (sleep_threshold - Vm[i])
                / (Vm[i + 1] - Vm[i])
            )

            wake_time = (
                t[i] + fraction * (t[i + 1] - t[i])
            )

            if sleep_start is not None:
                intervals.append((sleep_start, wake_time))

            sleep_start = None

    # Do NOT artificially close an interval at t[-1].
    return intervals


def measure_sleep_cycle(
    result,
    sleep_threshold=-5.0,
    clock_offset_hours=0.0,
):
    """
    Measure sleep duration, bedtime, wake time and H range
    over the final 24-hour cycle of a simulation.

    Assumes:
        result.t  : simulation time in seconds
        result.V_m: MA membrane potential in mV
        result.H  : somnogen concentration in nM

    Sleep is defined by Vm < sleep_threshold.
    """

    t = np.asarray(result.t, dtype=float)
    Vm = np.asarray(result.V_m, dtype=float)
    H = np.asarray(result.H, dtype=float)

    if not (len(t) == len(Vm) == len(H)):
        raise ValueError("t, V_m and H must have the same length.")

    if len(t) < 2 or np.any(np.diff(t) <= 0):
        raise ValueError("Simulation times must be strictly increasing.")

    if t[-1] - t[0] < DAY:
        raise ValueError(
            "At least 24 hours of post-warm-up simulation are required."
        )

    # Select the final 24-hour window
    t_start = t[-1] - DAY
    mask = (t >= t_start) & (t <= t[-1])

    H_cycle = H[mask]

    # Detect sleep intervals using the complete available trajectory
    intervals = _sleep_intervals(t, Vm, sleep_threshold)

    # Keep only complete sleep episodes within the final 24 hours
    # Select the most recent complete sleep episode
    if not intervals:
        raise ValueError(
            "No complete sleep episode detected. "
            "Check the sleep threshold and simulation duration."
        )

    bedtime_seconds, wake_seconds = intervals[-1]
    sleep_duration = (wake_seconds - bedtime_seconds) / HOUR

    bedtime = _format_clock_time(
        bedtime_seconds, clock_offset_hours
    )

    wake_time = _format_clock_time(
        wake_seconds, clock_offset_hours
    )

    H_min = np.min(H_cycle)
    H_max = np.max(H_cycle)

    results = {
        "sleep_duration_h": sleep_duration,
        "bedtime": bedtime,
        "wake_time": wake_time,
        "H_min_nM": H_min,
        "H_max_nM": H_max,
    }

    print("\n--- Sleep-wake analysis (final 24 hours) ---")
    print(f"Sleep duration : {sleep_duration:.2f} h")
    print(f"Bedtime        : {bedtime}")
    print(f"Wake time      : {wake_time}")
    print(f"H minimum      : {H_min:.4f} nM")
    print(f"H maximum      : {H_max:.4f} nM")
    print(f"H range        : {H_max - H_min:.4f} nM")

    return results

def run_sleep_analysis(
    model,
    analysis_days=2,
    sleep_threshold=-5.0,
    clock_offset_hours=0.0,
):
    
    """
    Run the model after its built-in warm-up and analyse
    the final 24-hour sleep-wake cycle.
    """

    result = model.run(analysis_days * DAY)

    stats = measure_sleep_cycle(
        result,
        sleep_threshold=sleep_threshold,
        clock_offset_hours=clock_offset_hours,
    )

    return result, stats