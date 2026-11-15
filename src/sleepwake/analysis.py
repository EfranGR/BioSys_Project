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


def _format_clock_time(t, clock_offset_hours=0.0):
    """Segundos de simulación -> 'HH:MM' (reloj = t/3600 + offset, módulo 24 h)."""
    minutes = int(round(((t / HOUR + clock_offset_hours) % 24.0) * 60)) % (24 * 60)
    return f"{minutes // 60:02d}:{minutes % 60:02d}"


def _crossings(t, x, threshold):
    """Cruces de `x` con `threshold` por interpolación lineal.

    Devuelve (bedtimes, wakes): cruces descendentes (vigilia->sueño) y
    ascendentes (sueño->vigilia). Nunca crea cruces en los extremos.
    """
    asleep = x < threshold
    down = np.where(~asleep[:-1] & asleep[1:])[0]
    up = np.where(asleep[:-1] & ~asleep[1:])[0]

    def interp(i):
        f = (threshold - x[i]) / (x[i + 1] - x[i])
        return t[i] + f * (t[i + 1] - t[i])

    return interp(down), interp(up)


def measure_sleep_cycle(
    result,
    sleep_threshold=None,
    clock_offset_hours=0.0,
    anchor_wake_clock=7.0,
    period=DAY,
    period_tol_s=120.0,
    verbose=True,
):
    """Mide el último ciclo completo [bedtime, bedtime] de `result`.

    Referencia temporal
    -------------------
    run() asienta un número entero de días y reinicia t en 0, así que t=0 es
    medianoche del reloj del modelo (C_max a t=alpha=16 h): clock_offset_hours=0.

    anchor_wake_clock: el artículo de 2008 fija el despertar en las 07:00 y
    deduce la hora de acostarse. Además del reloj del modelo se devuelven las
    horas con ese ancla (bedtime_anchored / wake_anchored); pasa None para omitirlo.
    """
    t = np.asarray(result.t, dtype=float)
    Vm = np.asarray(result.V_m, dtype=float)
    Vv = np.asarray(result.V_v, dtype=float)
    H = np.asarray(result.H, dtype=float)

    if not (len(t) == len(Vm) == len(Vv) == len(H)):
        raise ValueError("t, V_m, V_v y H deben tener la misma longitud.")
    if len(t) < 2 or np.any(np.diff(t) <= 0):
        raise ValueError("Los tiempos deben ser estrictamente crecientes.")

    if sleep_threshold is None:
        signal, thr, criterion = Vm - Vv, 0.0, "V_m < V_v"
    else:
        signal, thr, criterion = Vm, float(sleep_threshold), f"V_m < {sleep_threshold:g} mV"

    warnings = []
    dt_med = float(np.median(np.diff(t)))
    if dt_med > 60.0:
        warnings.append(
            f"Muestreo grueso (dt mediano {dt_med:.0f} s): H_min/H_max pierden precisión."
        )

    bed, wake = _crossings(t, signal, thr)
    if len(bed) < 2:
        raise ValueError(
            f"Hacen falta >=2 acostarse para cerrar un ciclo; hay {len(bed)}. "
            "Simula más días (>=2 tras el warm-up) o revisa el criterio."
        )

    b0, b1 = bed[-2], bed[-1]  # último ciclo cerrado
    w_in = wake[(wake > b0) & (wake < b1)]
    if len(w_in) != 1:
        raise ValueError(
            f"Se esperaba 1 despertar entre t={b0 / HOUR:.2f} h y {b1 / HOUR:.2f} h; "
            f"hay {len(w_in)}. Revisa el criterio o la dinámica."
        )
    w = float(w_in[0])
    duration_h = (w - b0) / HOUR
    cycle_len = b1 - b0

    # H en el mismo ciclo, con extremos interpolados
    inside = (t > b0) & (t < b1)
    H_win = np.concatenate(([np.interp(b0, t, H)], H[inside], [np.interp(b1, t, H)]))
    H_min, H_max = float(H_win.min()), float(H_win.max())

    # Comprobaciones de calidad
    if abs(cycle_len - period) > period_tol_s:
        warnings.append(
            f"Ciclo de {cycle_len / HOUR:.3f} h != {period / HOUR:.1f} h: "
            "posible régimen no periódico o warm-up insuficiente."
        )
    if len(bed) >= 3:
        w_prev = wake[(wake > bed[-3]) & (wake < bed[-2])]
        if len(w_prev) == 1:
            d_prev = (w_prev[0] - bed[-3]) / HOUR
            if abs(d_prev - duration_h) > 0.05:
                warnings.append(
                    f"Duración del ciclo anterior {d_prev:.3f} h vs {duration_h:.3f} h: "
                    "aún no es periódico."
                )
    else:
        warnings.append("Solo 2 acostarse: no se pudo comparar con el ciclo anterior.")

    stats = {
        "criterion": criterion,
        "sleep_duration_h": duration_h,
        "bedtime": _format_clock_time(b0, clock_offset_hours),
        "wake_time": _format_clock_time(w, clock_offset_hours),
        "bedtime_s": float(b0),
        "wake_s": w,
        "cycle_length_h": cycle_len / HOUR,
        "H_min_nM": H_min,
        "H_max_nM": H_max,
        "H_range_nM": H_max - H_min,
        "warnings": warnings,
    }
    if anchor_wake_clock is not None:
        shift = anchor_wake_clock - ((w / HOUR + clock_offset_hours) % 24.0)
        stats["bedtime_anchored"] = _format_clock_time(b0, clock_offset_hours + shift)
        stats["wake_anchored"] = _format_clock_time(w, clock_offset_hours + shift)

    if verbose:
        print("--- Sleep-wake analysis (one full cycle, bedtime to bedtime) ---")
        print(f"Criterion      : {criterion}")
        print(f"Sleep duration : {duration_h:.2f} h")
        print(f"Bedtime        : {stats['bedtime']}  (model clock, t=0 at midnight)")
        print(f"Wake time      : {stats['wake_time']}")
        if anchor_wake_clock is not None:
            print(f"Anchored clock : bed {stats['bedtime_anchored']}, wake {stats['wake_anchored']} "
                  f"(wake fixed at {anchor_wake_clock:05.2f} h, as in the paper)")
        print(f"Cycle length   : {cycle_len / HOUR:.3f} h")
        print(f"H minimum      : {H_min:.4f} nM")
        print(f"H maximum      : {H_max:.4f} nM")
        print(f"H range        : {H_max - H_min:.4f} nM")
        for msg in warnings:
            print("WARNING:", msg)
    return stats


def run_sleep_analysis(
    model,
    analysis_days=4,
    sleep_threshold=None,
    clock_offset_hours=0.0,
):
    """Run the model after its built-in warm-up and measure one full cycle.

    4 days give 3-4 bedtimes, enough to close a cycle and compare it with the previous one.
    """
    result = model.run(analysis_days * DAY)
    stats = measure_sleep_cycle(
        result,
        sleep_threshold=sleep_threshold,
        clock_offset_hours=clock_offset_hours,
    )
    return result, stats