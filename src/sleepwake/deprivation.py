"""Protocolo de privación total de sueño (Phillips & Robinson 2008, Secs. 2.2 y 3.4, Fig. 5).

Convención temporal del artículo: t = 0 es el máximo del drive circadiano
(C(t) = c0 + cos[w(t - alpha)], pico en t_modelo = alpha). Por tanto
    t_artículo = t_modelo - alpha        (alpha = model.params.alpha = 16 h)

Protocolo (Fig. 5, 80 h de privación):
  1. Ciclo normal hasta el despertar normal más cercano a t = 40 h.
  2. Privación: V_v y V_m se mantienen en sus valores de vigilia (dV/dt = 0) y
     H crece. Con V_m fijo, H tiene solución exacta: H -> mu*Q_m con constante chi.
  3. En t = 120 h (circadiano máximo) se sueltan V_v y V_m y se integra el
     modelo completo: el exceso de H provoca el sueño de recuperación.
Curva continua = protocolo; discontinua = ciclo normal sin privación.
"""
from dataclasses import dataclass

import numpy as np

from .parameters import HOUR, DAY
from .analysis import measure_sleep_cycle
from .latency import (settle_transition, quasi_steady_V_v, PAPER_VM_WAKING)


@dataclass
class DeprivationResult:
    t_h: np.ndarray            # tiempo del artículo (h), 0 = máximo circadiano
    V_m: np.ndarray
    V_v: np.ndarray
    H: np.ndarray
    V_m_base: np.ndarray       # ciclo normal (sin privación)
    V_v_base: np.ndarray
    H_base: np.ndarray
    dH: np.ndarray             # H - H_base (0 antes de la privación)
    asleep: np.ndarray         # V_m < V_v en el protocolo
    start_h: float             # inicio real de la privación (h, tiempo del artículo)
    release_h: float
    waking_values: tuple       # (V_v, V_m) mantenidos
    first_night_sleep_h: float
    baseline_sleep_h: float


def plateau_waking_values(model, clock_h=None):
    """(V_v, V_m) de vigilia para mantener el modelo despierto (Sec. 2.2 del articulo).

    Por defecto (clock_h=None): el instante de mayor vigilia del ciclo normal, es decir
    el minimo de V_v y el maximo de V_m dentro de la vigilia (V_m > V_v), que coinciden
    (maximo circadiano, ~15:07 del reloj del modelo). Es lo que muestra la Fig. 5 del
    articulo (rectas planas en los valles de V_v y en el techo de V_m); el articulo no
    da el valor numerico. Con clock_h dado, usa los valores del ciclo a esa hora.
    """
    base = model.run(DAY, dt_out=60.0)
    if clock_h is None:
        awake = base.V_m > base.V_v
        i = int(np.argmax(np.where(awake, base.V_m - base.V_v, -np.inf)))
        return float(base.V_v[i]), float(base.V_m[i])
    t = clock_h * HOUR
    return (float(np.interp(t, base.t, base.V_v)),
            float(np.interp(t, base.t, base.V_m)))

def _crossings(t, x):
    """Cruces de x con 0: (descendentes, ascendentes), interpolados."""
    down = np.where((x[:-1] > 0) & (x[1:] <= 0))[0]
    up = np.where((x[:-1] <= 0) & (x[1:] > 0))[0]

    def interp(i):
        f = (0.0 - x[i]) / (x[i + 1] - x[i])
        return t[i] + f * (t[i + 1] - t[i])

    return interp(down), interp(up)


def simulate_deprivation(
    model,
    start_h=40.0,
    release_h=120.0,
    end_h=192.0,
    waking_values=None,
    dt_out=60.0,
):
    """Simula privación + recuperación (Fig. 5). Tiempos en horas del artículo.

    start_h        : se usa el despertar normal más cercano a este instante.
    release_h      : instante de liberación (120 h = máximo circadiano).
    waking_values  : (V_v, V_m) fijos durante la privación. Por defecto, los del
                     ciclo normal a las 12:00 (plateau de vigilia).
    """
    p = model.params
    alpha = p.alpha
    t_end = alpha + end_h * HOUR

    base = model.run(t_end, dt_out=dt_out)         # t_modelo desde 0 (medianoche)
    t = base.t

    # despertar normal más cercano a start_h
    _, wakes = _crossings(t, base.V_m - base.V_v)
    target = alpha + start_h * HOUR
    t_s = float(wakes[np.argmin(np.abs(wakes - target))])
    i_s = int(round(t_s / dt_out))
    i_r = int(round((alpha + release_h * HOUR) / dt_out))
    if not (0 < i_s < i_r < len(t) - 1):
        raise ValueError("Instantes de inicio, liberación y fin incompatibles.")
    t_s = t[i_s]

    if waking_values is None:
        waking_values = plateau_waking_values(model)
    V_v_w, V_m_w = waking_values

    # Privación: H exacta con V_m fijo
    H_inf = p.mu * float(model.firing_rate(V_m_w))
    H_s = float(base.H[i_s])
    H_hold = lambda tt: H_inf + (H_s - H_inf) * np.exp(-(tt - t_s) / p.chi)

    V_m = base.V_m.copy()
    V_v = base.V_v.copy()
    H = base.H.copy()
    V_m[i_s:i_r] = V_m_w
    V_v[i_s:i_r] = V_v_w
    H[i_s:i_r] = H_hold(t[i_s:i_r])

    # Recuperación: se sueltan V_v y V_m y se integra el modelo completo
    n_rec = len(t) - i_r
    rec = model.simulate(t[-1] - t[i_r], [V_v_w, V_m_w, float(H_hold(t[i_r]))],
                         t_start=t[i_r], dt_out=dt_out)
    V_m[i_r:] = rec.V_m[:n_rec]
    V_v[i_r:] = rec.V_v[:n_rec]
    H[i_r:] = rec.H[:n_rec]

    dH = H - base.H
    asleep = V_m < V_v

    # primera noche de recuperación: primer sueño tras la liberación
    d = (V_m - V_v)[i_r:]
    down, up = _crossings(t[i_r:], d)
    first_night = np.nan
    if len(down):
        later = up[up > down[0]]
        if len(later):
            first_night = float(later[0] - down[0]) / HOUR

    keep = t >= alpha
    return DeprivationResult(
        t_h=(t[keep] - alpha) / HOUR,
        V_m=V_m[keep], V_v=V_v[keep], H=H[keep],
        V_m_base=base.V_m[keep], V_v_base=base.V_v[keep], H_base=base.H[keep],
        dH=dH[keep], asleep=asleep[keep],
        start_h=(t_s - alpha) / HOUR, release_h=release_h,
        waking_values=(V_v_w, V_m_w),
        first_night_sleep_h=first_night,
        baseline_sleep_h=measure_sleep_cycle(base, verbose=False)["sleep_duration_h"],
    )

def recovery_sweep(model, deprivation_h, release_clock_h=None, n_nights=3,
                   waking_values=None, dt_out=60.0):
    """Duración del sueño de las n primeras noches tras L horas de privación.

    La privación termina en `release_clock_h` (por defecto el acostarse normal del
    modelo) y empieza L horas antes. Durante la privación V_v y V_m están fijos
    (Sec. 2.2) y H crece con solución exacta. Devuelve un dict con arrays por L.
    """
    p = model.params
    base = model.run(2 * DAY, dt_out=60.0)
    cyc = measure_sleep_cycle(base, verbose=False)
    baseline = cyc["sleep_duration_h"]
    t_release = (cyc["bedtime_s"] % DAY) if release_clock_h is None else release_clock_h * HOUR
    t_release += 3 * DAY                                  # tiempo absoluto lejos de t = 0
    if waking_values is None:
        waking_values = plateau_waking_values(model)
    V_v_w, V_m_w = waking_values
    H_inf = p.mu * float(model.firing_rate(V_m_w))

    day = base.t <= DAY
    H_day, t_day = base.H[day], base.t[day]

    nights = np.full((len(deprivation_h), n_nights), np.nan)
    for k, L in enumerate(deprivation_h):
        t_s = t_release - L * HOUR
        H_s = float(np.interp(t_s % DAY, t_day, H_day))
        H_r = H_inf + (H_s - H_inf) * np.exp(-(L * HOUR) / p.chi)
        rec = model.simulate((n_nights + 1) * DAY, [V_v_w, V_m_w, H_r],
                             t_start=t_release, dt_out=dt_out)
        down, up = _crossings(rec.t, rec.V_m - rec.V_v)
        for j in range(n_nights):
            if j < len(down):
                later = up[up > down[j]]
                if len(later):
                    nights[k, j] = (later[0] - down[j]) / HOUR
    deprivation_h = np.asarray(deprivation_h, dtype=float)
    debt = deprivation_h / 24.0 * baseline
    cumulative = np.cumsum(nights - baseline, axis=1) / debt[:, None]
    return {"L_h": deprivation_h, "nights_h": nights, "baseline_h": baseline,
            "cumulative_fraction": cumulative}


def tib_protocol(model, tib_h=9.0, skip_nights=1, n_nights=6, lights_off_h=22.75,
                 V_m_waking=PAPER_VM_WAKING, V_v_waking=None, settle_days=20, dt_out=5.0):
    """Protocolo de tiempo en cama limitado (Lamond et al. 2007, Sec. 6.2).

    Cada día: V_m fijo en V_m_waking hasta el lights-off (V_v cuasi-estacionario, o
    fijo si se da V_v_waking). En el lights-off se sueltan y se integra el modelo
    `tib_h` horas; al terminar el TIB se vuelve a forzar la vigilia.

    skip_nights: noches sin TIB tras el periodo de asentamiento = privación de sueño
    (con TIB de 9 h, 1 noche = 39 h y 2 noches = 63 h de vigilia, sea cual sea el
    lights-off). Devuelve {"baseline": última noche asentada, "nights": noches tras
    la privación}. El artículo no da la hora del TIB: lights_off_h es un parámetro libre.
    """
    p = model.params
    H_inf = p.mu * float(model.firing_rate(V_m_waking))
    base = model.run(2 * DAY, dt_out=60.0)
    day = base.t <= DAY
    t_on_clock = (lights_off_h + tib_h) * HOUR
    H_on = float(np.interp(t_on_clock % DAY, base.t[day], base.H[day]))
    t_on = (-1) * DAY + t_on_clock % DAY            # lights-on previo (día -1)

    lo_days = list(range(settle_days)) + [settle_days + skip_nights + j for j in range(n_nights)]
    out = []
    for d in lo_days:
        t_lo = d * DAY + lights_off_h * HOUR
        H_lo = H_inf + (H_on - H_inf) * np.exp(-(t_lo - t_on) / p.chi)
        V_v0 = (quasi_steady_V_v(model, t_lo, H_lo, V_m_waking)
                if V_v_waking is None else V_v_waking)
        res = model.simulate(tib_h * HOUR, [V_v0, V_m_waking, H_lo], t_start=t_lo, dt_out=dt_out)
        t_A, t_B, _ = settle_transition(model, res.t, res.V_v, res.V_m, res.H, t_lo)
        out.append({
            "day": d,
            "sleep_h": float(np.mean(res.V_m < res.V_v) * tib_h),
            "latency_transition_min": None if t_A is None else (t_B - t_A) / 60.0,
            "latency_release_to_settle_min": None if t_A is None else (t_B - t_lo) / 60.0,
            "H_lights_off_nM": float(H_lo),
        })
        H_on = float(res.H[-1])
        t_on = t_lo + tib_h * HOUR
    baseline = out[settle_days - 1]
    return {"baseline": baseline, "nights": out[settle_days:]}


def calibrate_waking_Vm(model, target_sleep_h=8.25, tib_h=9.0, lights_off_h=22.5,
                        bracket=(0.8, 1.15), tol=1e-4):
    """Held V_m of the TIB protocol that gives `target_sleep_h` of sleep in `tib_h` of time in bed.

    The paper fixes V_m = 1.15 mV "to produce 8.25 h normal sleep duration when allowed 9 h
    TIB" (Sec. 6.2), so the held value is a calibration of the protocol, not a model
    parameter. Bisection on the settled baseline night of `tib_protocol`; the sleep must
    grow with V_m inside `bracket` and the target must lie between its two ends.
    Use a model with tau_v = tau_m = 20 s (latency_model) to match the paper's runs.
    """
    def excess(vm):
        r = tib_protocol(model, tib_h, skip_nights=1, n_nights=1, lights_off_h=lights_off_h,
                         V_m_waking=vm)
        return r["baseline"]["sleep_h"] - target_sleep_h

    lo, hi = bracket
    f_lo, f_hi = excess(lo), excess(hi)
    if f_lo * f_hi > 0:
        raise ValueError(f"target {target_sleep_h} h is not inside the bracket: "
                         f"sleep = {f_lo + target_sleep_h:.2f} h at V_m = {lo}, {f_hi + target_sleep_h:.2f} h at {hi}")
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if excess(mid) * f_lo > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)