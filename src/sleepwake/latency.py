"""Protocolo de latencia de sueño (Phillips & Robinson 2008, Sec. 6.2).

(a) Fuera del tiempo en cama el modelo se mantiene despierto: V_v y V_m fijos en
    sus valores de vigilia (constantes). H sigue creciendo porque V_m fijo mantiene
    Q_m alta (solución exacta: H -> mu*Q_m con constante de tiempo chi).
(b) En "lights-off" se sueltan V_v y V_m y se integra el modelo completo.
(c) La latencia es el tiempo hasta que el sistema se asienta en sueño, con
    velocidad v = sqrt(dV_v/dt^2 + dV_m/dt^2) < 0.1 mV/min.
    OJO: la condición es sobre las DERIVADAS (velocidad en el plano V_v-V_m),
    no sobre las tensiones.

Se devuelven dos definiciones:
  latency_release_to_settle_min : desde la liberación hasta v < 0.1 mV/min en sueño.
  latency_transition_min        : del punto A (v sube por encima de 0.1) al B
                                  (v baja de 0.1), como en la Fig. 14 del artículo.

La transición considerada es la primera fase "en movimiento" (v > 0.1) que termina
con el modelo dormido (V_m < V_v). Un transitorio corto que vuelve a vigilia no
cuenta. Si no hay ninguna, la latencia es None (la vigilia sigue estable).
Reloj: horas del reloj del modelo (t=0 a medianoche, como en measure_sleep_cycle).
"""
import numpy as np

from .parameters import HOUR, DAY
from .analysis import measure_sleep_cycle, _format_clock_time

LATENCY_TAU = 20.0       # s, tau_v = tau_m para las simulaciones de latencia
SETTLED_SPEED = 0.1      # mV/min


def latency_model(model, tau=LATENCY_TAU):
    """Copia del modelo con tau_v = tau_m = tau (20 s por defecto)."""
    return model.with_params(tau_v=tau, tau_m=tau)


def speed_mV_per_min(model, t, V_v, V_m, H):
    """v = sqrt((dV_v/dt)^2 + (dV_m/dt)^2) en mV/min, con las derivadas exactas del modelo."""
    dv = model.dV_v(t, V_v, V_m, H)
    dm = model.dV_m(t, V_v, V_m, H)
    return 60.0 * np.hypot(dv, dm)


def default_waking_values(model, margin_h=1.0):
    """(V_v, V_m) de vigilia: ciclo base `margin_h` horas antes del acostarse natural."""
    base = model.run(2 * DAY, dt_out=60.0)
    cyc = measure_sleep_cycle(base, verbose=False)
    t_ref = cyc["bedtime_s"] - margin_h * HOUR
    return (float(np.interp(t_ref, base.t, base.V_v)),
            float(np.interp(t_ref, base.t, base.V_m)))


def _crossing(t, v, i, thr):
    f = (thr - v[i]) / (v[i + 1] - v[i])
    return t[i] + f * (t[i + 1] - t[i])


def sleep_latency(
    model,
    lights_off_h,
    waking_values=None,
    hold_from_h=None,
    window_h=3.0,
    dt_out=5.0,
    v_settled=SETTLED_SPEED,
):
    """Latencia de sueño con el protocolo de mantener despierto y soltar.

    lights_off_h  : hora del reloj del modelo del lights-off (0-24).
    waking_values : (V_v, V_m) constantes durante el hold. Por defecto, los del ciclo
                    base 1 h antes del acostarse natural (default_waking_values).
    hold_from_h   : inicio del hold (reloj del modelo). Por defecto, el despertar base.
    window_h      : duración máxima simulada tras soltar.
    """
    t_off = lights_off_h * HOUR

    base = model.run(2 * DAY, dt_out=60.0)
    cyc = measure_sleep_cycle(base, verbose=False)
    t_hold = cyc["wake_s"] % DAY if hold_from_h is None else hold_from_h * HOUR
    if t_hold > t_off:
        raise ValueError("El hold debe empezar antes del lights-off.")

    if waking_values is None:
        waking_values = default_waking_values(model)
    V_v_w, V_m_w = waking_values

    # (a) hold: V fijos, H exacta
    p = model.params
    H_inf = p.mu * float(model.firing_rate(V_m_w))
    H0 = float(np.interp(t_hold, base.t, base.H))
    H_off = H_inf + (H0 - H_inf) * np.exp(-(t_off - t_hold) / p.chi)

    # (b) soltar e integrar (t absoluto: respeta la fase circadiana)
    res = model.simulate(window_h * HOUR, [V_v_w, V_m_w, H_off], t_start=t_off, dt_out=dt_out)
    t, V_v, V_m, H = res.t, res.V_v, res.V_m, res.H

    # (c) velocidad y detección
    v = speed_mV_per_min(model, t, V_v, V_m, H)
    above = v > v_settled
    asleep = V_m < V_v

    warnings = []
    out = {
        "lights_off": _format_clock_time(t_off),
        "H_at_release_nM": float(H_off),
        "waking_values_mV": (V_v_w, V_m_w),
        "speed_at_release_mV_min": float(v[0]),
        "latency_release_to_settle_min": None,
        "latency_transition_min": None,
        "t_A": None, "t_B": None,
        "warnings": warnings,
    }

    # primera fase en movimiento que termina asentada y dormida
    n = len(t)
    i = 0
    found = False
    while i < n:
        if not above[i]:
            i += 1
            continue
        j = i
        while j < n and above[j]:
            j += 1                      # j = primera muestra con v <= thr (o n)
        if j == n:
            warnings.append(f"Sigue en movimiento al final de la ventana de {window_h:g} h.")
            break
        if asleep[j]:
            t_A = float(t[0]) if i == 0 else float(_crossing(t, v, i - 1, v_settled))
            t_B = float(_crossing(t, v, j - 1, v_settled))
            out.update({
                "latency_release_to_settle_min": (t_B - t_off) / 60.0,
                "latency_transition_min": (t_B - t_A) / 60.0,
                "t_A": _format_clock_time(t_A),
                "t_B": _format_clock_time(t_B),
            })
            found = True
            break
        i = j                            # transitorio que vuelve a vigilia: ignorar
    if not found and not warnings:
        warnings.append("No hay transición a sueño: la vigilia sigue estable tras soltar.")
    return out

def quasi_steady_V_v(model, t, H, V_m):
    """V_v de equilibrio con V_m fijo y D constante: D + nu_vm * Q(V_m)."""
    return float(model.drive(t, H) + model.params.nu_vm * model.firing_rate(V_m))

def settle_transition(model, t, V_v, V_m, H, t_off, v_settled=SETTLED_SPEED):
    """Detecta la primera transición (v > thr) que termina asentada y dormida.

    Devuelve (t_A, t_B, aviso): t_A y t_B en segundos (None si no hay transición).
    """
    v = speed_mV_per_min(model, t, V_v, V_m, H)
    above = v > v_settled
    asleep = V_m < V_v
    n = len(t)
    i = 0
    while i < n:
        if not above[i]:
            i += 1
            continue
        j = i
        while j < n and above[j]:
            j += 1                      # j = primera muestra con v <= thr (o n)
        if j == n:
            return None, None, "Sigue en movimiento al final de la ventana."
        if asleep[j]:
            t_A = float(t[0]) if i == 0 else float(_crossing(t, v, i - 1, v_settled))
            t_B = float(_crossing(t, v, j - 1, v_settled))
            return t_A, t_B, None
        i = j                            # transitorio que vuelve a vigilia: ignorar
    return None, None, "No hay transición a sueño: la vigilia sigue estable tras soltar."

PAPER_VM_WAKING = 1.15   # mV, valor de V_m fijo en el protocolo de Lamond (Sec. 6.2)