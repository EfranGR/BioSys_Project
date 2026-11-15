"""Figures 3, 5 and 7 of Phillips & Robinson (2007), the sleep-per-day table and
the (A, D) tipping-point map of Step 3.

Each figure function takes a model (or results) and returns a matplotlib
Figure. Saving is separate, see `save`.
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib.ticker import FixedLocator
from .deprivation import simulate_deprivation

from .parameters import HOUR, DAY
from .model import ExternalDriveModel, parameter_sweep, ExternalDriveModel2008
from .profiles import constant_profile, sinusoidal_profile, sawtooth_profile
from .analysis import D0_and_DF, coupling_from_K1, s_curve, tipping_points, tipping_map, critical_A


def save(fig, name, output_dir):
    """Write the figure to output_dir/name.png and name.pdf (created if missing)."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        fig.savefig(output_dir / f"{name}.{extension}", dpi=200, bbox_inches="tight")


# ---------------------------------------------------------------- figure 3

def hysteresis_loop(model, low, high, rate_per_hour):
    """Ramp D from low to high and back once; return (D, V_m) along the way.

    The model first sits at D = low for 5 h so that the ramp starts on the wake branch.
    """
    ramp = sawtooth_profile(low, high, rate_per_hour)
    start = ExternalDriveModel(constant_profile(low), model.params).simulate(5 * HOUR).final_state()
    result = ExternalDriveModel(ramp, model.params).simulate(2 * ramp.half_period, start, dt_out=10.0)
    return result.D, result.V_m

def hysteresis_loop_2008(model, low, high, rate_per_hour):
    """Ramp D from low to high and back once; return (D, V_m).

    The model first sits at D = low for 5 h.
    """

    ramp = sawtooth_profile(low, high, rate_per_hour)

    start = ExternalDriveModel2008(
        constant_profile(low),
        model.params
    ).simulate(5 * HOUR).final_state()

    result = ExternalDriveModel2008(
        ramp,
        model.params
    ).simulate(
        2 * ramp.half_period,
        start,
        dt_out=10.0
    )
    return result.D, result.V_m

def _mark_points(ax, D_slow, V_slow, D0, high):
    """Mark A (only sleep exists) and B (bistable, but on the sleep branch).

    Both points are taken on the way down of the slow nominal loop.
    """
    going_down = np.arange(len(D_slow)) > np.argmax(D_slow)
    for name, D_point in (("A", high - 0.03), ("B", D0)):
        i = np.argmin(np.abs(D_slow - D_point) + 1e3 * ~going_down)
        ax.plot(D_slow[i], V_slow[i], "ko", ms=4)
        ax.annotate(name, (D_slow[i], V_slow[i]), xytext=(0, -14), textcoords="offset points", ha="center")

def _add_inset(ax, model):
    """Inset: V_m over 48 h with the sinusoidal drive D = 0.77 + 0.42 cos(wt)."""
    sine_model = ExternalDriveModel(sinusoidal_profile(0.77, 0.42), model.params)
    result = sine_model.run(2 * DAY, settle_days=3)
    inset = ax.inset_axes([0.1, 0.1, 0.35, 0.3])
    inset.plot(result.t_hours, result.V_m, "k-", lw=1)
    inset.set_xlim(0, 48)
    inset.set_xticks([0, 24, 48])
    inset.set_xlabel("t (h)", fontsize=8, labelpad=1)
    inset.set_ylabel(r"$V_m$", fontsize=8, labelpad=1)
    inset.tick_params(labelsize=7)


def figure_3(model):
    """Hysteresis of V_m against an externally ramped drive D."""
    D0, _ = D0_and_DF(model)
    low, high = 0.7, 1.3

    # narrower loop: smaller mutual inhibition, nu_vm = nu_mv given by K1 = -7.5 mV
    nu_narrow = coupling_from_K1(model, -7.5)
    narrow = model.with_params(nu_vm=nu_narrow, nu_mv=nu_narrow)

    fig, ax = plt.subplots(figsize=(6.5, 5))
    curves = [
        (model, 0.02, "--", r"$\pm0.02$ mV h$^{-1}$, $K_1=-8.0$ mV"),
        (model, 0.5, ":", r"$\pm0.5$ mV h$^{-1}$, $K_1=-8.0$ mV"),
        (narrow, 0.02, "-", r"$\pm0.02$ mV h$^{-1}$, $K_1=-7.5$ mV"),
    ]
    loops = []
    for loop_model, rate, style, label in curves:
        D, V_m = hysteresis_loop(loop_model, low, high, rate)
        loops.append((D, V_m))
        ax.plot(D, V_m, color="k", ls=style, lw=1.2, label=label)

    _mark_points(ax, *loops[0], D0, high)

    ax.annotate("Wake", (low + 0.02, 0.2))
    ax.annotate("Sleep", (high - 0.1, -6.2))
    ax.annotate("", xy=(0.9, 1.3), xytext=(0.8, 1.3), arrowprops={"arrowstyle": "->"})
    ax.annotate("", xy=(1.1, -8.3), xytext=(1.2, -8.3), arrowprops={"arrowstyle": "->"})

    ax.set_xlim(low, high)
    ax.set_ylim(-9, 2)
    ax.set_xlabel(r"$D$ (mV)")
    ax.set_ylabel(r"$V_m$ (mV)")
    ax.yaxis.set_major_locator(MultipleLocator(2))
    ax.legend(frameon=False, loc="upper right", fontsize=8)

    _add_inset(ax, model)
    fig.tight_layout()
    return fig



def figure_3_2008(model):
    """Plot the original 2008 hysteresis loop with paper annotations."""

    low, high = 0.0, 3.5

    D, V_m = hysteresis_loop_2008(
        model, low, high, rate_per_hour=0.02
    )

    fig, ax = plt.subplots(figsize=(6.5, 5))

    D1 = 1.438
    D2 = 2.472

    # Vertical threshold lines (drawn behind the hysteresis curve)
    ax.axvline(
        D1, color="gray", linestyle="--",
        linewidth=0.8, zorder=1
    )
    ax.axvline(
        D2, color="gray", linestyle="--",
        linewidth=0.8, zorder=1
    )

    # Hysteresis curve (drawn in front of threshold lines)
    ax.plot(
        D, V_m,
        color="black",
        linewidth=1.3,
        zorder=3
    )

    # Threshold labels
    ax.text(D1 - 0.10, -18.0, r"$D_1$",
            ha="center", va="top", fontsize=11)

    ax.text(D2 - 0.08, -18.0, r"$D_2$",
            ha="center", va="top", fontsize=11)

    # State labels
    ax.text(0.30, 1.8, "Wake", fontsize=10)
    ax.text(2.85, -13.0, "Sleep", fontsize=10)
    # Keep the hysteresis curve above the vertical threshold lines
    ax.plot(D, V_m, color="black", linewidth=1.5, zorder=4)

    # -------------------------------------------------
    # Arrows following the four directions of the loop
    # -------------------------------------------------
    arrow_style = dict(
    arrowstyle="-|>",
    color="black",
    linewidth=1.2,
    mutation_scale=12,
)

    # Find the turning point of the triangular drive
    peak = np.argmax(D)

    # 1. Upper branch: Wake state, moving to the right
    i = int(0.30 * peak)
    j = int(0.38 * peak)

    ax.annotate(
        "",
        xy=(D[j]+1, V_m[j]+0.3),
        xytext=(D[i]+0.5, V_m[i]+0.3),
        arrowprops=arrow_style,
        zorder=6,
    )

    # 2. Right transition: Wake -> Sleep (downward)
    # Find the steepest downward section before the peak
    upper_diff = np.diff(V_m[:peak + 1])
    j = np.argmin(upper_diff)

    i0 = max(0, j - 8)
    i1 = min(peak, j + 8)

    ax.annotate(
        "",
        xy=(D[i1]+0.1, V_m[i1]+0.3),
        xytext=(D[i0]+0.1, V_m[i0]+0.3),
        arrowprops=arrow_style,
        zorder=6,
    )

    # 3. Lower branch: Sleep state, moving left and slightly upward
    n = len(D)
    i = peak + int(0.30 * (n - peak))
    j = peak + int(0.40 * (n - peak))

    ax.annotate(
        "",
        xy=(D[j] - 0.6, V_m[j] + 2.2),
        xytext=(D[i] - 0.1, V_m[i] - 0.1),
        arrowprops=arrow_style,
        zorder=6,
    )

    # 4. Left transition: Sleep -> Wake
    # Longer arrow, shifted slightly downward
    lower_diff = np.diff(V_m[peak:])
    j = peak + np.argmax(lower_diff)

    i0 = max(peak, j - 12)
    i1 = min(n - 1, j + 12)
    ax.annotate(
        "",
        xy=(D[i1] - 0.1, V_m[i1] - 0.5),
        xytext=(D[i0] - 0.1, V_m[i0] - 1.0),
        arrowprops=arrow_style,
        zorder=6,
    )

    # Axes
    ax.set_xlim(0, 3.5)
    ax.set_ylim(-20, 5)

    ax.set_xlabel(r"$D$ (mV)")
    ax.set_ylabel(r"$V_m$ (mV)")

    ax.yaxis.set_major_locator(MultipleLocator(5))

    fig.tight_layout()

    return fig



# ---------------------------------------------------------------- figure 5

def figure_5(model, hours=72):
    """V_m, V_v and H over `hours` hours of the settled nominal cycle."""
    result = model.run(hours * HOUR)

    fig, axes = plt.subplots(3, 1, figsize=(7, 6.5), sharex=True)
    rows = [
        (result.V_m, r"$V_m$ (mV)", (-20, 5)),
        (result.V_v, r"$V_v$ (mV)", (-15, 10)),
        (result.H, r"$H$ (nM)", (10, 17)),
    ]
    for ax, (values, label, limits) in zip(axes, rows):
        ax.plot(result.t_hours, values, "k-", lw=1.2)
        ax.set_ylabel(label)
        ax.set_ylim(*limits)
        ax.yaxis.set_major_locator(MultipleLocator(5))

    axes[-1].set_xlim(0, hours)
    axes[-1].xaxis.set_major_locator(MultipleLocator(12))
    axes[-1].set_xlabel("t (h)")
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------- figure 7

# (panel, label, parameter name, values). mu and chi are in seconds in ModelParameters.
SWEEPS = [
    ("a", r"$\nu_{vm}$", "nu_vm", [-1.6, -2.3]),
    ("b", r"$\nu_{mv}$", "nu_mv", [-1.6, -2.3]),
    ("c", r"$A$", "A", [0.0, 0.5, 1.5]),
    ("d", r"$\nu_{vc}$", "nu_vc", [-5.0, -13.0]),
    ("e", r"$\nu_{vh}$", "nu_vh", [0.05, 0.10, 0.33]),
    ("f", r"$\mu$", "mu", [9.4e-4 * HOUR, 1.1e-3 * HOUR]),
    ("g", r"$\chi$", "chi", [9.4 * HOUR, 12.3 * HOUR]),
]

# line style of the 1st, 2nd and 3rd non-nominal value in each panel
LINE_STYLES = ["--", ":", "-."]


def run_sweeps(model, duration=DAY):
    """Run the nominal model and every sweep in SWEEPS.

    Returns (nominal_result, {parameter name: [result for each value]}).
    """
    nominal = model.run(duration)
    sweep_results = {name: parameter_sweep(model, name, values, duration) for _, _, name, values in SWEEPS}
    return nominal, sweep_results


def figure_7(nominal, sweep_results):
    """One column per swept parameter; rows are V_m, V_v and H over a day."""
    fig, axes = plt.subplots(3, len(SWEEPS), figsize=(2.1 * len(SWEEPS), 6.5), sharex=True, sharey="row")
    for column, (panel, label, name, values) in enumerate(SWEEPS):
        for row, variable in enumerate(("V_m", "V_v", "H")):
            ax = axes[row, column]
            ax.plot(nominal.t_hours, nominal.variable(variable), "k-", lw=1.2)
            for res, style in zip(sweep_results[name], LINE_STYLES):
                ax.plot(res.t_hours, res.variable(variable), color="k", ls=style, lw=1)
        axes[0, column].set_title(f"({panel}) {label}")

    row_labels = (r"$V_m$ (mV)", r"$V_v$ (mV)", r"$H$ (nM)")
    row_limits = ((-12, 2), (-14, 3), (5, 18))
    for ax, label, limits in zip(axes[:, 0], row_labels, row_limits):
        ax.set_ylabel(label)
        ax.set_ylim(*limits)
    for ax in axes[-1]:
        ax.set_xlim(0, 24)
        ax.set_xticks([6, 18])
    fig.supxlabel("t (h)")
    fig.tight_layout()
    return fig


def print_sleep_table(nominal, sweep_results):
    """Print hours of sleep per day for the nominal run and each swept value."""
    print(f"nominal: {nominal.sleep_hours_per_day():.1f} h")
    for panel, _, name, values in SWEEPS:
        listed = ", ".join(f"{v:.3g} -> {r.sleep_hours_per_day():.1f} h" for v, r in zip(values, sweep_results[name]))
        print(f"({panel}) {name}: {listed}")


# ---------------------------------------------------------------- Step 3: (A, D) map

def ramp_jumps(model, rate_per_hour=0.05, margin=0.3):
    """Step 5 check: ramp D slowly up and down (full simulation) and return the D (mV)
    of the jump into sleep (way up) and of the jump into wake (way down)."""
    lower, upper = tipping_points(model)
    D, V_m = hysteresis_loop(model, lower - margin, upper + margin, rate_per_hour)
    top = np.argmax(D)  # end of the way up
    jump = np.abs(np.diff(V_m))  # change of V_m between consecutive samples
    into_sleep = np.argmax(jump[:top])
    into_wake = top + np.argmax(jump[top:])
    return D[into_sleep], D[into_wake]


def _plot_s_curve(ax, model, A, style):
    """Panel (a): V_m against D for one A, unstable middle piece dotted, tipping points as dots."""
    _, V_m, D = s_curve(model.with_params(A=A))
    label = f"A = {A} mV"

    # Walk down the list. D rises, then falls back, then rises again.
    # i_max: first row where D stops rising   -> tipping point into sleep
    # i_min: first row after that where D starts rising again -> tipping point into wake
    i_max = None
    i_min = None
    for i in range(1, len(D) - 1):
        if i_max is None:
            if D[i + 1] < D[i]:
                i_max = i
        else:
            if D[i + 1] > D[i]:
                i_min = i
                break

    # Below the cusp D never falls back: there is no S and no switch
    if i_max is None or i_min is None:
        ax.plot(D, V_m, color="k", ls=style, lw=1, label=label + " (no switch)")
        return

    ax.plot(D[:i_max + 1], V_m[:i_max + 1], color="k", ls=style, lw=1.2, label=label)  # wake branch
    ax.plot(D[i_max:i_min + 1], V_m[i_max:i_min + 1], color="0.6", ls=":", lw=1)  # unstable middle
    ax.plot(D[i_min:], V_m[i_min:], color="k", ls=style, lw=1.2)  # sleep branch
    ax.plot(D[i_max], V_m[i_max], "ko", ms=4)  # tipping point into sleep
    ax.plot(D[i_min], V_m[i_min], "ko", ms=4)  # tipping point into wake


def figure_tipping_map(model, A_values=np.arange(0.3, 2.0001, 0.005), A_checks=(0.6, 1.0, 1.3)):
    """(a) S-curves V_m against D for a few A (step 2). (b) Tipping points against A in the
    orientation of Fulcher et al. (2014) Fig. 2A: D on x, A on y (steps 3-5)."""
    fig, (ax_s, ax_map) = plt.subplots(1, 2, figsize=(11, 4.5))

    # (a) one S-curve per A
    for A, style in zip((1.3, 1.0, 0.6, 0.39),("-", "--", "-.", (0, (1, 1)))):
        _plot_s_curve(ax_s, model, A, style)
    ax_s.set_xlim(-1, 4)
    ax_s.set_ylim(-22, 3)
    ax_s.set_xlabel(r"$D$ (mV)")
    ax_s.set_ylabel(r"$V_m$ (mV)")
    ax_s.set_title("(a) resting states for fixed A", loc="left", fontsize=10)
    ax_s.annotate("wake", (-0.8, 1.5))
    ax_s.annotate("sleep", (3.3, -15))
    ax_s.legend(frameon=False, fontsize=8, loc="lower left")

    # (b) the map
    D_wake, D_sleep = tipping_map(model, A_values)
    A_crit = critical_A(model)
    D_crit = tipping_points(model.with_params(A=A_crit))[0]
    # same look as Fulcher et al. (2014) Fig. 2A: grey bistable band with solid black edges
    ax_map.fill_betweenx(A_values, D_wake, D_sleep, color="0.88")
    ax_map.plot(D_wake, A_values, "k-", lw=2)   # tipping point into wake (left edge)
    ax_map.plot(D_sleep, A_values, "k-", lw=2)  # tipping point into sleep (right edge)
    ax_map.plot(D_crit, A_crit, "ko", ms=5)
    ax_map.annotate(rf"cusp $A_{{crit}}$ = {A_crit:.2f} mV", (D_crit, A_crit), xytext=(8, -12), textcoords="offset points", fontsize=8)

    # the healthy model has a constant A, so over a day it moves along this horizontal line
    ax_map.axhline(model.params.A, color="0.45", lw=2)
    ax_map.annotate("(Phillips-Robinson model)", (1.65, model.params.A + 0.05), color="0.35", fontsize=8)

    # region names in bold italic, as in Fulcher Fig. 2A
    ax_map.text(0.95, 1.6, "wake", style="italic", fontweight="bold")
    ax_map.text(3.0, 1.75, "bistable", style="italic", fontweight="bold")
    ax_map.text(3.15, 0.6, "sleep", style="italic", fontweight="bold")

    for i, a in enumerate(A_checks):
        up, down = ramp_jumps(model.with_params(A=a))
        ax_map.plot([down, up], [a, a], "rx", ms=6, label="slow ramp of D (simulated)" if i == 0 else None)
        lower, upper = tipping_points(model.with_params(A=a))
        print(f"A = {a:.2f} mV: tipping points {lower:.3f}, {upper:.3f} mV; ramp jumps {down:.3f}, {up:.3f} mV")

    ax_map.set_xlim(0.5, 4)  # same D range as Fulcher et al. (2014) Fig. 3A
    ax_map.set_ylim(0, 2)
    ax_map.set_xlabel(r"$D$ (mV)")
    ax_map.set_ylabel(r"$A$ (mV)")
    ax_map.set_title("(b) tipping points against A", loc="left", fontsize=10)
    ax_map.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------- Fulcher 2014, Fig. 2A points

# (D_v, D_m, region according to Fulcher). Fulcher's D_v is our D and his D_m is our A.
FULCHER_POINTS = {
    "B": (1.00, 1.20, "wake"),
    "C": (1.60, 0.60, "sleep"),
    "D": (1.60, 1.10, "bistable"),
    "E": (1.11, 0.61, "bistable"),
    "F": (1.05, 0.58, "bistable"),
}


def check_fulcher_points(model):
    """Print where each point of Fulcher's Fig. 2A falls on our map."""
    print("\nFulcher Fig. 2A points on our map")
    print("point     D     A  wake line  sleep line  our region   Fulcher")
    for name, (D, A, fulcher) in FULCHER_POINTS.items():
        wake_line, sleep_line = tipping_points(model.with_params(A=A))
        if D < wake_line:
            region = "wake"
        elif D > sleep_line:
            region = "sleep"
        else:
            region = "bistable"
        ok = "OK" if region == fulcher else "DIFFERENT"
        print(f"{name:>5} {D:5.2f} {A:5.2f} {wake_line:10.3f} {sleep_line:11.3f} "
              f"{region:>11} {fulcher:>9}  {ok}")

"""Figura 5 de Phillips & Robinson (2008): privación de 80 h y recuperación.

Para integrarlo en plotting.py:
  1. añade estas importaciones al principio (si no están):
         from matplotlib.ticker import MultipleLocator, FixedLocator
         from .deprivation import simulate_deprivation
  2. pega la función figure_5_2008 al final del archivo.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FixedLocator

from .deprivation import simulate_deprivation


def figure_5_2008(model, start_h=40.0, release_h=120.0, end_h=192.0, waking_values=None):
    """Fig. 5 (2008): V_m, V_v, H y dH en un protocolo de privación de ~80 h.

    Continua: protocolo (ciclo normal, privación con V_v y V_m fijos, recuperación).
    Discontinua: ciclo normal sin privación. Sombreado: periodos de sueño del
    protocolo (V_m < V_v). Tiempo del artículo: t = 0 es el máximo circadiano.
    """
    r = simulate_deprivation(model, start_h=start_h, release_h=release_h,
                             end_h=end_h, waking_values=waking_values)

    fig, axes = plt.subplots(4, 1, figsize=(7, 8.5), sharex=True)
    panels = [
        ("a", r.V_m, r.V_m_base, r"$V_m$ (mV)", (-40, 5), [-30, -15, 0]),
        ("b", r.V_v, r.V_v_base, r"$V_v$ (mV)", (-17, 7), [-15, -5, 5]),
        ("c", r.H, r.H_base, r"$H$ (nM)", (10, 22), [10, 15, 20]),
        ("d", r.dH, None, r"$\Delta H$ (nM)", (0, max(8.0, 1.1 * float(r.dH.max()))), [0, 5]),
    ]
    for ax, (letter, y, y_base, label, limits, ticks) in zip(axes, panels):
        if y_base is not None:
            ax.plot(r.t_h, y_base, color="k", ls="--", lw=0.9)
        ax.plot(r.t_h, y, color="k", lw=1.2)
        ax.set_ylabel(label)
        ax.set_ylim(*limits)
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.text(0.015, 0.82, letter, transform=ax.transAxes, fontsize=12, fontweight="bold")

    # sombreado: periodos de sueño del protocolo
    edges = np.flatnonzero(np.diff(r.asleep.astype(int)))
    starts = list(r.t_h[edges[r.asleep[edges + 1]]]) if len(edges) else []
    ends = list(r.t_h[edges[~r.asleep[edges + 1]]]) if len(edges) else []
    if r.asleep[0]:
        starts.insert(0, r.t_h[0])
    if r.asleep[-1]:
        ends.append(r.t_h[-1])
    for a, b in zip(starts, ends):
        for ax in axes:
            ax.axvspan(a, b, color="0.85", zorder=0, lw=0)

    axes[-1].set_xlim(r.t_h[0], r.t_h[-1])
    axes[-1].xaxis.set_major_locator(MultipleLocator(24))
    axes[-1].set_xlabel("t (h)")
    fig.tight_layout()
    fig.deprivation_result = r          # para inspeccionar los datos desde el notebook
    return fig