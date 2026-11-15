"""Figures for the Phillips & Robinson sleep-wake model (2007 and 2008 papers),
the sleep-per-day table, the (A, D) tipping-point map of Step 3 and the drug
input of Step 4.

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
from .analysis import D0_and_DF, fold_drives, K_v1, K_v2, coupling_from_K1, s_curve, tipping_points, tipping_map, critical_A
from .protocols import sleep_deprivation, recovery_sleep


def save(fig, name, output_dir):
    """Write the figure to output_dir/name.png and name.pdf (created if missing)."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        fig.savefig(output_dir / f"{name}.{extension}", dpi=200, bbox_inches="tight")


def _shade_sleep(axes, result):
    """Grey bands on every axis where the model is asleep."""
    asleep = ~result.is_awake()
    edges = np.flatnonzero(np.diff(np.concatenate(([False], asleep, [False])).astype(int)))
    for start, end in zip(edges[::2], edges[1::2]):
        for ax in axes:
            ax.axvspan(result.t_hours[start], result.t_hours[end - 1], color="0.9", lw=0)


# ------------------------------------------------------- numbers to check

def print_check(model):
    """Print the numbers we compare with the papers: the switch (folds, K_v1, K_v2)
    and one settled day (sleep length, sleep and wake times, ranges of the variables)."""
    D0, DF = D0_and_DF(model)
    lower, upper = fold_drives(model)
    print(f"D0 = {D0:.3f} mV, D_F = {DF:.3f} mV, folds at D = {lower:.3f} and {upper:.3f} mV")
    print(f"K_v1 = {K_v1(model, D0):.2f} mV, K_v2 = {K_v2(model, D0):.2f} mV")

    day = model.run(DAY, dt_out=10.0)
    awake = day.is_awake()
    print(f"sleep per day: {day.sleep_hours_per_day():.2f} h")
    for name, times in (("falls asleep", day.sleep_onsets()), ("wakes up", day.wake_times())):
        print(f"{name} at t = " + ", ".join(f"{t / HOUR:.2f} h" for t in times))
    print(f"V_m in [{day.V_m.min():.1f}, {day.V_m.max():.1f}] mV, "
          f"V_v in [{day.V_v.min():.1f}, {day.V_v.max():.1f}] mV, "
          f"H in [{day.H.min():.2f}, {day.H.max():.2f}] nM")
    print(f"Q_m: {day.Q_m[awake].min():.1f} to {day.Q_m[awake].max():.1f} per s awake, "
          f"{day.Q_m[~awake].min():.2f} to {day.Q_m[~awake].max():.1f} per s asleep")


# ------------------------------------------------------------ daily cycle

def figure_cycle(model, hours=72, limits=None, shade_sleep=False):
    """V_m, V_v and H over `hours` hours of the settled cycle (2007 Fig. 5).

    limits is an optional list of three (low, high) pairs for the y axes; by
    default each axis fits its own curve, so the figure works for any parameter set.
    """
    result = model.run(hours * HOUR)

    fig, axes = plt.subplots(3, 1, figsize=(7, 6.5), sharex=True)
    rows = [(result.V_m, r"$V_m$ (mV)"), (result.V_v, r"$V_v$ (mV)"), (result.H, r"$H$ (nM)")]
    for i, (ax, (values, label)) in enumerate(zip(axes, rows)):
        ax.plot(result.t_hours, values, "k-", lw=1.2)
        ax.set_ylabel(label)
        if limits is not None:
            ax.set_ylim(*limits[i])
    if shade_sleep:
        _shade_sleep(axes, result)

    axes[-1].set_xlim(0, hours)
    axes[-1].xaxis.set_major_locator(MultipleLocator(12))
    axes[-1].set_xlabel("t (h)")
    fig.tight_layout()
    return fig


# ------------------------------------------------------------- hysteresis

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

def _mark_points(ax, D_slow, V_slow, D0, high, low):
    """Mark A (only sleep exists) and B (bistable, but on the sleep branch).

    Both points are taken on the way down of the slow nominal loop.
    """
    going_down = np.arange(len(D_slow)) > np.argmax(D_slow)
    for name, D_point in (("A", high - 0.05 * (high - low)), ("B", D0)):
        i = np.argmin(np.abs(D_slow - D_point) + 1e3 * ~going_down)
        ax.plot(D_slow[i], V_slow[i], "ko", ms=4)
        ax.annotate(name, (D_slow[i], V_slow[i]), xytext=(0, -14), textcoords="offset points", ha="center")

def _add_inset(ax, model, mean, amplitude):
    """Inset: V_m over 48 h with the sinusoidal drive D = mean + amplitude cos(wt)."""
    sine_model = ExternalDriveModel(sinusoidal_profile(mean, amplitude), model.params)
    result = sine_model.run(2 * DAY, settle_days=3)
    inset = ax.inset_axes([0.1, 0.1, 0.35, 0.3])
    inset.plot(result.t_hours, result.V_m, "k-", lw=1)
    inset.set_xlim(0, 48)
    inset.set_xticks([0, 24, 48])
    inset.set_xlabel("t (h)", fontsize=8, labelpad=1)
    inset.set_ylabel(r"$V_m$", fontsize=8, labelpad=1)
    inset.tick_params(labelsize=7)


def figure_hysteresis(model, low=None, high=None, rates=(0.02, 0.5), narrow_K1=None, inset_drive=None):
    """Hysteresis of V_m against an externally ramped drive D (2007 Fig. 3).

    low, high    range of the ramp in mV. By default three half-widths of the loop either side of its centre.
    rates        slow and fast ramp rate in mV/h.
    narrow_K1    if given, add a slow loop with weaker mutual inhibition, nu_vm = nu_mv set
                 so that the wake root is K1 (mV). Only meaningful when nu_vm = nu_mv (2007).
    inset_drive  if given, (mean, amplitude) in mV of a sinusoidal drive shown in an inset.
    """
    D0, DF = D0_and_DF(model)
    if low is None:
        low = D0 - 3 * DF
    if high is None:
        high = D0 + 3 * DF
    slow, fast = rates

    curves = [
        (model, slow, "--", rf"$\pm{slow}$ mV h$^{{-1}}$"),
        (model, fast, ":", rf"$\pm{fast}$ mV h$^{{-1}}$"),
    ]
    if narrow_K1 is not None:
        nu_narrow = coupling_from_K1(model, narrow_K1)
        narrow = model.with_params(nu_vm=nu_narrow, nu_mv=nu_narrow)
        curves.append((narrow, slow, "-", rf"$\pm{slow}$ mV h$^{{-1}}$, $K_1={narrow_K1}$ mV"))

    fig, ax = plt.subplots(figsize=(6.5, 5))
    loops = []
    for loop_model, rate, style, label in curves:
        D, V_m = hysteresis_loop(loop_model, low, high, rate)
        loops.append((D, V_m))
        ax.plot(D, V_m, color="k", ls=style, lw=1.2, label=label)

    _mark_points(ax, *loops[0], D0, high, low)

    ax.annotate("Wake", (0.03, 0.86), xycoords="axes fraction")
    ax.annotate("Sleep", (0.83, 0.26), xycoords="axes fraction")
    ax.annotate("", xy=(0.33, 0.95), xytext=(0.17, 0.95), xycoords="axes fraction", arrowprops={"arrowstyle": "->"})
    ax.annotate("", xy=(0.67, 0.06), xytext=(0.83, 0.06), xycoords="axes fraction", arrowprops={"arrowstyle": "->"})

    ax.set_xlim(low, high)
    V_all = np.concatenate([V for _, V in loops])
    ax.set_ylim(V_all.min() - 0.2 * np.ptp(V_all), V_all.max() + 0.25 * np.ptp(V_all))
    ax.set_xlabel(r"$D$ (mV)")
    ax.set_ylabel(r"$V_m$ (mV)")
    ax.legend(frameon=False, loc="upper right", fontsize=8)

    if inset_drive is not None:
        _add_inset(ax, model, *inset_drive)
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
def figure_daily_loop(model):
    """V_m against the drive D over one normal day (2008 Fig. 12).

    Black: the full model going round its loop once a day. Grey: the resting states of
    the switch for a fixed D (dotted where unstable). Dashed verticals: the two folds.
    """
    day = model.run(DAY, dt_out=10.0)
    _, V_m, D = s_curve(model, np.arange(-25.0, 10.0, 0.01))
    lower, upper = fold_drives(model)
    i_max, i_min = np.flatnonzero(np.diff(np.sign(np.diff(D))) != 0)[:2] + 1

    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.plot(D[:i_max + 1], V_m[:i_max + 1], color="0.6", lw=3, label="resting states (fixed $D$)")
    ax.plot(D[i_max:i_min + 1], V_m[i_max:i_min + 1], color="0.6", lw=1.5, ls=":")
    ax.plot(D[i_min:], V_m[i_min:], color="0.6", lw=3)
    ax.plot(day.D, day.V_m, "k-", lw=1.2, label="full model, one day")
    for fold, name in ((lower, r"$D_1$"), (upper, r"$D_2$")):
        ax.axvline(fold, color="k", ls="--", lw=0.8)
        ax.annotate(name, (fold, 0.08), xycoords=("data", "axes fraction"), xytext=(-18, 0), textcoords="offset points")

    margin = 0.08 * np.ptp(day.D)
    ax.set_xlim(day.D.min() - margin, day.D.max() + margin)
    ax.set_ylim(day.V_m.min() - 2, day.V_m.max() + 2)
    ax.annotate("Wake", (0.05, 0.83), xycoords="axes fraction")
    ax.annotate("Sleep", (0.85, 0.3), xycoords="axes fraction")
    ax.set_xlabel(r"$D$ (mV)")
    ax.set_ylabel(r"$V_m$ (mV)")
    ax.legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0.12, 0.0))
    fig.tight_layout()
    return fig


# ---------------------------------------------------- parameter sensitivity

# (panel, label, parameter name, values). mu and chi are in seconds in ModelParameters.
# These are the values of Fig. 7 of the 2007 paper.
SWEEPS_2007 = [
    ("a", r"$\nu_{vm}$", "nu_vm", [-1.6, -2.3]),
    ("b", r"$\nu_{mv}$", "nu_mv", [-1.6, -2.3]),
    ("c", r"$A$", "A", [0.0, 0.5, 1.5]),
    ("d", r"$\nu_{vc}$", "nu_vc", [-5.0, -13.0]),
    ("e", r"$\nu_{vh}$", "nu_vh", [0.05, 0.10, 0.33]),
    ("f", r"$\mu$", "mu", [9.4e-4 * HOUR, 1.1e-3 * HOUR]),
    ("g", r"$\chi$", "chi", [9.4 * HOUR, 12.3 * HOUR]),
]
# y limits of the V_m, V_v and H rows that go with SWEEPS_2007
SWEEP_LIMITS_2007 = ((-12, 2), (-14, 3), (5, 18))

# The 2008 paper only varies the clearance time chi (its Fig. 8), over the constrained range of Table 1.
SWEEPS_2008 = [
    ("a", r"$\chi$", "chi", [34 * HOUR, 72 * HOUR]),
]

# line style of the 1st, 2nd and 3rd non-nominal value in each panel
LINE_STYLES = ["--", ":", "-."]


def run_sweeps(model, sweeps=SWEEPS_2007, duration=DAY):
    """Run the nominal model and every sweep in `sweeps`.

    Returns (nominal_result, {parameter name: [result for each value]}).
    """
    nominal = model.run(duration)
    sweep_results = {name: parameter_sweep(model, name, values, duration) for _, _, name, values in sweeps}
    return nominal, sweep_results


def figure_sweeps(nominal, sweep_results, sweeps=SWEEPS_2007, limits=None):
    """One column per swept parameter; rows are V_m, V_v and H over a day (2007 Fig. 7).

    limits is an optional list of three (low, high) pairs for the rows.
    """
    fig, axes = plt.subplots(3, len(sweeps), figsize=(max(2.1 * len(sweeps), 4), 6.5), sharex=True, sharey="row", squeeze=False)
    for column, (panel, label, name, values) in enumerate(sweeps):
        for row, variable in enumerate(("V_m", "V_v", "H")):
            ax = axes[row, column]
            ax.plot(nominal.t_hours, nominal.variable(variable), "k-", lw=1.2)
            for res, style in zip(sweep_results[name], LINE_STYLES):
                ax.plot(res.t_hours, res.variable(variable), color="k", ls=style, lw=1)
        axes[0, column].set_title(f"({panel}) {label}")

    row_labels = (r"$V_m$ (mV)", r"$V_v$ (mV)", r"$H$ (nM)")
    for row, (ax, label) in enumerate(zip(axes[:, 0], row_labels)):
        ax.set_ylabel(label)
        if limits is not None:
            ax.set_ylim(*limits[row])
    for ax in axes[-1]:
        ax.set_xlim(0, 24)
        ax.set_xticks([6, 18])
    fig.supxlabel("t (h)")
    fig.tight_layout()
    return fig


def print_sleep_table(nominal, sweep_results, sweeps=SWEEPS_2007):
    """Print hours of sleep per day for the nominal run and each swept value."""
    print(f"nominal: {nominal.sleep_hours_per_day():.1f} h")
    for panel, _, name, values in sweeps:
        listed = ", ".join(f"{v:.3g} -> {r.sleep_hours_per_day():.1f} h" for v, r in zip(values, sweep_results[name]))
        print(f"({panel}) {name}: {listed}")


# ------------------------------------------------------- sleep deprivation

def figure_deprivation(model, hours_awake=80, days_before=1, days_after=3):
    """Forced wake and recovery (2008 Fig. 5): V_m, V_v, H and the excess of H over a normal day.

    Solid: the deprived model. Dashed: the normal cycle. Grey: sleep of the deprived model.
    """
    result = sleep_deprivation(model, hours_awake, days_before, days_after)
    normal = model.run(result.t[-1])  # same time points, no deprivation

    fig, axes = plt.subplots(4, 1, figsize=(7, 7.5), sharex=True)
    rows = [
        (result.V_m, normal.V_m, r"$V_m$ (mV)"),
        (result.V_v, normal.V_v, r"$V_v$ (mV)"),
        (result.H, normal.H, r"$H$ (nM)"),
        (result.H - normal.H, None, r"$\Delta H$ (nM)"),
    ]
    for ax, (values, reference, label) in zip(axes, rows):
        if reference is not None:
            ax.plot(normal.t_hours, reference, "k--", lw=0.8)
        ax.plot(result.t_hours, values, "k-", lw=1.2)
        ax.set_ylabel(label)
    _shade_sleep(axes, result)

    axes[-1].set_xlim(0, result.t_hours[-1])
    axes[-1].xaxis.set_major_locator(MultipleLocator(24))
    axes[-1].set_xlabel("t (h)")
    fig.tight_layout()
    return fig


def figure_recovery_sleep(model, hours_awake=np.arange(40, 201, 10), nights=3):
    """Length of the first sleep episodes of recovery against the length of deprivation (2008 Fig. 6)."""
    sleep = np.array([recovery_sleep(model, hours, nights) for hours in hours_awake])

    fig, ax = plt.subplots(figsize=(6, 4.5))
    names = ("1st night", "2nd night", "3rd night", "4th night", "5th night")
    for night, style in zip(range(nights), ["-", "--", ":", "-.", (0, (1, 3))]):
        ax.plot(hours_awake, sleep[:, night], color="k", ls=style, lw=1.2, label=names[night])
    ax.axhline(model.run(DAY).sleep_hours_per_day(), color="0.6", lw=0.8)
    ax.set_xlim(hours_awake[0], hours_awake[-1])
    ax.set_xlabel("Deprivation (h)")
    ax.set_ylabel("Sleep (h)")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------- Step 3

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

def figure_drug_input(model, hours=48):
    """Drug level scaled by EC50, blockade and MA input (plan eqs 8-10)."""
    t = np.linspace(0.0, hours * HOUR, 2001)
    fig, axes = plt.subplots(3, 1, figsize=(7, 6.5), sharex=True)
    rows = [
        (model.concentration_function(t), r"$c$ (scaled by $EC_{50}$)"),
        (model.blockade(t), r"$E$"),
        (model.ach_input(t), r"$A$ (mV)"),
    ]
    for ax, (values, label) in zip(axes, rows):
        ax.plot(t / HOUR, values, "k-", lw=1.2)
        ax.set_ylabel(label)
    axes[1].set_ylim(0, 1)
    axes[2].axhline(model.params.A, color="0.5", ls="--", label=r"untreated $A_0$")
    axes[2].legend(frameon=False)
    axes[-1].set_xlim(0, hours)
    axes[-1].xaxis.set_major_locator(MultipleLocator(6))
    axes[-1].set_xlabel("t (h)")
    fig.tight_layout()
    return fig
