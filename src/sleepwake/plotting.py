"""Figures 3, 5 and 7 of Phillips & Robinson (2007), and the sleep-per-day table.

Each figure function takes a model (or results) and returns a matplotlib
Figure. Saving is separate, see `save`.
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

from .parameters import HOUR, DAY
from .model import ExternalDriveModel, parameter_sweep
from .profiles import constant_profile, sinusoidal_profile, sawtooth_profile
from .analysis import D0_and_DF, coupling_from_K1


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
