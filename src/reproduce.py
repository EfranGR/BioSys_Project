"""Regenerate the figures of Phillips & Robinson (2007) or (2008), and the Step 3 map.

Usage, from src/:
    python reproduce.py                       # 2007 paper: Figures 3, 5 and 7
    python reproduce.py --paper 2008          # 2008 paper: cycle, daily loop, deprivation, recovery
    python reproduce.py --figures 3 7         # a subset of the 2007 figures (2 is the Step 3 map)
    python reproduce.py --output-dir DIR
"""
import argparse
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")

from sleepwake import SleepWakeModel, Model2008, s_curve, tipping_points
from sleepwake import plotting


def table_3(model, output_dir):
    """Table 3 of the project plan: resting states at fixed A, using coarse steps of V_v.

    Prints the table and writes it to output_dir/table_3.txt.
    """
    p = model.params
    V_v = np.array([-12, -8, -4, -2, 0, 2, 4], dtype=float)
    _, V_m, D = s_curve(model, V_v)

    lines = []
    lines.append(f"Table 3 (A = {p.A} mV)")
    lines.append("   Vv      Qv      Vm      Qm       D   state")
    for i in range(len(V_v)):
        # does D rise towards the next row? (on the last row, compare with the previous one)
        if i < len(V_v) - 1:
            D_sube = D[i + 1] > D[i]
        else:
            D_sube = D[i] > D[i - 1]

        if not D_sube:
            state = "unstable"
        elif V_m[i] > V_v[i]:
            state = "wake"
        else:
            state = "sleep"

        lines.append(f"{V_v[i]:6.1f} {model.firing_rate(V_v[i]):7.2f} {V_m[i]:7.2f} "
                     f"{model.firing_rate(V_m[i]):7.2f} {D[i]:7.2f}   {state}")

    lower, upper = tipping_points(model)
    lines.append(f"exact tipping points: into wake D = {lower:.3f} mV, into sleep D = {upper:.3f} mV")

    text = "\n".join(lines)
    print("\n" + text)
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / "table_3.txt"
    path.write_text(text + "\n", encoding="utf-8")
    print(f"table written to {path}")


def reproduce_2007(figures, output_dir):
    """Figures 3, 5 and 7 of the 2007 paper (and the Step 3 map as number 2)."""
    model = SleepWakeModel()
    plotting.print_check(model)

    if 2 in figures:
        # Step 3 works on the 2008 parameters, like the S3 notebook
        step_3_model = Model2008()
        table_3(step_3_model, output_dir)
        plotting.save(plotting.figure_tipping_map(step_3_model), "tipping_map", output_dir)
        plotting.check_fulcher_points(step_3_model)
    if 3 in figures:
        fig = plotting.figure_hysteresis(model, low=0.7, high=1.3, narrow_K1=-7.5, inset_drive=(0.77, 0.42))
        plotting.save(fig, "figure_3", output_dir)
    if 5 in figures:
        fig = plotting.figure_cycle(model, hours=72, limits=[(-12, 2), (-14, 3), (5, 17)])
        plotting.save(fig, "figure_5", output_dir)
    if 7 in figures:
        nominal, sweep_results = plotting.run_sweeps(model, plotting.SWEEPS_2007)
        fig = plotting.figure_sweeps(nominal, sweep_results, plotting.SWEEPS_2007, limits=plotting.SWEEP_LIMITS_2007)
        plotting.save(fig, "figure_7", output_dir)
        plotting.print_sleep_table(nominal, sweep_results, plotting.SWEEPS_2007)


def reproduce_2008(output_dir):
    """Normal cycle, daily loop (Fig. 12), 80 h deprivation (Fig. 5) and recovery sleep (Fig. 6) of the 2008 paper."""
    model = Model2008()
    plotting.print_check(model)

    plotting.save(plotting.figure_cycle(model, hours=72, shade_sleep=True), "cycle", output_dir)
    plotting.save(plotting.figure_daily_loop(model), "daily_loop", output_dir)
    plotting.save(plotting.figure_deprivation(model, hours_awake=80), "deprivation_80h", output_dir)
    plotting.save(plotting.figure_recovery_sleep(model), "recovery_sleep", output_dir)


def main():
    figures_dir = Path(__file__).resolve().parent.parent / "figures"
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--paper", choices=("2007", "2008"), default="2007")
    parser.add_argument("--figures", nargs="+", type=int, choices=(2, 3, 5, 7), default=[3, 5, 7],
                        help="2007 only")
    parser.add_argument("--output-dir", type=Path, default=None)
    args = parser.parse_args()

    if args.paper == "2007":
        output_dir = args.output_dir or figures_dir / "2007"
        reproduce_2007(args.figures, output_dir)
    else:
        output_dir = args.output_dir or figures_dir / "2008_Healthy"
        reproduce_2008(output_dir)
    print(f"figures written to {output_dir}")


if __name__ == "__main__":
    main()
