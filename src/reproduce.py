"""Regenerate Figures 3, 5 and 7 of Phillips & Robinson (2007) and the Step 3 map (2).

Usage, from src/:  python reproduce.py [--figures 2 3 5 7] [--output-dir DIR]
"""
import argparse
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")

from sleepwake import NOMINAL, DAY, SleepWakeModel, Model2008, D0_and_DF, fold_drives, K_v1, K_v2, s_curve, tipping_points
from sleepwake import plotting


def sanity_check(model):
    """Print the fold drives, K_v1, K_v2 and one simulated day (section 3.1 of the paper)."""
    D0, DF = D0_and_DF(model)
    lower, upper = fold_drives(model)
    print(f"D0 = {D0:.3f} mV, D_F = {DF:.3f} mV, folds at D = {lower:.3f} and {upper:.3f} mV")
    print(f"K_v1 = {K_v1(model, D0):.2f} mV, K_v2 = {K_v2(model, D0):.2f} mV")

    day = model.run(DAY)
    print(f"sleep per day: {day.sleep_hours_per_day():.1f} h (paper: roughly 7 h)")
    print(f"V_m in [{day.V_m.min():.1f}, {day.V_m.max():.1f}] mV, "
          f"V_v in [{day.V_v.min():.1f}, {day.V_v.max():.1f}] mV, "
          f"H in [{day.H.min():.1f}, {day.H.max():.1f}] nM")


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


def main():
    default_dir = Path(__file__).resolve().parent.parent / "figures"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", nargs="+", type=int, choices=(2, 3, 5, 7), default=[2, 3, 5, 7])
    parser.add_argument("--output-dir", type=Path, default=default_dir)
    args = parser.parse_args()

    model = SleepWakeModel()
    sanity_check(model)

    if 2 in args.figures:
        table_3(model, args.output_dir)
        plotting.save(plotting.figure_tipping_map(model), "tipping_map", args.output_dir)
        plotting.check_fulcher_points(model)
        plotting.save(plotting.figure_fulcher_2a(model), "fulcher_2a", args.output_dir)
    if 3 in args.figures:
        plotting.save(plotting.figure_3(SleepWakeModel()), "figure_3", args.output_dir)
    if 5 in args.figures:
        plotting.save(plotting.figure_5(model), "figure_5", args.output_dir)
    if 7 in args.figures:
        nominal, sweep_results = plotting.run_sweeps(model)
        plotting.save(plotting.figure_7(nominal, sweep_results), "figure_7", args.output_dir)
        plotting.print_sleep_table(nominal, sweep_results)
    print(f"figures written to {args.output_dir}")


if __name__ == "__main__":
    main()
