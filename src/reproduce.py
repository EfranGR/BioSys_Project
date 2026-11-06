"""Regenerate Figures 3, 5 and 7 of Phillips & Robinson (2007).

Usage, from src/:  python reproduce.py [--figures 3 5 7] [--output-dir DIR]
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

from sleepwake import NOMINAL, DAY, SleepWakeModel, D0_and_DF, fold_drives, K_v1, K_v2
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


def main():
    default_dir = Path(__file__).resolve().parent.parent / "figures"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", nargs="+", type=int, choices=(3, 5, 7), default=[3, 5, 7])
    parser.add_argument("--output-dir", type=Path, default=default_dir)
    args = parser.parse_args()

    model = SleepWakeModel(NOMINAL)
    sanity_check(model)

    if 3 in args.figures:
        plotting.save(plotting.figure_3(model), "figure_3", args.output_dir)
    if 5 in args.figures:
        plotting.save(plotting.figure_5(model), "figure_5", args.output_dir)
    if 7 in args.figures:
        nominal, sweep_results = plotting.run_sweeps(model)
        plotting.save(plotting.figure_7(nominal, sweep_results), "figure_7", args.output_dir)
        plotting.print_sleep_table(nominal, sweep_results)
    print(f"figures written to {args.output_dir}")


if __name__ == "__main__":
    main()
