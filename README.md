# Sleep-wake switch model

This project reproduces two papers with one code base. The first is Phillips and Robinson (2007), "A quantitative model of sleep-wake dynamics based on the physiology of the brainstem ascending arousal system", *Journal of Biological Rhythms* 22(2):167-179. The second is Phillips and Robinson (2008), "Sleep deprivation in a quantitative physiologically based model of the ascending arousal system", *Journal of Theoretical Biology* 255:413-423, which keeps the equations and retunes the parameters. The model has three state variables: the mean voltages of the VLPO and the monoaminergic (MA) group, which inhibit each other and form a wake-sleep switch, and a somnogen level that builds up while the MA group is active. A circadian input and the somnogen push the switch between wake and sleep. On top of the reproduction, the project adds an orexin antagonist (suvorexant) that lowers the input to the MA group, builds insomnia versions of the model and runs dosing experiments on them. The drug parameters are calibrated against the published effect on sleep-onset latency (`src/S7.ipynb`), and the final dosing results and figures come from `src/S8.ipynb`.

The equations are in the two papers, and the functions are documented in the docstrings of `src/sleepwake/`.

## Setup

With conda:

```bash
conda env create -f environment.yml
conda activate BioSys_Project
```

With pip, in an existing Python 3.14 environment:

```bash
pip install -r requirements.txt
```

The versions are those used for the results of the report: Python 3.14.6, NumPy 2.5.2, SciPy 1.18.1, pandas 3.0.5 and Matplotlib 3.11. jinja2 is used for the styled tables. To open the notebooks you also need a Jupyter front end, such as JupyterLab or VS Code, which can use the ipykernel that is installed.

## Notebooks

Run everything from the `src/` folder. The notebooks save their figures under `figures/`.

| Notebook | Content |
|---|---|
| `S1-2007_reproduce.ipynb` | 2007 paper with `SleepWakeModel()`: the numbers of section 3.1 and Figures 3, 5 and 7 |
| `S2-2008_reproduce.ipynb` | 2008 paper with `Model2008()`: switch thresholds (Fig. 12), normal cycle, sleep deprivation and recovery (Figs 5 to 8), sleep latency (Figs 14 and 15) |
| `S3.ipynb` | tipping points of the switch in the (A, D) plane |
| `S4.ipynb` | the drug: pharmacokinetics, receptor blockade and the input A(t) |
| `S5.ipynb` | candidate insomnia mechanisms |
| `S5_mu_A_coupling.ipynb` | how the effect of the drug changes if the somnogen rate follows A |
| `S6.ipynb` | single-dose experiments on the healthy model |
| `S6b.ipynb` | single-dose experiments on the insomnia models |
| `S7.ipynb` | matched insomnia models, drug calibration, Morris and Sobol sensitivity analysis |
| `S8.ipynb` | dosing with the calibrated drug, research questions, 2007 check and the final figures |
| `S8b_all_insomnia.ipynb` | the calibrated drug, the per-model calibration and the coupled-mu case on every insomnia model of S5/S6b |
| `S9_paper_figures.ipynb` | the figures of the report that the other notebooks do not draw |

Run `S7.ipynb` before `S8.ipynb`, `S8b_all_insomnia.ipynb` and `S9_paper_figures.ipynb`: the first writes `results/calibration.json` and `results/sensitivity.json`, the second reads them. The sensitivity analysis runs in parallel on 12 processes and is by far the slowest part of the project.

`S6.ipynb` and `S6b.ipynb` are the earlier, exploratory dosing experiments. They use uncalibrated drug parameters and a different protocol, so their numbers differ from those of `S8.ipynb`.

`doc/results.md` explains what was reproduced and what was not, and summarises the drug experiments.

## Figures of the report

| Report | File in the report | Repository file (png and pdf) | Notebook |
|---|---|---|---|
| Fig. 1 | `sleep_wake_model_diagram` | drawing, not model output | - |
| Fig. 2 | `vlpo_ma_activity` | `figures/paper/vlpo_ma_activity` | S9 |
| Fig. 3a | `figure_methods_drug_a` | `figures/paper/figure_methods_drug_a` | S9 |
| Fig. 3b | protocol timeline | drawn in the LaTeX source | - |
| Fig. 4 | `fig5_onset_before_after_calibrated` | `figures/paper/fig5_onset_before_after_calibrated` | S9 |
| Fig. A1 | `figS1_reproduction` | `figures/final/figure_1_reproduction` | S8 |
| Fig. A2 | `fig1_bifurcation` | `figures/final/figure_2_tipping_map` | S8 |
| Fig. A3 | `figS3_dose_time_matched` | `figures/final/figure_4_latency_insomnia` | S8 |
| Fig. A4 | `fig2_dose_time_models` | `figures/final/figure_7_all_models_dose_time` | S8b |
| Fig. A5 | `fig3_response_vs_latency` | `figures/final/figure_8_all_models_response` | S8b |
| Fig. A6 | `figS4_cusp_margin` | `figures/final/figure_5_distance_to_cusp` | S8 |
| Fig. A7 | `fig4_repeated_dosing` | `figures/final/figure_9_all_models_week` | S8b |
| Fig. A8 | `fig6_onset_before_after_without_calibration` | `figures/paper/fig6_onset_before_after_without_calibration` | S9 |

The numbers in the tables of the report are printed by `S7.ipynb` (calibration), `S8.ipynb` (healthy and matched models) and `S8b_all_insomnia.ipynb` (all insomnia models); the screening table comes from `S5.ipynb`.

## Reproducing the paper figures from the command line

```bash
cd src
python reproduce.py                      # 2007 paper, Figures 3, 5 and 7
python reproduce.py --figures 3 7        # a subset of the 2007 figures
python reproduce.py --paper 2008         # 2008 paper
python reproduce.py --output-dir out     # write somewhere else
```

Each figure is saved as png and pdf, by default in `figures/2007/` or `figures/2008/` (the script creates the folder). The script also prints the check numbers (fold drives, K values, sleep length and times).

## Repository layout

```
environment.yml, requirements.txt
doc/
  results.md               what we reproduced, in plain words
  figures/results/         the figures shown in results.md
  phillips-robinson-2007-....pdf   the 2007 paper
  2008.pdf                 the 2008 paper
  Biosystems - Project (1).pdf     course project brief
  Project plan.pdf         step-by-step plan (parts no longer match the code)
figures/
  2007/                    Figures 3, 5 and 7 of the 2007 paper
  2008/                    figures of the 2008 paper
  S3/, S6_2008/, S6b_insomnia/     figures of those notebooks
  final/                   the final figures, from S8 and S8b
  paper/                   the remaining figures of the report, from S9
results/                   numbers saved by S7, S8 and S8b (json)
src/
  S*.ipynb                 the notebooks listed above
  reproduce.py             command-line version of the paper figures
  sleepwake/
    __init__.py            re-exports the core functions
    parameters.py          HOUR, DAY, ModelParameters, NOMINAL (2007), PARAMS_2008
    model.py               sigmoid, SimulationResult, SleepWakeModel (2007), Model2008,
                           HyperarousalModel, OrexinAntagonistModel, AlarmModel,
                           external-drive models, parameter_sweep
    profiles.py            constant_profile, sinusoidal_profile, sawtooth_profile
    analysis.py            folds, D0 and D_F, K_v1, K_v2, tipping points, critical A,
                           sleep-cycle measurements
    protocols.py           deprivation and recovery used by plotting.py and reproduce.py,
                           switch_on
    deprivation.py         deprivation, recovery and time-in-bed protocols used by S2
    latency.py             sleep latency
    pharmacology.py        oral_dose_profile, hill_blockade
    insomnia.py            insomnia models and DrugModel, used by S6b
    experiments.py         matched insomnia models, bedtime protocol, calibration and
                           dosing outcomes (S7, S8)
    sensitivity.py         Morris and Sobol sampling and indices (S7)
    plotting.py            figure functions
```


## Using the model

Time is in seconds everywhere. Use the constants `HOUR` (3600 s) and `DAY` (86400 s) rather than typing numbers. Voltages are in mV, firing rates in 1/s and the somnogen level in nM.

```python
from sleepwake import SleepWakeModel, NOMINAL, DAY, HOUR

model = SleepWakeModel(NOMINAL)
day = model.run(DAY)                  # settles for 15 days, then simulates one day
print(day.sleep_hours_per_day())      # about 6.4 with the nominal parameters

# V_m, V_v, H are arrays; day.t_hours gives the time axis in hours
print(day.V_m.min(), day.V_m.max())

# change one parameter without touching the original model
weaker = model.with_params(nu_vh=0.10)
print(weaker.run(DAY).sleep_hours_per_day())
```

`ModelParameters` is a frozen dataclass, so `NOMINAL` is never modified. `with_params` returns a new model with the changes applied.

## Known differences from the paper

We compared the output with section 3.1 and Figures 3 and 5. The wake and sleep voltages ($K_{v1} = -7.99$ mV, $K_{v2} = 1.02$ mV), the two fold drives (0.930 and 1.107 mV) and the ranges of $V_m$, $V_v$ and $H$ over one day agree with the paper. Two things do not.

1. Sleep is about 0.6 h shorter than in the paper. The paper reports roughly 7 h of sleep per day and the code gives 6.4 h. The parameter sweeps stay inside the ranges quoted in section 3.2, but most sit 0.4 to 0.6 h lower, which looks like a small consistent offset. We have not found the cause.
2. Table 2 of the paper does not seem to agree with itself. With $\nu_{vc} = -6.3$, $\nu_{vh} = 0.19$ and a mean somnogen level of about 12 nM, the mean drive comes out near $-0.9$ mV, not the 0.77 mV in the table. The listed $D_A = 0.42$ mV is also far below half the circadian coupling (3.15 mV). The code follows the full model. The two table values are only used in the inset of Figure 3, where the drive is set by hand.
