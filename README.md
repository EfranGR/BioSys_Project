# Sleep-wake switch model

This project reproduces two papers with one code base. The first is Phillips and Robinson (2007), "A quantitative model of sleep-wake dynamics based on the physiology of the brainstem ascending arousal system", *Journal of Biological Rhythms* 22(2):167-179. The second is Phillips and Robinson (2008), "Sleep deprivation in a quantitative physiologically based model of the ascending arousal system", *Journal of Theoretical Biology* 255:413-423, which keeps the equations and retunes the parameters. The model has three state variables: the mean voltages of the VLPO and the monoaminergic (MA) group, which inhibit each other and form a wake-sleep switch, and a somnogen level that builds up while the MA group is active. A circadian input and the somnogen push the switch between wake and sleep. The code is written so that the model can later be extended, for example with a drug acting on the input to the MA group.

The equations, parameters and analysis functions are described in [doc/model.md](doc/model.md).

## Setup

With conda:

```bash
conda env create -f environment.yml
conda activate BioSys_Project
```

With pip, in an existing Python 3.12 environment:

```bash
pip install -r requirements.txt
```

The dependencies are numpy, scipy, matplotlib and ipykernel. To open the notebook you also need a Jupyter front end, such as JupyterLab or VS Code, which can use the ipykernel that is installed.

## Reproducing the figures

Run everything from the `src/` folder.

There is one notebook per paper, and both call the same functions with a different model:

- `src/S1-2007_reproduce.ipynb` uses `SleepWakeModel()`. It checks the numbers of section 3.1 of the 2007 paper and builds its Figures 3, 5 and 7.
- `src/S2-2008_reproduce_Healthy.ipynb` uses `Model2008()`. It builds the normal cycle of the 2008 paper, its daily loop (Fig. 12), the 80 h sleep deprivation (Fig. 5) and the recovery sleep (Figs 6 and 7).

`doc/results.md` explains what was reproduced and what was not.

Script:

```bash
cd src
python reproduce.py                      # 2007 paper, Figures 3, 5 and 7
python reproduce.py --figures 3 7        # a subset of the 2007 figures
python reproduce.py --paper 2008         # 2008 paper
python reproduce.py --output-dir out     # write somewhere else
```

Each figure is saved as png and pdf, by default in `figures/2007/` or `figures/2008_Healthy/`. The script also prints the check numbers (fold drives, K values, sleep length and times).

## Repository layout

```
environment.yml, requirements.txt
doc/
  model.md                 model guide: equations, parameters, analysis
  results.md               what we reproduced, in plain words
  phillips-robinson-2007-....pdf   the 2007 paper
  2008.pdf                 the 2008 paper
  Biosystems - Project (1).pdf     course project brief
figures/2007/              figure_3, figure_5, figure_7
figures/2008_Healthy/      cycle, daily_loop, deprivation_80h, recovery_sleep
src/
  S1-2007_reproduce.ipynb          the 2007 paper
  S2-2008_reproduce_Healthy.ipynb  the 2008 paper
  reproduce.py             command-line version of both
  sleepwake/
    __init__.py            re-exports everything below
    parameters.py          HOUR, DAY, ModelParameters, NOMINAL (2007), PARAMS_2008
    model.py               sigmoid, SimulationResult, SleepWakeModel (2007),
                           Model2008, ExternalDriveModel, parameter_sweep
    profiles.py            constant_profile, sinusoidal_profile, sawtooth_profile
    analysis.py            f_v, asymptotes, turning points, folds, D0 and D_F,
                           K_v1, K_v2, coupling_from_K1
    protocols.py           held_awake, sleep_deprivation, recovery_sleep
    plotting.py            print_check, figure_cycle, figure_hysteresis, figure_daily_loop,
                           figure_sweeps, figure_deprivation, figure_recovery_sleep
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
