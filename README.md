# Sleep-wake switch model

This project reproduces Figures 3, 5 and 7 of Phillips and Robinson (2007), "A quantitative model of sleep-wake dynamics based on the physiology of the brainstem ascending arousal system", *Journal of Biological Rhythms* 22(2):167-179. The model has three state variables: the mean voltages of the VLPO and the monoaminergic (MA) group, which inhibit each other and form a wake-sleep switch, and a somnogen level that builds up while the MA group is active. A circadian input and the somnogen push the switch between wake and sleep. The code is written so that the model can later be extended, for example with a drug acting on the input to the MA group.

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

Notebook: open `src/reproduce.ipynb` and run all cells. It walks through a check against section 3.1 of the paper, then builds Figures 3, 5 and 7.

Script:

```bash
cd src
python reproduce.py                      # all three figures
python reproduce.py --figures 3 7        # a subset
python reproduce.py --output-dir out     # write somewhere else
```

Each figure is saved as `figure_N.png` and `figure_N.pdf`, by default in `figures/` next to `src/`. The script also prints the sanity-check numbers (fold drives, K values, hours of sleep per day for each parameter sweep).

## Repository layout

```
environment.yml, requirements.txt
doc/
  model.md                 model guide: equations, parameters, analysis
  phillips-robinson-2007-....pdf   the paper
  Biosystems - Project (1).pdf     course project brief
figures/                   generated figures (figure_3, 5, 7 as png and pdf)
src/
  reproduce.ipynb          narrative notebook
  reproduce.py             command-line version
  sleepwake/
    __init__.py            re-exports everything below
    parameters.py          HOUR, DAY, ModelParameters, NOMINAL
    model.py               sigmoid, SimulationResult, SleepWakeModel,
                           ExternalDriveModel, parameter_sweep
    profiles.py            constant_profile, sinusoidal_profile, sawtooth_profile
    analysis.py            f_v, asymptotes, turning points, folds, D0 and D_F,
                           K_v1, K_v2, coupling_from_K1
    plotting.py            figure_3, figure_5, figure_7 and helpers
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
