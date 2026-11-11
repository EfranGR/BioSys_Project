# Results

## Reproduction of the 2007 figures

Using the nominal parameters of Phillips and Robinson (2007), we reproduced the main behaviour shown in Figures 3, 5 and 7.

![Reproduction of the 2007 hysteresis experiment.](figures/results/2007_figure_3.png)

*Figure 3 reproduction.* Increasing and decreasing the drive produces different switching thresholds between wake and sleep. A faster drive ramp broadens the hysteresis loop, while weaker mutual inhibition narrows it. The inset shows repeated switching under a sinusoidal drive.

![Reproduction of the 2007 daily sleep–wake cycle.](figures/results/2007_figure_5.png)

*Figure 5 reproduction.* MA activity is high during wake and low during sleep, with the opposite pattern in the VLPO. Somnogen accumulates during wake and decreases during sleep. The cycle repeats daily, with rapid transitions between states.

![Reproduction of the 2007 parameter sensitivity experiments.](figures/results/2007_figure_7.png)

*Figure 7 reproduction.* Varying individual parameters changes sleep duration, transition timing, and somnogen levels. Increasing MA input reduces sleep; reducing homeostatic coupling also shortens sleep and can suppress the sleep episode.

| Quantity, 2007 parameters | Our result | 2007 paper |
|---|---:|---:|
| Sleep duration per day | 6.37 h | Approximately 7 h |
| Approximate wake-branch voltage, $K_{v1}$ | −7.99 mV | −8.0 mV |
| Approximate sleep-branch voltage, $K_{v2}$ | 1.02 mV | 1.0 mV |

The branch-voltage estimates agree closely with the paper's nominal values. Daily sleep is about 0.6 h shorter, while the switching behaviour, daily cycle, and parameter responses are reproduced. The voltage estimates refer to the fixed-drive analysis at the centre of the bistable interval. Paper comparisons use sections 3.1–3.2 and Table 2.

## "Standard sleeper" with the 2008 parameters 

Using the nominal parameters from Table 1 of Phillips and Robinson (2008) and its circadian expression, we obtain the following standard, untreated sleep–wake cycle.

![Standard sleep–wake cycle using the 2008 parameters.](figures/results/2008_nominal_cycle.png)

*Standard cycle with 2008 parameters.* From top to bottom: MA voltage, VLPO voltage, and somnogen level over three days. The model maintains a regular daily cycle, with somnogen varying from **12.51 to 15.07 nM**.

| Quantity, 2008 parameters | Our result | 2008 paper |
|---|---:|---:|
| Sleep onset | 22:45 | 22:27 |
| Waking time | 07:18 | 07:00 |
| Sleep duration per day | 8.56 h | 8.55 h |

Our clock times assume a circadian peak at exactly 16:00. The paper places this peak at approximately 16:00 (section 2.2) and defines waking as 07:00 (section 3.4). Aligning our waking time to that reference also gives sleep onset at 22:27, while sleep duration agrees within one minute. This is consistent with a phase-reference difference, although the precise source of the offset has not been established. This cycle provides the baseline for subsequent insomnia and drug simulations.


## References

- Phillips, A. J. K., and Robinson, P. A. (2007). *A quantitative model of sleep-wake dynamics based on the physiology of the brainstem ascending arousal system.* Journal of Biological Rhythms, 22(2), 167–179. [Paper](phillips-robinson-2007-a-quantitative-model-of-sleep-wake-dynamics-based-on-the-physiology-of-the-brainstem-ascending.pdf).
- Phillips, A. J. K., and Robinson, P. A. (2008). *Sleep deprivation in a quantitative physiologically based model of the ascending arousal system.* Journal of Theoretical Biology, 255(4), 413–423. [Paper](2008.pdf).
