# Results

## Reproduction of the 2007 paper

### What we are doing

Phillips and Robinson (2007) describe sleep and wake with a very small model. Two groups of neurons, the MA group (active when we are awake) and the VLPO (active when we sleep), each try to silence the other. Whichever one is winning keeps the other one quiet, so the system sits in one of two states, wake or sleep, and flips quickly between them. This is the "flip-flop" switch.

Two slow signals push the switch. One is the body clock, a 24-hour rhythm. The other is sleep pressure, a substance $H$ (think adenosine) that builds up while we are awake and is cleared while we sleep. Together they form the drive $D$. When $D$ gets high enough the switch flips to sleep, and when it drops low enough it flips back to wake.

Before using this model for anything new, we wanted to know that our code really is the model in the paper. So we wrote the three equations with the parameter values of the paper's Table 2, ran them, and compared what came out with what the paper reports. We rebuilt Figures 3, 5 and 7 and checked the numbers quoted in the text.

### How we checked the code

We checked in two ways.

First, the method. We read the code line by line against the paper: the three equations, the sigmoid that turns a voltage into a firing rate, the drive, and every value in Table 2. They all match. The only thing that needs care is units. The code counts time in seconds, while the paper gives the two somnogen parameters in hours, so they are converted ($\chi = 10.8$ h, $\mu = 10^{-3}$ nM h $= 3.6$ nM s). We confirmed the conversion by redoing the paper's own calculation: with these values $H$ climbs from 8 to about 16 nM in 16.5 h of wake, drops back to 8 nM in 7.5 h of sleep, and reaches 18 nM after 60 h without sleep, which are exactly the numbers the paper uses.

Second, the results. We ran the model and compared its output with the paper. We also solved the equations again with a different numerical solver and a much longer warm-up. The answers were the same to six decimals, so the numbers below come from the model and not from the solver.

### What matches

| What we compared | Our code | Paper |
|---|---:|---:|
| Wake voltage estimate, $K_{v1}$ | −7.99 mV | −8.0 mV |
| Sleep voltage estimate, $K_{v2}$ | 1.02 mV | 1.0 mV |
| Smallest gap $K_2 - K_1$ that still gives a switch | 8.20 mV | 8.2 mV |
| Value of $A$ below which the switch disappears | 0.70 mV | about 0.7 mV |
| MA firing rate while awake | 1.7 to 4.6 per s | 2 to 5 per s |
| Body-clock peak, relative to the middle of the wake period | 0.6 h after | 1 h after |
| Sleep range when $\nu_{vh}$ is varied | 0 to 9.1 h | 0 to 9 h |
| Sleep range when $\nu_{vc}$ is varied | 4.9 to 6.8 h | 5 to 7 h |
| Sleep range when $\mu$ is varied | 6.1 to 6.8 h | 6 to 7 h |

The second and third rows are the strongest evidence. The paper never tells the reader how to get 8.2 mV or 0.7 mV. They fall out of the equations, and our code lands on both.

![Reproduction of the 2007 hysteresis experiment.](figures/results/2007_figure_3.png)

*Figure 3.* Here we set the drive by hand, raise it slowly and then lower it again. The switch flips to sleep at one value of the drive (about 1.11 mV) and back to wake at a lower one (about 0.93 mV). Between those two values both states are possible, and which one the system is in depends on where it came from. That is the hysteresis loop (dashed line). Changing the drive faster makes the loop look wider (dotted). Weakening the mutual inhibition makes it narrower (solid), which is how the paper pictures narcolepsy: a switch that flips too easily. All three loops sit where the paper's do.

![Reproduction of the 2007 daily sleep-wake cycle.](figures/results/2007_figure_5.png)

*Figure 5.* Three days of the full model. MA voltage is high during wake and low during sleep, and the VLPO does the opposite. Sleep pressure $H$ rises during the day and falls at night, between 8.1 and 14.1 nM. The shapes and ranges agree with the paper's figure.

![Reproduction of the 2007 parameter sensitivity experiments.](figures/results/2007_figure_7.png)

*Figure 7.* Each column changes one parameter and leaves the rest alone. The solid line is always the normal model. The directions all agree with the paper: more input to the MA group ($A$) means less sleep, a weaker link between sleep pressure and the switch ($\nu_{vh}$) means less sleep and, at the lowest value, no sleep at all.

### What does not match

**Sleep is a bit short.** Our model sleeps 6.4 h a day and the paper says "roughly 7 h". We tried several ways of deciding when the model is asleep (which voltage is higher, firing rate under a threshold, voltage under a threshold) and all give between 5.9 and 6.5 h, so the definition is not the reason. Two things make us think this is not a mistake in our code. The paper's own Figure 6a shows a sleep episode of about 6.5 h when read off the plot. And if we replace the real drive by the simple sine wave the paper uses to choose its parameters, we get 6.8 h. So "roughly 7 h" looks like a rounded figure from the simplified calculation. We cannot prove this, because the paper gives no exact number.

**Some parameter ranges reach less far.** For $\nu_{vm}$, $\nu_{mv}$ and $A$ the paper quotes sleep up to 8 h, and we get 7.4 to 7.7 h. For $\chi$ the paper says the peak of $H$ changes by about 3 nM and sleep covers 6 to 7 h; we see only 0.5 nM and 6.3 to 6.5 h. This last one is the largest disagreement we found and we have no explanation for it.

**The clock starts at a different hour.** In the paper's figures sleep falls at about 14 to 21 h on the time axis. In ours it falls at 8.2 to 14.6 h. This is only a choice of where $t = 0$ is. The paper does not state it, and it changes nothing about how long or how deep sleep is.

**The small inset of Figure 3.** We drive it with the mean and amplitude listed in Table 2 (0.77 and 0.42 mV). Our curve dips to about −6.5 mV, while the paper's inset appears to reach about −10 mV. Those two table values also do not fit the rest of the table: the other parameters give a mean drive near −0.95 mV, not 0.77 mV. They were used to derive the constraints and are not part of the final model, so nothing else in our results depends on them.

**Not checked.** We did not reproduce Figure 8 or the paper's transition times (10 min into sleep, 7 min out of it). Our transitions take about 6 min each way with our own way of measuring them, but the paper's measuring rule is hard to apply to a running simulation, so we do not count this as a result either way.

### Bottom line

The equations and parameters in the code are those of the paper, and the model behaves like the paper's: same switch, same hysteresis, same thresholds, same daily cycle. What remains are differences of a few tenths of an hour in sleep length and one unexplained difference in how strongly $\chi$ matters. We consider the 2007 model reproduced and safe to build on.

## Reproduction of the 2008 paper

### What changes in 2008

The 2008 paper uses the same equations. What it changes is the numbers. The authors found that their 2007 model reacted badly to a missed night: after 200 hours awake it slept hardly any longer than usual, because the body clock decided almost everything. So they tuned the model again, this time asking it to behave sensibly after sleep deprivation. In the new version sleep pressure $H$ counts for much more, and it builds up and clears much more slowly (its time constant goes from about 11 to 45 hours). The body clock is also written in a slightly different form, with $t$ as clock time.

In the code this is the same model class with one function replaced (the clock) and a second set of parameters. The 2008 notebook calls exactly the same functions as the 2007 one.

### The normal day

![Normal sleep-wake cycle using the 2008 parameters.](figures/results/2008_nominal_cycle.png)

*Normal cycle with the 2008 parameters.* MA voltage, VLPO voltage and sleep pressure over three days. Grey bands are sleep. Sleep pressure moves between 12.5 and 15.1 nM.

| Quantity | Our result | 2008 paper |
|---|---:|---:|
| Sleep per day | 8.56 h | 8.6 h |
| Falls asleep | 22:45 | 22:27 |
| Wakes up | 07:18 | 07:00 |

Sleep length agrees. Both clock times are 18 minutes late, by the same amount. The paper sets its clock by calling the waking time 07:00. We set ours by putting the peak of the body clock at exactly 16:00, which the paper only describes as "approximately 4 pm". Shifting our clock by 18 minutes gives 07:00 and 22:27.

![The daily loop of the 2008 model.](figures/results/2008_daily_loop.png)

*Daily loop (paper's Fig. 12).* The same day drawn as MA voltage against the drive. The grey curve shows where the switch can rest for a fixed drive. Between the two dashed lines both wake and sleep are possible. The black line is the model going round once a day: it falls asleep at a drive of 2.58 mV and wakes up at 1.35 mV. The paper's figure shows about 2.6 and 1.3 mV.

### Staying awake for 80 hours

To keep the model awake we do what the paper does: we freeze the two voltages at their waking values, so that only sleep pressure changes. It keeps climbing for as long as the model is held awake. Then we let go and watch the recovery.

![80 hours of sleep deprivation and the recovery.](figures/results/2008_deprivation_80h.png)

*80 h of deprivation (paper's Fig. 5).* Solid: the deprived model. Dashed: the same days with normal sleep. Bottom: how far sleep pressure is above normal.

Sleep pressure reaches 19.8 nM, 7 nM above normal. The paper's figure shows about 20 nM and about 7 nM. When we let go it is mid-afternoon, the time of day when the clock pushes hardest towards wake, and the model still falls asleep at once. That first sleep lasts 17.5 hours and is deeper than a normal night. Two nights later the model is back on its usual cycle.

### How much sleep comes back

![Recovery sleep against the length of deprivation.](figures/results/2008_recovery_sleep.png)

*Recovery sleep (paper's Fig. 6).* Length of the first three sleeps of the recovery, for 40 to 200 hours awake. The grey line is a normal night.

| | Ours, 40 h awake | Paper | Ours, 200 h awake | Paper |
|---|---:|---:|---:|---:|
| 1st night | 10.7 h | 10.7 h | 13.2 h | 13.0 h |
| 2nd night | 9.7 h | 9.9 h | 11.4 h | 11.3 h |
| 3rd night | 8.7 h | 8.7 h | 8.9 h | 8.9 h |

The curves flatten out. However long the model stays awake, the first recovery sleep does not go much beyond 13 hours, because sleep pressure cannot grow without limit.

The paper also asks what share of the lost sleep is slept back (its Fig. 7). Counting one normal night of debt for each night missed:

| Hours awake | Ours after 1, 2, 3 nights | Paper |
|---|---:|---:|
| 60 | 0.18, 0.28, 0.29 | 0.19, 0.29, 0.31 |
| 120 | 0.10, 0.16, 0.17 | 0.10, 0.16, 0.17 |
| 180 | 0.08, 0.12, 0.13 | 0.08, 0.12, 0.13 |

So less than a third of the lost sleep ever comes back, and the share shrinks as the deprivation gets longer. The paper values in these two tables are read off its figures, so they are good to about one digit in the last place.

Finally, the same experiment on the 2007 model shows why the new numbers were needed. After 200 hours awake the 2007 model sleeps 0.2 h longer than usual. The 2008 model sleeps 4.7 h longer.

### What to keep in mind

- The paper does not say which "waking values" it freezes the voltages at. We use the average of each voltage over a normal wake period. With that choice Figs 5, 6 and 7 come out as above. Other reasonable choices move the first recovery night by up to 0.7 h.
- For the old parameters the paper reports 1.5 h of extra sleep after 200 h, and we get 0.2 h. The paper says it adjusted some of the old values for that figure, so this is not a like-for-like comparison.
- We did not reproduce Figs 8 to 11 (sensitivity to the clearance time, and to the time of day at which recovery starts) or Figs 14 and 15 (how fast the model falls asleep).

### Bottom line

With the 2008 parameters our model sleeps the right amount at the right time, and it answers sleep deprivation the way the paper's does, night by night. This healthy sleeper is the baseline for the insomnia and drug simulations that follow.


## References

- Phillips, A. J. K., and Robinson, P. A. (2007). *A quantitative model of sleep-wake dynamics based on the physiology of the brainstem ascending arousal system.* Journal of Biological Rhythms, 22(2), 167–179. [Paper](phillips-robinson-2007-a-quantitative-model-of-sleep-wake-dynamics-based-on-the-physiology-of-the-brainstem-ascending.pdf).
- Phillips, A. J. K., and Robinson, P. A. (2008). *Sleep deprivation in a quantitative physiologically based model of the ascending arousal system.* Journal of Theoretical Biology, 255(4), 413–423. [Paper](2008.pdf).
