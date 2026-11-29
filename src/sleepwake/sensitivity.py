"""Global sensitivity analysis (plan Step 7): Morris screening and Sobol indices.

Both work on points of the unit cube, which are mapped to parameter values with `scale`.
Morris (1991) gives mu_star, the mean absolute elementary effect (Campolongo et al. 2007),
and sigma, its spread (non-linearity and interactions). Sobol indices use the estimators
of Saltelli et al. (2010) for the first order S1 and Jansen (1999) for the total ST.
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import qmc

from . import experiments as ex

OUTCOMES = ("latency_change_min", "sleep_change_min", "margin_to_cusp")


# ------------------------------------------------------------------ sampling

def scale(unit, ranges):
    """Map unit-cube points (n, k) to values. ranges: {name: (low, high, "linear" or "log")}."""
    unit = np.atleast_2d(unit)
    values = []
    for row in unit:
        point = {}
        for u, (name, (low, high, kind)) in zip(row, ranges.items()):
            if kind == "log":
                point[name] = float(low * (high / low) ** u)
            else:
                point[name] = float(low + u * (high - low))
        values.append(point)
    return values


def morris_sample(k, trajectories, levels=4, seed=0):
    """Trajectories (trajectories, k + 1, k) in the unit cube; each step moves one parameter."""
    rng = np.random.default_rng(seed)
    delta = levels / (2.0 * (levels - 1))
    starts = np.arange(levels // 2) / (levels - 1)      # values from which +delta stays inside
    sample = np.empty((trajectories, k + 1, k))
    for r in range(trajectories):
        point = rng.choice(starts, size=k)
        up = rng.random(k) < 0.5
        point = np.where(up, point, point + delta)      # half of the moves go down
        sample[r, 0] = point
        for step, i in enumerate(rng.permutation(k), start=1):
            point = point.copy()
            point[i] += delta if up[i] else -delta
            sample[r, step] = point
    return sample


def morris_indices(sample, output):
    """mu, mu_star and sigma per parameter; output has shape (trajectories, k + 1)."""
    steps = np.diff(sample, axis=1)                     # one non-zero entry per row
    effects = np.empty((sample.shape[0], sample.shape[2]))
    for r in range(sample.shape[0]):
        for s in range(sample.shape[2]):
            i = int(np.argmax(np.abs(steps[r, s])))
            effects[r, i] = (output[r, s + 1] - output[r, s]) / steps[r, s, i]
    return {"mu": effects.mean(axis=0), "mu_star": np.abs(effects).mean(axis=0),
            "sigma": effects.std(axis=0, ddof=1)}


def sobol_sample(k, n, seed=0):
    """Saltelli design of n * (k + 2) points: A, B and A with column i taken from B."""
    base = qmc.Sobol(d=2 * k, scramble=True, seed=seed).random(n)
    A, B = base[:, :k], base[:, k:]
    blocks = [A, B]
    for i in range(k):
        mixed = A.copy()
        mixed[:, i] = B[:, i]
        blocks.append(mixed)
    return np.vstack(blocks)


def sobol_indices(output, k, resamples=500, seed=0):
    """S1 and ST per parameter with the half width of a bootstrap 95 % interval."""
    blocks = np.asarray(output, dtype=float).reshape(k + 2, -1)
    fA, fB, mixed = blocks[0], blocks[1], blocks[2:]
    n = fA.size

    def estimate(rows):
        a, b, ab = fA[rows], fB[rows], mixed[:, rows]
        centre = np.mean(np.r_[a, b])
        variance = np.var(np.r_[a, b])
        if variance == 0:
            return np.full(k, np.nan), np.full(k, np.nan)
        S1 = np.mean((b - centre) * (ab - a), axis=1) / variance
        ST = 0.5 * np.mean((a - ab) ** 2, axis=1) / variance
        return S1, ST

    S1, ST = estimate(np.arange(n))
    rng = np.random.default_rng(seed)
    boot = np.array([estimate(rng.integers(0, n, n)) for _ in range(resamples)])
    low, high = np.nanpercentile(boot, [2.5, 97.5], axis=0)
    half = 0.5 * (high - low)
    return {"S1": S1, "ST": ST, "S1_ci": half[0], "ST_ci": half[1]}


# ------------------------------------------------------------ model evaluation

def evaluate(job):
    """One sample: job = (kind, params_name, lights_off_h, nominal, point).

    nominal holds ec50, hill, a_orx, tau, value and dose; point overrides any of
    them. Returns the three outcomes of the plan for a dose 30 min before lights off.
    """
    kind, params_name, lights_off_h, nominal, point = job
    p = {**nominal, **point}
    subject = ex.make_subject(kind, p.get("value"), ex.PARAMETER_SETS[params_name], p["tau"], lights_off_h)
    control = ex.two_nights(subject, subject.model, n_nights=1)
    model = ex.dosed_model(subject, p["dose"], ex.LABEL_OFFSET_H, p["ec50"], p["hill"], p["a_orx"])
    treated = ex.two_nights(subject, model, n_nights=1)
    t_dose = ex.dose_night_start(subject) + ex.LABEL_OFFSET_H * ex.HOUR
    t = np.arange(t_dose, t_dose + 2 * ex.DAY, 60.0)
    lowest = float(np.min(model.ach_input(t)))
    return (treated[0].latency_min - control[0].latency_min,
            60.0 * (treated[0].sleep_h - control[0].sleep_h),
            lowest - ex.a_critical(subject.model.params))


def run_jobs(jobs, workers=12):
    """Evaluate all jobs in parallel; returns an array (len(jobs), len(OUTCOMES))."""
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return np.array(list(pool.map(evaluate, jobs, chunksize=4)))
