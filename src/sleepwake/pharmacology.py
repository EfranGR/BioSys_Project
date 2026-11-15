"""Single-dose pharmacokinetics and Hill blockade for the orexin antagonist.

Project plan, Step 4, eqs (8)-(9) and Table 4. Time is in s and dose is in mg.
c is dimensionless because the dose scale EC50 is absorbed into the profile.
EC50 is an effective parameter on the dose scale, to be calibrated in Step 7. Timing: Merck (2020), sec 12.3:
https://www.accessdata.fda.gov/drugsatfda_docs/label/2020/204569s006lbl.pdf
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from .parameters import HOUR


def oral_dose_profile(dose, t_dose, ec50, half_life=12 * HOUR, t_peak=2 * HOUR):
    """Return the plan's scaled drug level c(t) after one oral dose, eq (8).

    c = dose/ec50 * k_a/(k_a-k_e) * [exp(-k_e u) - exp(-k_a u)],
    where u = t - t_dose; c = 0 before dosing. Scalar and array times work.
    dose is in mg; ec50 uses the same effective dose units, making c
    dimensionless. ec50 is required: Table 4 leaves it unknown until Step 7.
    The curve is not normalized to its peak.

    k_e = log(2)/half_life. k_a is fitted to t_peak = log(k_a/k_e)/(k_a-k_e),
    taking the faster-absorption branch k_a > k_e (0 < t_peak < 1/k_e).
    The returned function exposes k_a and k_e (1/s) for checking the fit.

    Table 4 restricts experiments to 10-20 mg; zero is allowed as a control.
    Bedtime/waking constraints are checked in the experiment notebook, where
    those times are specified. No repeated doses or food effects are modeled.
    """
    if not np.all(np.isfinite([dose, t_dose, ec50, half_life, t_peak])):
        raise ValueError("dose-profile parameters must be finite")
    if dose != 0 and not 10 <= dose <= 20:
        raise ValueError("dose must be 0 (control) or 10-20 mg, as specified in Step 4")
    if ec50 <= 0 or half_life <= 0 or t_peak <= 0:
        raise ValueError("ec50, half_life and t_peak must be positive")

    k_e = np.log(2.0) / half_life
    if k_e * t_peak >= 1:
        raise ValueError("t_peak must be less than half_life / log(2) for k_a > k_e")

    # Fit x = (k_a-k_e)/k_e, so the root search is dimensionless.
    def peak_equation(x):
        return (1.0 if x == 0 else np.log1p(x) / x) - k_e * t_peak

    upper = 1.0
    while peak_equation(upper) > 0:
        upper *= 2.0
    x = brentq(peak_equation, 0.0, upper)
    k_a = k_e * (1.0 + x)

    def concentration(t):
        elapsed = np.maximum(np.asarray(t) - t_dose, 0.0)
        # expm1 avoids subtracting almost equal exponentials just after dosing.
        shape = np.exp(-k_e * elapsed) * -np.expm1(-(k_a - k_e) * elapsed)
        return dose / ec50 * k_a / (k_a - k_e) * shape

    concentration.k_a = k_a
    concentration.k_e = k_e
    return concentration


def hill_blockade(concentration, hill):
    """Blockade E = c**hill / (1 + c**hill), between 0 and 1, plan eq (9).

    c is already scaled by ec50 in oral_dose_profile, so E = 0.5 at c = 1.
    hill is the positive exponent n. It is required because Table 4 leaves it
    unknown until Step 7; a demonstration value is not a calibrated estimate.
    """
    if not np.isfinite(hill) or hill <= 0:
        raise ValueError("hill must be finite and positive")
    c = np.asarray(concentration)
    if np.any(~np.isfinite(c)) or np.any(c < 0):
        raise ValueError("concentration must be finite and nonnegative")
    # Log form avoids overflow at high concentrations; log(0) gives E = 0.
    with np.errstate(divide="ignore"):
        return expit(hill * np.log(c))
