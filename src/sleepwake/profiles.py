"""Input profiles for the drive: functions of time (s) that return mV, numpy friendly."""
import numpy as np

from .parameters import DAY, HOUR


def constant_profile(value):
    """Profile that returns value (mV) at every time. Output has the shape of t."""

    def profile(t):
        return value + 0.0 * np.asarray(t)

    return profile


def sinusoidal_profile(mean, amplitude, period=DAY, phase=0.0):
    """D(t) = D_A cos(wt + phase) + D_mean, eq (17) of the paper.

    mean and amplitude in mV, period in s, phase in rad.
    """
    omega = 2.0 * np.pi / period

    def profile(t):
        return mean + amplitude * np.cos(omega * np.asarray(t) + phase)

    return profile


def sawtooth_profile(low, high, rate_per_hour):
    """Triangular wave between low and high (mV), repeating.

    Goes up linearly from low to high and then back down at the same rate,
    rate_per_hour in mV/h. Used to ramp D slowly through the hysteresis loop
    (Fig 3). The returned function has a half_period attribute (s), the
    duration of one ramp.
    """
    rate = rate_per_hour / HOUR  # mV per second
    half_period = (high - low) / rate

    def profile(t):
        phase = np.mod(np.asarray(t), 2.0 * half_period)
        going_up = phase < half_period
        return np.where(going_up, low + rate * phase, high - rate * (phase - half_period))

    profile.half_period = half_period  # handy to know how long one ramp lasts
    return profile
