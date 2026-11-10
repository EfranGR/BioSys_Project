"""Units and parameters of the Phillips & Robinson (2007) sleep-wake model.

Units used everywhere: time in s, voltages in mV, firing rates in 1/s and
somnogen (adenosine) level H in nM.
"""
from dataclasses import dataclass, replace, asdict

HOUR = 3600.0  # seconds in one hour
DAY = 24 * HOUR  # seconds in one day


@dataclass(frozen=True)
class ModelParameters:
    """Model parameters, defaults from Table 2 of the paper. Immutable."""

    # sigmoid (same for every population)
    Q_max: float = 100.0  # maximum firing rate (1/s)
    theta: float = 10.0  # mean firing threshold relative to resting (mV)
    sigma: float = 3.0  # sigmoid width sigma' (mV)

    # time constants (s)
    tau_v: float = 10.0
    tau_m: float = 10.0

    # connection strengths
    nu_vm: float = -1.9  # MA -> VLPO (mV s)
    nu_mv: float = -1.9  # VLPO -> MA (mV s)
    A: float = 1.0  # constant ACh input to MA, nu_ma * Q_a0 (mV)

    # drive D = nu_vc * C + nu_vh * H
    nu_vc: float = -6.3  # circadian coupling (mV)
    nu_vh: float = 0.19  # homeostatic coupling (mV/nM)

    # somnogen (adenosine) dynamics, chi dH/dt + H = mu Q_m
    chi: float = 10.8 * HOUR  # clearance time (s)
    mu: float = 1.0e-3 * HOUR  # 1e-3 nM h in the paper -> nM s, so mu*Q_m comes out in nM

    # circadian rhythm
    period: float = DAY  # period of the circadian drive (s)
    C_0: float = 4.5
    alpha: float = 16 * HOUR

    def with_changes(self, **changes):
        """Return a copy with the named parameters changed. The original is not touched."""
        return replace(self, **changes)

    def as_dict(self):
        """Return the parameters as a plain dict."""
        return asdict(self)


# nominal parameters used in every figure unless something else is said
NOMINAL = ModelParameters()

PARAMS_2008 = NOMINAL.with_changes(
    tau_v=10,
    tau_m=10,

    nu_vm=-2.1,
    nu_mv=-1.8,
    nu_vc=-2.9,
    nu_vh=1.0,

    Q_max=100,
    sigma=3,
    theta=10,

    A=1.3,

    chi=45 * HOUR,
    mu=4.4,

    C_0=4.5,
    alpha=16 * HOUR,
)