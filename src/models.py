# everything needed to run the Phillips & Robinson (2007) sleep-wake model:
# parameters, the model classes, the simulation results, input profiles and the
# steady state analysis of the switch. the figures live in reproduce.ipynb.
#
# to extend the model (e.g. orexin antagonists, caffeine...) subclass SleepWakeModel and
# override the pieces needed: ach_input (A), drive (D), circadian (C), or the derivatives
from dataclasses import dataclass, replace, asdict

import numpy as np
from scipy.integrate import solve_ivp


# ----------------------------------
# parameters (Table 2 of the paper)
# ----------------------------------

# units: time in seconds, voltages in mV, firing rates in 1/s and somnogen in nM
HOUR = 3600.0  # seconds in one hour
DAY = 24 * HOUR  # seconds in one day


@dataclass(frozen=True)
class ModelParameters:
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

    def with_changes(self, **changes):
        # returns a copy with some parameters changed, the original is not touched
        return replace(self, **changes)

    def as_dict(self):
        return asdict(self)


# nominal parameters used in every figure unless something else is said
NOMINAL = ModelParameters()


# ------------------
# simulation results
# ------------------

class SimulationResult:
    def __init__(self, model, t, states):
        self.model = model
        self.t = np.asarray(t)  # time in seconds
        self.states = np.asarray(states)  # one row per state variable

    # - state variables -

    def variable(self, name):
        return self.states[self.model.state_names.index(name)]

    @property
    def V_v(self):
        return self.variable("V_v")

    @property
    def V_m(self):
        return self.variable("V_m")

    @property
    def H(self):
        return self.variable("H")

    @property
    def t_hours(self):
        return self.t / HOUR

    def final_state(self):
        return self.states[:, -1].copy()

    # - derived quantities -

    @property
    def Q_m(self):
        return self.model.firing_rate(self.V_m)

    @property
    def Q_v(self):
        return self.model.firing_rate(self.V_v)

    @property
    def D(self):
        return self.model.drive(self.t, self.H)

    def is_awake(self):
        # wake when the MA group is more depolarised than the VLPO, the two
        # voltages cross halfway through every flip-flop transition
        return self.V_m > self.V_v

    def sleep_hours_per_day(self):
        # fraction of time asleep times 24 h, only meaningful for whole days
        return 24.0 * (1.0 - np.mean(self.is_awake()))


def parameter_sweep(model, name, values, duration, settle_days=15, dt_out=60.0):
    # runs the same model once per value of one parameter and returns the list of results
    # e.g. parameter_sweep(model, "nu_vh", [0.05, 0.1], DAY)
    return [model.with_params(**{name: value}).run(duration, settle_days, dt_out) for value in values]


# -------
# models
# -------

def sigmoid(voltage, Q_max, theta, sigma):
    # firing rate as a function of mean voltage, eq (1)
    # works both for floats and numpy arrays
    return Q_max / (1.0 + np.exp(-(voltage - theta) / sigma))


class SleepWakeModel:
    # names of the state variables, in the same order as the state vector
    state_names = ("V_v", "V_m", "H")

    def __init__(self, params=NOMINAL, rtol=1e-8, atol=1e-8, max_step=600.0):
        self.params = params
        # solver settings; max_step (s) keeps the solver from jumping over a transition
        self.rtol = rtol
        self.atol = atol
        self.max_step = max_step

    def with_params(self, **changes):
        # same kind of model but with some parameters changed (handy for sweeps)
        return type(self)(self.params.with_changes(**changes), self.rtol, self.atol, self.max_step)

    # - building blocks of the model -

    def firing_rate(self, voltage):
        p = self.params
        return sigmoid(voltage, p.Q_max, p.theta, p.sigma)

    def circadian(self, t):
        # C(t) = [1 + cos(wt)] / 2, maximal (most wake promoting) at t = 0
        return 0.5 * (1.0 + np.cos(2.0 * np.pi * t / self.params.period))

    def drive(self, t, H):
        # total drive to the VLPO, D = nu_vc C + nu_vh H
        p = self.params
        return p.nu_vc * self.circadian(t) + p.nu_vh * H

    def ach_input(self, t):
        # input to the MA group, A = nu_ma Q_a0 (constant here)
        # this is the hook for the orexin / drug extension, A(t) = A_0 - a_orx E(t)
        return self.params.A

    # - right hand side of the ODEs -

    def dV_v(self, t, V_v, V_m, H):
        # VLPO voltage, eq (2)
        p = self.params
        return (-V_v + p.nu_vm * self.firing_rate(V_m) + self.drive(t, H)) / p.tau_v

    def dV_m(self, t, V_v, V_m, H):
        # MA voltage, eq (3)
        p = self.params
        return (-V_m + p.nu_mv * self.firing_rate(V_v) + self.ach_input(t)) / p.tau_m

    def dH(self, t, V_v, V_m, H):
        # somnogen level, eq (4)
        p = self.params
        return (-H + p.mu * self.firing_rate(V_m)) / p.chi

    def derivatives(self, t, state):
        V_v, V_m, H = state
        return [
            self.dV_v(t, V_v, V_m, H),
            self.dV_m(t, V_v, V_m, H),
            self.dH(t, V_v, V_m, H),
        ]

    # - running the model -

    def default_initial_state(self):
        # somewhere around wake, the transient is thrown away anyway (see settle)
        return np.array([-10.0, 0.0, 10.0])

    def simulate(self, duration, initial_state=None, t_start=0.0, dt_out=60.0):
        # integrates the model from t_start to t_start + duration (seconds)
        # dt_out is only the spacing of the stored points, the solver picks its own step
        if initial_state is None:
            initial_state = self.default_initial_state()
        t_eval = np.arange(t_start, t_start + duration + dt_out / 2, dt_out)
        solution = solve_ivp(
            self.derivatives,
            (t_start, t_eval[-1]),
            initial_state,
            t_eval=t_eval,
            method="LSODA",
            rtol=self.rtol,
            atol=self.atol,
            max_step=self.max_step,
        )
        if not solution.success:
            raise RuntimeError(f"integration failed: {solution.message}")
        return SimulationResult(self, solution.t, solution.y)

    def settle(self, days=15, initial_state=None):
        # runs the model for a few days and returns the final state, so that the
        # next simulation starts on the periodic (entrained) solution.
        # an integer number of days keeps the circadian phase at t = 0
        result = self.simulate(days * DAY, initial_state, dt_out=DAY)
        return result.final_state()

    def run(self, duration, settle_days=15, dt_out=60.0):
        # settle first and then simulate, what we want most of the time
        return self.simulate(duration, self.settle(settle_days), dt_out=dt_out)


class ExternalDriveModel(SleepWakeModel):
    # same switch, but the drive D(t) is imposed from outside instead of being
    # computed from C and H. used for the hysteresis loops of Figure 3.
    # drive_function takes the time in seconds and returns D in mV

    def __init__(self, drive_function, params=NOMINAL, **solver_options):
        super().__init__(params, **solver_options)
        self.drive_function = drive_function

    def with_params(self, **changes):
        return type(self)(
            self.drive_function,
            self.params.with_changes(**changes),
            rtol=self.rtol,
            atol=self.atol,
            max_step=self.max_step,
        )

    def drive(self, t, H):
        return self.drive_function(t)


# ----------------------------------------------------------------------
# input profiles, functions of time (s) that return mV, numpy friendly
# ----------------------------------------------------------------------

def constant_profile(value):
    def profile(t):
        return value + 0.0 * np.asarray(t)

    return profile


def sinusoidal_profile(mean, amplitude, period=DAY, phase=0.0):
    # D(t) = D_A cos(wt + phase) + D_mean, eq (17) of the paper
    omega = 2.0 * np.pi / period

    def profile(t):
        return mean + amplitude * np.cos(omega * np.asarray(t) + phase)

    return profile


def sawtooth_profile(low, high, rate_per_hour):
    # goes up linearly from low to high and then back down to low, at the same rate,
    # and keeps repeating. used to ramp D slowly through the hysteresis loop (Fig 3)
    rate = rate_per_hour / HOUR  # mV per second
    half_period = (high - low) / rate

    def profile(t):
        phase = np.mod(np.asarray(t), 2.0 * half_period)
        going_up = phase < half_period
        return np.where(going_up, low + rate * phase, high - rate * (phase - half_period))

    profile.half_period = half_period  # handy to know how long one ramp lasts
    return profile


# ---------------------------------------------------------------
# steady state analysis of the fast VLPO-MA switch (section 3.1)
# ---------------------------------------------------------------

# D is treated as a fixed parameter here, fine because it changes much more slowly
# than V_v and V_m (adiabatic approximation)
def f_v(model, V_v, D):
    # eq (5): setting dV_m/dt = 0 and substituting V_m into the V_v equation,
    # f_v(V_v) = tau_v dV_v/dt, so steady states are the roots of f_v
    p = model.params
    V_m = p.nu_mv * model.firing_rate(V_v) + p.A
    return -V_v + D + p.nu_vm * model.firing_rate(V_m)


def asymptote_wake(model, V_v, D):
    # eq (6), limit of f_v for V_v -> -inf (VLPO silent)
    p = model.params
    return -V_v + D + p.nu_vm * model.firing_rate(p.A)


def asymptote_sleep(model, V_v, D):
    # eq (7), limit of f_v for V_v -> +inf (VLPO firing at Q_max)
    p = model.params
    return -V_v + D + p.nu_vm * model.firing_rate(p.nu_mv * p.Q_max + p.A)


def turning_points(model, v_range=(-30.0, 20.0), points=200001):
    # local minimum and maximum of f_v, D only shifts f_v up and down so we use D = 0
    # returns [(V_min, f_min), (V_max, f_max)], empty if the switch is not bistable
    V = np.linspace(*v_range, points)
    f = f_v(model, V, 0.0)
    slope_change = np.where(np.diff(np.sign(np.diff(f))) != 0)[0] + 1
    return [(V[i], f[i]) for i in slope_change]


def fold_drives(model):
    # values of D at the two saddle-node bifurcations, D0 - D_F and D0 + D_F.
    # below the lower one only wake exists, above the upper one only sleep
    points = turning_points(model)
    if len(points) != 2:
        return None  # monostable, no hysteresis
    (_, f_min), (_, f_max) = points
    return -f_max, -f_min


def D0_and_DF(model):
    # D0 is the centre of the bistable region and D_F its half width
    folds = fold_drives(model)
    if folds is None:
        return None
    lower, upper = folds
    return 0.5 * (lower + upper), 0.5 * (upper - lower)


def K_v1(model, D):
    # approximate wake root of f_v, eq (8)
    p = model.params
    return D + p.nu_vm * model.firing_rate(p.A)


def K_v2(model, D):
    # approximate sleep root of f_v, eq (9)
    p = model.params
    return D + p.nu_vm * model.firing_rate(p.nu_mv * p.Q_max + p.A)


def coupling_from_K1(model, K1):
    # under the symmetry assumption nu_vm = nu_mv = b, eq (13) gives b = (K1 - a) / S(a)
    # with a = A. used to get the narrower loop (K1 = -7.5 mV) of Figure 3
    a = model.params.A
    return (K1 - a) / model.firing_rate(a)
