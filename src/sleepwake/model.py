"""The sleep-wake model: sigmoid, ODE model classes, simulation results and sweeps.

To extend the model (e.g. orexin antagonists, caffeine) subclass SleepWakeModel
and override the pieces needed: ach_input (A), drive (D), circadian (C), or the
derivatives.
"""
import numpy as np
from scipy.integrate import odeint

from .parameters import DAY, HOUR, NOMINAL, PARAMS_2008
from .pharmacology import hill_blockade


def sigmoid(voltage, Q_max, theta, sigma):
    """Firing rate (1/s) from mean voltage (mV), eq (1). Works for floats and numpy arrays."""
    return Q_max / (1.0 + np.exp(-(voltage - theta) / sigma))


class SimulationResult:
    """Output of a simulation: time points (s) and one row of states per variable."""

    def __init__(self, model, t, states):
        self.model = model
        self.t = np.asarray(t)  # time in seconds
        self.states = np.asarray(states)  # one row per state variable

    # - state variables -

    def variable(self, name):
        """Return the time series of one state variable, by name (see model.state_names)."""
        return self.states[self.model.state_names.index(name)]

    @property
    def V_v(self):
        """VLPO voltage (mV)."""
        return self.variable("V_v")

    @property
    def V_m(self):
        """MA group voltage (mV)."""
        return self.variable("V_m")

    @property
    def H(self):
        """Somnogen level (nM)."""
        return self.variable("H")

    @property
    def t_hours(self):
        """Time in hours."""
        return self.t / HOUR

    def final_state(self):
        """Return a copy of the state vector at the last time point."""
        return self.states[:, -1].copy()

    # - derived quantities -

    @property
    def Q_m(self):
        """MA firing rate (1/s)."""
        return self.model.firing_rate(self.V_m)

    @property
    def Q_v(self):
        """VLPO firing rate (1/s)."""
        return self.model.firing_rate(self.V_v)

    @property
    def D(self):
        """Drive to the VLPO (mV)."""
        return self.model.drive(self.t, self.H)

    def is_awake(self):
        """Boolean array, True when V_m > V_v.

        The two voltages cross halfway through every flip-flop transition,
        so this marks wake versus sleep.
        """
        return self.V_m > self.V_v

    def sleep_hours_per_day(self):
        """Fraction of time asleep times 24 h. Only meaningful for whole days."""
        return 24.0 * (1.0 - np.mean(self.is_awake()))

    def cumulative_sleep_hours(self):
        """Total sleep (h) accumulated from the first time point up to each time point."""
        asleep = (~self.is_awake()[:-1]).astype(float)
        return np.concatenate([[0.0], np.cumsum(asleep * np.diff(self.t))]) / HOUR

    def nightly_sleep_hours(self, day_start_hour=12.0):
        """Sleep (h) in each whole 24 h bin starting at clock time day_start_hour.

        Starting the bins at noon keeps every night in one bin. Partial bins at
        either end are dropped. Returns (bin_start_times_s, sleep_h).
        """
        period = self.model.params.period
        start = day_start_hour * HOUR
        first = np.ceil((self.t[0] - start) / period) * period + start
        edges = np.arange(first, self.t[-1] + 1e-9, period)
        cumulative = self.cumulative_sleep_hours()
        at_edges = np.interp(edges, self.t, cumulative)
        return edges[:-1], np.diff(at_edges)

    def sleep_onsets(self):
        """Times (s) at which the model falls asleep."""
        return self.t[1:][np.diff(self.is_awake().astype(int)) == -1]

    def wake_times(self):
        """Times (s) at which the model wakes up."""
        return self.t[1:][np.diff(self.is_awake().astype(int)) == 1]


def daily_window(t, start_hour, end_hour, edge_hours, period=DAY):
    """Smooth daily window in [0, 1]: 1 from start_hour to end_hour (clock time = t mod period).

    t in s (works on arrays); the window may wrap through midnight. tanh edges of
    width edge_hours keep it smooth, which odeint needs.
    """
    start = start_hour * HOUR
    length = (end_hour - start_hour) * HOUR % period
    width = edge_hours * HOUR
    x = (np.asarray(t, dtype=float) - start) % period  # time since the window opened
    # sum over neighbouring periods so the window is smooth across the wrap point
    return sum(
        0.5 * (np.tanh((x + k * period) / width) - np.tanh((x + k * period - length) / width))
        for k in (-1, 0, 1)
    )


class SleepWakeModel:
    """Phillips & Robinson sleep-wake model: VLPO and MA voltages plus somnogen H."""

    # names of the state variables, in the same order as the state vector
    state_names = ("V_v", "V_m", "H")

    def __init__(self, params=NOMINAL, rtol=1e-8, atol=1e-8, max_step=600.0, mxstep=50000):
        self.params = params
        # solver settings, passed to scipy's odeint
        self.rtol = rtol
        self.atol = atol
        # max_step (s) is odeint's hmax: it keeps the solver from jumping over a transition
        self.max_step = max_step
        # odeint allows only 500 internal steps between two output points by default.
        # settle() stores one point per day, and with max_step = 600 s one day needs at
        # least 144 steps plus extra steps at the transitions, so the limit is raised.
        self.mxstep = mxstep

    def with_params(self, **changes):
        """Return a model of the same kind with some parameters changed (handy for sweeps)."""
        return type(self)(self.params.with_changes(**changes), self.rtol, self.atol, self.max_step, self.mxstep)

    # - building blocks of the model -

    def firing_rate(self, voltage):
        """Firing rate (1/s) for a voltage (mV), eq (1) with the model parameters."""
        p = self.params
        return sigmoid(voltage, p.Q_max, p.theta, p.sigma)

    def circadian(self, t):
        """Circadian signal C(t) = [1 + cos(wt)] / 2 for t in s, maximal (most wake promoting) at t = 0."""
        return 0.5 * (1.0 + np.cos(2.0 * np.pi * t / self.params.period))

    def drive(self, t, H):
        """Total drive to the VLPO in mV, D = nu_vc C + nu_vh H (t in s, H in nM)."""
        p = self.params
        return p.nu_vc * self.circadian(t) + p.nu_vh * H

    def ach_input(self, t):
        """Input to the MA group in mV, A = nu_ma Q_a0 (constant here).

        This is the hook for the orexin / drug extension, A(t) = A_0 - a_orx E(t).
        """
        return self.params.A

    # - right hand side of the ODEs -

    def dV_v(self, t, V_v, V_m, H):
        """dV_v/dt in mV/s, VLPO voltage, eq (2)."""
        p = self.params
        return (-V_v + p.nu_vm * self.firing_rate(V_m) + self.drive(t, H)) / p.tau_v

    def dV_m(self, t, V_v, V_m, H):
        """dV_m/dt in mV/s, MA voltage, eq (3)."""
        p = self.params
        return (-V_m + p.nu_mv * self.firing_rate(V_v) + self.ach_input(t)) / p.tau_m

    def dH(self, t, V_v, V_m, H):
        """dH/dt in nM/s, somnogen level, eq (4)."""
        p = self.params
        return (-H + p.mu * self.firing_rate(V_m)) / p.chi

    def derivatives(self, t, state):
        """Right hand side for the ODE solver, state = (V_v, V_m, H)."""
        V_v, V_m, H = state
        return [
            self.dV_v(t, V_v, V_m, H),
            self.dV_m(t, V_v, V_m, H),
            self.dH(t, V_v, V_m, H),
        ]

    # - running the model -

    def default_initial_state(self):
        """Initial (V_v, V_m, H) somewhere around wake. The transient is thrown away anyway (see settle)."""
        return np.array([-10.0, 0.0, 10.0])

    def simulate(self, duration, initial_state=None, t_start=0.0, dt_out=60.0):
        """Integrate the model from t_start to t_start + duration (all in s).

        dt_out is only the spacing of the stored points, the solver picks its own step.
        The solver is scipy's odeint (ODEPACK LSODA, which switches between stiff and
        non-stiff methods). Returns a SimulationResult.
        """
        if initial_state is None:
            initial_state = self.default_initial_state()
        t_eval = np.arange(t_start, t_start + duration + dt_out / 2, dt_out)
        states, info = odeint(
            self.derivatives,
            initial_state,
            t_eval,  # odeint needs the initial time as the first point
            tfirst=True,  # derivatives(t, state) keeps its argument order
            rtol=self.rtol,
            atol=self.atol,
            hmax=self.max_step,
            mxstep=self.mxstep,
            full_output=True,
        )
        if info["message"] != "Integration successful.":
            raise RuntimeError(f"integration failed: {info['message']}")
        return SimulationResult(self, t_eval, states.T)  # odeint returns one row per time

    def settle(self, days=15, initial_state=None):
        """Run for a few days and return the final state.

        The next simulation then starts on the periodic (entrained) solution.
        A whole number of days keeps the circadian phase at t = 0.
        """
        result = self.simulate(days * DAY, initial_state, dt_out=DAY)
        return result.final_state()

    def run(self, duration, settle_days=15, dt_out=60.0):
        """Settle first and then simulate for duration (s). What we want most of the time."""
        return self.simulate(duration, self.settle(settle_days), dt_out=dt_out)


class ExternalDriveModel(SleepWakeModel):
    """Same switch, but the drive D(t) is imposed from outside instead of computed from C and H.

    Used for the hysteresis loops of Figure 3. drive_function takes the time
    in s and returns D in mV.
    """

    def __init__(self, drive_function, params=NOMINAL, **solver_options):
        super().__init__(params, **solver_options)
        self.drive_function = drive_function

    def with_params(self, **changes):
        """Same drive function, some parameters changed."""
        return type(self)(
            self.drive_function,
            self.params.with_changes(**changes),
            rtol=self.rtol,
            atol=self.atol,
            max_step=self.max_step,
            mxstep=self.mxstep,
        )

    def drive(self, t, H):
        """D(t) from drive_function, H is ignored."""
        return self.drive_function(t)


def parameter_sweep(model, name, values, duration, settle_days=15, dt_out=60.0):
    """Run the same model once per value of one parameter and return the list of results.

    Example: parameter_sweep(model, "nu_vh", [0.05, 0.1], DAY). duration is in s.
    """
    return [model.with_params(**{name: value}).run(duration, settle_days, dt_out) for value in values]



class Model2008(SleepWakeModel):
    """2008 version of the sleep-wake model."""

    def __init__(
        self,
        params=PARAMS_2008,
        rtol=1e-8,
        atol=1e-8,
        max_step=600.0,
        mxstep=50000
    ):
        super().__init__(
            params=params,
            rtol=rtol,
            atol=atol,
            max_step=max_step,
            mxstep=mxstep
        )

    def default_initial_state(self):
        """Initial conditions for the 2008 model."""
        return np.array([-12.5, 0.0, 15.0])

    def circadian(self, t):
        """Circadian equation of the 2008 model."""
        p = self.params

        return p.C_0 + np.cos(2.0 * np.pi * (t - p.alpha) / p.period)


class HyperarousalModel(Model2008):
    """2008 model with hyperarousal only in the evening and at night.

    A(t) = A_0 + delta_A * G(t), with A_0 = params.A the healthy daytime input
    and G(t) a smooth daily window that is 1 from start_hour to end_hour
    (clock time = t mod 24 h, wrapping through midnight) and 0 otherwise.
    The window repeats with the circadian period, so it stays phase locked to
    C(t). edge_hours sets how fast it switches on and off (tanh edges, which keep
    the right hand side smooth for odeint).

    Inside the window the extra input is scaled by 1/C(t), the same circadian
    signal used in D, normalised by C_min = C_0 - 1 so it reaches delta_A at the
    circadian trough: A(t) = A_0 + delta_A * G(t) * C_min / C(t).

    The default window 18:00-06:00 covers the evening before the healthy sleep
    onset (~22:45) and the night up to the healthy wake time (~07:20).
    With delta_A = 0 this is exactly the healthy Model2008.
    """

    def __init__(self, delta_A=0.2, start_hour=18.0, end_hour=6.0, edge_hours=0.25,
                 params=PARAMS_2008, **solver_options):
        super().__init__(params, **solver_options)
        if not np.isfinite(delta_A) or delta_A < 0:
            raise ValueError("delta_A must be finite and non-negative (hyperarousal only adds A)")
        if not edge_hours > 0:
            raise ValueError("edge_hours must be positive")
        if not params.C_0 > 1.0:
            raise ValueError("C_0 must exceed 1 so that C(t) stays positive and 1/C is defined")
        self.delta_A = delta_A
        self.start_hour = start_hour
        self.end_hour = end_hour
        self.edge_hours = edge_hours

    def with_params(self, **changes):
        """Change sleep-model parameters, keeping the hyperarousal window and solver settings."""
        return type(self)(
            delta_A=self.delta_A, start_hour=self.start_hour, end_hour=self.end_hour,
            edge_hours=self.edge_hours, params=self.params.with_changes(**changes),
            rtol=self.rtol, atol=self.atol, max_step=self.max_step, mxstep=self.mxstep,
        )

    def with_hyperarousal(self, **changes):
        """Copy with delta_A, start_hour, end_hour or edge_hours changed."""
        settings = dict(delta_A=self.delta_A, start_hour=self.start_hour,
                        end_hour=self.end_hour, edge_hours=self.edge_hours)
        settings.update(changes)
        return type(self)(**settings, params=self.params, rtol=self.rtol, atol=self.atol,
                          max_step=self.max_step, mxstep=self.mxstep)

    def gate(self, t):
        """Evening/night window G(t) in [0, 1], for t in s (works on arrays)."""
        return daily_window(t, self.start_hour, self.end_hour, self.edge_hours, self.params.period)

    def circadian_weight(self, t):
        """C_min / C(t), using the same C(t) that enters the drive D.

        C_min = C_0 - 1 is the daily minimum of C, so the weight is 1 at the
        circadian trough (alpha + 12 h, ~04:00) and smaller when C is higher.
        """
        C_min = self.params.C_0 - 1.0
        return C_min / self.circadian(t)

    def ach_input(self, t):
        """MA input in mV: A_0 + delta_A * G(t) * C_min / C(t).

        The extra input only acts in the evening/night window G and follows 1/C,
        so it peaks (A_0 + delta_A) at the circadian minimum.
        """
        return self.params.A + self.delta_A * self.gate(t) * self.circadian_weight(t)


class OrexinAntagonistModel(Model2008):
    """2008 model with A(t) = A_0 - a_orx E(t), project plan eq (10).

    concentration_function takes time in s and returns c already scaled by EC50.
    hill is the exponent n, to be calibrated in Step 7. a_orx defaults to the
    Table 4 starting value 0.78 mV (60% of the nominal A_0 = 1.3 mV).
    params.A is the untreated input A_0, including orexin;
    a_orx is the part removed at full blockade, leaving A_0 - a_orx.

    Only ach_input changes the ODEs. The three states, homeostatic dynamics and
    2008 circadian signal are inherited. A different concentration function can
    later describe another dosing schedule without changing the sleep model.
    """

    def __init__(self, concentration_function, hill, a_orx=0.78,
                 params=PARAMS_2008, **solver_options):
        super().__init__(params, **solver_options)
        if not callable(concentration_function):
            raise TypeError("concentration_function must be callable")
        if not np.isfinite(a_orx) or not 0 <= a_orx <= params.A:
            raise ValueError("a_orx must be finite and between 0 and the untreated input A")
        hill_blockade(0.0, hill)  # validate the response exponent
        self.concentration_function = concentration_function
        self.a_orx = a_orx
        self.hill = hill

    def with_params(self, **changes):
        """Change sleep-model parameters, keeping the same drug and solver settings."""
        return type(self)(
            self.concentration_function, hill=self.hill, a_orx=self.a_orx,
            params=self.params.with_changes(**changes),
            rtol=self.rtol, atol=self.atol, max_step=self.max_step, mxstep=self.mxstep,
        )

    def blockade(self, t):
        """Fractional orexin blockade E(t), for time in s."""
        return hill_blockade(self.concentration_function(t), self.hill)

    def ach_input(self, t):
        """Total MA input in mV: untreated A_0 minus blocked orexin input."""
        return self.params.A - self.a_orx * self.blockade(t)

    def settle(self, days=15, initial_state=None):
        """Settle without drug, so run() starts from the untreated daily cycle.

        Dose times belong to the subsequent simulation clock (t = 0 onwards).
        To continue an exposed trajectory, use simulate() with its final state
        and the corresponding t_start; run() starts a new single-dose experiment.
        """
        untreated = Model2008(
            self.params, rtol=self.rtol, atol=self.atol,
            max_step=self.max_step, mxstep=self.mxstep,
        )
        return untreated.settle(days, initial_state)


class ExternalDriveModel2008(Model2008):
    """Model2008 with an externally imposed drive D(t)."""

    def __init__(self, drive_function, params=PARAMS_2008, **solver_options):
        super().__init__(params=params, **solver_options)
        self.drive_function = drive_function

    def drive(self, t, H):
        """External drive D(t), in mV."""
        return self.drive_function(t)


def natural_wake_hour(model, days=3, settle_days=15):
    """Mean clock time (h) at which a model wakes up by itself on its settled cycle.

    Uses a circular mean so wake times on either side of midnight average correctly.
    Returns nan if the model never wakes up.
    """
    result = model.run(days * DAY, settle_days)
    phases = 2.0 * np.pi * (result.wake_times() % model.params.period) / model.params.period
    if phases.size == 0:
        return np.nan
    mean_phase = np.angle(np.mean(np.exp(1j * phases))) % (2.0 * np.pi)
    return float(mean_phase / (2.0 * np.pi) * model.params.period / HOUR)


class AlarmModel(SleepWakeModel):
    """Any sleep-wake model plus a daily alarm clock acting on the MA group.

    The alarm is an extra excitatory input to V_m,
        A_alarm(t, V_v, V_m) = strength * W(t) * S(V_v - V_m),
    where W(t) is a smooth daily window that opens at alarm_hour and stays open
    for duration_hours (the alarm keeps ringing / snoozing), and
    S(x) = [1 + tanh(x / gate_mV)] / 2 is ~1 while asleep (V_v > V_m) and ~0
    while awake. So the alarm does nothing to someone already awake, and it
    stops as soon as the switch has flipped to wake. If the wake state is not
    stable yet the model falls asleep again and the alarm fires again while the
    window is open. After the window closes the model may sleep in.

    The wrapped model keeps its own drive, circadian signal and MA input A(t)
    (e.g. HyperarousalModel), so alarm and insomnia mechanism combine freely.
    Use natural_wake_hour(Model2008()) to set the alarm to the healthy wake time.
    """

    def __init__(self, base, alarm_hour, strength=5.0, duration_hours=1.0,
                 edge_hours=0.05, gate_mV=1.0):
        if isinstance(base, AlarmModel):
            raise TypeError("base already has an alarm")
        if not np.isfinite(alarm_hour):
            raise ValueError("alarm_hour must be finite")
        if not (strength >= 0 and duration_hours > 0 and edge_hours > 0 and gate_mV > 0):
            raise ValueError("strength must be >= 0; duration_hours, edge_hours, gate_mV > 0")
        self.base = base
        self.alarm_hour = float(alarm_hour) % (base.params.period / HOUR)
        self.strength = strength
        self.duration_hours = duration_hours
        self.edge_hours = edge_hours
        self.gate_mV = gate_mV
        # solver settings follow the wrapped model
        self.rtol, self.atol = base.rtol, base.atol
        self.max_step, self.mxstep = base.max_step, base.mxstep

    @property
    def params(self):
        return self.base.params

    def _alarm_settings(self):
        return dict(alarm_hour=self.alarm_hour, strength=self.strength,
                    duration_hours=self.duration_hours, edge_hours=self.edge_hours,
                    gate_mV=self.gate_mV)

    def with_params(self, **changes):
        """Same alarm, sleep-model parameters of the wrapped model changed."""
        return AlarmModel(self.base.with_params(**changes), **self._alarm_settings())

    def with_alarm(self, **changes):
        """Copy with alarm settings changed (alarm_hour, strength, duration_hours, ...)."""
        settings = self._alarm_settings()
        settings.update(changes)
        return AlarmModel(self.base, **settings)

    def with_base(self, base):
        """Same alarm on another model (e.g. a different insomnia case)."""
        return AlarmModel(base, **self._alarm_settings())

    # - delegate the model pieces to the wrapped model -

    def circadian(self, t):
        return self.base.circadian(t)

    def drive(self, t, H):
        return self.base.drive(t, H)

    def ach_input(self, t):
        """MA input of the wrapped model, without the alarm (see total_ma_input)."""
        return self.base.ach_input(t)

    def default_initial_state(self):
        return self.base.default_initial_state()

    # - alarm -

    def alarm_window(self, t):
        """Daily alarm window W(t) in [0, 1]."""
        return daily_window(t, self.alarm_hour, self.alarm_hour + self.duration_hours,
                            self.edge_hours, self.params.period)

    def alarm_input(self, t, V_v, V_m):
        """Extra MA input from the alarm (mV): only while the window is open and asleep."""
        asleep = 0.5 * (1.0 + np.tanh((V_v - V_m) / self.gate_mV))
        return self.strength * self.alarm_window(t) * asleep

    def total_ma_input(self, t, V_v, V_m):
        """A(t) of the wrapped model plus the alarm input (mV)."""
        return self.ach_input(t) + self.alarm_input(t, V_v, V_m)

    def dV_v(self, t, V_v, V_m, H):
        return self.base.dV_v(t, V_v, V_m, H)

    def dV_m(self, t, V_v, V_m, H):
        return self.base.dV_m(t, V_v, V_m, H) + self.alarm_input(t, V_v, V_m) / self.params.tau_m

    def dH(self, t, V_v, V_m, H):
        return self.base.dH(t, V_v, V_m, H)
