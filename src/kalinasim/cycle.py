"""Steady-state model of a single-separator Kalina cycle (KCS-34 type layout).

State numbering (per 1 kg/s of basic solution leaving the condenser)::

     1  saturated liquid basic solution leaving the condenser      (P_low)
     2  after the feed pump                                        (P_high)
     3  after the low-temperature (LT) recuperator, cold side      (P_high)
     4  after the high-temperature (HT) recuperator, cold side     (P_high)
     5  two-phase mixture leaving the evaporator                   (P_high, T_sep)
     6  saturated ammonia-rich vapour from the separator           (P_high)
     7  saturated lean liquid from the separator                   (P_high)
     8  turbine exhaust                                            (P_low)
     9  lean liquid after the HT recuperator, hot side             (P_high)
    10  lean liquid after the throttle valve                       (P_low)
    11  turbine exhaust mixed with throttled lean liquid           (P_low)
    12  mixed stream after the LT recuperator, hot side            (P_low)

The condenser takes stream 12 back to state 1.  P_low is the bubble pressure of
the basic solution at the condenser outlet temperature.

Balances (kJ per kg of basic solution; m_v = vapour mass fraction at state 5)::

    w_pump    = h2 - h1 = v1 (P_high - P_low) / eta_pump
    w_turbine = m_v (h6 - h8),   h8 = h6 - eta_turbine (h6 - h8s)
    q_in      = h5 - h4
    q_cond    = h12 - h1
    w_net     = eta_generator * w_turbine - w_pump
    eta_th    = w_net / q_in
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

from . import props
from .props import State


class CycleError(ValueError):
    """Raised when the requested operating point is not physically feasible."""


@dataclass(frozen=True)
class CycleInputs:
    """Operating point of the cycle.

    w_basic        NH3 mass fraction of the basic solution [-]
    P_high         evaporator / separator pressure [bar]
    T_sep          separator (turbine inlet) temperature [K]
    T_cond         temperature of the saturated liquid leaving the condenser [K]
    eta_turbine    turbine isentropic efficiency [-]
    eta_pump       pump isentropic efficiency [-]
    eta_generator  combined mechanical and generator efficiency [-]
    dT_recup       minimum temperature approach in both recuperators [K]
    use_ht_recuperator / use_lt_recuperator  switch the recuperators on or off
    """

    w_basic: float = 0.82
    P_high: float = 30.0
    T_sep: float = 393.15
    T_cond: float = 298.15
    eta_turbine: float = 0.85
    eta_pump: float = 0.70
    eta_generator: float = 0.96
    dT_recup: float = 5.0
    use_ht_recuperator: bool = True
    use_lt_recuperator: bool = True


@dataclass
class CycleResult:
    inputs: CycleInputs
    states: dict[int, State]
    flows: dict[int, float]  # kg per kg of basic solution
    P_low: float
    vapour_fraction: float
    w_turbine: float
    w_pump: float
    w_net: float
    q_in: float
    q_cond: float
    q_ht_recup: float
    q_lt_recup: float
    eta_thermal: float
    eta_carnot: float
    entropy_generation: dict[str, float] = field(default_factory=dict)
    min_approach: dict[str, float] = field(default_factory=dict)

    @property
    def energy_balance_residual(self) -> float:
        """q_in + w_pump - w_turbine - q_cond  [kJ/kg]; zero for a closed balance."""
        return self.q_in + self.w_pump - self.w_turbine - self.q_cond

    def state_table(self) -> str:
        lines = [" pt   m[kg/kg]   P[bar]    T[K]    T[C]   w_NH3     q      h[kJ/kg]  s[kJ/kgK]"]
        for i in sorted(self.states):
            s = self.states[i]
            lines.append(
                f"{i:3d}   {self.flows[i]:8.4f} {s.P:8.3f} {s.T:8.2f} {s.T - 273.15:7.2f}  "
                f"{s.w:6.4f} {s.q:6.3f}  {s.h:10.2f}  {s.s:8.4f}"
            )
        return "\n".join(lines)

    def summary(self) -> str:
        r = self
        return "\n".join([
            f"Condenser pressure          {r.P_low:10.3f} bar",
            f"Vapour fraction at separator{r.vapour_fraction:10.4f} kg/kg",
            f"Turbine work                {r.w_turbine:10.2f} kJ/kg basic solution",
            f"Pump work                   {r.w_pump:10.2f} kJ/kg",
            f"Net electrical work         {r.w_net:10.2f} kJ/kg",
            f"Heat input                  {r.q_in:10.2f} kJ/kg",
            f"Heat rejected               {r.q_cond:10.2f} kJ/kg",
            f"HT / LT recuperator duty    {r.q_ht_recup:10.2f} / {r.q_lt_recup:.2f} kJ/kg",
            f"Thermal efficiency          {100 * r.eta_thermal:10.2f} %",
            f"Carnot limit (T_sep/T_cond) {100 * r.eta_carnot:10.2f} %",
            f"Energy balance residual     {r.energy_balance_residual:10.2e} kJ/kg",
        ])


# --------------------------------------------------------------------------
def _profile_min_dT(hot_out: State, m_hot: float, cold_in: State, m_cold: float,
                    Q: float, n: int) -> float:
    """Smallest hot-minus-cold temperature difference along a counter-flow exchanger."""
    dmin = math.inf
    for k in range(n + 1):
        f = k / n
        th = props.state_Ph(hot_out.P, hot_out.h + f * Q / m_hot, hot_out.w).T
        tc = props.state_Ph(cold_in.P, cold_in.h + f * Q / m_cold, cold_in.w).T
        dmin = min(dmin, th - tc)
    return dmin


def recuperator(hot_in: State, m_hot: float, cold_in: State, m_cold: float,
                dT_min: float, n_profile: int = 6) -> tuple[float, State, State, float]:
    """Counter-flow heat exchanger sized by a minimum temperature approach.

    Returns (Q [kJ per kg basic solution], hot outlet state, cold outlet state,
    minimum approach [K]).  The duty is the largest value for which the
    temperature difference is at least dT_min at both ends and at n_profile + 1
    points along the exchanger (internal pinch check; both streams can change
    phase with a temperature glide).
    """
    if m_hot <= 0.0 or m_cold <= 0.0 or hot_in.T - cold_in.T <= dT_min:
        return 0.0, hot_in, cold_in, hot_in.T - cold_in.T
    q_hot = m_hot * (hot_in.h - props.state_PT(hot_in.P, cold_in.T + dT_min, hot_in.w).h)
    q_cold = m_cold * (props.state_PT(cold_in.P, hot_in.T - dT_min, cold_in.w).h - cold_in.h)
    Q = max(0.0, min(q_hot, q_cold))
    if Q == 0.0:
        return 0.0, hot_in, cold_in, hot_in.T - cold_in.T

    def outlets(Qv):
        return (props.state_Ph(hot_in.P, hot_in.h - Qv / m_hot, hot_in.w),
                props.state_Ph(cold_in.P, cold_in.h + Qv / m_cold, cold_in.w))

    hot_out, cold_out = outlets(Q)
    dmin = _profile_min_dT(hot_out, m_hot, cold_in, m_cold, Q, n_profile)
    if dmin < dT_min - 1e-3:  # internal pinch: reduce the duty by bisection
        lo, hi = 0.0, Q
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            ho, _co = outlets(mid)
            if _profile_min_dT(ho, m_hot, cold_in, m_cold, mid, n_profile) >= dT_min:
                lo = mid
            else:
                hi = mid
        Q = lo
        hot_out, cold_out = outlets(Q)
        dmin = _profile_min_dT(hot_out, m_hot, cold_in, m_cold, Q, n_profile)
    return Q, hot_out, cold_out, dmin


def solve_cycle(inp: CycleInputs) -> CycleResult:
    """Solve the cycle for one operating point. Raises CycleError if infeasible."""
    w = inp.w_basic
    if not 0.0 < w < 1.0:
        raise CycleError("w_basic must be between 0 and 1")
    if inp.T_sep <= inp.T_cond:
        raise CycleError("T_sep must exceed T_cond")

    P_low = props.bubble_pressure(inp.T_cond, w)
    if inp.P_high <= P_low:
        raise CycleError(f"P_high ({inp.P_high:.2f} bar) must exceed the condenser "
                         f"pressure ({P_low:.2f} bar)")

    s1 = props.state_PQ(P_low, 0.0, w)
    w_pump = s1.v * (inp.P_high - P_low) * 100.0 / inp.eta_pump  # bar -> kPa
    s2 = props.state_Ph(inp.P_high, s1.h + w_pump, w)

    s5 = props.state_PT(inp.P_high, inp.T_sep, w)
    if s5.phase == "liquid":
        raise CycleError("no vapour is generated: T_sep is below the bubble point "
                         f"({props.bubble_temperature(inp.P_high, w):.1f} K) at P_high")
    m_v = s5.q
    m_l = 1.0 - m_v
    if s5.phase == "vapour":
        s6, s7 = s5, s5
    else:
        s6 = props.state_PQ(inp.P_high, 1.0, s5.w_vap)
        s7 = props.state_PQ(inp.P_high, 0.0, s5.w_liq)

    s8s = props.state_Ps(P_low, s6.s, s6.w)
    h8 = s6.h - inp.eta_turbine * (s6.h - s8s.h)
    s8 = props.state_Ph(P_low, h8, s6.w)

    # Recuperators are coupled through the lean-liquid return: fixed-point iteration on h9.
    h9 = s7.h
    q_ht = q_lt = 0.0
    dt_ht = dt_lt = float("nan")
    s3 = s4 = s2
    s9 = s7
    for _ in range(50):
        if m_l > 1e-12:
            s10 = props.state_Ph(P_low, h9, s7.w)
            h11 = m_v * s8.h + m_l * s10.h
        else:
            s10 = s8
            h11 = s8.h
        s11 = props.state_Ph(P_low, h11, w)
        if inp.use_lt_recuperator:
            q_lt, s12, s3, dt_lt = recuperator(s11, 1.0, s2, 1.0, inp.dT_recup)
        else:
            q_lt, s12, s3 = 0.0, s11, s2
        if inp.use_ht_recuperator and m_l > 1e-12:
            q_ht, s9, s4, dt_ht = recuperator(s7, m_l, s3, 1.0, inp.dT_recup)
        else:
            q_ht, s9, s4 = 0.0, s7, s3
        if abs(s9.h - h9) < 1e-7:
            break
        h9 = s9.h
    else:  # pragma: no cover - not observed
        raise CycleError("recuperator iteration did not converge")

    q_in = s5.h - s4.h
    if q_in <= 0.0:
        raise CycleError("non-positive evaporator duty")
    w_turbine = m_v * (s6.h - s8.h)
    q_cond = s12.h - s1.h
    w_net = inp.eta_generator * w_turbine - w_pump

    states = {1: s1, 2: s2, 3: s3, 4: s4, 5: s5, 6: s6, 7: s7, 8: s8,
              9: s9, 10: s10, 11: s11, 12: s12}
    flows = {1: 1.0, 2: 1.0, 3: 1.0, 4: 1.0, 5: 1.0, 6: m_v, 7: m_l, 8: m_v,
             9: m_l, 10: m_l, 11: 1.0, 12: 1.0}
    sgen = {
        "pump": s2.s - s1.s,
        "turbine": m_v * (s8.s - s6.s),
        "throttle": m_l * (s10.s - s9.s),
        "mixer": s11.s - m_v * s8.s - m_l * s10.s,
        "lt_recuperator": (s3.s - s2.s) + (s12.s - s11.s),
        "ht_recuperator": (s4.s - s3.s) + m_l * (s9.s - s7.s),
        "separator": m_v * s6.s + m_l * s7.s - s5.s,
    }
    return CycleResult(
        inputs=inp, states=states, flows=flows, P_low=P_low, vapour_fraction=m_v,
        w_turbine=w_turbine, w_pump=w_pump, w_net=w_net, q_in=q_in, q_cond=q_cond,
        q_ht_recup=q_ht, q_lt_recup=q_lt, eta_thermal=w_net / q_in,
        eta_carnot=1.0 - inp.T_cond / inp.T_sep, entropy_generation=sgen,
        min_approach={"ht_recuperator": dt_ht, "lt_recuperator": dt_lt},
    )


# --------------------------------------------------------------------------
# coupling to a sensible heat source
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class HeatSource:
    """Sensible waste-heat stream: inlet temperature [K], mass flow [kg/s],
    constant specific heat [kJ/(kg K)], optional minimum outlet temperature [K]
    (for example an acid dew point limit)."""

    T_in: float
    m_dot: float
    cp: float
    T_out_min: float | None = None


@dataclass
class SourceCoupling:
    m_working_fluid: float  # kg/s of basic solution
    heat_recovered: float  # kW
    net_power: float  # kW electric
    T_source_out: float  # K
    pinch_dT: float  # K
    pinch_T_fluid: float  # K, working-fluid temperature at the pinch
    exergy_in: float  # kW, source exergy relative to T0
    eta_second_law: float
    eta_utilisation: float  # net power / heat available down to T0
    profile: list[tuple[float, float, float]]  # (fraction of duty, T_fluid, T_source)


def couple_to_source(result: CycleResult, source: HeatSource, dT_pinch: float = 8.0,
                     T0: float = 298.15, n: int = 24) -> SourceCoupling:
    """Size the working-fluid flow against a sensible heat source.

    The evaporator (state 4 -> 5) is counter-flow.  With f the fraction of the
    duty counted from the working-fluid inlet, the source temperature is

        T_src(f) = T_in - m_wf q_in (1 - f) / (m_src cp)

    and the largest working-fluid flow that keeps T_src(f) - T_wf(f) >= dT_pinch
    at every point of the discretised profile is

        m_wf = min_f  m_src cp (T_in - dT_pinch - T_wf(f)) / (q_in (1 - f)).

    Second-law efficiency is net power over the source exergy flow
    m_src cp [(T_in - T0) - T0 ln(T_in / T0)].
    """
    s4, s5 = result.states[4], result.states[5]
    if source.T_in - s5.T < dT_pinch:
        raise CycleError("source inlet temperature is too low for the chosen T_sep and pinch")
    C = source.m_dot * source.cp
    q_in = result.q_in
    pts = []
    m_wf = math.inf
    for k in range(n + 1):
        f = k / n
        t = props.state_Ph(s4.P, s4.h + f * q_in, s4.w).T
        pts.append((f, t))
        if f < 1.0:
            m_wf = min(m_wf, C * (source.T_in - dT_pinch - t) / (q_in * (1.0 - f)))
    if source.T_out_min is not None:
        m_wf = min(m_wf, C * (source.T_in - source.T_out_min) / q_in)
    if m_wf <= 0.0:
        raise CycleError("no feasible working-fluid flow for this source")
    profile = [(f, t, source.T_in - m_wf * q_in * (1.0 - f) / C) for f, t in pts]
    f_p, t_p, ts_p = min(profile, key=lambda r: r[2] - r[1])
    Q = m_wf * q_in
    W = m_wf * result.w_net
    ex = C * ((source.T_in - T0) - T0 * math.log(source.T_in / T0))
    return SourceCoupling(
        m_working_fluid=m_wf, heat_recovered=Q, net_power=W,
        T_source_out=source.T_in - Q / C, pinch_dT=ts_p - t_p, pinch_T_fluid=t_p,
        exergy_in=ex, eta_second_law=W / ex,
        eta_utilisation=W / (C * (source.T_in - T0)), profile=profile,
    )


def sweep(base: CycleInputs, source: HeatSource, P_high_values, w_values,
          dT_pinch: float = 8.0, T0: float = 298.15) -> list[dict]:
    """Evaluate the cycle on a grid of separator pressure and basic-solution
    composition for a fixed heat source. Infeasible points are returned with
    feasible=False and the reason."""
    rows = []
    for w in w_values:
        for P in P_high_values:
            row = {"w_basic": float(w), "P_high": float(P)}
            try:
                res = solve_cycle(replace(base, w_basic=float(w), P_high=float(P)))
                sc = couple_to_source(res, source, dT_pinch, T0)
                row.update(feasible=True, eta_thermal=res.eta_thermal, w_net=res.w_net,
                           vapour_fraction=res.vapour_fraction, P_low=res.P_low,
                           turbine_exit_quality=res.states[8].q,
                           net_power=sc.net_power, T_source_out=sc.T_source_out,
                           eta_second_law=sc.eta_second_law, m_working_fluid=sc.m_working_fluid)
            except (CycleError, ValueError) as exc:
                row.update(feasible=False, reason=str(exc))
            rows.append(row)
    return rows


def best_point(rows: list[dict], key: str = "net_power") -> dict:
    """Feasible row of a sweep with the largest value of `key`."""
    feas = [r for r in rows if r.get("feasible")]
    if not feas:
        raise CycleError("no feasible operating point in the sweep")
    return max(feas, key=lambda r: r[key])
