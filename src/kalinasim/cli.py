"""Command-line interface: `kalina-sim`."""
from __future__ import annotations

import argparse
import sys

from .cycle import CycleError, CycleInputs, HeatSource, couple_to_source, solve_cycle


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="kalina-sim",
        description="Solve a single-separator ammonia-water Kalina cycle (KCS-34 type).")
    p.add_argument("--w", type=float, default=0.82, help="NH3 mass fraction of basic solution")
    p.add_argument("--p-high", type=float, default=30.0, help="separator pressure [bar]")
    p.add_argument("--t-sep", type=float, default=120.0, help="separator temperature [C]")
    p.add_argument("--t-cond", type=float, default=25.0, help="condenser outlet temperature [C]")
    p.add_argument("--eta-turbine", type=float, default=0.85)
    p.add_argument("--eta-pump", type=float, default=0.70)
    p.add_argument("--eta-generator", type=float, default=0.96)
    p.add_argument("--dt-recup", type=float, default=5.0, help="recuperator approach [K]")
    p.add_argument("--no-ht-recup", action="store_true")
    p.add_argument("--no-lt-recup", action="store_true")
    g = p.add_argument_group("heat source (optional)")
    g.add_argument("--source-temp", type=float, help="source inlet temperature [C]")
    g.add_argument("--source-flow", type=float, help="source mass flow [kg/s]")
    g.add_argument("--source-cp", type=float, default=4.19, help="source cp [kJ/kg K]")
    g.add_argument("--pinch", type=float, default=8.0, help="evaporator pinch [K]")
    g.add_argument("--t0", type=float, default=25.0, help="dead-state temperature [C]")
    return p


def main(argv: list[str] | None = None) -> int:
    a = build_parser().parse_args(argv)
    inp = CycleInputs(
        w_basic=a.w, P_high=a.p_high, T_sep=a.t_sep + 273.15, T_cond=a.t_cond + 273.15,
        eta_turbine=a.eta_turbine, eta_pump=a.eta_pump, eta_generator=a.eta_generator,
        dT_recup=a.dt_recup, use_ht_recuperator=not a.no_ht_recup,
        use_lt_recuperator=not a.no_lt_recup)
    try:
        res = solve_cycle(inp)
        print(res.state_table())
        print()
        print(res.summary())
        if a.source_temp is not None and a.source_flow is not None:
            sc = couple_to_source(
                res, HeatSource(a.source_temp + 273.15, a.source_flow, a.source_cp),
                dT_pinch=a.pinch, T0=a.t0 + 273.15)
            print()
            print(f"Working-fluid flow          {sc.m_working_fluid:10.3f} kg/s")
            print(f"Heat recovered              {sc.heat_recovered:10.1f} kW")
            print(f"Net electrical power        {sc.net_power:10.1f} kW")
            print(f"Source outlet temperature   {sc.T_source_out - 273.15:10.2f} C")
            print(f"Pinch                       {sc.pinch_dT:10.2f} K at fluid "
                  f"{sc.pinch_T_fluid - 273.15:.1f} C")
            print(f"Second-law efficiency       {100 * sc.eta_second_law:10.2f} %")
    except CycleError as exc:
        print(f"infeasible operating point: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
