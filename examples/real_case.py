"""Comparison with the Husavik (Iceland) Kalina geothermal plant.

Published design data and the November 2001 performance test are read from
data/husavik/husavik_plant.csv (sources: data/SOURCES.md).

What is taken from the papers: basic-solution composition, separator pressure
and temperature, condenser outlet temperature, evaporator duty, brine data and
electrical power.

What is assumed because the papers do not state it:
  - pump isentropic efficiency 0.70 and generator efficiency 0.96 (package defaults);
  - recuperator minimum approach 5 K (package default);
  - no pressure drops: the turbine expands to the bubble pressure of the basic
    solution at the condenser outlet temperature;
  - turbine isentropic efficiency: not published. Part 1 reports results for the
    package default (0.85) and the value implied by the design gross power;
  - for the 2001 test: separator temperature = brine inlet temperature minus the
    design approach of 2.8 K, brine outlet 80 C, brine heat capacity equal to
    the value implied by the design duty, same condenser outlet temperature.

Run:  python examples/real_case.py
"""
import csv
import pathlib
import sys
from dataclasses import replace

from scipy.optimize import brentq

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))  # run from a checkout

from kalinasim import CycleInputs, solve_cycle  # noqa: E402

DATA = ROOT / "data" / "husavik" / "husavik_plant.csv"


def load_plant() -> dict[str, float]:
    with open(DATA, newline="", encoding="utf-8") as f:
        return {row["key"]: float(row["value"]) for row in csv.DictReader(f)}


def design_inputs(p: dict[str, float], eta_turbine: float = 0.85) -> CycleInputs:
    return CycleInputs(
        w_basic=p["basic_solution_nh3"] / 100.0,
        P_high=p["turbine_inlet_P"],
        T_sep=p["separator_T"] + 273.15,
        T_cond=p["condenser_outlet_T"] + 273.15,
        eta_turbine=eta_turbine, eta_pump=0.70, eta_generator=0.96, dT_recup=5.0)


def gross_power(inp: CycleInputs, duty_kw: float) -> tuple[float, float]:
    """Gross electrical power [kW] and working-fluid flow [kg/s] for a given evaporator duty."""
    r = solve_cycle(inp)
    m = duty_kw / r.q_in
    return m * r.w_turbine * inp.eta_generator, m


def implied_turbine_efficiency(p: dict[str, float]) -> float:
    duty = p["evaporator_duty"] * 1000.0
    return brentq(lambda e: gross_power(design_inputs(p, e), duty)[0] - p["gross_power"], 0.4, 0.98)


def design_comparison(p: dict[str, float], eta_turbine: float) -> list[tuple[str, float, float, str]]:
    """Rows of (quantity, published, computed, unit) at the design point."""
    inp = design_inputs(p, eta_turbine)
    r = solve_cycle(inp)
    s = r.states
    duty = p["evaporator_duty"] * 1000.0
    m = duty / r.q_in
    return [
        ("Condenser outlet pressure", p["condenser_outlet_P"], r.P_low, "bar-a"),
        ("Separator vapour quality", p["separator_vapour_quality"], 100 * r.vapour_fraction, "%"),
        ("Separator vapour NH3", p["separator_vapour_nh3"], 100 * s[6].w, "mass %"),
        ("Separator liquid NH3", p["separator_liquid_nh3"], 100 * s[7].w, "mass %"),
        ("Wetness after mixing", p["mixed_stream_wetness"], 100 * (1 - s[11].q), "%"),
        ("Evaporator inlet temperature", p["evaporator_inlet_T"], s[4].T - 273.15, "degC"),
        ("Lean liquid after HT recuperator", p["lean_liquid_T_after_HT_recuperator"], s[9].T - 273.15, "degC"),
        ("Turbine exhaust temperature", p["turbine_exhaust_T"], s[8].T - 273.15, "degC"),
        ("Mixed stream after LT recuperator", p["mixed_stream_T_after_LT_recuperator"], s[12].T - 273.15, "degC"),
        ("Condenser duty", p["condenser_duty"], m * r.q_cond / 1000.0, "MW"),
        ("Gross electrical power", p["gross_power"], m * r.w_turbine * inp.eta_generator, "kW"),
    ]


def test_prediction(p: dict[str, float], eta_turbine: float) -> list[tuple[str, float, float, float]]:
    """Rows of (test date, brine inlet C, measured gross kW, predicted gross kW)."""
    cp = p["evaporator_duty"] * 1000.0 / (p["brine_flow"] * (p["brine_T_in"] - p["brine_T_out"]))
    rows = []
    for tag, label in (("test_2001_11_28", "28 Nov 2001"), ("test_2001_11_29", "29 Nov 2001")):
        tb = p[f"{tag}_brine_T_in"]
        inp = replace(design_inputs(p, eta_turbine), T_sep=tb - p["evaporator_approach"] + 273.15)
        duty = p["brine_flow"] * cp * (tb - p["brine_T_out"])
        rows.append((label, tb, p[f"{tag}_gross_power"], gross_power(inp, duty)[0]))
    return rows


def main() -> None:
    p = load_plant()
    eta_imp = implied_turbine_efficiency(p)
    print("Husavik Kalina plant: published data vs kalinasim")
    print(f"Inputs from the papers: {p['basic_solution_nh3']} % NH3, separator {p['turbine_inlet_P']} bar-a / "
          f"{p['separator_T']} C, condenser outlet {p['condenser_outlet_T']} C, evaporator duty "
          f"{p['evaporator_duty']} MW")
    print(f"Turbine isentropic efficiency implied by the design gross power: {eta_imp:.3f} "
          "(not published; generator 0.96 assumed)\n")
    for eta, label in ((0.85, "package default turbine efficiency 0.85"),
                       (eta_imp, f"implied turbine efficiency {eta_imp:.3f}")):
        print(f"Part 1. Design point, {label}")
        print(f"  {'quantity':36s} {'published':>10s} {'computed':>10s}  {'diff':>8s}")
        for name, pub, calc, unit in design_comparison(p, eta):
            diff = f"{calc - pub:+.1f}" if unit in ("degC", "%", "mass %") else f"{100 * (calc / pub - 1):+.1f}%"
            print(f"  {name:36s} {pub:10.1f} {calc:10.1f}  {diff:>8s}  [{unit}]")
        print()
    print(f"Part 2. Performance test, gross power predicted with the implied turbine efficiency {eta_imp:.3f}")
    print(f"  {'test':12s} {'brine in C':>10s} {'measured kW':>12s} {'predicted kW':>13s} {'diff':>7s}")
    for label, tb, meas, pred in test_prediction(p, eta_imp):
        print(f"  {label:12s} {tb:10.0f} {meas:12.0f} {pred:13.0f} {100 * (pred / meas - 1):+6.1f}%")
    print("\nThe plant papers attribute part of the shortfall of the tested output against design to")
    print("turbine wear after 15 months and to brine below the design temperature; the model has")
    print("neither wear nor pressure drops, so it is expected to over-predict the test.")


if __name__ == "__main__":
    main()
