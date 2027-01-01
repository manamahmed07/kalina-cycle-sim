"""Worked example: Kalina cycle on a 130 C pressurised hot-water waste-heat stream.

The stream data are hypothetical and chosen only to illustrate the workflow:
solve one operating point, then sweep separator pressure and basic-solution
composition to find the combination giving the most net power from the source.

Run:  python examples/waste_heat_case.py
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))  # run from a checkout

from kalinasim import (CycleInputs, HeatSource, best_point, couple_to_source,
                       solve_cycle, sweep)

source = HeatSource(T_in=130.0 + 273.15, m_dot=20.0, cp=4.19)  # hypothetical stream
base = CycleInputs(w_basic=0.82, P_high=30.0, T_sep=120.0 + 273.15, T_cond=25.0 + 273.15)

res = solve_cycle(base)
print("Base operating point")
print(res.state_table())
print()
print(res.summary())
sc = couple_to_source(res, source, dT_pinch=8.0)
print(f"Net power from source       {sc.net_power:10.1f} kW  "
      f"(second-law efficiency {100 * sc.eta_second_law:.1f} %)")

print("\nEntropy generation by component [kJ/(kg K) per kg basic solution]")
for name, sg in sorted(res.entropy_generation.items(), key=lambda kv: -kv[1]):
    print(f"  {name:16s} {sg:8.5f}")

print("\nSweep: net power [kW] from the source vs separator pressure and NH3 fraction")
pressures = [20.0, 25.0, 30.0, 35.0, 40.0]
fractions = [0.70, 0.76, 0.82, 0.88, 0.94]
rows = sweep(base, source, pressures, fractions)
print("w_NH3 \\ P[bar] " + "".join(f"{p:9.0f}" for p in pressures))
for w in fractions:
    cells = []
    for p in pressures:
        r = next(r for r in rows if r["w_basic"] == w and r["P_high"] == p)
        cells.append(f"{r['net_power']:9.1f}" if r["feasible"] else "      n/a")
    print(f"{w:14.2f} " + "".join(cells))
b = best_point(rows)
print(f"\nBest grid point: w = {b['w_basic']:.2f}, P_high = {b['P_high']:.0f} bar -> "
      f"{b['net_power']:.1f} kW, thermal efficiency {100 * b['eta_thermal']:.2f} %, "
      f"source outlet {b['T_source_out'] - 273.15:.1f} C, "
      f"turbine exit quality {b['turbine_exit_quality']:.3f}")
