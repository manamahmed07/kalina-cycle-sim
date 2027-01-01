# kalina-cycle-sim

A steady-state simulator for the ammonia-water Kalina cycle, aimed at engineers
screening low-grade heat sources (roughly 90-200 C: industrial waste heat,
low-temperature geothermal brine, solar-thermal loops) for power generation.

It contains two parts that can be used separately:

- `kalinasim.props` - thermodynamic properties and vapour-liquid equilibrium of
  ammonia-water mixtures (bubble and dew points, PT / Ph / Ps / PQ flashes).
  Pure Python, depends only on SciPy. No REFPROP or EES licence is needed.
- `kalinasim.cycle` - a single-separator Kalina cycle with high- and
  low-temperature recuperators (the KCS-34 type layout used for low-temperature
  sources), sizing against a sensible heat source with an evaporator pinch
  check, and parameter sweeps over separator pressure and solution composition.

## Install

```
git clone https://github.com/manamahmed07/kalina-cycle-sim.git
cd kalina-cycle-sim
pip install -e .[dev]
pytest
```

Python 3.10 or newer. The only runtime dependency is SciPy.

## Quick start

```python
from kalinasim import CycleInputs, HeatSource, solve_cycle, couple_to_source

res = solve_cycle(CycleInputs(w_basic=0.82, P_high=30.0,
                              T_sep=393.15, T_cond=298.15))
print(res.state_table())
print(res.summary())

src = HeatSource(T_in=403.15, m_dot=20.0, cp=4.19)   # 130 C water, 20 kg/s
sc = couple_to_source(res, src, dT_pinch=8.0)
print(sc.net_power, sc.T_source_out, sc.eta_second_law)
```

Output of `python examples/waste_heat_case.py` (hypothetical source: 20 kg/s of
water at 130 C; separator at 120 C and 30 bar; 82 % NH3; condenser outlet 25 C;
turbine 85 %, pump 70 %, generator 96 %; 5 K recuperator approach; 8 K pinch):

```
 pt   m[kg/kg]   P[bar]    T[K]    T[C]   w_NH3     q      h[kJ/kg]  s[kJ/kgK]
  1     1.0000    8.277   298.15   25.00  0.8200  0.000      -10.79    0.3375
  2     1.0000   30.000   298.82   25.67  0.8200  0.000       -6.29    0.3420
  3     1.0000   30.000   330.48   57.33  0.8200  0.000      145.34    0.8241
  4     1.0000   30.000   346.55   73.40  0.8200  0.000      225.97    1.0623
  5     1.0000   30.000   393.15  120.00  0.8200  0.706     1156.91    3.6280
  6     0.7057   30.000   393.15  120.00  0.9628  1.000     1507.60    4.5158
  7     0.2943   30.000   393.15  120.00  0.4775  0.000      315.87    1.4986
  8     0.7057    8.277   335.97   62.82  0.9628  0.949     1338.03    4.6056
  9     0.2943   30.000   335.48   62.33  0.4775  0.000       41.89    0.7461
 10     0.2943    8.277   335.11   61.96  0.4775  0.002       41.89    0.7541
 11     1.0000    8.277   335.48   62.33  0.8200  0.671      956.61    3.4722
 12     1.0000    8.277   321.75   48.60  0.8200  0.595      804.98    3.0103

Condenser pressure               8.277 bar
Vapour fraction at separator    0.7057 kg/kg
Turbine work                    119.67 kJ/kg basic solution
Pump work                         4.50 kJ/kg
Net electrical work             110.38 kJ/kg
Heat input                      930.94 kJ/kg
Heat rejected                   815.78 kJ/kg
HT / LT recuperator duty         80.62 / 151.63 kJ/kg
Thermal efficiency               11.86 %
Carnot limit (T_sep/T_cond)      24.16 %
Energy balance residual      -1.54e-08 kJ/kg
Net power from source            480.8 kW  (second-law efficiency 38.1 %)

Sweep: net power [kW] from the source vs separator pressure and NH3 fraction
w_NH3 \ P[bar]        20       25       30       35       40
          0.70     456.4    430.8    393.8    339.0    276.8
          0.76     498.9    464.0    443.3    403.1    350.6
          0.82     531.3    496.2    480.8    451.9    414.3
          0.88     533.0    524.0    510.5    490.0    474.6
          0.94     517.9    540.3    535.2    521.5    516.0
```

The sweep shows the trade-off the cycle is known for: the operating point with
the highest thermal efficiency is not the one that extracts the most power from
a finite source, because a lower separator pressure cools the source further.

Command line:

```
kalina-sim --w 0.82 --p-high 30 --t-sep 120 --t-cond 25 --source-temp 130 --source-flow 20
```

## Method

### Mixture properties

Gibbs-energy formulation: the pure-component functions of Ziegler and Trepp
(1984) and the liquid excess Gibbs energy of Ibrahim and Klein (1993), using the
coefficient set collected by Xu and Goswami (1999). With reduced variables
`Tr = T/100 K`, `Pr = P/10 bar`, `Gr = G/(R * 100 K)`:

```
liquid mixture   Gr = x Gr_L,NH3 + (1-x) Gr_L,H2O + Tr [x ln x + (1-x) ln(1-x)] + Gr_E
excess           Gr_E = x (1-x) [F1 + F2 (2x-1) + F3 (2x-1)^2],  F_i = F_i(Tr, Pr), 16 coefficients
vapour mixture   Gr = y Gr_g,NH3 + (1-y) Gr_g,H2O + Tr [y ln y + (1-y) ln(1-y)]   (ideal solution)

h = -R TB Tr^2 d(Gr/Tr)/dTr     s = -R dGr/dTr     v = (R TB / PB) dGr/dPr
```

The full pure-component expressions are in the module docstring of
`props.py`. Temperature derivatives are taken with the complex-step method, so
enthalpy and entropy are exact derivatives of the Gibbs function and the model
is thermodynamically consistent by construction.

Phase equilibrium is the equality of chemical potentials of each component,
written as equilibrium ratios

```
K_i = y_i / x_i = exp[(mu_i,L - Gr_g,i) / Tr],   mu_i,L = Gr_L,i + partial molar excess
bubble point:  sum_i x_i K_i(T, P, x) = 1
```

Dew points and PT / Ph / Ps flashes are solved as one-dimensional bracketed
root problems in the liquid composition, which is robust because ammonia-water
has no azeotrope.

### Cycle

State numbering and balances are documented in `cycle.py`. Main assumptions:
saturated liquid at the condenser outlet, isentropic efficiencies for pump and
turbine, adiabatic separator, isenthalpic throttle, adiabatic mixing, no
pressure drops. Each recuperator transfers the largest duty that keeps the
specified minimum approach at both ends and at interior points (internal pinch
check, needed because both streams can change phase with a temperature glide).

Source coupling: with `f` the fraction of evaporator duty from the working-fluid
inlet, the working-fluid flow is the largest that keeps
`T_source(f) - T_fluid(f) >= dT_pinch` along a discretised counter-flow profile.
Second-law efficiency is net power divided by the source exergy
`m cp [(T_in - T0) - T0 ln(T_in/T0)]`.

## Validation

All of the following are automated in `tests/` (85 tests).

Pure-component limits of the mixture model against reference equations of
state (values computed with CoolProp 8.2 and hard-coded in the tests):

| Fluid | Pressure range | Saturation temperature | Latent heat |
|---|---|---|---|
| Ammonia | 1.013 - 40 bar | within 0.07 K | within 0.15 % |
| Water | 0.5 - 20 bar | within 0.10 K | within 0.25 % |

Mixture vapour-liquid equilibrium against the program-verification points of
the IAPWS guideline for the Tillner-Roth and Friend (1998) formulation, the
current reference for this mixture:

| Point (mole fractions) | Quantity | IAPWS | This code | Deviation |
|---|---|---|---|---|
| Bubble, x = 0.2, 300 K | pressure | 0.4071 bar | 0.3720 bar | -8.6 % |
| | vapour NH3 fraction | 0.9360 | 0.9284 | -0.008 |
| Bubble, x = 0.4, 400 K | pressure | 25.545 bar | 23.902 bar | -6.4 % |
| | vapour NH3 fraction | 0.9363 | 0.9347 | -0.002 |
| Dew, y = 0.2, 300 K | pressure | 0.04371 bar | 0.04370 bar | -0.0 % |
| | liquid NH3 fraction | 0.01067 | 0.00833 | -0.002 |
| Dew, y = 0.4, 400 K | pressure | 3.947 bar | 3.902 bar | -1.1 % |
| | liquid NH3 fraction | 0.05154 | 0.06065 | +0.009 |

The bubble-pressure deviation of 6-9 % corresponds to 2-4 K in bubble
temperature at fixed pressure. This is a property of the 1993 correlation, not
of the implementation; it is the accuracy to expect from this package.

Internal consistency checks: Clausius-Clapeyron relation for the pure fluids;
`dh = T ds` at constant pressure in the liquid, two-phase and vapour regions;
continuity of h and s across the bubble and dew lines; equal chemical
potentials and species balance in every flash; PT / Ph / Ps / PQ round trips.

Cycle checks: first-law closure of the cycle (residual below 1e-5 of the heat
input) and of each component; species balance at the separator; non-negative
entropy generation in every component; thermal efficiency below the Carnot
limit; recuperator approach temperatures respected; evaporator pinch respected
along the whole profile.

### Comparison with a real plant (Husavik, Iceland)

`examples/real_case.py` runs the model at the published design point of the
2 MW Husavik Kalina geothermal plant and against its November 2001 performance
test. Values and page references are in `data/husavik/husavik_plant.csv`;
sources are in `data/SOURCES.md` (Leibowitz and Mlcak 1999; Mlcak et al. 2002).

Taken from the papers: 82.1 % NH3, separator at 32.5 bar-a and 121.2 C,
condenser outlet 12.4 C, evaporator duty 16.5 MW. Assumed, because the papers
do not state them: pump efficiency 0.70, generator efficiency 0.96, 5 K
recuperator approach, no pressure drops. No turbine efficiency is published.

Design point, with the turbine isentropic efficiency left at the package
default of 0.85 and with the value that reproduces the design gross power
(0.706):

| Quantity | Published | Computed, 0.85 | Computed, 0.706 |
|---|---|---|---|
| Condenser outlet pressure [bar-a] | 5.4 | 5.5 | 5.5 |
| Separator vapour quality [%] | 73.8 | 69.4 | 69.4 |
| Separator vapour NH3 [mass %] | 94.6 | 96.5 | 96.5 |
| Separator liquid NH3 [mass %] | 47.2 | 49.4 | 49.4 |
| Evaporator inlet temperature [C] | 68.4 | 61.9 | 63.9 |
| Lean liquid after HT recuperator [C] | 48 | 43.9 | 46.9 |
| Turbine exhaust temperature [C] | 60 | 42.5 | 49.6 |
| Mixed stream after LT recuperator [C] | 38 | 33.7 | 34.9 |
| Condenser duty [MW] | 14.3 | 13.9 | 14.4 |
| Gross electrical power [kW] | 2130 | 2540 (+19 %) | 2130 (fitted) |

November 2001 test, gross power predicted with the fitted turbine efficiency
(separator temperature taken as brine inlet minus the 2.8 K design approach):

| Test | Brine inlet | Measured gross | Predicted gross | Difference |
|---|---|---|---|---|
| 28 Nov 2001 | 122 C | 1823 kW | 2015 kW | +10.5 % |
| 29 Nov 2001 | 121 C | 1836 kW | 1958 kW | +6.6 % |

Reading the result honestly:

- The condenser pressure, which comes straight from the property model, is
  within 2.3 % of the plant value.
- The separator split is 4 points of vapour quality low and about 2 points of
  ammonia fraction high in both phases, in line with the bubble-point deviation
  of the property correlation quantified above.
- With the default turbine efficiency the model over-predicts the design gross
  power by 19 %. Matching it needs an isentropic efficiency of about 0.71. The
  design paper gives the turbine velocity ratio (U/C = 0.38) but no efficiency,
  so this value is a fit, not a validation. Once it is fixed, the condenser
  duty agrees within 0.5 % and the recuperator outlet temperatures within
  1 to 5 K, but the turbine exhaust is still about 10 K colder than reported.
- The fitted model over-predicts the tested gross output by 7 to 11 %. The
  plant report attributes part of the tested shortfall to turbine wear after
  15 months; the model has no wear, pressure drops or heat losses.
- Test bounds in `tests/test_real_data.py` were set after seeing these
  differences. They are regression guards, not accuracy claims.

## Limitations

- Property correlation accuracy as quantified above. Stated validity of the
  underlying correlations is about 230-600 K and up to 110 bar, but the
  pure-fluid comparison degrades above roughly 40 bar (water saturation
  temperature is 1.9 K off at 80 bar). Do not use near the critical region.
- The vapour phase is an ideal solution of the pure vapours.
- No transport properties, so no heat-exchanger sizing (areas, pressure drops).
- No pressure drops, heat losses or off-design component maps. Against the
  Husavik plant this shows as over-predicted power unless the turbine
  efficiency is fitted (see Validation).
- One cycle layout. Multi-pressure and distillation-condensation (DCSS)
  configurations are not modelled.
- The sweep is a grid evaluation, not a gradient-based optimiser.
- Source streams have constant specific heat.

## References

- B. Ziegler and Ch. Trepp, "Equation of state for ammonia-water mixtures",
  International Journal of Refrigeration 7 (1984).
- O. M. Ibrahim and S. A. Klein, "Thermodynamic properties of ammonia-water
  mixtures", ASHRAE Transactions 99 (1993).
- H. M. Leibowitz and H. A. Mlcak, "Design of a 2 MW Kalina Cycle Binary Module
  for Installation in Husavik, Iceland", Geothermal Resources Council
  Transactions 23 (1999).
- H. Mlcak, M. Mirolli, H. Hjartarson and M. Ralph, "Notes from the North: A
  Report on the Debut Year of the 2 MW Kalina Cycle Geothermal Power Plant in
  Husavik, Iceland", Geothermal Resources Council Transactions 26 (2002).
- F. Xu and D. Y. Goswami, "Thermodynamic properties of ammonia-water mixtures
  for power-cycle applications", Energy 24 (1999).
- R. Tillner-Roth and D. G. Friend, "A Helmholtz free energy formulation of the
  thermodynamic properties of the mixture {water + ammonia}", Journal of
  Physical and Chemical Reference Data 27 (1998); and the IAPWS Guideline on the
  IAPWS Formulation 2001 for the Thermodynamic Properties of Ammonia-Water
  Mixtures.
- A. I. Kalina, "Combined-cycle system with novel bottoming cycle", Journal of
  Engineering for Gas Turbines and Power 106 (1984).

## License

MIT. See `LICENSE`.
