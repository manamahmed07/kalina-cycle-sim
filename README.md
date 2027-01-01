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

All of the following are automated in `tests/` (78 tests).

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

The cycle model has not been compared against measured plant data.

## Limitations

- Property correlation accuracy as quantified above. Stated validity of the
  underlying correlations is about 230-600 K and up to 110 bar, but the
  pure-fluid comparison degrades above roughly 40 bar (water saturation
  temperature is 1.9 K off at 80 bar). Do not use near the critical region.
- The vapour phase is an ideal solution of the pure vapours.
- No transport properties, so no heat-exchanger sizing (areas, pressure drops).
- No pressure drops, heat losses or off-design component maps.
- One cycle layout. Multi-pressure and distillation-condensation (DCSS)
  configurations are not modelled.
- The sweep is a grid evaluation, not a gradient-based optimiser.
- Source streams have constant specific heat.

## References

- B. Ziegler and Ch. Trepp, "Equation of state for ammonia-water mixtures",
  International Journal of Refrigeration 7 (1984).
- O. M. Ibrahim and S. A. Klein, "Thermodynamic properties of ammonia-water
  mixtures", ASHRAE Transactions 99 (1993).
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
