"""Property-model tests.

Pure-fluid reference values are from the reference equations of state as
implemented in CoolProp 8.2 (IAPWS-95 for water, the CoolProp default for
ammonia), hard-coded here so the tests need no extra dependency.  Mixture
reference values are the program-verification points of the IAPWS Guideline on
the IAPWS Formulation 2001 for the Thermodynamic Properties of Ammonia-Water
Mixtures (Tillner-Roth and Friend), Tables 7 and 8.
"""
import math

import pytest
from scipy.optimize import brentq

from kalinasim import props as p

# (fluid, P [bar], Tsat [K], hfg [kJ/kg])
PURE = [
    ("ammonia", 1.01325, 239.834, 1369.7),
    ("ammonia", 5.0, 277.299, 1246.9),
    ("ammonia", 10.0, 298.063, 1166.2),
    ("ammonia", 20.0, 322.521, 1054.1),
    ("ammonia", 40.0, 351.558, 885.1),
    ("water", 0.5, 354.467, 2304.7),
    ("water", 1.01325, 373.124, 2256.5),
    ("water", 5.0, 424.981, 2108.0),
    ("water", 10.0, 453.028, 2014.6),
    ("water", 20.0, 485.527, 1889.8),
]


@pytest.mark.parametrize("fluid,P,Tref,hfg_ref", PURE)
def test_pure_saturation_temperature(fluid, P, Tref, hfg_ref):
    assert p.saturation_temperature(P, fluid) == pytest.approx(Tref, abs=0.15)


@pytest.mark.parametrize("fluid,P,Tref,hfg_ref", PURE)
def test_pure_latent_heat(fluid, P, Tref, hfg_ref):
    w = 1.0 if fluid == "ammonia" else 0.0
    hfg = p.state_PQ(P, 1.0, w).h - p.state_PQ(P, 0.0, w).h
    assert hfg == pytest.approx(hfg_ref, rel=0.004)


@pytest.mark.parametrize("fluid,P", [("ammonia", 10.0), ("water", 5.0)])
def test_clausius_clapeyron(fluid, P):
    """dP/dT along saturation equals hfg / (T (vg - vl))."""
    w = 1.0 if fluid == "ammonia" else 0.0
    T = p.saturation_temperature(P, fluid)
    dP = 0.01
    dPdT = 2 * dP * 100.0 / (p.saturation_temperature(P + dP, fluid)
                             - p.saturation_temperature(P - dP, fluid))  # kPa/K
    L, V = p.state_PQ(P, 0.0, w), p.state_PQ(P, 1.0, w)
    assert dPdT == pytest.approx((V.h - L.h) / (T * (V.v - L.v)), rel=2e-3)


# IAPWS guideline Table 7: liquid mole fraction, T [K], bubble pressure [bar], vapour mole fraction
IAPWS_BUBBLE = [(0.2, 300.0, 0.40710, 0.9360), (0.4, 400.0, 25.545, 0.9363)]
# Table 8: vapour mole fraction, T [K], dew pressure [bar], liquid mole fraction
IAPWS_DEW = [(0.2, 300.0, 0.0437062, 0.010672), (0.4, 400.0, 3.94694, 0.051541)]


@pytest.mark.parametrize("x,T,Pref,yref", IAPWS_BUBBLE)
def test_bubble_point_against_iapws(x, T, Pref, yref):
    P = p.bubble_pressure(T, p.mole_to_mass(x))
    assert P == pytest.approx(Pref, rel=0.10)  # correlation is 6-9 % low, see README
    assert p._bubble_y(P, x, T) == pytest.approx(yref, abs=0.01)
    # the same deviation expressed as bubble temperature at the reference pressure
    assert p.bubble_temperature(Pref, p.mole_to_mass(x)) == pytest.approx(T, abs=4.0)


@pytest.mark.parametrize("y,T,Pref,xref", IAPWS_DEW)
def test_dew_point_against_iapws(y, T, Pref, xref):
    P = brentq(lambda P: p._dew_T(P, y) - T, 0.7 * Pref, 1.4 * Pref)
    assert P == pytest.approx(Pref, rel=0.10)
    assert p._dew_x(P, y) == pytest.approx(xref, abs=0.01)


def test_atmospheric_boiling_point_of_aqueous_ammonia():
    # 25 wt % aqueous ammonia boils near 38 C at atmospheric pressure (handbook/SDS value)
    assert p.bubble_temperature(1.01325, 0.25) - 273.15 == pytest.approx(38.0, abs=3.0)


@pytest.mark.parametrize("P", [2.0, 10.0, 30.0])
def test_bubble_below_dew_and_monotonic(P):
    ws = [0.1, 0.3, 0.5, 0.7, 0.9]
    tb = [p.bubble_temperature(P, w) for w in ws]
    td = [p.dew_temperature(P, w) for w in ws]
    assert all(b < d for b, d in zip(tb, td))
    assert all(a > b for a, b in zip(tb, tb[1:]))
    assert all(a > b for a, b in zip(td, td[1:]))
    assert p.saturation_temperature(P, "ammonia") < tb[-1] < td[0] < p.saturation_temperature(P, "water")


def test_bubble_pressure_inverts_bubble_temperature():
    for w in (0.2, 0.5, 0.82):
        P = p.bubble_pressure(310.0, w)
        assert p.bubble_temperature(P, w) == pytest.approx(310.0, abs=1e-6)


@pytest.mark.parametrize("P,T,w", [(10.0, 350.0, 0.5), (30.0, 393.15, 0.82), (5.0, 320.0, 0.6)])
def test_flash_species_balance_and_equilibrium(P, T, w):
    s = p.state_PT(P, T, w)
    assert s.phase == "two-phase" and 0.0 < s.q < 1.0
    assert s.q * s.w_vap + (1 - s.q) * s.w_liq == pytest.approx(w, abs=1e-10)
    assert s.w_liq < w < s.w_vap
    # both phases are saturated at the flash temperature
    assert p.bubble_temperature(P, s.w_liq) == pytest.approx(T, abs=1e-6)
    assert p.dew_temperature(P, s.w_vap) == pytest.approx(T, abs=1e-5)
    # equal chemical potentials of each component in both phases
    xl, yv = p.mass_to_mole(s.w_liq), p.mass_to_mole(s.w_vap)
    ka, kw = p._K(T, P, xl)
    assert yv == pytest.approx(xl * ka, rel=1e-8)
    assert 1 - yv == pytest.approx((1 - xl) * kw, rel=1e-8)


@pytest.mark.parametrize("P,T,w", [
    (30.0, 300.0, 0.82),   # subcooled liquid
    (30.0, 393.15, 0.82),  # two-phase
    (8.0, 450.0, 0.95),    # superheated vapour
    (10.0, 350.0, 0.5),
])
def test_state_round_trips(P, T, w):
    s = p.state_PT(P, T, w)
    for other in (p.state_Ph(P, s.h, w), p.state_Ps(P, s.s, w)):
        assert other.T == pytest.approx(T, abs=1e-5)
        assert other.q == pytest.approx(s.q, abs=1e-7)
        assert other.h == pytest.approx(s.h, abs=1e-5)
        assert other.s == pytest.approx(s.s, abs=1e-7)
    if s.phase == "two-phase":
        assert p.state_PQ(P, s.q, w).T == pytest.approx(T, abs=1e-6)


@pytest.mark.parametrize("P,T,w", [(30.0, 310.0, 0.82), (8.0, 450.0, 0.95), (10.0, 350.0, 0.5)])
def test_dh_equals_T_ds_at_constant_pressure(P, T, w):
    """Fundamental relation dh = T ds + v dP; at constant P and composition dh = T ds.
    Holds in the two-phase region too because both phases are in equilibrium."""
    dT = 0.01
    a, b = p.state_PT(P, T - dT, w), p.state_PT(P, T + dT, w)
    assert (b.h - a.h) == pytest.approx(T * (b.s - a.s), rel=1e-5)


def test_continuity_across_phase_boundaries():
    P, w = 20.0, 0.7
    tb, td = p.bubble_temperature(P, w), p.dew_temperature(P, w)
    for t in (tb, td):
        lo, hi = p.state_PT(P, t - 1e-4, w), p.state_PT(P, t + 1e-4, w)
        assert hi.h == pytest.approx(lo.h, abs=0.05)
        assert hi.s == pytest.approx(lo.s, abs=2e-4)


def test_mass_mole_conversion():
    for w in (0.0, 0.1, 0.5, 0.9, 1.0):
        assert p.mole_to_mass(p.mass_to_mole(w)) == pytest.approx(w, abs=1e-14)
    assert p.mass_to_mole(0.5) == pytest.approx((0.5 / 17.03026) / (0.5 / 17.03026 + 0.5 / 18.01528))


def test_mixing_liquid_is_exothermic():
    """Ammonia dissolving in water releases heat: excess enthalpy is negative."""
    P, T, w = 20.0, 300.0, 0.4
    hmix = p.state_PT(P, T, w).h
    hideal = w * p.state_PT(P, T, 1.0).h + (1 - w) * p.state_PT(P, T, 0.0).h
    assert hmix < hideal - 50.0
    assert math.isfinite(hmix)
