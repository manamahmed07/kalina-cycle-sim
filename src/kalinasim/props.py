"""Thermodynamic properties of ammonia-water mixtures.

Gibbs-free-energy formulation of Ziegler and Trepp (1984) for the pure
components, with the excess Gibbs energy correlation for the liquid mixture of
Ibrahim and Klein (1993), in the form collected by Xu and Goswami (1999).
The vapour phase is treated as an ideal solution of the two real pure vapours.

Reduced variables
-----------------
    Tr = T / TB,   Pr = P / PB,   Gr = G / (R TB)
    TB = 100 K,    PB = 10 bar,   R = 8.314 kJ/(kmol K)

Pure liquid::

    Gr_L = h0_L - Tr s0_L + B1 (Tr - T0) + B2/2 (Tr^2 - T0^2) + B3/3 (Tr^3 - T0^3)
           - B1 Tr ln(Tr/T0) - B2 Tr (Tr - T0) - B3/2 Tr (Tr^2 - T0^2)
           + (A1 + A3 Tr + A4 Tr^2)(Pr - P0) + A2/2 (Pr^2 - P0^2)

Pure vapour::

    Gr_g = h0_g - Tr s0_g + D1 (Tr - T0) + D2/2 (Tr^2 - T0^2) + D3/3 (Tr^3 - T0^3)
           - D1 Tr ln(Tr/T0) - D2 Tr (Tr - T0) - D3/2 Tr (Tr^2 - T0^2)
           + Tr ln(Pr/P0) + C1 (Pr - P0)
           + C2 (Pr/Tr^3 - 4 P0/T0^3 + 3 P0 Tr/T0^4)
           + C3 (Pr/Tr^11 - 12 P0/T0^11 + 11 P0 Tr/T0^12)
           + C4/3 (Pr^3/Tr^11 - 12 P0^3/T0^11 + 11 P0^3 Tr/T0^12)

Liquid excess Gibbs energy (x = ammonia mole fraction)::

    Gr_E = x (1 - x) [F1 + F2 (2x - 1) + F3 (2x - 1)^2]
    F1 = E1 + E2 Pr + (E3 + E4 Pr) Tr + E5/Tr + E6/Tr^2
    F2 = E7 + E8 Pr + (E9 + E10 Pr) Tr + E11/Tr + E12/Tr^2
    F3 = E13 + E14 Pr + E15/Tr + E16/Tr^2

Derived properties (molar)::

    h = -R TB Tr^2 d(Gr/Tr)/dTr      s = -R dGr/dTr      v = (R TB / PB) dGr/dPr

Temperature derivatives are evaluated with the complex-step method, which is
exact to round-off for these analytic expressions.

Public functions take pressure in bar, temperature in K and the ammonia *mass*
fraction, and return specific properties per kg of mixture.

Stated validity of the underlying correlations: about 230-600 K and 0.2-110 bar.
"""
from __future__ import annotations

import cmath
import math
from dataclasses import dataclass
from functools import lru_cache

from scipy.optimize import brentq

R = 8.314  # kJ/(kmol K)
TB = 100.0  # K
PB = 10.0  # bar
M_NH3 = 17.03026  # kg/kmol
M_H2O = 18.01528  # kg/kmol

T_MIN = 200.0  # K, numerical search limits (wider than the validity range)
T_MAX = 700.0


@dataclass(frozen=True)
class _Pure:
    A1: float
    A2: float
    A3: float
    A4: float
    B1: float
    B2: float
    B3: float
    C1: float
    C2: float
    C3: float
    C4: float
    D1: float
    D2: float
    D3: float
    hL0: float
    hg0: float
    sL0: float
    sg0: float
    T0: float
    P0: float


_NH3 = _Pure(
    A1=3.971423e-2, A2=-1.790557e-5, A3=-1.308905e-2, A4=3.752836e-3,
    B1=1.634519e1, B2=-6.508119, B3=1.448937,
    C1=-1.049377e-2, C2=-8.288224, C3=-6.647257e2, C4=-3.045352e3,
    D1=3.673647, D2=9.989629e-2, D3=3.617622e-2,
    hL0=4.878573, hg0=26.468873, sL0=1.644773, sg0=8.339026,
    T0=3.2252, P0=2.0,
)

_H2O = _Pure(
    A1=2.748796e-2, A2=-1.016665e-5, A3=-4.452025e-3, A4=8.389246e-4,
    B1=1.214557e1, B2=-1.898065, B3=2.911966e-1,
    C1=2.136131e-2, C2=-3.169291e1, C3=-4.634611e4, C4=0.0,
    D1=4.019170, D2=-5.175550e-2, D3=1.951939e-2,
    hL0=21.821141, hg0=60.965058, sL0=5.733498, sg0=13.453430,
    T0=5.0705, P0=3.0,
)

_E = (
    -41.733398, 0.02414, 6.702285, -0.011475, 63.608967, -62.490768,
    1.761064, 0.008626, 0.387983, -0.004772, -4.648107, 0.836376,
    -3.553627, 0.000904, 24.361723, -20.736547,
)

_H = 1.0e-30  # complex step


def _log(z):
    return cmath.log(z) if isinstance(z, complex) else math.log(z)


# --------------------------------------------------------------------------
# reduced Gibbs energies
# --------------------------------------------------------------------------
def _g_liq(c: _Pure, Tr, Pr):
    T0, P0 = c.T0, c.P0
    return (
        c.hL0 - Tr * c.sL0
        + c.B1 * (Tr - T0) + c.B2 / 2 * (Tr**2 - T0**2) + c.B3 / 3 * (Tr**3 - T0**3)
        - c.B1 * Tr * _log(Tr / T0) - c.B2 * Tr * (Tr - T0) - c.B3 / 2 * Tr * (Tr**2 - T0**2)
        + (c.A1 + c.A3 * Tr + c.A4 * Tr**2) * (Pr - P0) + c.A2 / 2 * (Pr**2 - P0**2)
    )


def _g_vap(c: _Pure, Tr, Pr):
    T0, P0 = c.T0, c.P0
    return (
        c.hg0 - Tr * c.sg0
        + c.D1 * (Tr - T0) + c.D2 / 2 * (Tr**2 - T0**2) + c.D3 / 3 * (Tr**3 - T0**3)
        - c.D1 * Tr * _log(Tr / T0) - c.D2 * Tr * (Tr - T0) - c.D3 / 2 * Tr * (Tr**2 - T0**2)
        + Tr * math.log(Pr / P0) + c.C1 * (Pr - P0)
        + c.C2 * (Pr / Tr**3 - 4 * P0 / T0**3 + 3 * P0 * Tr / T0**4)
        + c.C3 * (Pr / Tr**11 - 12 * P0 / T0**11 + 11 * P0 * Tr / T0**12)
        + c.C4 / 3 * (Pr**3 / Tr**11 - 12 * P0**3 / T0**11 + 11 * P0**3 * Tr / T0**12)
    )


def _F(Tr, Pr):
    E = _E
    F1 = E[0] + E[1] * Pr + (E[2] + E[3] * Pr) * Tr + E[4] / Tr + E[5] / Tr**2
    F2 = E[6] + E[7] * Pr + (E[8] + E[9] * Pr) * Tr + E[10] / Tr + E[11] / Tr**2
    F3 = E[12] + E[13] * Pr + E[14] / Tr + E[15] / Tr**2
    return F1, F2, F3


def _g_excess(Tr, Pr, x):
    F1, F2, F3 = _F(Tr, Pr)
    u = 2 * x - 1
    return x * (1 - x) * (F1 + F2 * u + F3 * u * u)


def _mu_excess(Tr, Pr, x):
    """Partial molar excess Gibbs energies (ammonia, water), reduced."""
    F1, F2, F3 = _F(Tr, Pr)
    u = 2 * x - 1
    poly = F1 + F2 * u + F3 * u * u
    ge = x * (1 - x) * poly
    dge = (1 - 2 * x) * poly + x * (1 - x) * (2 * F2 + 4 * F3 * u)
    return ge + (1 - x) * dge, ge - x * dge


def _xlnx(x):
    return x * math.log(x) if x > 0.0 else 0.0


def _g_liq_mix(Tr, Pr, x):
    return (
        x * _g_liq(_NH3, Tr, Pr) + (1 - x) * _g_liq(_H2O, Tr, Pr)
        + Tr * (_xlnx(x) + _xlnx(1 - x)) + _g_excess(Tr, Pr, x)
    )


def _g_vap_mix(Tr, Pr, y):
    return (
        y * _g_vap(_NH3, Tr, Pr) + (1 - y) * _g_vap(_H2O, Tr, Pr)
        + Tr * (_xlnx(y) + _xlnx(1 - y))
    )


def _hsv(gfun, T, P, x):
    """Molar h [kJ/kmol], s [kJ/(kmol K)], v [m3/kmol] from a reduced Gibbs function."""
    Tr, Pr = T / TB, P / PB
    g = gfun(Tr, Pr, x)
    dg_dT = gfun(complex(Tr, _H), Pr, x).imag / _H
    dP = 1e-6
    dg_dP = (gfun(Tr, Pr + dP, x) - gfun(Tr, Pr - dP, x)) / (2 * dP)
    h = R * TB * (g - Tr * dg_dT)
    s = -R * dg_dT
    v = R * TB / (PB * 100.0) * dg_dP  # PB in kPa -> m3/kmol
    return h, s, v


# --------------------------------------------------------------------------
# composition helpers
# --------------------------------------------------------------------------
def mass_to_mole(w: float) -> float:
    """Ammonia mass fraction -> mole fraction."""
    return (w / M_NH3) / (w / M_NH3 + (1 - w) / M_H2O)


def mole_to_mass(x: float) -> float:
    """Ammonia mole fraction -> mass fraction."""
    return x * M_NH3 / (x * M_NH3 + (1 - x) * M_H2O)


def molar_mass(x: float) -> float:
    """Molar mass [kg/kmol] of a mixture with ammonia mole fraction x."""
    return x * M_NH3 + (1 - x) * M_H2O


# --------------------------------------------------------------------------
# phase equilibrium (molar basis, internal)
# --------------------------------------------------------------------------
def _K(T, P, x):
    """Equilibrium ratios y_i / x_i for (ammonia, water) at liquid composition x."""
    Tr, Pr = T / TB, P / PB
    mue_a, mue_w = _mu_excess(Tr, Pr, x)
    ka = math.exp((_g_liq(_NH3, Tr, Pr) + mue_a - _g_vap(_NH3, Tr, Pr)) / Tr)
    kw = math.exp((_g_liq(_H2O, Tr, Pr) + mue_w - _g_vap(_H2O, Tr, Pr)) / Tr)
    return ka, kw


@lru_cache(maxsize=20000)
def _bubble_T(P: float, x: float) -> float:
    def f(T):
        ka, kw = _K(T, P, x)
        return x * ka + (1 - x) * kw - 1.0

    # The vapour correlation is not meaningful far below saturation at high
    # pressure, so f(T) can have a spurious second root at low temperature.
    # March down from the hot end and take the first sign change, which is the
    # physical bubble point.
    step = 20.0
    hi = T_MAX
    while hi - step >= T_MIN:
        lo = hi - step
        if f(lo) < 0.0:
            return brentq(f, lo, hi, xtol=1e-10, rtol=1e-12)
        hi = lo
    raise ValueError(f"no bubble point found for P={P} bar, x={x}")


def _bubble_y(P: float, x: float, T: float | None = None) -> float:
    if T is None:
        T = _bubble_T(P, x)
    ka, kw = _K(T, P, x)
    ya, yw = x * ka, (1 - x) * kw
    return ya / (ya + yw)


@lru_cache(maxsize=20000)
def _dew_x(P: float, y: float) -> float:
    """Liquid mole fraction in equilibrium with vapour of mole fraction y."""
    if y <= 0.0:
        return 0.0
    if y >= 1.0:
        return 1.0

    def f(x):
        if x <= 0.0:
            return -y
        if x >= 1.0:
            return 1.0 - y
        return _bubble_y(P, x) - y

    return brentq(f, 0.0, 1.0, xtol=1e-12, rtol=1e-12)


def _dew_T(P: float, y: float) -> float:
    return _bubble_T(P, _dew_x(P, y))


# --------------------------------------------------------------------------
# public saturation functions (mass fractions)
# --------------------------------------------------------------------------
def bubble_temperature(P: float, w: float) -> float:
    """Bubble-point temperature [K] at pressure P [bar] and NH3 mass fraction w."""
    return _bubble_T(float(P), mass_to_mole(w))


def dew_temperature(P: float, w: float) -> float:
    """Dew-point temperature [K] at pressure P [bar] and NH3 mass fraction w."""
    return _dew_T(float(P), mass_to_mole(w))


def bubble_pressure(T: float, w: float) -> float:
    """Bubble-point pressure [bar] at temperature T [K] and NH3 mass fraction w."""
    x = mass_to_mole(w)

    def f(P):
        ka, kw = _K(T, P, x)
        return x * ka + (1 - x) * kw - 1.0

    # march up in pressure from the low end; first sign change is physical
    lo = 1e-3
    while lo < 200.0:
        hi = lo * 1.5
        if f(hi) < 0.0:
            return brentq(f, lo, hi, xtol=1e-12, rtol=1e-13)
        lo = hi
    raise ValueError(f"no bubble pressure found for T={T} K, w={w}")


def saturation_temperature(P: float, fluid: str) -> float:
    """Saturation temperature [K] of pure 'ammonia' or 'water' at P [bar]."""
    return _bubble_T(float(P), 1.0 if fluid.lower().startswith("a") else 0.0)


# --------------------------------------------------------------------------
# state object and flashes
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class State:
    """Equilibrium state of an ammonia-water stream.

    P [bar], T [K], w = overall NH3 mass fraction, q = vapour mass fraction
    (0 subcooled/saturated liquid, 1 saturated/superheated vapour),
    h [kJ/kg], s [kJ/(kg K)], v [m3/kg], w_liq / w_vap = phase NH3 mass
    fractions (equal to w for a single-phase state).
    """

    P: float
    T: float
    w: float
    q: float
    h: float
    s: float
    v: float
    w_liq: float
    w_vap: float
    phase: str

    def __str__(self) -> str:  # pragma: no cover - convenience
        return (f"P={self.P:8.3f} bar  T={self.T:7.2f} K  w={self.w:.4f}  q={self.q:.4f}  "
                f"h={self.h:9.2f} kJ/kg  s={self.s:7.4f} kJ/kgK  [{self.phase}]")


def _single(P, T, x, phase):
    gfun = _g_liq_mix if phase == "liquid" else _g_vap_mix
    h, s, v = _hsv(gfun, T, P, x)
    M = molar_mass(x)
    w = mole_to_mass(x)
    return State(P, T, w, 0.0 if phase == "liquid" else 1.0, h / M, s / M, v / M, w, w, phase)


def _two_phase(P, z, xl):
    """Two-phase state with overall mole fraction z and liquid mole fraction xl."""
    T = _bubble_T(P, xl)
    yv = _bubble_y(P, xl, T)
    beta = (z - xl) / (yv - xl)  # vapour mole fraction
    hl, sl, vl = _hsv(_g_liq_mix, T, P, xl)
    hv, sv, vv = _hsv(_g_vap_mix, T, P, yv)
    M = molar_mass(z)
    h = ((1 - beta) * hl + beta * hv) / M
    s = ((1 - beta) * sl + beta * sv) / M
    v = ((1 - beta) * vl + beta * vv) / M
    q = beta * molar_mass(yv) / M
    return State(P, T, mole_to_mass(z), q, h, s, v, mole_to_mass(xl), mole_to_mass(yv), "two-phase")


def state_PT(P: float, T: float, w: float) -> State:
    """State from pressure [bar], temperature [K] and overall NH3 mass fraction."""
    P = float(P)
    z = mass_to_mole(w)
    Tb = _bubble_T(P, z)
    if T <= Tb:
        return _single(P, T, z, "liquid")
    xd = _dew_x(P, z)
    Td = _bubble_T(P, xd)
    if T >= Td:
        return _single(P, T, z, "vapour")
    xl = brentq(lambda x: _bubble_T(P, x) - T, xd, z, xtol=1e-13, rtol=1e-13)
    return _two_phase(P, z, xl)


def state_PQ(P: float, q: float, w: float) -> State:
    """Saturated state at vapour *mass* fraction q (0 = bubble point, 1 = dew point)."""
    P = float(P)
    z = mass_to_mole(w)
    if q <= 0.0:
        return _single(P, _bubble_T(P, z), z, "liquid")
    xd = _dew_x(P, z)
    if q >= 1.0:
        return _single(P, _bubble_T(P, xd), z, "vapour")
    xl = brentq(lambda x: _two_phase(P, z, x).q - q, xd, z, xtol=1e-13, rtol=1e-13)
    return _two_phase(P, z, xl)


def _state_P_prop(P: float, target: float, w: float, prop: str) -> State:
    P = float(P)
    z = mass_to_mole(w)
    Tb = _bubble_T(P, z)
    sat_l = _single(P, Tb, z, "liquid")
    if target <= getattr(sat_l, prop):
        T = brentq(lambda T: getattr(_single(P, T, z, "liquid"), prop) - target,
                   T_MIN, Tb, xtol=1e-9)
        return _single(P, T, z, "liquid")
    xd = _dew_x(P, z)
    Td = _bubble_T(P, xd)
    sat_v = _single(P, Td, z, "vapour")
    if target >= getattr(sat_v, prop):
        T = brentq(lambda T: getattr(_single(P, T, z, "vapour"), prop) - target,
                   Td, T_MAX, xtol=1e-9)
        return _single(P, T, z, "vapour")
    if z <= 0.0 or z >= 1.0:  # pure component: quality from lever rule
        a, b = getattr(sat_l, prop), getattr(sat_v, prop)
        q = (target - a) / (b - a)
        return State(P, Tb, w, q, sat_l.h + q * (sat_v.h - sat_l.h), sat_l.s + q * (sat_v.s - sat_l.s),
                     sat_l.v + q * (sat_v.v - sat_l.v), w, w, "two-phase")
    xl = brentq(lambda x: getattr(_two_phase(P, z, x), prop) - target, xd, z,
                xtol=1e-13, rtol=1e-13)
    return _two_phase(P, z, xl)


def state_Ph(P: float, h: float, w: float) -> State:
    """State from pressure [bar], specific enthalpy [kJ/kg] and NH3 mass fraction."""
    return _state_P_prop(P, h, w, "h")


def state_Ps(P: float, s: float, w: float) -> State:
    """State from pressure [bar], specific entropy [kJ/(kg K)] and NH3 mass fraction."""
    return _state_P_prop(P, s, w, "s")
