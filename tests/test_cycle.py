from dataclasses import replace

import pytest

from kalinasim import (CycleError, CycleInputs, HeatSource, best_point, couple_to_source,
                       props, recuperator, solve_cycle, sweep)

BASE = CycleInputs()
CASES = [
    BASE,
    replace(BASE, w_basic=0.70, P_high=25.0, T_sep=413.15),
    replace(BASE, w_basic=0.90, P_high=35.0, T_sep=383.15, T_cond=303.15),
    replace(BASE, use_ht_recuperator=False),
    replace(BASE, use_ht_recuperator=False, use_lt_recuperator=False),
]


@pytest.fixture(scope="module", params=range(len(CASES)))
def result(request):
    return solve_cycle(CASES[request.param])


def test_first_law_closure(result):
    assert abs(result.energy_balance_residual) < 1e-5 * result.q_in


def test_component_energy_balances(result):
    s, m = result.states, result.flows
    assert s[5].h == pytest.approx(m[6] * s[6].h + m[7] * s[7].h, abs=1e-6)       # separator
    assert s[11].h == pytest.approx(m[8] * s[8].h + m[10] * s[10].h, abs=1e-6)    # mixer
    assert s[10].h == pytest.approx(s[9].h, abs=1e-5)                             # throttle
    assert s[3].h - s[2].h == pytest.approx(s[11].h - s[12].h, abs=1e-6)          # LT recuperator
    assert s[4].h - s[3].h == pytest.approx(m[7] * (s[7].h - s[9].h), abs=1e-6)   # HT recuperator


def test_species_balance(result):
    s, m = result.states, result.flows
    w = result.inputs.w_basic
    assert m[6] + m[7] == pytest.approx(1.0)
    assert m[6] * s[6].w + m[7] * s[7].w == pytest.approx(w, abs=1e-9)
    assert s[6].w > w > s[7].w


def test_second_law(result):
    for name, sg in result.entropy_generation.items():
        assert sg >= -1e-7, name
    assert 0.0 < result.eta_thermal < result.eta_carnot


def test_recuperator_approach_respected(result):
    dT = result.inputs.dT_recup
    s = result.states
    if result.q_lt_recup > 0:
        assert s[11].T - s[3].T >= dT - 1e-3 and s[12].T - s[2].T >= dT - 1e-3
    if result.q_ht_recup > 0:
        assert s[7].T - s[4].T >= dT - 1e-3 and s[9].T - s[3].T >= dT - 1e-3


def test_turbine_and_pump_definitions():
    r = solve_cycle(BASE)
    s = r.states
    s8s = props.state_Ps(r.P_low, s[6].s, s[6].w)
    assert (s[6].h - s[8].h) == pytest.approx(BASE.eta_turbine * (s[6].h - s8s.h), rel=1e-9)
    assert r.w_pump == pytest.approx(s[1].v * (BASE.P_high - r.P_low) * 100 / BASE.eta_pump)
    ideal = solve_cycle(replace(BASE, eta_turbine=1.0, eta_pump=1.0, eta_generator=1.0))
    assert ideal.entropy_generation["turbine"] == pytest.approx(0.0, abs=1e-7)
    assert ideal.eta_thermal > r.eta_thermal


def test_recuperation_improves_efficiency():
    full = solve_cycle(BASE)
    lt_only = solve_cycle(replace(BASE, use_ht_recuperator=False))
    none = solve_cycle(replace(BASE, use_ht_recuperator=False, use_lt_recuperator=False))
    assert full.eta_thermal > lt_only.eta_thermal > none.eta_thermal
    # net work is unchanged by recuperation; only the heat input falls
    assert full.w_net == pytest.approx(none.w_net, rel=1e-9)


def test_efficiency_rises_with_source_temperature():
    etas = [solve_cycle(replace(BASE, T_sep=t)).eta_thermal for t in (383.15, 393.15, 403.15)]
    assert etas[0] < etas[1] < etas[2]


def test_infeasible_points_raise():
    with pytest.raises(CycleError):
        solve_cycle(replace(BASE, T_sep=330.0))  # below bubble point at 30 bar
    with pytest.raises(CycleError):
        solve_cycle(replace(BASE, P_high=5.0))   # below condenser pressure
    with pytest.raises(CycleError):
        solve_cycle(replace(BASE, T_sep=290.0))


def test_recuperator_internal_pinch():
    hot = props.state_PT(8.0, 340.0, 0.82)
    cold = props.state_PT(30.0, 300.0, 0.82)
    Q, ho, co, dmin = recuperator(hot, 1.0, cold, 1.0, 5.0, n_profile=10)
    assert Q > 0 and dmin >= 5.0 - 1e-3
    assert hot.h - ho.h == pytest.approx(co.h - cold.h, abs=1e-8)
    Q0, *_ = recuperator(cold, 1.0, hot, 1.0, 5.0)  # hot side colder than cold side
    assert Q0 == 0.0


def test_source_coupling():
    r = solve_cycle(BASE)
    src = HeatSource(T_in=403.15, m_dot=20.0, cp=4.19)
    sc = couple_to_source(r, src, dT_pinch=8.0, T0=298.15, n=40)
    assert sc.pinch_dT == pytest.approx(8.0, abs=1e-6)
    assert all(ts - tf >= 8.0 - 1e-6 for _, tf, ts in sc.profile)
    assert sc.heat_recovered == pytest.approx(src.m_dot * src.cp * (src.T_in - sc.T_source_out))
    assert sc.net_power == pytest.approx(sc.m_working_fluid * r.w_net)
    assert 0.0 < sc.eta_second_law < 1.0
    assert sc.T_source_out > BASE.T_cond
    # a larger pinch can only reduce the recovered power
    assert couple_to_source(r, src, dT_pinch=9.5).net_power < sc.net_power
    limited = couple_to_source(r, replace(src, T_out_min=373.15))
    assert limited.T_source_out >= 373.15 - 1e-9
    with pytest.raises(CycleError):
        couple_to_source(r, HeatSource(T_in=395.0, m_dot=20.0, cp=4.19), dT_pinch=8.0)


def test_sweep_and_best_point():
    src = HeatSource(T_in=403.15, m_dot=20.0, cp=4.19)
    rows = sweep(BASE, src, P_high_values=[5.0, 20.0, 30.0], w_values=[0.75, 0.85])
    assert len(rows) == 6
    assert any(not r["feasible"] for r in rows)  # 5 bar is below the condenser pressure
    best = best_point(rows)
    assert best["net_power"] == max(r["net_power"] for r in rows if r["feasible"])
