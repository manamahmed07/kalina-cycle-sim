"""Comparison with published data of the Husavik Kalina plant (data/SOURCES.md).

The bounds below record the discrepancies found when the comparison was first
run; they were set after seeing the results and are regression guards, not
accuracy claims. The README discusses each difference.
"""
import importlib.util
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("real_case", ROOT / "examples" / "real_case.py")
real_case = importlib.util.module_from_spec(spec)
spec.loader.exec_module(real_case)


@pytest.fixture(scope="module")
def plant():
    return real_case.load_plant()


@pytest.fixture(scope="module")
def eta_implied(plant):
    return real_case.implied_turbine_efficiency(plant)


def test_data_file_is_internally_consistent(plant):
    # lever rule on the published separator compositions reproduces the published quality
    q = (plant["basic_solution_nh3"] - plant["separator_liquid_nh3"]) / (
        plant["separator_vapour_nh3"] - plant["separator_liquid_nh3"])
    assert 100 * q == pytest.approx(plant["separator_vapour_quality"], abs=0.5)
    # net = gross - auxiliaries (127 kW) in the test table
    assert plant["test_2001_11_28_gross_power"] - plant["test_2001_11_28_net_power"] == 127
    assert plant["test_2001_11_29_gross_power"] - plant["test_2001_11_29_net_power"] == 127
    # published duties and gross power close an energy balance within a few percent
    balance = plant["evaporator_duty"] * 1000 - plant["condenser_duty"] * 1000 - plant["gross_power"]
    assert abs(balance) < 0.02 * plant["evaporator_duty"] * 1000


def test_condenser_pressure_from_property_model(plant):
    rows = dict((r[0], r) for r in real_case.design_comparison(plant, 0.85))
    _, published, computed, _ = rows["Condenser outlet pressure"]
    assert computed == pytest.approx(published, rel=0.04)


def test_separator_split_against_design(plant):
    rows = dict((r[0], r) for r in real_case.design_comparison(plant, 0.85))
    assert rows["Separator vapour quality"][2] == pytest.approx(plant["separator_vapour_quality"], abs=6.0)
    assert rows["Separator vapour NH3"][2] == pytest.approx(plant["separator_vapour_nh3"], abs=2.5)
    assert rows["Separator liquid NH3"][2] == pytest.approx(plant["separator_liquid_nh3"], abs=3.0)


def test_default_turbine_efficiency_overpredicts_gross_power(plant):
    """Documented discrepancy: with the default 0.85 the design gross power is about 19 % high."""
    rows = dict((r[0], r) for r in real_case.design_comparison(plant, 0.85))
    ratio = rows["Gross electrical power"][2] / plant["gross_power"]
    assert 1.10 < ratio < 1.25


def test_implied_turbine_efficiency_is_plausible(eta_implied):
    assert 0.65 < eta_implied < 0.78


def test_design_point_with_implied_efficiency(plant, eta_implied):
    rows = dict((r[0], r) for r in real_case.design_comparison(plant, eta_implied))
    assert rows["Gross electrical power"][2] == pytest.approx(plant["gross_power"], rel=1e-6)  # by construction
    # independent checks once the turbine efficiency is fixed
    assert rows["Condenser duty"][2] == pytest.approx(plant["condenser_duty"], rel=0.03)
    assert rows["Lean liquid after HT recuperator"][2] == pytest.approx(
        plant["lean_liquid_T_after_HT_recuperator"], abs=3.0)
    assert rows["Mixed stream after LT recuperator"][2] == pytest.approx(
        plant["mixed_stream_T_after_LT_recuperator"], abs=5.0)
    assert rows["Evaporator inlet temperature"][2] == pytest.approx(plant["evaporator_inlet_T"], abs=6.0)
    # known miss: turbine exhaust temperature is about 10 K low
    assert 5.0 < plant["turbine_exhaust_T"] - rows["Turbine exhaust temperature"][2] < 15.0


def test_measured_performance_test_is_overpredicted_within_band(plant, eta_implied):
    for _label, _tb, measured, predicted in real_case.test_prediction(plant, eta_implied):
        assert 1.0 < predicted / measured < 1.15
