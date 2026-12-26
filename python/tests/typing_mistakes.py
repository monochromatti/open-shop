# ruff: noqa: F821
"""Mistakes that a type checker must report. Run by `ty check`, not by pytest.

Every line below is wrong, and `ty` must say so: an ignore comment that nothing
needs is itself an error.
"""

import openshop as op

spot, cap = op.Input("spot"), op.Input("cap")
lake = op.Reservoir("Lake", storage=(1, 2), level={1: 60, 2: 120})
sea = op.Boundary("Sea", level=0)
g1 = op.Turbine("G1", flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
pump = op.Pump("P1", flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9)
station = op.Plant("Station", lake, sea, [g1])
brook = op.River("Brook", lake, sea, capacity=10)


def limit(rule: op.Rule) -> None: ...


def limits() -> None:
    limit(sttaion.power >= 3)  # ty: ignore[unresolved-reference]
    limit(brook.power >= 3)  # ty: ignore[missing-attribute]
    limit(station.power.rates() <= 20)  # ty: ignore[missing-attribute]
    limit(lake.storage.mean(every="1d") >= 3)  # ty: ignore[missing-attribute]
    limit(brook.flow + lake.storage >= 3)  # ty: ignore[unsupported-operator]
    limit(station.power + station.flow >= 3)  # ty: ignore[unsupported-operator]
    limit(lake.level.range(every="1d") >= 0.5)  # ty: ignore[unsupported-operator]
    limit(abs(station.power) <= 3)  # ty: ignore[invalid-argument-type]
    limit((g1.running <= 0).or_pay(5))  # ty: ignore[missing-attribute]
    limit((station.power.rate() <= 20).or_pay(5))  # ty: ignore[missing-attribute]
    limit((station.power.mean(rolling="6h") >= 5).or_pay(5))  # ty: ignore[missing-attribute]
    limit((lake.storage >= 3).when(g1.running))  # ty: ignore[missing-attribute]
    limit((station.power >= 3).when(g1.starting))  # ty: ignore[invalid-argument-type]
    limit(-20 <= station.power <= 20)  # ty: ignore[unsupported-bool-conversion]
    limit(station.power == brook.flow)  # ty: ignore[invalid-argument-type]
    limit(station.power)  # ty: ignore[invalid-argument-type]
    limit(cap <= spot)  # ty: ignore[unsupported-operator]
    limit(station.power <= "cap")  # ty: ignore[unsupported-operator]
    limit(station.power + cap <= 3)  # ty: ignore[unsupported-operator]
    limit(sea.level >= 0)  # ty: ignore[unsupported-operator]


def components() -> None:
    op.River("Wrong", station, sea, capacity=10)  # ty: ignore[invalid-argument-type]
    op.Tunnel("Wrong", lake, station, capacity=10)  # ty: ignore[invalid-argument-type]
    op.Plant("Wrong", lake, sea, [g1, pump])  # ty: ignore[invalid-argument-type]
    op.River("Wrong", lake, sea, capacity=10, delay=0.75)  # ty: ignore[invalid-argument-type]
    0.04 * brook.flow  # ty: ignore[unsupported-operator]
    op.State({lake.level: 100.0})  # ty: ignore[invalid-argument-type]
    op.Problem([g1], price=3.0)  # ty: ignore[invalid-argument-type]


def forecasts() -> None:
    op.Forecast([0, 1], {spto: 3.0})  # ty: ignore[unresolved-reference]
    op.Forecast([0, 1], {"spot": 3.0})  # ty: ignore[invalid-argument-type]
    op.Forecast([0, 1], {station.power: 3.0})  # ty: ignore[invalid-argument-type]
    op.Forecast([0, 1], {spot: "3"})  # ty: ignore[invalid-argument-type]
    op.Forecast([0, 1], {spot: 2 * cap})  # ty: ignore[invalid-argument-type]
    op.Forecast(["2026-01-01"], {spot: 3.0})  # ty: ignore[invalid-argument-type]
    op.State({lake.inflow: 3.0})  # ty: ignore[invalid-argument-type]
    op.times(0, 24, every=1)  # ty: ignore[invalid-argument-type]
