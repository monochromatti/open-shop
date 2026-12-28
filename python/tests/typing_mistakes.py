# ruff: noqa: F821
"""Mistakes that a type checker must report. Run by `ty check`, not by pytest.

Every line below is wrong, and `ty` must say so: an ignore comment that nothing
needs is itself an error.
"""

from datetime import datetime

import straum as op

lake = op.Reservoir(storage=(1, 2), level={1: 60, 2: 120}, name="Lake")
sea = op.Boundary(level=0, name="Sea")
g1 = op.Turbine(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, name="G1")
pump = op.Pump(flow=(5, 20), power=(1, 25), head=(35, 105), efficiency=0.9, name="P1")
station = op.Plant(lake, sea, [g1], name="Station")
brook = op.River(lake, sea, capacity=10, name="Brook")

fcr = op.Reserve([g1], response="30s", name="FCR")
junction = op.Junction(name="Intake")


course = op.Watercourse([station, brook, fcr])
case = course.case(0, 24, every="1h")


def limit(rule: op.Rule) -> None: ...


def limits() -> None:
    limit(sttaion.power >= 3)  # ty: ignore[unresolved-reference]
    limit(brook.power >= 3)  # ty: ignore[missing-attribute]
    limit(station.power.rates() <= 20)  # ty: ignore[missing-attribute]
    limit(lake.storage.mean(every="1d") >= 3)  # ty: ignore[missing-attribute]
    limit(brook.flow + lake.storage >= 3)  # ty: ignore[unsupported-operator]
    limit(station.power + station.flow >= 3)  # ty: ignore[unsupported-operator]
    limit(lake.level.range(every="1d") >= 0.5)  # ty: ignore[unsupported-operator]
    limit(station.power.abs() <= 3)  # ty: ignore[missing-attribute]
    limit((g1.running <= 0).or_pay(5))  # ty: ignore[missing-attribute]
    limit((station.power.rate() <= 20).or_pay(5))  # ty: ignore[missing-attribute]
    limit((station.power.mean(rolling="6h") >= 5).or_pay(5))  # ty: ignore[missing-attribute]
    limit((lake.storage >= 3).when(g1.running))  # ty: ignore[missing-attribute]
    limit((station.power >= 3).when(g1.starting))  # ty: ignore[invalid-argument-type]
    limit(-20 <= station.power <= 20)  # ty: ignore[unsupported-bool-conversion]
    limit(station.power == brook.flow)  # ty: ignore[invalid-argument-type]
    limit(station.power)  # ty: ignore[invalid-argument-type]
    limit(lake.inflow <= course.price)  # ty: ignore[unsupported-operator]
    limit(station.power <= "3")  # ty: ignore[unsupported-operator]
    limit(station.power + lake.inflow <= 3)  # ty: ignore[unsupported-operator]
    limit(sea.level >= 0)  # ty: ignore[unsupported-operator]


def reserves() -> None:
    limit(fcr.up.on(g1) <= 3)  # ty: ignore[unsupported-operator]
    limit((fcr.up >= 3).when(g1.running))  # ty: ignore[missing-attribute]
    limit((fcr.up >= 3).or_pay(course.price))  # ty: ignore[invalid-argument-type]
    limit(fcr.up.mean(every="1d") >= 3)  # ty: ignore[missing-attribute]
    limit((junction.level >= 3).or_pay(3))  # ty: ignore[missing-attribute]


class Valley(op.Watercourse):
    lake = op.Reservoir(storage=(1, 2), level={1: 60, 2: 120})


def watercourses(valley: Valley) -> None:
    case.observe({valley.lak.level: 3.0})  # ty: ignore[missing-attribute]
    case.observe({valley.lake.power: 3.0})  # ty: ignore[missing-attribute]
    op.Watercourse([station], price=3.0)  # ty: ignore[unknown-argument]
    valley.parts(op.Case)  # ty: ignore[invalid-argument-type]


def components() -> None:
    op.River(station, sea, capacity=10, name="Wrong")  # ty: ignore[invalid-argument-type]
    op.Tunnel(lake, station, capacity=10, name="Wrong")  # ty: ignore[invalid-argument-type]
    op.Plant(lake, sea, [g1, pump], name="Wrong")  # ty: ignore[invalid-argument-type]
    brook.delay(0.75)  # ty: ignore[invalid-argument-type]
    0.04 * brook.flow  # ty: ignore[unsupported-operator]
    lake.start_cost(3)  # ty: ignore[missing-attribute]
    pump.generator(0.9)  # ty: ignore[missing-attribute]
    op.Turbine(flow=(5, 20))  # ty: ignore[missing-argument]
    op.Watercourse([g1])  # ty: ignore[invalid-argument-type]
    op.Reserve([pump], response="30s")  # ty: ignore[invalid-argument-type]
    op.Reserve([g1], response=0.5)  # ty: ignore[invalid-argument-type]


def cases() -> None:
    price = course.price
    course.case(0, 24)  # ty: ignore[missing-argument]
    course.case(0, 24, every=1)  # ty: ignore[invalid-argument-type]
    course.case("2026-01-01", 24, every="1h")  # ty: ignore[invalid-argument-type]
    course.case(0, datetime(2026, 1, 1), every="1h")  # ty: ignore[invalid-argument-type]
    case.continue_from(case.solve(), at=datetime(2026, 1, 1))  # ty: ignore[invalid-argument-type]
    case.expect({price: {9.0, 2.0}})  # ty: ignore[invalid-argument-type]
    case.expect({price: {0.0: "a"}})  # ty: ignore[invalid-argument-type]
    case.expect({prise: 3.0})  # ty: ignore[unresolved-reference]
    case.expect({"price": 3.0})  # ty: ignore[invalid-argument-type]
    case.expect({station.power: 3.0})  # ty: ignore[invalid-argument-type]
    case.expect({price: "3"})  # ty: ignore[invalid-argument-type]
    case.expect({price: 2 * price})  # ty: ignore[unsupported-operator]
    case.observe({lake.inflow: 3.0})  # ty: ignore[invalid-argument-type]
    case.observe({lake.water_value: 3.0})  # ty: ignore[invalid-argument-type]
    case.limit(station.power <= 3)  # ty: ignore[too-many-positional-arguments]
    case.limit(cap=3.0)  # ty: ignore[invalid-argument-type]
    case.simulate({station.power: 3.0})  # ty: ignore[invalid-argument-type]
    case.solve(time_limit=10)  # ty: ignore[invalid-argument-type]
    case.solve(start=course.case(datetime(2026, 1, 1), datetime(2026, 1, 2), every="1h").solve())  # ty: ignore[invalid-argument-type]
    case.solve().limits[station.power]  # ty: ignore[invalid-argument-type]
