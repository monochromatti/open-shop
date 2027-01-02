"""The operator's deadline includes Python preparation."""

from datetime import timedelta
from threading import Event
from time import monotonic

import pytest

import straum as st
from examples import reservoir as example


def test_preparation_cannot_hold_up_the_result(monkeypatch: pytest.MonkeyPatch) -> None:
    lake = st.Reservoir(storage=(0, 1000), level={0: 1, 1000: 2}, name="Lake")
    course = st.Watercourse([lake])
    case = course.case(0, 1, every="1h").observe({lake.storage: 500})
    finished = Event()
    original = case._for_core

    def delayed(c: st.Case[float]):
        assert c is case
        finished.wait(5)
        return original()

    monkeypatch.setattr(st.Case, "_for_core", delayed)
    start = monotonic()
    try:
        with pytest.raises(st.NoSolutionError, match="time limit") as caught:
            case.solve(time_limit="20ms", absolute_gap=1)
        assert caught.value.out_of_time and caught.value.nearest is None
        assert monotonic() - start < 0.5
    finally:
        finished.set()


def test_invalid_budget_is_not_a_failed_search() -> None:
    case = st.Watercourse([]).case(0, 1, every="1h")
    with pytest.raises(st.InputError, match="time limit"):
        case.solve(time_limit="0s")


def test_deadline_returns_a_verified_incumbent_without_a_certificate() -> None:
    valley = example.valley
    case = (
        valley.case(example.start, example.start + timedelta(days=7), every="15m")
        .observe({valley.lake.level: 100.0})
        .expect(
            {
                valley.price: [price for price in example.prices * 7 for _ in range(4)],
                valley.lake.inflow: 0.5,
                valley.lake.water_value: 0.009,
            }
        )
    )
    seed = case.simulate({valley.g1.flow: 0.0})
    assert seed.verified
    assert seed.stop_reason is None
    started = monotonic()
    schedule = case.solve(time_limit="1s", absolute_gap=1e-12, start=seed)
    assert monotonic() - started < 1.4
    assert schedule.stop_reason is st.StopReason.TIME_LIMIT
    assert schedule.verified
    assert schedule.objective >= seed.objective - 1e-6
    if (bound := schedule.bound) is not None and bound.absolute_gap is not None:
        assert bound.absolute_gap > 1e-12
    assert case.simulate({valley.g1.flow: schedule[valley.g1.flow]}).verified


def test_proven_infeasibility_is_not_a_deadline() -> None:
    case = example.base.limit(
        full=example.valley.lake.storage.at(example.start + timedelta(hours=2)) >= 4e6
    )
    with pytest.raises(st.InfeasibleError):
        case.solve(time_limit="10s")
