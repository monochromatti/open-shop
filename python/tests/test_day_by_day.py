"""The cuts that value water at the end of a day."""

import pytest

from examples.day_by_day import STATES, least_concave, mean_days, tomorrow, worth


def test_cuts_follow_a_concave_income_and_bridge_a_dent() -> None:
    pond = [0.0, 1e6, 2e6, 4e6]
    income = [0.0, 10_000.0, 18_000.0, 20_000.0]
    cuts = least_concave(pond, income)
    assert [worth(cuts, x) for x in pond] == pytest.approx(income)
    assert worth(cuts, 3e6) == pytest.approx(19_000)
    # A concave function cannot follow a sample below the line between its neighbours.
    cuts = least_concave(pond, [0.0, 5_000.0, 18_000.0, 20_000.0])
    assert [worth(cuts, x) for x in pond] == pytest.approx([0, 9_000, 18_000, 20_000])


def test_the_mean_forecast_follows_the_probabilities() -> None:
    for state in STATES:
        assert sum(tomorrow(state).values()) == pytest.approx(1)
    after_first_day = {s.flood for s in tomorrow(STATES[1])}
    assert after_first_day == {2}
    # 40 m³/s of flood with a probability of 12%, above 4 m³/s.
    assert mean_days(STATES[0], 1)[0].inflow[0] == pytest.approx(4 + 0.12 * 40)
