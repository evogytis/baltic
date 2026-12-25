import datetime as dt

import pytest

from baltic import bt_utils


def test_decimal_to_calendar_date_docstring_example():
    assert bt_utils.decimal_to_calendar_date(2020.5) == "2020-07-02"


@pytest.mark.parametrize("date", ["2022-01-02", "2019-03-10", "2020-02-29", "2021-12-31"])
def test_decimal_to_calendar_date_inverts_calendar_to_decimal_date(date):
    decimal = bt_utils.calendar_to_decimal_date(date)
    assert bt_utils.decimal_to_calendar_date(decimal) == date


def test_decimal_date_round_trip_every_day():
    day = dt.date(2019, 1, 1)
    wrong = []
    while day < dt.date(2023, 1, 1):
        date = day.strftime("%Y-%m-%d")
        if bt_utils.decimal_to_calendar_date(bt_utils.calendar_to_decimal_date(date)) != date:
            wrong.append(date)
        day += dt.timedelta(days=1)
    assert wrong == []
