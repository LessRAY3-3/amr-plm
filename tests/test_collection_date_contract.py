"""Ranges must not silently become a precise year through a second field."""
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from amr_contract import collection_year  # noqa: E402


@pytest.mark.parametrize("year,date,expected", [
    ("2010", "2010-2012", ""),
    ("1996", "2012-2014", ""),
    ("2016", "2005-20", ""),
    ("2010", "2011-02-03", ""),
    ("2010", "2010-02-30", ""),
    ("2010", "2010-13", ""),
    ("2010", "2010-02", "2010"),
    ("", "2020-02-29", "2020"),
    ("", "2019-02-29", ""),
    ("2010", "not provided", "2010"),
    (None, "2010-03-04", "2010"),
    ("unknown", "", ""),
    ("2010", "2010", "2010"),
    ("2010", "approximately 2010", ""),
])
def test_conservative_collection_year(year, date, expected):
    assert collection_year({"collection_year": year, "collection_date": date}) == expected
