import pytest

from geo_synapse.geo import _parse_geo_contributor


@pytest.mark.parametrize("raw, expected", [
    ("Iman,,Osman", "Iman Osman"),      # GSE277269
    ("Lai,M,Wu", "Lai M Wu"),           # GSE178989: middle initial
    ("Nancy,,Ratner", "Nancy Ratner"),  # GSE41747
    (" Raymond , , Lo ", "Raymond Lo"),
    ("Consortium", "Consortium"),       # single-part name
    ("", ""),
])
def test_parse_geo_contributor_is_first_middle_last(raw, expected):
    assert _parse_geo_contributor(raw) == expected
