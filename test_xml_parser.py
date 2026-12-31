"""Unit tests for Astro-Databank XML parser, coordinate bounds, JD conversion, and event date suffixes."""

from __future__ import annotations

import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import pytest

from src import xml_parser as xp


def _make_adb_entry(
    adb_id: str,
    rating: str = "AA",
    slati: str = "40n43",
    slong: str = "74w00",
    jd_ut: str = "2440587.5",
    time_unknown: str | None = None,
    sbtime_text: str = "12:00",
    event_date_text: str | None = None,
    event_sevcode: str = "Death, Cause unspecified",
) -> str:
    tu_attr = f' time_unknown="{time_unknown}"' if time_unknown is not None else ""
    ev_block = ""
    if event_date_text is not None:
        ev_block = (
            f'<research_data><events>'
            f'<event sevcode="{event_sevcode}">'
            f'<event_data><sbdate>{event_date_text}</sbdate></event_data>'
            f'</event></events></research_data>'
        )
    return (
        f'<adb_entry adb_id="{adb_id}">'
        f'<public_data>'
        f'<name>Synthetic {adb_id}</name>'
        f'<gender>M</gender>'
        f'<roddenrating>{rating}</roddenrating>'
        f'<bdata>'
        f'<place slati="{slati}" slong="{slong}"/>'
        f'<sbtime jd_ut="{jd_ut}"{tu_attr}>{sbtime_text}</sbtime>'
        f'</bdata>'
        f'</public_data>'
        f'{ev_block}'
        f'</adb_entry>'
    )


def test_parse_coord_formats_and_signs() -> None:
    assert abs(xp.parse_coord("40n43") - (40.0 + 43.0 / 60.0)) < 1e-9
    assert abs(xp.parse_coord("40s30") + 40.5) < 1e-9
    assert abs(xp.parse_coord("74w0018") + (74.0 + 18.0 / 3600.0)) < 1e-9
    assert abs(xp.parse_coord("12e3456") - (12.0 + 34.0 / 60.0 + 56.0 / 3600.0)) < 1e-9
    assert abs(xp.parse_coord("45N") - 45.0) < 1e-9
    assert abs(xp.parse_coord("5e5") - (5.0 + 5.0 / 60.0)) < 1e-9


@pytest.mark.parametrize(
    "bad",
    [
        "",
        "   ",
        "4043",
        "n40",
        "40n60",
        "40n1060",
        "40n123",
        "91n00",
        "181e00",
    ],
)
def test_parse_coord_invalid_bounds_and_formats(bad: str) -> None:
    with pytest.raises(ValueError):
        xp.parse_coord(bad)


def test_jd_to_utc_and_validation() -> None:
    epoch = xp.jd_to_utc(2440587.5)
    assert epoch == datetime(1970, 1, 1, 0, 0, 0, tzinfo=timezone.utc)

    rounded = xp.jd_to_utc(2440587.5 + 0.6 / 86400.0)
    assert rounded == datetime(1970, 1, 1, 0, 0, 1, tzinfo=timezone.utc)

    for bad in ("", "0", "-10", "nan", "inf", "-inf", "abc"):
        with pytest.raises(ValueError):
            xp.parse_birth_jd_and_utc(bad)


def test_event_date_jg_suffix_and_attributes() -> None:
    el_jg = ET.fromstring("<sbdate>1995/07/14jg</sbdate>")
    assert xp._parse_event_date(el_jg) == datetime(1995, 7, 14, 12, 0, 0, tzinfo=timezone.utc)

    el_j = ET.fromstring("<sbdate>1900/02/03j</sbdate>")
    assert xp._parse_event_date(el_j) == datetime(1900, 2, 3, 12, 0, 0, tzinfo=timezone.utc)

    el_g = ET.fromstring("<sbdate>2001/11/09g</sbdate>")
    assert xp._parse_event_date(el_g) == datetime(2001, 11, 9, 12, 0, 0, tzinfo=timezone.utc)

    el_attr = ET.fromstring('<sbdate iyear="2005" imonth="04" iday="20">1999/01/01jg</sbdate>')
    assert xp._parse_event_date(el_attr) == datetime(2005, 4, 20, 12, 0, 0, tzinfo=timezone.utc)

    assert xp._parse_event_date(ET.fromstring("<sbdate>bad</sbdate>")) is None


def test_time_unknown_filtered_in_both_loaders(tmp_path: Path) -> None:
    xml_doc = (
        "<astrodatabank>"
        + _make_adb_entry("1", time_unknown="0", event_date_text="2010/05/01jg")
        + _make_adb_entry("2", time_unknown="1", event_date_text="2012/06/01jg")
        + _make_adb_entry("5", time_unknown="yes", event_date_text="2013/06/01")
        + _make_adb_entry("3", time_unknown=None, event_date_text="2015/07/01")
        + _make_adb_entry("4", rating="A", time_unknown="0", event_date_text="2010/05/01")
        + "</astrodatabank>"
    )
    p = tmp_path / "sample.xml"
    p.write_text(xml_doc, encoding="utf-8")

    cases, counts = xp.load_all_aa_natal_cases(p)
    assert counts.total_aa == 4
    assert counts.dropped_time_unknown == 2
    assert counts.valid_aa == 2
    assert [c.chart_id for c in cases] == ["1", "3"]

    charts, funnel, _cutoff = xp.load_aa_charts(p)
    assert funnel.aa_entries == 4
    assert funnel.dropped_time_unknown == 2
    assert funnel.accepted_charts == 2
    assert [c.chart_id for c in charts] == ["1", "3"]
