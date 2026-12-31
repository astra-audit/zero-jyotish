"""Streaming Astro-Databank XML parser with strict Rodden AA & DMS validation."""

from __future__ import annotations

import hashlib
import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple

DAYS_PER_TROPICAL_YEAR = 365.24219878
DAYS_PER_JULIAN_YEAR = 365.25

CAT_DEATH = "Death"
CAT_MARRIAGE = "Marriage"
CAT_DIVORCE = "Divorce"
CAT_CHILDBIRTH = "ChildBirth"
CAT_CAREER = "Career"
CAT_HEALTH_CRISIS = "HealthCrisis"

ALL_CATEGORIES: Tuple[str, ...] = (
    CAT_DEATH,
    CAT_MARRIAGE,
    CAT_DIVORCE,
    CAT_CHILDBIRTH,
    CAT_CAREER,
    CAT_HEALTH_CRISIS,
)

TASK_A_CATEGORIES: Tuple[str, ...] = (
    CAT_DEATH,
    CAT_MARRIAGE,
    CAT_CHILDBIRTH,
    CAT_CAREER,
)

SEVCODE_CATEGORY_MAP: Dict[str, str] = {
    "Death, Cause unspecified": CAT_DEATH,
    "Death by Disease": CAT_DEATH,
    "Death by Heart Attack": CAT_DEATH,
    "Death by Accident": CAT_DEATH,
    "Death by Homicide": CAT_DEATH,
    "Death by Suicide": CAT_DEATH,
    "Other Death": CAT_DEATH,
    "Death by War or Terrorism": CAT_DEATH,
    "Death by Execution": CAT_DEATH,
    "Death, Mysterious": CAT_DEATH,
    "Relationship : Marriage": CAT_MARRIAGE,
    "Relationship : Divorce dates": CAT_DIVORCE,
    "Work : Prize": CAT_CAREER,
    "Work : Gain social status": CAT_CAREER,
    "Work : New Job": CAT_CAREER,
    "Health : Medical procedure": CAT_HEALTH_CRISIS,
    "Health : Accident (Non-fatal)": CAT_HEALTH_CRISIS,
    "Health : Medical diagnosis": CAT_HEALTH_CRISIS,
    "Health : Acute illness": CAT_HEALTH_CRISIS,
    "Health : Job related injury": CAT_HEALTH_CRISIS,
    "Health : Violent trauma": CAT_HEALTH_CRISIS,
    "Health : Decumbiture": CAT_HEALTH_CRISIS,
}

_CHILD_BIRTH_RE = re.compile(r"born:\s*(\d{4})/(\d{1,2})/(\d{1,2})", re.IGNORECASE)

@dataclass(frozen=True)
class DatedEvent:
    event_type: str
    sevcode: str
    date_utc: datetime

@dataclass
class BirthChart:
    chart_id: str
    name: str
    gender: str
    rodden_rating: str
    birth_utc: datetime
    birth_jd: float
    lat: float
    lon: float
    minute_mod5_nonzero: bool
    sbtime_raw: str = ""
    events: List[DatedEvent] = field(default_factory=list)

@dataclass
class DatasetFunnel:
    total_entries: int = 0
    aa_entries: int = 0
    invalid_coords_or_jd: int = 0
    dropped_time_unknown: int = 0
    dropped_pre_1800: int = 0
    total_xml_events: int = 0
    dropped_undated_event: int = 0
    dropped_unmapped_tag: int = 0
    dropped_duplicate: int = 0
    dropped_future_or_bad_age: int = 0
    dropped_adopted_child: int = 0
    dropped_posthumous_event: int = 0
    dropped_real_sanity_bounds: int = 0
    dropped_real_sanity_by_type: Dict[str, int] = field(
        default_factory=lambda: {c: 0 for c in ALL_CATEGORIES}
    )
    accepted_charts: int = 0
    accepted_events_by_type: Dict[str, int] = field(
        default_factory=lambda: {c: 0 for c in ALL_CATEGORIES}
    )

@dataclass
class NatalExtractionCounts:
    total_xml_entries: int = 0
    total_aa: int = 0
    dropped_pre_1800: int = 0
    dropped_invalid_coords: int = 0
    dropped_invalid_jd: int = 0
    dropped_time_unknown: int = 0
    valid_aa: int = 0
    gender_m: int = 0
    gender_f: int = 0
    gender_unknown: int = 0
    minute_mod5_nonzero: int = 0

def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def validate_dataset_path(path: str | Path) -> None:
    if "vedastro" in str(path).lower():
        raise ValueError(f"Dataset '{path}' is quarantined and rejected.")

def parse_coord(raw: str) -> float:
    """Strictly parse DDMM or DDMMSS DMS coordinate strings with bounds checks."""
    s = (raw or "").strip().lower()
    if not s:
        raise ValueError("empty coordinate")
    split_idx = -1
    direction = ""
    for i, ch in enumerate(s):
        if ch in ("n", "s", "e", "w"):
            split_idx = i
            direction = ch
            break
    if split_idx == -1:
        raise ValueError(f"invalid coordinate format: {raw!r}")
    deg_str = s[:split_idx]
    if not deg_str:
        raise ValueError(f"missing degrees in coordinate: {raw!r}")
    deg = float(deg_str)
    tail = s[split_idx + 1 :]
    if len(tail) == 0:
        minutes = 0.0
        seconds = 0.0
    elif len(tail) in (1, 2):
        minutes = float(tail)
        seconds = 0.0
    elif len(tail) == 4:
        minutes = float(tail[:2])
        seconds = float(tail[2:])
    else:
        raise ValueError(f"invalid DMS tail length {len(tail)} in {raw!r}")
    if minutes < 0 or minutes >= 60 or seconds < 0 or seconds >= 60:
        raise ValueError(f"minutes/seconds out of range in {raw!r}")
    val = deg + (minutes / 60.0) + (seconds / 3600.0)
    if direction in ("s", "w"):
        val = -val
    if direction in ("n", "s") and abs(val) > 90.0:
        raise ValueError(f"latitude out of bounds: {val:.6f}")
    if direction in ("e", "w") and abs(val) > 180.0:
        raise ValueError(f"longitude out of bounds: {val:.6f}")
    return val

def jd_to_utc(jd: float) -> datetime:
    """Convert Julian Day (UT) to UTC datetime using round-to-nearest second."""
    total_sec = (jd - 2440587.5) * 86400.0
    rounded_sec = int(round(total_sec))
    return datetime.fromtimestamp(rounded_sec, tz=timezone.utc)

def parse_birth_jd_and_utc(jd_str: str) -> Tuple[float, datetime]:
    jd = float((jd_str or "").strip())
    if jd <= 0 or math.isnan(jd) or math.isinf(jd):
        raise ValueError(f"invalid jd_ut: {jd}")
    return jd, jd_to_utc(jd)

def parse_gender(raw: Optional[str]) -> str:
    g = (raw or "").strip().upper()
    if g == "M":
        return "M"
    if g == "F":
        return "F"
    return "unknown"

def parse_clock_minute_mod5_nonzero(raw: str, fallback: datetime) -> bool:
    s = (raw or "").strip()
    if ":" in s:
        rest = s.split(":", 1)[1]
        digits = []
        for ch in rest:
            if ch.isdigit():
                digits.append(ch)
            else:
                break
        if digits:
            return (int("".join(digits)) % 5) != 0
    return (fallback.minute % 5) != 0

def _valid_calendar_date(y: int, m: int, d: int) -> Optional[datetime]:
    if y < 1500 or m < 1 or m > 12 or d < 1 or d > 31:
        return None
    try:
        return datetime(y, m, d, 12, 0, 0, tzinfo=timezone.utc)
    except ValueError:
        return None

def _parse_event_date(sbdate_elem: Optional[ET.Element]) -> Optional[datetime]:
    if sbdate_elem is None:
        return None
    try:
        y = int(sbdate_elem.attrib.get("iyear", "0") or 0)
        m = int(sbdate_elem.attrib.get("imonth", "0") or 0)
        d = int(sbdate_elem.attrib.get("iday", "0") or 0)
    except ValueError:
        y = m = d = 0
    if y > 0 and m > 0 and d > 0:
        return _valid_calendar_date(y, m, d)
    val = (sbdate_elem.text or "").strip()
    if len(val) >= 8:
        val = val.rstrip("jg")
        parts = val.split("/")
        if len(parts) == 3:
            try:
                return _valid_calendar_date(int(parts[0]), int(parts[1]), int(parts[2]))
            except ValueError:
                return None
    return None

def _parse_child_birth_date(rel_text: str) -> Optional[datetime]:
    match = _CHILD_BIRTH_RE.search(rel_text or "")
    if not match:
        return None
    return _valid_calendar_date(int(match.group(1)), int(match.group(2)), int(match.group(3)))

def real_event_within_sanity_bounds(cat: str, age_years: float) -> bool:
    if cat == CAT_DEATH:
        return 0.0 < age_years <= 125.0
    if cat in (CAT_MARRIAGE, CAT_DIVORCE, CAT_CAREER):
        return 14.0 <= age_years <= 100.0
    if cat == CAT_CHILDBIRTH:
        return 14.0 <= age_years <= 55.0
    if cat == CAT_HEALTH_CRISIS:
        return 0.0 < age_years <= 100.0
    return False

def diff_days(a: datetime, b: datetime) -> float:
    return (a - b).total_seconds() / 86400.0

def _is_time_unknown(sbtime: ET.Element) -> bool:
    return sbtime.attrib.get("time_unknown", "").strip().lower() in ("1", "yes", "true")

def load_aa_charts(xml_path: str | Path) -> Tuple[List[BirthChart], DatasetFunnel, datetime]:
    """Stream Astro-Databank XML returning validated AA charts with mapped events, funnel, and T_cutoff."""
    validate_dataset_path(xml_path)
    funnel = DatasetFunnel()
    pending: List[Tuple[BirthChart, List[Tuple[str, str, datetime]]]] = []
    max_event_date: Optional[datetime] = None

    for _ev, elem in ET.iterparse(str(xml_path), events=("end",)):
        if elem.tag != "adb_entry":
            continue
        funnel.total_entries += 1
        pub = elem.find("public_data")
        if pub is None:
            funnel.invalid_coords_or_jd += 1
            elem.clear()
            continue

        rating = (pub.findtext("roddenrating") or "").strip()
        if rating.upper() != "AA":
            elem.clear()
            continue
        funnel.aa_entries += 1

        bdata = pub.find("bdata")
        place = bdata.find("place") if bdata is not None else None
        sbtime = bdata.find("sbtime") if bdata is not None else None
        if place is None or sbtime is None:
            funnel.invalid_coords_or_jd += 1
            elem.clear()
            continue

        if _is_time_unknown(sbtime):
            funnel.dropped_time_unknown += 1
            elem.clear()
            continue

        try:
            lat = parse_coord(place.attrib.get("slati", ""))
            lon = parse_coord(place.attrib.get("slong", ""))
            jd, birth_utc = parse_birth_jd_and_utc(sbtime.attrib.get("jd_ut", ""))
        except (ValueError, TypeError):
            funnel.invalid_coords_or_jd += 1
            elem.clear()
            continue

        if abs(lat) > 90.0 or abs(lon) > 180.0:
            funnel.invalid_coords_or_jd += 1
            elem.clear()
            continue
        if birth_utc.year < 1800:
            funnel.dropped_pre_1800 += 1
            elem.clear()
            continue

        sbtime_raw = (sbtime.text or "").strip()
        bc = BirthChart(
            chart_id=(elem.attrib.get("adb_id") or "").strip(),
            name=(pub.findtext("name") or "").strip(),
            gender=parse_gender(pub.findtext("gender")),
            rodden_rating=rating,
            birth_utc=birth_utc,
            birth_jd=jd,
            lat=lat,
            lon=lon,
            minute_mod5_nonzero=parse_clock_minute_mod5_nonzero(sbtime_raw, birth_utc),
            sbtime_raw=sbtime_raw,
        )

        res_data = elem.find("research_data")
        if res_data is None:
            elem.clear()
            continue

        evs: List[Tuple[str, str, datetime]] = []
        events_node = res_data.find("events")
        if events_node is not None:
            for ev_el in events_node.findall("event"):
                funnel.total_xml_events += 1
                sev = (ev_el.attrib.get("sevcode") or "").strip()
                if sev == "Family : Adopted a child":
                    funnel.dropped_adopted_child += 1
                    continue
                cat = SEVCODE_CATEGORY_MAP.get(sev)
                if cat is None:
                    funnel.dropped_unmapped_tag += 1
                    continue
                ev_data = ev_el.find("event_data")
                sbdate = ev_data.find("sbdate") if ev_data is not None else None
                dt = _parse_event_date(sbdate)
                if dt is None:
                    funnel.dropped_undated_event += 1
                    continue
                if dt <= birth_utc:
                    funnel.dropped_future_or_bad_age += 1
                    continue
                if max_event_date is None or dt > max_event_date:
                    max_event_date = dt
                evs.append((cat, sev, dt))

        rels_node = res_data.find("relationships")
        if rels_node is not None:
            for rel_el in rels_node.findall("relationship"):
                rel_text = (rel_el.text or "").strip()
                if "parent->child relationship" not in rel_text.lower():
                    continue
                funnel.total_xml_events += 1
                dt = _parse_child_birth_date(rel_text)
                if dt is None:
                    funnel.dropped_undated_event += 1
                    continue
                if dt <= birth_utc:
                    funnel.dropped_future_or_bad_age += 1
                    continue
                if max_event_date is None or dt > max_event_date:
                    max_event_date = dt
                evs.append((CAT_CHILDBIRTH, "parent->child relationship", dt))

        if evs:
            pending.append((bc, evs))
        elem.clear()

    if max_event_date is None:
        raise ValueError("No valid event dates found in XML")
    t_cutoff = datetime(
        max_event_date.year, max_event_date.month, max_event_date.day, 0, 0, 0, tzinfo=timezone.utc
    )

    cutoff_end = datetime(t_cutoff.year, t_cutoff.month, t_cutoff.day, 23, 59, 59, tzinfo=timezone.utc)
    charts: List[BirthChart] = []

    for bc, raw_evs in pending:
        sane: List[Tuple[str, str, datetime]] = []
        real_death: Optional[datetime] = None
        for cat, sev, dt in raw_evs:
            if dt > cutoff_end:
                funnel.dropped_future_or_bad_age += 1
                continue
            age_years = diff_days(dt, bc.birth_utc) / DAYS_PER_TROPICAL_YEAR
            if not real_event_within_sanity_bounds(cat, age_years):
                funnel.dropped_real_sanity_bounds += 1
                funnel.dropped_real_sanity_by_type[cat] += 1
                continue
            if cat == CAT_DEATH:
                if real_death is None or dt < real_death:
                    real_death = dt
            sane.append((cat, sev, dt))

        seen = set()
        deduped: List[DatedEvent] = []
        for cat, sev, dt in sane:
            if cat != CAT_DEATH and real_death is not None and dt > real_death:
                funnel.dropped_posthumous_event += 1
                continue
            key = (bc.chart_id, cat, dt.strftime("%Y-%m-%d"))
            if key in seen:
                funnel.dropped_duplicate += 1
                continue
            seen.add(key)
            deduped.append(DatedEvent(event_type=cat, sevcode=sev, date_utc=dt))
            funnel.accepted_events_by_type[cat] += 1

        if deduped:
            bc.events = deduped
            charts.append(bc)

    funnel.accepted_charts = len(charts)
    return charts, funnel, t_cutoff

def load_all_aa_natal_cases(xml_path: str | Path) -> Tuple[List[BirthChart], NatalExtractionCounts]:
    """Stream Astro-Databank XML returning ALL valid Rodden AA charts (birthYear >= 1800) for Track 2."""
    validate_dataset_path(xml_path)
    counts = NatalExtractionCounts()
    cases: List[BirthChart] = []

    for _ev, elem in ET.iterparse(str(xml_path), events=("end",)):
        if elem.tag != "adb_entry":
            continue
        counts.total_xml_entries += 1
        pub = elem.find("public_data")
        if pub is None:
            elem.clear()
            continue

        rating = (pub.findtext("roddenrating") or "").strip()
        if rating.upper() != "AA":
            elem.clear()
            continue
        counts.total_aa += 1

        bdata = pub.find("bdata")
        place = bdata.find("place") if bdata is not None else None
        sbtime = bdata.find("sbtime") if bdata is not None else None
        if place is None or sbtime is None:
            counts.dropped_invalid_coords += 1
            elem.clear()
            continue

        if _is_time_unknown(sbtime):
            counts.dropped_time_unknown += 1
            elem.clear()
            continue

        try:
            lat = parse_coord(place.attrib.get("slati", ""))
            lon = parse_coord(place.attrib.get("slong", ""))
        except (ValueError, TypeError):
            counts.dropped_invalid_coords += 1
            elem.clear()
            continue
        if abs(lat) > 90.0 or abs(lon) > 180.0:
            counts.dropped_invalid_coords += 1
            elem.clear()
            continue

        try:
            jd, birth_utc = parse_birth_jd_and_utc(sbtime.attrib.get("jd_ut", ""))
        except (ValueError, TypeError):
            counts.dropped_invalid_jd += 1
            elem.clear()
            continue

        if birth_utc.year < 1800:
            counts.dropped_pre_1800 += 1
            elem.clear()
            continue

        gender = parse_gender(pub.findtext("gender"))
        if gender == "M":
            counts.gender_m += 1
        elif gender == "F":
            counts.gender_f += 1
        else:
            counts.gender_unknown += 1

        sbtime_raw = (sbtime.text or "").strip()
        mod5 = parse_clock_minute_mod5_nonzero(sbtime_raw, birth_utc)
        if mod5:
            counts.minute_mod5_nonzero += 1

        counts.valid_aa += 1
        cases.append(
            BirthChart(
                chart_id=(elem.attrib.get("adb_id") or "").strip(),
                name=(pub.findtext("name") or "").strip(),
                gender=gender,
                rodden_rating=rating,
                birth_utc=birth_utc,
                birth_jd=jd,
                lat=lat,
                lon=lon,
                minute_mod5_nonzero=mod5,
                sbtime_raw=sbtime_raw,
            )
        )
        elem.clear()

    return cases, counts
