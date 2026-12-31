"""Pure-Python Swiss Ephemeris wrapper implementing canonical classical Jyotish rules.

Coordinate canon:
- Ayanamsha: True Chitra Paksha (swe.SIDM_TRUE_CITRA, 180 deg Spica)
- Frame: Geocentric Apparent Sidereal (NO topocentric, NO truepos)
- Lunar Node: True Node (swe.TRUE_NODE); Ketu = (Rahu + 180 deg) % 360
- Houses: Whole Sign ('W')
- Sunrise/Sunset: Apparent with refraction (atpress=1013.25 hPa, attemp=15.0 C)
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import swisseph as swe

DASHAYEAR_SIDEREAL = 365.25636
DASHAYEAR_SAVANA = 360.0

DEFAULT_ATPRESS_HPA = 1013.25
DEFAULT_ATTEMP_C = 15.0
BORDER_TOLERANCE_SEC = 2.0

SUNRISE_DISC_CENTER_REFR = "disc_center_refr"
SUNRISE_UPPER_LIMB_REFR = "upper_limb_refr"
SUNRISE_UPPER_LIMB_NO_REFR = "upper_limb_no_refraction"

SIGN_NAMES: Tuple[str, ...] = (
    "",
    "Aries",
    "Taurus",
    "Gemini",
    "Cancer",
    "Leo",
    "Virgo",
    "Libra",
    "Scorpio",
    "Sagittarius",
    "Capricorn",
    "Aquarius",
    "Pisces",
)

NAKSHATRA_NAMES: Tuple[str, ...] = (
    "",
    "Ashwini",
    "Bharani",
    "Krittika",
    "Rohini",
    "Mrigashirsha",
    "Ardra",
    "Punarvasu",
    "Pushya",
    "Ashlesha",
    "Magha",
    "Purva Phalguni",
    "Uttara Phalguni",
    "Hasta",
    "Chitra",
    "Swati",
    "Vishakha",
    "Anuradha",
    "Jyeshtha",
    "Mula",
    "Purva Ashadha",
    "Uttara Ashadha",
    "Shravana",
    "Dhanishtha",
    "Shatabhisha",
    "Purva Bhadrapada",
    "Uttara Bhadrapada",
    "Revati",
)

CLASSICAL_PLANETS: Tuple[str, ...] = (
    "Sun",
    "Moon",
    "Mars",
    "Mercury",
    "Jupiter",
    "Venus",
    "Saturn",
    "Rahu",
    "Ketu",
)

PLANET_SHORT: Dict[str, str] = {
    "Sun": "sun",
    "Moon": "moon",
    "Mars": "mars",
    "Mercury": "mer",
    "Jupiter": "jup",
    "Venus": "ven",
    "Saturn": "sat",
    "Rahu": "rahu",
    "Ketu": "ketu",
}

PLANET_ID_MAP: Dict[str, int] = {
    "Sun": 1,
    "Moon": 2,
    "Mars": 3,
    "Mercury": 4,
    "Jupiter": 5,
    "Venus": 6,
    "Saturn": 7,
    "Rahu": 8,
    "Ketu": 9,
}

_SWE_PLANET_MAP: Dict[str, int] = {
    "Sun": swe.SUN,
    "Moon": swe.MOON,
    "Mars": swe.MARS,
    "Mercury": swe.MERCURY,
    "Jupiter": swe.JUPITER,
    "Venus": swe.VENUS,
    "Saturn": swe.SATURN,
    "Rahu": swe.TRUE_NODE,
}

VIMSHOTTARI_ORDER: Tuple[str, ...] = (
    "Ketu",
    "Venus",
    "Sun",
    "Moon",
    "Mars",
    "Rahu",
    "Jupiter",
    "Saturn",
    "Mercury",
)

VIMSHOTTARI_YEARS: Tuple[float, ...] = (7.0, 20.0, 6.0, 10.0, 7.0, 18.0, 16.0, 19.0, 17.0)

SIGN_LORD: Dict[int, str] = {
    1: "Mars",
    2: "Venus",
    3: "Mercury",
    4: "Moon",
    5: "Sun",
    6: "Mercury",
    7: "Venus",
    8: "Mars",
    9: "Jupiter",
    10: "Saturn",
    11: "Saturn",
    12: "Jupiter",
}

WEEKDAY_NAMES: Tuple[str, ...] = (
    "Sunday",
    "Monday",
    "Tuesday",
    "Wednesday",
    "Thursday",
    "Friday",
    "Saturday",
)

_BASE_TATTVAS: Tuple[str, ...] = ("Prithvi", "Apas", "Tejas", "Vayu", "Akasha")
_SIDDHANTA_WEIGHT_MIN: Dict[str, float] = {
    "Prithvi": 6.0,
    "Apas": 12.0,
    "Tejas": 18.0,
    "Vayu": 24.0,
    "Akasha": 30.0,
}

_EPHE_FLAG: int = swe.FLG_SWIEPH
_EPHE_MODE_NAME: str = "SWIEPH"
_SID_MODE: int = swe.SIDM_TRUE_CITRA
_NODE_MODE: int = swe.TRUE_NODE

def set_astro_modes(sid_mode: int = swe.SIDM_TRUE_CITRA, node_mode: int = swe.TRUE_NODE) -> None:
    global _SID_MODE, _NODE_MODE
    _SID_MODE = int(sid_mode)
    _NODE_MODE = int(node_mode)
    swe.set_sid_mode(_SID_MODE, 0, 0)

def get_sid_mode() -> int:
    return _SID_MODE

def get_node_mode() -> int:
    return _NODE_MODE

def init_ephe(
    ephe_path: Optional[str | Path] = None,
    allow_moshier: bool = False,
    sid_mode: int = swe.SIDM_TRUE_CITRA,
    node_mode: int = swe.TRUE_NODE,
) -> str:
    global _EPHE_FLAG, _EPHE_MODE_NAME
    set_astro_modes(sid_mode=sid_mode, node_mode=node_mode)
    if ephe_path is not None:
        p = Path(ephe_path)
        if p.is_dir() and any(p.glob("*.se1")):
            swe.set_ephe_path(str(p))
            _EPHE_FLAG = swe.FLG_SWIEPH
            _EPHE_MODE_NAME = "SWIEPH"
            return _EPHE_MODE_NAME
        if not allow_moshier:
            raise FileNotFoundError(
                f"No Swiss Ephemeris .se1 files found in '{p}'. Supply valid .se1 files or pass allow_moshier=True."
            )
        warnings.warn(
            f"No Swiss Ephemeris .se1 files found in '{p}'; using Moshier (FLG_MOSEPH) because allow_moshier=True.",
            RuntimeWarning,
            stacklevel=2,
        )
    else:
        if not allow_moshier:
            raise FileNotFoundError(
                "No ephemeris directory supplied. Supply a directory containing .se1 files or pass allow_moshier=True."
            )
        warnings.warn(
            "No --ephe directory supplied; using Moshier (FLG_MOSEPH) because allow_moshier=True.",
            RuntimeWarning,
            stacklevel=2,
        )
    _EPHE_FLAG = swe.FLG_MOSEPH
    _EPHE_MODE_NAME = "MOSEPH"
    return _EPHE_MODE_NAME

def get_ephe_mode() -> str:
    return _EPHE_MODE_NAME

def close_ephe() -> None:
    swe.close()

def norm_deg(deg: float) -> float:
    d = math.fmod(deg, 360.0)
    if d < 0.0:
        d += 360.0
    return d

def calc_julian_day(dt_utc: datetime) -> float:
    u = dt_utc.astimezone(timezone.utc)
    hour = u.hour + u.minute / 60.0 + (u.second + u.microsecond / 1e6) / 3600.0
    return float(swe.julday(u.year, u.month, u.day, hour, swe.GREG_CAL))

def jd_to_utc(jd: float) -> datetime:
    total_sec = (jd - 2440587.5) * 86400.0
    return datetime.fromtimestamp(int(round(total_sec)), tz=timezone.utc)

def lmt_weekday_sun0(dt_utc: datetime, lon: float) -> int:
    """Return LMT weekday with Sunday=0 .. Saturday=6."""
    offset_sec = int(round(lon * 240.0))
    lmt_dt = dt_utc + timedelta(seconds=offset_sec)
    return (lmt_dt.weekday() + 1) % 7

def lon_to_sign(lon: float) -> int:
    s = int(math.floor(norm_deg(lon) / 30.0)) + 1
    return max(1, min(12, s))

def deg_in_sign(planet: str, lon: float) -> float:
    d = math.fmod(norm_deg(lon), 30.0)
    if planet in ("Rahu", "Ketu"):
        return 30.0 - d
    return d

def house_to_sign(lagna_sign: int, house: int) -> int:
    return ((lagna_sign - 1 + house - 1) % 12) + 1

def sign_to_house(lagna_sign: int, target_sign: int) -> int:
    return ((target_sign - lagna_sign + 12) % 12) + 1

def get_ayanamsha_ut(jd: float) -> float:
    return float(swe.get_ayanamsa_ut(jd))

def calculate_planet(jd: float, planet: str) -> Tuple[float, float, float]:
    """Compute Geocentric Apparent Sidereal (longitude, latitude, speed)."""
    if planet == "Ketu":
        r_lon, r_lat, r_spd = calculate_planet(jd, "Rahu")
        return norm_deg(r_lon + 180.0), -r_lat, r_spd
    swe_id = _NODE_MODE if planet == "Rahu" else _SWE_PLANET_MAP.get(planet)
    if swe_id is None:
        raise ValueError(f"Invalid classical planet: {planet!r}")
    flags = _EPHE_FLAG | swe.FLG_SIDEREAL | swe.FLG_SPEED
    xx, _ret = swe.calc_ut(jd, swe_id, flags)
    return norm_deg(float(xx[0])), float(xx[1]), float(xx[3])

def calculate_lagna(jd: float, lat: float, lon: float) -> float:
    """Compute Geocentric Apparent Sidereal Ascendant using Whole Sign ('W')."""
    _cusps, ascmc = swe.houses_ex(jd, lat, lon, b"W", swe.FLG_SIDEREAL)
    return norm_deg(float(ascmc[0]))

def calculate_nakshatra(lon: float) -> Tuple[int, str, int, str]:
    """Return (number 1..27, name, pada 1..4, vimshottari_lord)."""
    nl = norm_deg(lon)
    span = 360.0 / 27.0
    idx0 = int(math.floor(nl / span))
    idx0 = max(0, min(26, idx0))
    deg_in_nak = nl - idx0 * span
    pada = int(math.floor(deg_in_nak / (span / 4.0))) + 1
    pada = max(1, min(4, pada))
    lord = VIMSHOTTARI_ORDER[idx0 % 9]
    return idx0 + 1, NAKSHATRA_NAMES[idx0 + 1], pada, lord

def calculate_varga_sign(lon: float, division: int) -> int:
    """Compute BPHS Varga sign (1..12) for supported divisions."""
    nl = norm_deg(lon)
    sign_num = int(math.floor(nl / 30.0)) + 1
    deg = nl - (sign_num - 1) * 30.0

    def norm_sign(num: int) -> int:
        return ((num - 1) % 12) + 1

    if division == 1:
        return sign_num
    if division == 2:
        if sign_num % 2 != 0:
            return 5 if deg < 15.0 else 4
        return 4 if deg < 15.0 else 5
    if division == 3:
        part = int(math.floor(deg / 10.0))
        return norm_sign(sign_num + part * 4)
    if division == 7:
        start = sign_num if sign_num % 2 != 0 else norm_sign(sign_num + 6)
        part = int(math.floor(deg / (30.0 / 7.0)))
        return norm_sign(start + part)
    if division == 9:
        if sign_num in (1, 5, 9):
            start = 1
        elif sign_num in (2, 6, 10):
            start = 10
        elif sign_num in (3, 7, 11):
            start = 7
        else:
            start = 4
        part = int(math.floor(deg / (30.0 / 9.0)))
        return norm_sign(start + part)
    if division == 10:
        start = sign_num if sign_num % 2 != 0 else norm_sign(sign_num + 8)
        part = int(math.floor(deg / 3.0))
        return norm_sign(start + part)
    if division == 12:
        part = int(math.floor(deg / 2.5))
        return norm_sign(sign_num + part)
    if division == 30:
        if sign_num % 2 != 0:
            if deg < 5.0:
                return 1
            if deg < 10.0:
                return 11
            if deg < 18.0:
                return 9
            if deg < 25.0:
                return 3
            return 7
        else:
            if deg < 5.0:
                return 2
            if deg < 12.0:
                return 6
            if deg < 20.0:
                return 12
            if deg < 25.0:
                return 10
            return 8
    raise ValueError(f"Unsupported varga division: {division}")

def calculate_sunrise_sunset_jd(
    jd: float, lat: float, lon: float, alt: float, mode: str
) -> Tuple[float, float]:
    """Compute next apparent sunrise and sunset JD (UT) after jd."""
    if mode == SUNRISE_DISC_CENTER_REFR:
        rise_rsmi = swe.CALC_RISE | swe.BIT_DISC_CENTER
        set_rsmi = swe.CALC_SET | swe.BIT_DISC_CENTER
        atpress = DEFAULT_ATPRESS_HPA
        attemp = DEFAULT_ATTEMP_C
    elif mode == SUNRISE_UPPER_LIMB_REFR:
        rise_rsmi = swe.CALC_RISE
        set_rsmi = swe.CALC_SET
        atpress = DEFAULT_ATPRESS_HPA
        attemp = DEFAULT_ATTEMP_C
    elif mode == SUNRISE_UPPER_LIMB_NO_REFR:
        rise_rsmi = swe.CALC_RISE | swe.BIT_NO_REFRACTION
        set_rsmi = swe.CALC_SET | swe.BIT_NO_REFRACTION
        atpress = 0.0
        attemp = 0.0
    else:
        raise ValueError(f"Unsupported sunrise mode: {mode!r}")

    geopos = (lon, lat, alt)
    res_r, tret_r = swe.rise_trans(jd, swe.SUN, rise_rsmi, geopos, atpress, attemp, _EPHE_FLAG)
    if res_r < 0:
        raise RuntimeError(f"sunrise ({mode}) failed at lat={lat:.2f}, jd={jd:.4f}")
    res_s, tret_s = swe.rise_trans(jd, swe.SUN, set_rsmi, geopos, atpress, attemp, _EPHE_FLAG)
    if res_s < 0:
        raise RuntimeError(f"sunset ({mode}) failed at lat={lat:.2f}, jd={jd:.4f}")
    return float(tret_r[0]), float(tret_s[0])

@dataclass(frozen=True)
class SunCycle:
    is_day: bool
    mode: str
    prev_sunrise_jd: float
    prev_sunset_jd: float
    next_sunset_jd: float
    next_sunrise_jd: float
    day_dur_days: float
    night_dur_days: float
    vara_sun0: int

def _find_prev_sun_event(
    target_jd: float, lat: float, lon: float, alt: float, want_rise: bool, mode: str
) -> float:
    probe = target_jd - 1.05
    sr, ss = calculate_sunrise_sunset_jd(probe, lat, lon, alt, mode)
    val = sr if want_rise else ss
    for _ in range(4):
        if val < target_jd:
            break
        probe -= 1.0
        sr, ss = calculate_sunrise_sunset_jd(probe, lat, lon, alt, mode)
        val = sr if want_rise else ss
    if val >= target_jd:
        raise RuntimeError(f"failed to bracket previous sun event ({mode}) before JD {target_jd:.6f}")
    for _ in range(5):
        try:
            sr2, ss2 = calculate_sunrise_sunset_jd(val + 0.02, lat, lon, alt, mode)
        except RuntimeError:
            break
        nxt = sr2 if want_rise else ss2
        if nxt <= val or nxt > target_jd:
            break
        val = nxt
    return val

def resolve_sun_cycle(t_jd: float, lat: float, lon: float, alt: float, mode: str) -> SunCycle:
    next_sr, next_ss = calculate_sunrise_sunset_jd(t_jd, lat, lon, alt, mode)
    if next_ss < next_sr:
        prev_sr = _find_prev_sun_event(t_jd, lat, lon, alt, True, mode)
        day_dur = next_ss - prev_sr
        if day_dur <= 0.0 or day_dur >= 1.0:
            raise RuntimeError(f"invalid day duration {day_dur:.6f} days at lat={lat:.2f}")
        vara = lmt_weekday_sun0(jd_to_utc(prev_sr), lon)
        return SunCycle(
            is_day=True,
            mode=mode,
            prev_sunrise_jd=prev_sr,
            prev_sunset_jd=0.0,
            next_sunset_jd=next_ss,
            next_sunrise_jd=0.0,
            day_dur_days=day_dur,
            night_dur_days=0.0,
            vara_sun0=vara,
        )

    prev_ss = _find_prev_sun_event(t_jd, lat, lon, alt, False, mode)
    prev_sr = _find_prev_sun_event(prev_ss, lat, lon, alt, True, mode)
    night_dur = next_sr - prev_ss
    if night_dur <= 0.0 or night_dur >= 1.0:
        raise RuntimeError(f"invalid night duration {night_dur:.6f} days at lat={lat:.2f}")
    vara = lmt_weekday_sun0(jd_to_utc(prev_sr), lon)
    return SunCycle(
        is_day=False,
        mode=mode,
        prev_sunrise_jd=prev_sr,
        prev_sunset_jd=prev_ss,
        next_sunset_jd=0.0,
        next_sunrise_jd=next_sr,
        day_dur_days=0.0,
        night_dur_days=night_dur,
        vara_sun0=vara,
    )

@dataclass(frozen=True)
class PlanetPoint:
    longitude: float
    latitude: float
    speed: float
    is_retrograde: bool
    sign: int
    house: int

@dataclass
class NatalSnapshot:
    birth_utc: datetime
    birth_jd: float
    lat: float
    lon: float
    lagna_lon: float
    lagna_sign: int
    moon_lon: float
    planets: Dict[str, PlanetPoint]
    karaka_by_planet: Dict[str, str]
    planet_by_ck: Dict[str, str]
    scorpio_lord: str
    aquarius_lord: str

def calculate_charakarakas(planets: Dict[str, PlanetPoint]) -> Dict[str, str]:
    ck_planets = ("Sun", "Moon", "Mars", "Mercury", "Jupiter", "Venus", "Saturn", "Rahu")
    items: List[Tuple[float, str]] = []
    for p in ck_planets:
        pt = planets[p]
        d = pt.longitude - (pt.sign - 1) * 30.0
        if p in ("Rahu", "Ketu"):
            d = 30.0 - d
        items.append((d, p))
    items.sort(key=lambda x: x[0], reverse=True)
    labels = ("AK", "AmK", "BK", "MK", "PiK", "PK", "GK", "DK")
    return {p: labels[i] for i, (_d, p) in enumerate(items[: len(labels)])}

def is_direct_chara_group(sign: int) -> bool:
    return sign in (1, 2, 3, 7, 8, 9)

def chara_md_is_direct(lagna_sign: int) -> bool:
    ninth = ((lagna_sign - 1 + 8) % 12) + 1
    return is_direct_chara_group(ninth)

def bphs_dignity(planet: str, lon: float) -> Tuple[str, int]:
    """Canonical BPHS dignity with exact Moolatrikona bounds."""
    sign = lon_to_sign(lon)
    deg = math.fmod(norm_deg(lon), 30.0)
    if planet == "Sun":
        if sign == 1:
            return "uchcha", 5
        if sign == 5:
            return ("moolatrikona", 4) if deg < 20.0 else ("svakshetra", 3)
        if sign == 7:
            return "neecha", 1
    elif planet == "Moon":
        if sign == 2:
            return ("uchcha", 5) if deg < 3.0 else ("moolatrikona", 4)
        if sign == 4:
            return "svakshetra", 3
        if sign == 8:
            return "neecha", 1
    elif planet == "Mars":
        if sign == 10:
            return "uchcha", 5
        if sign == 1:
            return ("moolatrikona", 4) if deg < 12.0 else ("svakshetra", 3)
        if sign == 8:
            return "svakshetra", 3
        if sign == 4:
            return "neecha", 1
    elif planet == "Mercury":
        if sign == 6:
            if deg < 15.0:
                return "uchcha", 5
            if deg < 20.0:
                return "moolatrikona", 4
            return "svakshetra", 3
        if sign == 3:
            return "svakshetra", 3
        if sign == 12:
            return "neecha", 1
    elif planet == "Jupiter":
        if sign == 4:
            return "uchcha", 5
        if sign == 9:
            return ("moolatrikona", 4) if deg < 10.0 else ("svakshetra", 3)
        if sign == 12:
            return "svakshetra", 3
        if sign == 10:
            return "neecha", 1
    elif planet == "Venus":
        if sign == 12:
            return "uchcha", 5
        if sign == 7:
            return ("moolatrikona", 4) if deg < 15.0 else ("svakshetra", 3)
        if sign == 2:
            return "svakshetra", 3
        if sign == 6:
            return "neecha", 1
    elif planet == "Saturn":
        if sign == 7:
            return "uchcha", 5
        if sign == 11:
            return ("moolatrikona", 4) if deg < 20.0 else ("svakshetra", 3)
        if sign == 10:
            return "svakshetra", 3
        if sign == 1:
            return "neecha", 1
    elif planet == "Ketu":
        if sign == 8:
            return "svakshetra", 3
        if sign == 9:
            return "uchcha", 5
        if sign == 3:
            return "neecha", 1
    elif planet == "Rahu":
        if sign == 11:
            return "svakshetra", 3
        if sign == 3:
            return "uchcha", 5
        if sign == 9:
            return "neecha", 1
    return "sama", 2

def dignity_code_by_sign(planet: str, sign: int) -> int:
    """Numeric sign-level dignity code (5=exalted, 3=own, 2=neutral, 1=debilitated)."""
    exalt = {
        "Sun": 1, "Moon": 2, "Mars": 10, "Mercury": 6,
        "Jupiter": 4, "Venus": 12, "Saturn": 7, "Rahu": 3, "Ketu": 9,
    }
    debil = {
        "Sun": 7, "Moon": 8, "Mars": 4, "Mercury": 12,
        "Jupiter": 10, "Venus": 6, "Saturn": 1, "Rahu": 9, "Ketu": 3,
    }
    own = {
        "Sun": (5,), "Moon": (4,), "Mars": (1, 8), "Mercury": (3, 6),
        "Jupiter": (9, 12), "Venus": (2, 7), "Saturn": (10, 11),
        "Rahu": (11,), "Ketu": (8,),
    }
    if exalt.get(planet) == sign:
        return 5
    if sign in own.get(planet, ()):
        return 3
    if debil.get(planet) == sign:
        return 1
    return 2

def resolve_dual_lord_kn_rao(sign: int, planets: Dict[str, PlanetPoint]) -> Tuple[str, str]:
    """K.N. Rao own-sign co-lord exclusion for Scorpio (Mars/Ketu) and Aquarius (Saturn/Rahu)."""
    if sign == 8:
        c1, c2 = "Mars", "Ketu"
    elif sign == 11:
        c1, c2 = "Saturn", "Rahu"
    else:
        w = SIGN_LORD[sign]
        return w, "single_lord"

    c1_in = planets[c1].sign == sign
    c2_in = planets[c2].sign == sign

    def co_occ(lord: str) -> int:
        sg = planets[lord].sign
        return sum(1 for p in CLASSICAL_PLANETS if p not in (c1, c2) and planets[p].sign == sg)

    n1, n2 = co_occ(c1), co_occ(c2)
    d1_str, d1 = bphs_dignity(c1, planets[c1].longitude)
    d2_str, d2 = bphs_dignity(c2, planets[c2].longitude)
    deg1 = deg_in_sign(c1, planets[c1].longitude)
    deg2 = deg_in_sign(c2, planets[c2].longitude)

    if c1_in and c2_in:
        return c1, "both_in_sign (12y)"
    if c1_in and not c2_in:
        return c2, f"kn_rao_exclude_own_sign ({c1} in {SIGN_NAMES[sign]} -> use {c2})"
    if not c1_in and c2_in:
        return c1, f"kn_rao_exclude_own_sign ({c2} in {SIGN_NAMES[sign]} -> use {c1})"
    if n1 != n2:
        w = c1 if n1 > n2 else c2
        return w, f"co_occupancy ({c1}={n1} vs {c2}={n2})"
    if d1 != d2:
        w = c1 if d1 > d2 else c2
        return w, f"bphs_dignity ({c1}={d1_str}[{d1}] vs {c2}={d2_str}[{d2}])"
    if abs(deg1 - deg2) > 1e-9:
        w = c1 if deg1 > deg2 else c2
        return w, f"deg_in_sign ({c1}={deg1:.4f} vs {c2}={deg2:.4f})"
    return c1, "default_tie_c1"

def chara_dasha_years_kn_rao(
    sign: int, planets: Dict[str, PlanetPoint], sco_lord: str, aqu_lord: str
) -> Tuple[float, str]:
    if sign == 8:
        lord = sco_lord
    elif sign == 11:
        lord = aqu_lord
    else:
        lord = SIGN_LORD[sign]
    lord_sign = planets[lord].sign
    if lord_sign == sign:
        return 12.0, lord
    if is_direct_chara_group(sign):
        dist = (lord_sign - sign + 12) % 12
    else:
        dist = (sign - lord_sign + 12) % 12
    return (12.0 if dist <= 0 else float(dist)), lord

@dataclass(frozen=True)
class CharaInterval:
    md_sign: int
    ad_sign: int
    md_years: float
    ad_years: float
    md_lord: str
    ad_lord: str
    md_direct: bool
    ad_direct: bool

def calc_chara_dasha_kn_rao(
    birth_utc: datetime,
    ev_utc: datetime,
    lagna_sign: int,
    planets: Dict[str, PlanetPoint],
    sco_lord: str,
    aqu_lord: str,
    year_days: float = DASHAYEAR_SIDEREAL,
) -> CharaInterval:
    elapsed_years = (ev_utc - birth_utc).total_seconds() / (86400.0 * year_days)
    if elapsed_years < 0.0:
        elapsed_years = 0.0

    md_direct = chara_md_is_direct(lagna_sign)
    step = 1 if md_direct else -1
    curr = 0.0

    for i in range(24):
        md_sign = ((lagna_sign - 1 + i * step) % 12 + 12) % 12 + 1
        dur, md_lord = chara_dasha_years_kn_rao(md_sign, planets, sco_lord, aqu_lord)
        if curr + dur > elapsed_years or i == 23:
            in_md = elapsed_years - curr
            ad_dur = dur / 12.0
            ad_idx = int(math.floor(in_md / ad_dur))
            ad_idx = max(0, min(11, ad_idx))
            ad_direct = is_direct_chara_group(md_sign)
            ad_step = 1 if ad_direct else -1
            ad_sign = ((md_sign - 1 + (ad_idx + 1) * ad_step) % 12 + 12) % 12 + 1
            _, ad_lord = chara_dasha_years_kn_rao(ad_sign, planets, sco_lord, aqu_lord)
            return CharaInterval(
                md_sign=md_sign,
                ad_sign=ad_sign,
                md_years=dur,
                ad_years=ad_dur,
                md_lord=md_lord,
                ad_lord=ad_lord,
                md_direct=md_direct,
                ad_direct=ad_direct,
            )
        curr += dur

    return CharaInterval(
        md_sign=lagna_sign, ad_sign=lagna_sign, md_years=12.0, ad_years=1.0,
        md_lord=SIGN_LORD[lagna_sign], ad_lord=SIGN_LORD[lagna_sign],
        md_direct=md_direct, ad_direct=is_direct_chara_group(lagna_sign),
    )

def calc_vimshottari_md_ad_pad(
    moon_lon: float,
    birth_utc: datetime,
    ev_utc: datetime,
    year_days: float = DASHAYEAR_SIDEREAL,
) -> Tuple[str, str, str]:
    """Canonical Vimshottari MD/AD/PAD with full birth-MD duration offset."""
    nl = norm_deg(moon_lon)
    nak_span = 360.0 / 27.0
    rem = math.fmod(nl, nak_span)
    if rem < 0.0:
        rem += nak_span
    balance_frac = max(0.0, min(1.0, (nak_span - rem) / nak_span))
    seed = int(math.floor(nl / nak_span)) % 9

    elapsed_years = (ev_utc - birth_utc).total_seconds() / (86400.0 * year_days)
    if elapsed_years < 0.0:
        elapsed_years = 0.0

    n = 9
    total_cycle = 120.0
    curr = 0.0
    for i in range(n * 2):
        idx = (seed + i) % n
        full_md = VIMSHOTTARI_YEARS[idx]
        span_md = full_md * balance_frac if i == 0 else full_md
        if curr + span_md > elapsed_years or i == n * 2 - 1:
            md = VIMSHOTTARI_ORDER[idx]
            in_md = elapsed_years - curr
            if i == 0:
                in_md = (full_md - span_md) + in_md
            in_md = max(0.0, min(math.nextafter(full_md, 0.0), in_md))
            curr_ad = 0.0
            for j in range(n):
                ad_idx = (idx + j) % n
                ad_years = (full_md * VIMSHOTTARI_YEARS[ad_idx]) / total_cycle
                if curr_ad + ad_years > in_md or j == n - 1:
                    ad = VIMSHOTTARI_ORDER[ad_idx]
                    in_ad = max(0.0, in_md - curr_ad)
                    curr_pad = 0.0
                    for k in range(n):
                        pad_idx = (ad_idx + k) % n
                        pad_years = (ad_years * VIMSHOTTARI_YEARS[pad_idx]) / total_cycle
                        if curr_pad + pad_years > in_ad or k == n - 1:
                            return md, ad, VIMSHOTTARI_ORDER[pad_idx]
                        curr_pad += pad_years
                    return md, ad, ad
                curr_ad += ad_years
            return md, md, md
        curr += span_md
    p0 = VIMSHOTTARI_ORDER[seed]
    return p0, p0, p0

def rashi_drishti_signs(from_sign: int) -> Tuple[int, ...]:
    if from_sign < 1 or from_sign > 12:
        return ()
    mod = from_sign % 3
    if mod == 1:
        return tuple(f for f in (2, 5, 8, 11) if (from_sign - f + 12) % 12 not in (1, 11))
    if mod == 2:
        return tuple(m for m in (1, 4, 7, 10) if (from_sign - m + 12) % 12 not in (1, 11))
    return tuple(d for d in (3, 6, 9, 12) if d != from_sign)

def has_rashi_drishti(from_sign: int, to_sign: int) -> bool:
    if from_sign == to_sign:
        return False
    return to_sign in rashi_drishti_signs(from_sign)

def calc_drishti_houses(planet: str, house: int = 1) -> Tuple[int, ...]:
    if planet == "Mars":
        offsets = (4, 7, 8)
    elif planet in ("Jupiter", "Rahu"):
        offsets = (5, 7, 9)
    elif planet == "Ketu":
        offsets = (5, 7, 9)
    elif planet == "Saturn":
        offsets = (3, 7, 10)
    else:
        offsets = (7,)
    return tuple(((house - 1 + off - 1) % 12) + 1 for off in offsets)

def planet_hits_sign_by_transit(planet: str, transit_sign: int, target_sign: int) -> bool:
    if transit_sign == target_sign:
        return True
    for ah in calc_drishti_houses(planet, 1):
        if house_to_sign(transit_sign, ah) == target_sign:
            return True
    return False

def compute_natal_snapshot(birth_utc: datetime, birth_jd: float, lat: float, lon: float) -> NatalSnapshot:
    lagna_lon = calculate_lagna(birth_jd, lat, lon)
    lagna_sign = lon_to_sign(lagna_lon)
    planets: Dict[str, PlanetPoint] = {}
    for p in CLASSICAL_PLANETS:
        p_lon, p_lat, p_spd = calculate_planet(birth_jd, p)
        sg = lon_to_sign(p_lon)
        planets[p] = PlanetPoint(
            longitude=p_lon,
            latitude=p_lat,
            speed=p_spd,
            is_retrograde=p_spd < 0.0,
            sign=sg,
            house=sign_to_house(lagna_sign, sg),
        )
    ck_by_p = calculate_charakarakas(planets)
    p_by_ck = {label: p for p, label in ck_by_p.items()}
    sco_lord, _ = resolve_dual_lord_kn_rao(8, planets)
    aqu_lord, _ = resolve_dual_lord_kn_rao(11, planets)
    return NatalSnapshot(
        birth_utc=birth_utc,
        birth_jd=birth_jd,
        lat=lat,
        lon=lon,
        lagna_lon=lagna_lon,
        lagna_sign=lagna_sign,
        moon_lon=planets["Moon"].longitude,
        planets=planets,
        karaka_by_planet=ck_by_p,
        planet_by_ck=p_by_ck,
        scorpio_lord=sco_lord,
        aquarius_lord=aqu_lord,
    )

def build_varga_snapshot(snap: NatalSnapshot, division: int) -> Tuple[int, Dict[str, int]]:
    lagna_s = calculate_varga_sign(snap.lagna_lon, division)
    p_signs = {p: calculate_varga_sign(snap.planets[p].longitude, division) for p in CLASSICAL_PLANETS}
    return lagna_s, p_signs

def is_auspicious_house(sign_a: int, sign_b: int) -> Tuple[int, bool]:
    h = ((sign_a - sign_b + 12) % 12) + 1
    return h, h in (1, 5, 7, 9)

def eval_n1_pranapada(
    birth_utc: datetime, active_sunrise_utc: datetime, sun_sunrise_lon: float, lagna_lon: float
) -> Tuple[float, int, int, bool]:
    diff_sec = (birth_utc - active_sunrise_utc).total_seconds()
    if diff_sec < 0.0:
        diff_sec += 86400.0
    vighati = diff_sec / 24.0
    pp_theta = (vighati / 15.0) * 30.0
    sun_sign_idx = int(math.floor(norm_deg(sun_sunrise_lon) / 30.0)) % 12
    mod = sun_sign_idx % 3
    sign_offset = 0.0 if mod == 0 else (240.0 if mod == 1 else 120.0)
    pp_lon = norm_deg(sun_sunrise_lon + pp_theta + sign_offset)
    pp_sign = lon_to_sign(pp_lon)
    lagna_sign = lon_to_sign(lagna_lon)
    house, hit = is_auspicious_house(lagna_sign, pp_sign)
    return pp_lon, pp_sign, house, hit

def eval_n2_kunda(lagna_lon: float, moon_lon: float) -> Tuple[float, int, int, bool]:
    kunda_lon = norm_deg(lagna_lon * 81.0)
    kunda_nak, _, _, _ = calculate_nakshatra(kunda_lon)
    moon_nak, _, _, _ = calculate_nakshatra(moon_lon)
    hit = ((kunda_nak - moon_nak + 27) % 9) == 0
    return kunda_lon, kunda_nak, moon_nak, hit

def _tattva_polarity(el: str) -> str:
    if el in ("Prithvi", "Apas"):
        return "F"
    if el in ("Tejas", "Vayu"):
        return "M"
    return "Neutral"

def _vara_maha_order(vara_sun0: int) -> Tuple[str, ...]:
    if vara_sun0 in (0, 2):
        start = "Tejas"
    elif vara_sun0 in (1, 5):
        start = "Apas"
    elif vara_sun0 == 3:
        start = "Prithvi"
    elif vara_sun0 == 4:
        start = "Akasha"
    else:
        start = "Vayu"
    idx = _BASE_TATTVAS.index(start)
    return tuple(_BASE_TATTVAS[(idx + i) % 5] for i in range(5))

def _sub_tattva_seq(start: str) -> Tuple[str, ...]:
    idx = _BASE_TATTVAS.index(start)
    return tuple(_BASE_TATTVAS[(idx + i) % 5] for i in range(5))

def _norm_mod(x: float, period: float) -> float:
    r = math.fmod(x, period)
    if r < 0.0:
        r += period
    if r >= period:
        r = 0.0
    return r

def _align_lmt_and_diff_sec(birth_utc: datetime, active_sunrise_utc: datetime, lon: float) -> Tuple[int, float]:
    offset = timedelta(seconds=int(round(lon * 240.0)))
    b_lmt = birth_utc + offset
    sr_lmt = active_sunrise_utc + offset
    if b_lmt < sr_lmt:
        sr_lmt -= timedelta(days=1)
    diff_sec = max(0.0, (b_lmt - sr_lmt).total_seconds())
    vara_sun0 = (sr_lmt.weekday() + 1) % 7
    return vara_sun0, diff_sec

def _shiva24_seg(vara_sun0: int, off: float) -> Tuple[str, str, str, float, float]:
    off = _norm_mod(off, 7200.0)
    maha_order = _vara_maha_order(vara_sun0)
    maha_idx = max(0, min(4, int(math.floor(off / 1440.0))))
    maha = maha_order[maha_idx]
    maha_start = maha_idx * 1440.0
    sub_seq = _sub_tattva_seq(maha)
    sub_idx = max(0, min(4, int(math.floor((off - maha_start) / 288.0))))
    sub = sub_seq[sub_idx]
    return maha, sub, "Equal", maha_start + sub_idx * 288.0, 288.0

def _siddhanta90_seg(vara_sun0: int, off: float) -> Tuple[str, str, str, float, float]:
    off = _norm_mod(off, 10800.0)
    aaroha = _vara_maha_order(vara_sun0)
    if off < 5400.0:
        phase = "Aaroha"
        order = aaroha
        half_start = 0.0
        off_in_half = off
    else:
        phase = "Avaroha"
        order = tuple(reversed(aaroha))
        half_start = 5400.0
        off_in_half = off - 5400.0

    maha = order[4]
    maha_dur = _SIDDHANTA_WEIGHT_MIN[maha] * 60.0
    maha_start = 5400.0 - maha_dur
    cur = 0.0
    for el in order:
        dur = _SIDDHANTA_WEIGHT_MIN[el] * 60.0
        if cur <= off_in_half < cur + dur:
            maha = el
            maha_start = cur
            maha_dur = dur
            break
        cur += dur

    off_in_maha = off_in_half - maha_start
    sub_seq = _sub_tattva_seq(maha)
    sub = sub_seq[4]
    sub_dur = maha_dur * (_SIDDHANTA_WEIGHT_MIN[sub] / 90.0)
    sub_start = maha_dur - sub_dur
    cur_sub = 0.0
    for s in sub_seq:
        dur = maha_dur * (_SIDDHANTA_WEIGHT_MIN[s] / 90.0)
        if cur_sub <= off_in_maha < cur_sub + dur:
            sub = s
            sub_start = cur_sub
            sub_dur = dur
            break
        cur_sub += dur

    return maha, sub, phase, half_start + maha_start + sub_start, sub_dur

def _eval_tattva_border(
    cycle_sec: float, off: float, seg_fn, expected_gender: str
) -> Tuple[str, str, str, str, str, bool]:
    maha, sub, phase, sub_start, sub_dur = seg_fn(off)
    eff = _tattva_polarity(sub)
    if eff == "Neutral":
        eff = _tattva_polarity(maha)

    delta_left = off - sub_start
    delta_right = (sub_start + sub_dur) - off

    def matches(sex: str) -> bool:
        return sex == expected_gender or sex == "Neutral"

    if matches(eff):
        return maha, sub, phase, eff, "MATCH", True

    if delta_left <= BORDER_TOLERANCE_SEC:
        pm, ps, _, _, _ = seg_fn(_norm_mod(sub_start - 0.5, cycle_sec))
        pe = _tattva_polarity(ps)
        if pe == "Neutral":
            pe = _tattva_polarity(pm)
        if matches(pe):
            return maha, sub, phase, eff, "BORDER_PASS", True

    if delta_right <= BORDER_TOLERANCE_SEC:
        nm, ns, _, _, _ = seg_fn(_norm_mod(sub_start + sub_dur + 0.5, cycle_sec))
        ne = _tattva_polarity(ns)
        if ne == "Neutral":
            ne = _tattva_polarity(nm)
        if matches(ne):
            return maha, sub, phase, eff, "BORDER_PASS", True

    return maha, sub, phase, eff, "MISMATCH", False

def eval_tattva_shiva24(
    birth_utc: datetime, active_sunrise_utc: datetime, lon: float, expected_gender: str
) -> Tuple[str, str, str, str, str, bool]:
    vara, diff_sec = _align_lmt_and_diff_sec(birth_utc, active_sunrise_utc, lon)
    off = _norm_mod(diff_sec, 7200.0)
    return _eval_tattva_border(7200.0, off, lambda o: _shiva24_seg(vara, o), expected_gender)

def eval_tattva_siddhanta90(
    birth_utc: datetime, active_sunrise_utc: datetime, lon: float, expected_gender: str
) -> Tuple[str, str, str, str, str, bool]:
    vara, diff_sec = _align_lmt_and_diff_sec(birth_utc, active_sunrise_utc, lon)
    off = _norm_mod(diff_sec, 10800.0)
    return _eval_tattva_border(10800.0, off, lambda o: _siddhanta90_seg(vara, o), expected_gender)

def gulika_saturn_part(vara_sun0: int, is_day: bool) -> Tuple[int, int]:
    """Return (0-indexed offset 0..7, 1-indexed part 1..8) for Saturn's 1/8th division."""
    if is_day:
        offset = (6 - vara_sun0 + 7) % 7
    else:
        offset = (2 - vara_sun0 + 7) % 7
    return offset, offset + 1

def eval_gulika_mandi(cycle: SunCycle, lat: float, lon: float) -> Tuple[float, float, float, float, int]:
    """Return (gulika_jd, gulika_lon, mandi_jd, mandi_lon, part_1based)."""
    offset, part1 = gulika_saturn_part(cycle.vara_sun0, cycle.is_day)
    if cycle.is_day:
        part_dur = cycle.day_dur_days / 8.0
        gulika_jd = cycle.prev_sunrise_jd + offset * part_dur
        mandi_jd = cycle.prev_sunrise_jd + (offset + 1) * part_dur
    else:
        part_dur = cycle.night_dur_days / 8.0
        gulika_jd = cycle.prev_sunset_jd + offset * part_dur
        mandi_jd = cycle.prev_sunset_jd + (offset + 1) * part_dur
    gulika_lon = calculate_lagna(gulika_jd, lat, lon)
    mandi_lon = calculate_lagna(mandi_jd, lat, lon)
    return gulika_jd, gulika_lon, mandi_jd, mandi_lon, part1

def eval_n5_shadvarga(lagna_lon: float, gender: str) -> Tuple[Tuple[int, ...], int, bool, bool, bool]:
    """Return (signs, odd_count, is_tie, applicable, hit)."""
    divs = (1, 2, 3, 9, 12, 30)
    signs = tuple(calculate_varga_sign(lagna_lon, d) for d in divs)
    odd_count = sum(1 for s in signs if s % 2 == 1)
    is_tie = odd_count == 3
    if gender == "M":
        return signs, odd_count, is_tie, True, odd_count >= 4
    if gender == "F":
        return signs, odd_count, is_tie, True, odd_count <= 2
    return signs, odd_count, is_tie, False, False
