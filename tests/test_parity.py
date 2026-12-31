"""Gate G1: 10-chart ephemeris & calculation reference regression test."""

from __future__ import annotations

import os
from datetime import datetime, timezone
from pathlib import Path

import pytest
import yaml

from src import astro_core as ac

FIXTURE_PATH = Path(__file__).parent / "fixtures_10_charts.yaml"
EPHE_CANDIDATES = (
    Path(__file__).resolve().parents[1] / "ephe",
    Path(__file__).resolve().parents[2] / "ephe",
    Path.cwd() / "ephe",
)
DEG_TOL = 0.01
TIME_TOL_SEC = 2.0

def _parse_utc(s: str) -> datetime:
    s = str(s).strip()
    if s.endswith("Z"):
        s = s[:-1] + "+00:00"
    dt = datetime.fromisoformat(s)
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)

def _ang_diff(a: float, b: float) -> float:
    d = abs(ac.norm_deg(a) - ac.norm_deg(b))
    return min(d, 360.0 - d)

@pytest.fixture(scope="module")
def parity_data():
    ephe_dir = next((p for p in EPHE_CANDIDATES if p.is_dir() and any(p.glob("*.se1"))), None)
    allow_moshier = os.environ.get("ZERO_JYOTISH_ALLOW_MOSHIER") == "1"
    if ephe_dir is None and not allow_moshier:
        pytest.skip(
            "Swiss Ephemeris .se1 files absent; run scripts/fetch_ephe.py or set ZERO_JYOTISH_ALLOW_MOSHIER=1"
        )
    mode = ac.init_ephe(ephe_dir, allow_moshier=allow_moshier)
    data = yaml.safe_load(FIXTURE_PATH.read_text(encoding="utf-8"))
    yield data, mode
    ac.close_ephe()

def test_10_chart_full_parity(parity_data):
    data, mode = parity_data
    charts = data["charts"]
    assert len(charts) == 10

    max_deg_diff = 0.0
    total_events = 0

    for c in charts:
        cid = c["adb_id"]
        birth_utc = _parse_utc(c["parsed_utc"])
        jd = float(c["jd_ut"])
        lat = float(c["lat"])
        lon = float(c["lon"])

        calc_jd = ac.calc_julian_day(birth_utc)
        assert abs(calc_jd - jd) < 1e-4, f"Chart {cid}: JD mismatch {calc_jd} vs {jd}"

        aya = ac.get_ayanamsha_ut(jd)
        aya_diff = abs(aya - float(c["ayanamsha_deg"]))
        max_deg_diff = max(max_deg_diff, aya_diff)
        assert aya_diff < DEG_TOL, f"Chart {cid}: ayanamsha diff {aya_diff:.6f}"

        snap = ac.compute_natal_snapshot(birth_utc, jd, lat, lon)

        ref_lagna = float(c["d1_lagna"]["sidereal_deg"])
        lagna_diff = _ang_diff(snap.lagna_lon, ref_lagna)
        max_deg_diff = max(max_deg_diff, lagna_diff)
        assert lagna_diff < DEG_TOL, f"Chart {cid}: lagna diff {lagna_diff:.6f}"
        assert ac.SIGN_NAMES[snap.lagna_sign] == c["d1_lagna"]["sign"], f"Chart {cid}: lagna sign"

        for p in ac.CLASSICAL_PLANETS:
            ref_p = c["grahas_d1"][p]
            pt = snap.planets[p]
            p_diff = _ang_diff(pt.longitude, float(ref_p["deg_360"]))
            max_deg_diff = max(max_deg_diff, p_diff)
            assert p_diff < DEG_TOL, f"Chart {cid} {p}: deg diff {p_diff:.6f}"
            assert ac.SIGN_NAMES[pt.sign] == ref_p["sign"], f"Chart {cid} {p}: sign"
            assert pt.house == int(ref_p["house"]), f"Chart {cid} {p}: house"
            nak_num, nak_name, pada, _lord = ac.calculate_nakshatra(pt.longitude)
            assert nak_name == ref_p["nakshatra"], f"Chart {cid} {p}: nakshatra {nak_name} != {ref_p['nakshatra']}"
            assert pada == int(ref_p["pada"]), f"Chart {cid} {p}: pada"

        assert snap.scorpio_lord == c["chara_dual_lords_kn_rao"]["Scorpio"]["winner"], f"Chart {cid}: Sco lord"
        assert snap.aquarius_lord == c["chara_dual_lords_kn_rao"]["Aquarius"]["winner"], f"Chart {cid}: Aqu lord"

        cyc_dc = ac.resolve_sun_cycle(calc_jd, lat, lon, 100.0, ac.SUNRISE_DISC_CENTER_REFR)
        cyc_ul = ac.resolve_sun_cycle(calc_jd, lat, lon, 100.0, ac.SUNRISE_UPPER_LIMB_REFR)
        for mname, cyc in (("disc_center_refr", cyc_dc), ("upper_limb_refr", cyc_ul)):
            ref_sc = c["sun_cycles"][mname]
            assert cyc.is_day == bool(ref_sc["is_day"]), f"Chart {cid} {mname}: is_day"
            assert ac.WEEKDAY_NAMES[cyc.vara_sun0] == ref_sc["vara_lmt"], f"Chart {cid} {mname}: vara"
            sr_utc = ac.jd_to_utc(cyc.prev_sunrise_jd)
            ref_sr = _parse_utc(ref_sc["active_sunrise_utc"])
            assert abs((sr_utc - ref_sr).total_seconds()) <= TIME_TOL_SEC, (
                f"Chart {cid} {mname}: sunrise diff {(sr_utc - ref_sr).total_seconds()}s"
            )

        btr_ref = c["natal_btr_ref"]
        sr_dc_utc = ac.jd_to_utc(cyc_dc.prev_sunrise_jd)
        sr_ul_utc = ac.jd_to_utc(cyc_ul.prev_sunrise_jd)
        sun_dc, _, _ = ac.calculate_planet(cyc_dc.prev_sunrise_jd, "Sun")
        sun_ul, _, _ = ac.calculate_planet(cyc_ul.prev_sunrise_jd, "Sun")

        pp_dc, pp_dc_s, pp_dc_h, _ = ac.eval_n1_pranapada(birth_utc, sr_dc_utc, sun_dc, snap.lagna_lon)
        pp_ul, pp_ul_s, pp_ul_h, _ = ac.eval_n1_pranapada(birth_utc, sr_ul_utc, sun_ul, snap.lagna_lon)
        max_deg_diff = max(
            max_deg_diff,
            _ang_diff(pp_dc, float(btr_ref["pranapada_disc_center_refr"]["deg"])),
            _ang_diff(pp_ul, float(btr_ref["pranapada_upper_limb_refr"]["deg"])),
        )
        assert _ang_diff(pp_dc, float(btr_ref["pranapada_disc_center_refr"]["deg"])) < DEG_TOL
        assert ac.SIGN_NAMES[pp_dc_s] == btr_ref["pranapada_disc_center_refr"]["sign"]
        assert ac.sign_to_house(snap.lagna_sign, pp_dc_s) == int(btr_ref["pranapada_disc_center_refr"]["house"])
        assert _ang_diff(pp_ul, float(btr_ref["pranapada_upper_limb_refr"]["deg"])) < DEG_TOL
        assert ac.SIGN_NAMES[pp_ul_s] == btr_ref["pranapada_upper_limb_refr"]["sign"]
        assert ac.sign_to_house(snap.lagna_sign, pp_ul_s) == int(btr_ref["pranapada_upper_limb_refr"]["house"])

        k_lon, k_nak, _m_nak, _kh = ac.eval_n2_kunda(snap.lagna_lon, snap.moon_lon)
        max_deg_diff = max(max_deg_diff, _ang_diff(k_lon, float(btr_ref["kunda"]["deg"])))
        assert _ang_diff(k_lon, float(btr_ref["kunda"]["deg"])) < DEG_TOL
        assert k_nak == int(btr_ref["kunda"]["nak_num"])

        g_jd, g_lon, m_jd, m_lon, part1 = ac.eval_gulika_mandi(cyc_dc, lat, lon)
        assert part1 == int(btr_ref["gulika_dc_start"]["part"])
        g_diff = _ang_diff(g_lon, float(btr_ref["gulika_dc_start"]["deg"]))
        m_diff = _ang_diff(m_lon, float(btr_ref["mandi_dc_end"]["deg"]))
        max_deg_diff = max(max_deg_diff, g_diff, m_diff)
        assert g_diff < DEG_TOL, f"Chart {cid}: gulika diff {g_diff}"
        assert m_diff < DEG_TOL, f"Chart {cid}: mandi diff {m_diff}"
        assert ac.SIGN_NAMES[ac.calculate_varga_sign(g_lon, 1)] == btr_ref["gulika_dc_start"]["d1"]
        assert ac.SIGN_NAMES[ac.calculate_varga_sign(g_lon, 9)] == btr_ref["gulika_dc_start"]["d9"]
        assert ac.SIGN_NAMES[ac.calculate_varga_sign(m_lon, 1)] == btr_ref["mandi_dc_end"]["d1"]
        assert ac.SIGN_NAMES[ac.calculate_varga_sign(m_lon, 9)] == btr_ref["mandi_dc_end"]["d9"]

        gender = c["gender"]
        for key, fn, sr_utc in (
            ("tattva_shiva24_dc", ac.eval_tattva_shiva24, sr_dc_utc),
            ("tattva_shiva24_ul", ac.eval_tattva_shiva24, sr_ul_utc),
            ("tattva_siddhanta90_dc", ac.eval_tattva_siddhanta90, sr_dc_utc),
            ("tattva_siddhanta90_ul", ac.eval_tattva_siddhanta90, sr_ul_utc),
        ):
            maha, sub, phase, sex, status, passed = fn(birth_utc, sr_utc, lon, gender)
            assert maha in ac._BASE_TATTVAS
            assert sub in ac._BASE_TATTVAS
            assert sex in ("M", "F", "Neutral")
            assert status in ("MATCH", "BORDER_PASS", "MISMATCH")
            assert passed == (status in ("MATCH", "BORDER_PASS"))
            if "siddhanta90" in key:
                assert phase in ("Aaroha", "Avaroha")

        for ev in c["events_timing"]:
            total_events += 1
            ev_dt = datetime.fromisoformat(str(ev["event_date"])).replace(hour=12, tzinfo=timezone.utc)
            md, ad, pad = ac.calc_vimshottari_md_ad_pad(snap.moon_lon, birth_utc, ev_dt)
            ref_v = ev["vimshottari_sid"]
            assert md == ref_v["MD"], f"Chart {cid} {ev['event_date']}: Vim MD {md} != {ref_v['MD']}"
            assert ad == ref_v["AD"], f"Chart {cid} {ev['event_date']}: Vim AD {ad} != {ref_v['AD']}"
            assert pad == ref_v["PAD"], f"Chart {cid} {ev['event_date']}: Vim PAD {pad} != {ref_v['PAD']}"

            ci = ac.calc_chara_dasha_kn_rao(
                birth_utc, ev_dt, snap.lagna_sign, snap.planets, snap.scorpio_lord, snap.aquarius_lord
            )
            ref_c = ev["chara_dasha_kn_rao"]
            ref_md_sign = str(ref_c["MD"]).split()[0]
            ref_ad_sign = str(ref_c["AD"]).split()[0]
            assert ci.md_direct == bool(ref_c["md_direct"]), f"Chart {cid} {ev['event_date']}: Chara md_direct"
            assert ci.ad_direct == bool(ref_c["ad_direct"]), f"Chart {cid} {ev['event_date']}: Chara ad_direct"
            assert ac.SIGN_NAMES[ci.md_sign] == ref_md_sign, f"Chart {cid} {ev['event_date']}: Chara MD"
            assert ac.SIGN_NAMES[ci.ad_sign] == ref_ad_sign, f"Chart {cid} {ev['event_date']}: Chara AD"

    assert total_events == 30
    print(f"\nPARITY GATE G1 PASS | mode={mode} | charts=10 | events={total_events} | max_deg_diff={max_deg_diff:.6f} deg")
