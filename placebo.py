"""Symmetric Birth-Cohort Risk Set Pair-Swapping Placebo & Connected-Component Grouping.

Prevents single-chart age/era confounding by symmetrically swapping event dates between
paired individuals within compatible birth-year cohorts (|birth_year_A - birth_year_B| <= 5).
Every swapped pair shares a swap_pair_id so CV splits can group by connected components
of (person_id, swap_pair_id) with zero leakage across train/val folds.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .xml_parser import (
    ALL_CATEGORIES,
    CAT_CAREER,
    CAT_CHILDBIRTH,
    CAT_DEATH,
    CAT_DIVORCE,
    CAT_HEALTH_CRISIS,
    CAT_MARRIAGE,
    DAYS_PER_JULIAN_YEAR,
    BirthChart,
    DatedEvent,
    diff_days,
)

DEFAULT_TRACK1_SEEDS: Tuple[int, ...] = (300001, 300002, 300003, 300004, 300005)
DEFAULT_COHORT_WINDOW_YEARS = 5
DEATH_BUFFER_DAYS = 30
ANTI_CONTAM_DAYS = 180

AGE_BOUNDS_YEARS: Dict[str, Tuple[float, float]] = {
    CAT_DEATH: (1.0, 95.0),
    CAT_MARRIAGE: (18.0, 75.0),
    CAT_DIVORCE: (19.0, 80.0),
    CAT_CHILDBIRTH: (18.0, 50.0),
    CAT_CAREER: (18.0, 75.0),
    CAT_HEALTH_CRISIS: (1.0, 95.0),
}

@dataclass(frozen=True)
class PairedEventRecord:
    swap_pair_id: int
    person_id: str
    partner_id: str
    event_type: str
    minute_mod5_nonzero: bool
    birth_utc: datetime
    real_date_utc: datetime
    placebo_date_utc: datetime
    real_age_years: float
    placebo_age_years: float
    event_index_in_chart: int

@dataclass
class PlaceboSwapResult:
    seed: int
    records: List[PairedEventRecord]
    excluded_no_valid_placebo: Dict[str, int]
    excluded_out_of_bounds: Dict[str, int]
    cohort_window_years: int

def _earliest_death_date(events: Sequence[DatedEvent]) -> Optional[datetime]:
    deaths = [e.date_utc for e in events if e.event_type == CAT_DEATH]
    return min(deaths) if deaths else None

def _is_valid_swapped_date(
    ev_type: str,
    birth_utc: datetime,
    swapped_date: datetime,
    real_date: datetime,
    death_utc: Optional[datetime],
    dataset_max_date: datetime,
    check_anti_contam: bool = False,
) -> bool:
    min_age, max_age = AGE_BOUNDS_YEARS[ev_type]
    age_y = diff_days(swapped_date, birth_utc) / DAYS_PER_JULIAN_YEAR
    if age_y < min_age or age_y > max_age:
        return False
    cutoff_end = datetime(
        dataset_max_date.year, dataset_max_date.month, dataset_max_date.day, 23, 59, 59, tzinfo=timezone.utc
    )
    if swapped_date > cutoff_end:
        return False
    if ev_type != CAT_DEATH and death_utc is not None:
        if swapped_date > death_utc - timedelta(days=DEATH_BUFFER_DAYS):
            return False
    if check_anti_contam and abs(diff_days(swapped_date, real_date)) < ANTI_CONTAM_DAYS:
        return False
    return True

def build_symmetric_risk_set_placebos(
    charts: Sequence[BirthChart],
    dataset_max_date: datetime,
    seed: int,
    cohort_window_years: int = DEFAULT_COHORT_WINDOW_YEARS,
    min_age_filter: bool = True,
) -> PlaceboSwapResult:
    """Pair compatible events across distinct charts within |birth_year_A - birth_year_B| <= window
    and symmetrically swap their event ages.

    Unmatched events fail closed and are counted in excluded_no_valid_placebo.
    """
    rng = np.random.default_rng(seed)
    death_by_person: Dict[str, Optional[datetime]] = {
        ch.chart_id: _earliest_death_date(ch.events) for ch in charts
    }

    records: List[PairedEventRecord] = []
    excluded_no_valid: Dict[str, int] = {c: 0 for c in ALL_CATEGORIES}
    excluded_oob: Dict[str, int] = {c: 0 for c in ALL_CATEGORIES}
    swap_pair_id = 0

    for cat in ALL_CATEGORIES:
        min_a, max_a = AGE_BOUNDS_YEARS[cat]
        candidates: List[Tuple[BirthChart, int, DatedEvent, float]] = []
        for ch in charts:
            for idx, ev in enumerate(ch.events):
                if ev.event_type != cat:
                    continue
                age_y = diff_days(ev.date_utc, ch.birth_utc) / DAYS_PER_JULIAN_YEAR
                if min_age_filter and (age_y < min_a or age_y > max_a):
                    excluded_oob[cat] += 1
                    continue
                candidates.append((ch, idx, ev, age_y))

        if not candidates:
            continue

        jitter = rng.random(len(candidates))
        order = sorted(
            range(len(candidates)),
            key=lambda i: (candidates[i][0].birth_utc.year, jitter[i]),
        )

        used = [False] * len(order)

        n = len(order)
        for pos in range(n):
            if used[pos]:
                continue
            i = order[pos]
            ch_a, idx_a, ev_a, age_a = candidates[i]
            by_a = ch_a.birth_utc.year
            death_a = death_by_person[ch_a.chart_id]
            age_a_td = ev_a.date_utc - ch_a.birth_utc

            valid_partners: List[int] = []
            for pos2 in range(pos + 1, n):
                if used[pos2]:
                    continue
                j = order[pos2]
                ch_b, _idx_b, ev_b, _age_b = candidates[j]
                if ch_b.birth_utc.year - by_a > cohort_window_years:
                    break
                if ch_b.chart_id == ch_a.chart_id:
                    continue
                p_date_a = ev_b.date_utc
                p_date_b = ev_a.date_utc
                death_b = death_by_person[ch_b.chart_id]
                if _is_valid_swapped_date(
                    cat, ch_a.birth_utc, p_date_a, ev_a.date_utc, death_a, dataset_max_date
                ) and _is_valid_swapped_date(
                    cat, ch_b.birth_utc, p_date_b, ev_b.date_utc, death_b, dataset_max_date
                ):
                    valid_partners.append(pos2)

            if not valid_partners:
                excluded_no_valid[cat] += 1
                continue

            pick_pos = valid_partners[int(rng.integers(0, len(valid_partners)))]
            used[pos] = True
            used[pick_pos] = True
            j = order[pick_pos]
            ch_b, idx_b, ev_b, age_b = candidates[j]

            p_date_a = ev_b.date_utc
            p_date_b = ev_a.date_utc

            swap_pair_id += 1
            records.append(
                PairedEventRecord(
                    swap_pair_id=swap_pair_id,
                    person_id=ch_a.chart_id,
                    partner_id=ch_b.chart_id,
                    event_type=cat,
                    minute_mod5_nonzero=ch_a.minute_mod5_nonzero,
                    birth_utc=ch_a.birth_utc,
                    real_date_utc=ev_a.date_utc,
                    placebo_date_utc=p_date_a,
                    real_age_years=age_a,
                    placebo_age_years=diff_days(p_date_a, ch_a.birth_utc) / DAYS_PER_JULIAN_YEAR,
                    event_index_in_chart=idx_a,
                )
            )
            records.append(
                PairedEventRecord(
                    swap_pair_id=swap_pair_id,
                    person_id=ch_b.chart_id,
                    partner_id=ch_a.chart_id,
                    event_type=cat,
                    minute_mod5_nonzero=ch_b.minute_mod5_nonzero,
                    birth_utc=ch_b.birth_utc,
                    real_date_utc=ev_b.date_utc,
                    placebo_date_utc=p_date_b,
                    real_age_years=age_b,
                    placebo_age_years=diff_days(p_date_b, ch_b.birth_utc) / DAYS_PER_JULIAN_YEAR,
                    event_index_in_chart=idx_b,
                )
            )

    return PlaceboSwapResult(
        seed=seed,
        records=records,
        excluded_no_valid_placebo=excluded_no_valid,
        excluded_out_of_bounds=excluded_oob,
        cohort_window_years=cohort_window_years,
    )

def connected_component_groups(
    person_ids: Sequence[str], swap_pair_ids: Sequence[int]
) -> np.ndarray:
    """Compute Union-Find connected component IDs over bipartite graph of (person_id, swap_pair_id).

    Ensures zero person overlap AND zero swap-pair overlap across CV train/val folds.
    """
    n = len(person_ids)
    parent: Dict[Tuple[str, object], Tuple[str, object]] = {}

    def find(x: Tuple[str, object]) -> Tuple[str, object]:
        if x not in parent:
            parent[x] = x
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:
            nxt = parent[x]
            parent[x] = root
            x = nxt
        return root

    def union(a: Tuple[str, object], b: Tuple[str, object]) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    for pid, spid in zip(person_ids, swap_pair_ids):
        union(("P", str(pid)), ("S", int(spid)))

    root_to_gid: Dict[Tuple[str, object], int] = {}
    out = np.empty(n, dtype=np.int64)
    for i, pid in enumerate(person_ids):
        r = find(("P", str(pid)))
        gid = root_to_gid.get(r)
        if gid is None:
            gid = len(root_to_gid)
            root_to_gid[r] = gid
        out[i] = gid
    return out

def group_kfold_splits(
    groups: np.ndarray, n_folds: int, seed: int
) -> List[Tuple[np.ndarray, np.ndarray]]:
    """Deterministic repeated GroupKFold splitting by connected component ID."""
    uniq = np.array(sorted(set(groups.tolist())))
    rng = np.random.default_rng(seed)
    rng.shuffle(uniq)
    fold_of_g = {int(g): i % n_folds for i, g in enumerate(uniq)}
    fold_ids = np.array([fold_of_g[int(g)] for g in groups], dtype=np.int64)
    splits: List[Tuple[np.ndarray, np.ndarray]] = []
    for f in range(n_folds):
        val_mask = fold_ids == f
        tr_idx = np.where(~val_mask)[0]
        va_idx = np.where(val_mask)[0]
        assert len(set(groups[tr_idx].tolist()) & set(groups[va_idx].tolist())) == 0, (
            "Connected-component group leakage detected!"
        )
        splits.append((tr_idx, va_idx))
    return splits
