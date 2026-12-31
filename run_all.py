#!/usr/bin/env python3
"""Standalone runner for zero-jyotish core Track 1-3 pipeline (updated time_unknown-filtered parser).

Usage:
    python3 run_all.py --xml data/c_sample.xml --ephe ephe/ --output-dir reports_rerun/
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

from src import astro_core as ac
from src.track1_eval import run_track1
from src.track2_eval import run_track2
from src.track3_ml import EMP_NULL_PERMS, run_track3
from src.xml_parser import load_aa_charts, load_all_aa_natal_cases, sha256_file

EXPECTED_CSAMPLE_SHA256 = "692a1e96f1e83ad702b2883e2196fde3f6ef835954a3efe4e8f30bf4650e0a0d"
FROZEN_REPORTS_DIR = Path(__file__).resolve().parent / "reports"


def main() -> int:
    parser = argparse.ArgumentParser(description="zero-jyotish Standalone Runner (Core Track 1-3 Pipeline)")
    parser.add_argument("--xml", required=True, help="Path to Astro-Databank XML dataset (e.g. c_sample.xml)")
    parser.add_argument("--ephe", default=None, help="Directory containing Swiss Ephemeris .se1 files")
    parser.add_argument("--allow-moshier", action="store_true", help="Explicitly allow Moshier fallback if .se1 files are absent")
    parser.add_argument(
        "--output-dir",
        "--out",
        dest="output_dir",
        default="reports_rerun/",
        help="Output directory for generated core Markdown reports (default: reports_rerun/ to preserve frozen reports/)",
    )
    parser.add_argument("--n-perms", type=int, default=EMP_NULL_PERMS, help="Empirical null permutations per combo (default: 200)")
    parser.add_argument("--quick", action="store_true", help="Alias for --n-perms 20 fast smoke check")
    args = parser.parse_args()

    t_start = time.time()
    xml_path = Path(args.xml)
    if not xml_path.is_file():
        print(f"ERROR: XML file not found: {xml_path}", file=sys.stderr)
        return 1

    out_dir = Path(args.output_dir)
    if out_dir.resolve() == FROZEN_REPORTS_DIR or any(
        (out_dir / fn).is_file()
        for fn in (
            "REPORT_TRACK1_EVENT_FORWARD.md",
            "REPORT_TRACK2_NATAL_ABLATION.md",
            "REPORT_TRACK3_ML_CEILING.md",
        )
    ):
        print(
            f"WARNING: Writing core Track 1-3 outputs (updated 3,628-chart parser) into '{out_dir}', "
            "overwriting existing report files (frozen 3,632-chart reports include standalone addenda).",
            file=sys.stderr,
            flush=True,
        )
    out_dir.mkdir(parents=True, exist_ok=True)

    ds_sha = sha256_file(xml_path)
    print(f"Dataset: {xml_path} | SHA-256: {ds_sha}", flush=True)
    if ds_sha == EXPECTED_CSAMPLE_SHA256:
        print("SHA-256 matches canonical c_sample.xml reference.", flush=True)

    ephe_mode = ac.init_ephe(args.ephe, allow_moshier=args.allow_moshier)
    print(f"Ephemeris mode: {ephe_mode} | Ayanamsha: SIDM_TRUE_CITRA (True Chitra Paksha)", flush=True)

    try:
        print("\n[1/3] Running Track 1 — Event Timing Analysis (5-seed symmetric risk set swap)...", flush=True)
        charts_t1, funnel, t_cutoff = load_aa_charts(xml_path)
        md1, s1 = run_track1(charts_t1, funnel, t_cutoff, ds_sha, ephe_mode)
        (out_dir / "REPORT_TRACK1_EVENT_FORWARD.md").write_text(md1, encoding="utf-8")
        print(
            f"  DONE Track 1 in {s1['runtime_s']:.1f}s | Core passes={s1['core_passes_holm']}/42 | Extended passes={s1['ext_passes_holm']}/75",
            flush=True,
        )

        print("\n[2/3] Running Track 2 — Natal BTR Ablation (12 rules, +/-30m control)...", flush=True)
        cases_t2, counts_t2 = load_all_aa_natal_cases(xml_path)
        md2, s2 = run_track2(cases_t2, counts_t2, ds_sha, ephe_mode)
        (out_dir / "REPORT_TRACK2_NATAL_ABLATION.md").write_text(md2, encoding="utf-8")
        print(
            f"  DONE Track 2 in {s2['runtime_s']:.1f}s | eval_ok={s2['eval_ok']} | mod5_nonzero={s2['mod5_count']}",
            flush=True,
        )

        n_perms = 20 if args.quick else args.n_perms
        print(f"\n[3/3] Running Track 3 — Non-Linear ML Ceiling ({n_perms}-perm null x 8 combos + 4-mode canary)...", flush=True)
        md3, s3 = run_track3(charts_t1, t_cutoff, ds_sha, ephe_mode, n_perms=n_perms)
        (out_dir / "REPORT_TRACK3_ML_CEILING.md").write_text(md3, encoding="utf-8")
        print(
            f"  DONE Track 3 in {s3['runtime_s']:.1f}s | pairs_A={s3['n_pairs_a']} | matched_B={s3['n_matched_pairs_b']} | triggered={s3['any_triggered']}",
            flush=True,
        )
    finally:
        ac.close_ephe()

    print(f"\nALL TRACKS COMPLETED in {time.time() - t_start:.1f}s | Reports written to {out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
