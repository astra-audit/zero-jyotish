#!/usr/bin/env python3
"""Helper to download public Swiss Ephemeris .se1 files (1800-2399 CE) into ./ephe/ with SHA-256 verification.

Only sepl_18.se1 and semo_18.se1 (1800-2399 CE) are required for the 1800+ audit.
Local runs against an existing ephemeris directory can pass --ephe <dir>.
By default astro_core.py requires .se1 files and raises FileNotFoundError unless allow_moshier=True is set.
"""

from __future__ import annotations

import argparse
import hashlib
import urllib.request
from pathlib import Path

BASE_URL = "https://github.com/aloistr/swisseph/raw/master/ephe"
SWISSEPH_MAGIC = b"SWISSEPH"
FILES = {
    "sepl_18.se1": "0b7e416e3c1be9e6a0dd1d711dae7f7685793a0e7df13f76363a493dc27b6ea1",
    "semo_18.se1": "ecfa54dbf5bc0b5a9bc3e04ed28629a821e98625eacae38f4070593bba0e2980",
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_swisseph_magic(data: bytes, fname: str) -> None:
    if not data.startswith(SWISSEPH_MAGIC):
        head = data[:64].decode("latin-1", errors="replace").strip()
        if "<!doctype html" in head.lower() or "<html" in head.lower():
            raise ValueError(f"Corrupt HTML received instead of Swiss Ephemeris binary for {fname}: {head[:80]!r}")
        raise ValueError(f"Invalid Swiss Ephemeris header for {fname}; expected prefix {SWISSEPH_MAGIC!r}, got {data[:16]!r}")


def verify_sha256(digest: str, expected: str, fname: str, skip_hash: bool) -> None:
    if not skip_hash and expected and digest != expected:
        raise ValueError(
            f"SHA-256 mismatch for {fname}: expected {expected}, got {digest} (pass --skip-hash to bypass)"
        )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fetch required Swiss Ephemeris .se1 files (sepl_18.se1, semo_18.se1 for 1800-2399 CE)."
    )
    parser.add_argument("--out", default="ephe", help="Destination directory (default: ephe)")
    parser.add_argument("--skip-hash", action="store_true", help="Allow SHA-256 mismatch on upstream mirror updates")
    args = parser.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    for fname, expected in FILES.items():
        dest = out_dir / fname
        if dest.is_file():
            existing = dest.read_bytes()
            verify_swisseph_magic(existing, fname)
            digest = sha256_bytes(existing)
            verify_sha256(digest, expected, fname, args.skip_hash)
            print(f"VERIFIED {dest} sha256={digest}")
            continue
        url = f"{BASE_URL}/{fname}"
        print(f"FETCHING {url} ...")
        with urllib.request.urlopen(url, timeout=60) as resp:
            data = resp.read()
        verify_swisseph_magic(data, fname)
        digest = sha256_bytes(data)
        verify_sha256(digest, expected, fname, args.skip_hash)
        dest.write_bytes(data)
        print(f"SAVED {dest} ({len(data)} bytes) sha256={digest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
