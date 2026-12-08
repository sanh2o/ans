#!/usr/bin/env python3
"""
Step 01: Astronomical Solar Nakshatra Ingress Catalog (Swiss Ephemeris) + NOAA ONI Fetch.

Computes exact UTC and IST timestamps when the apparent geocentric Sun enters each of
the 27 sidereal Nakshatras (width 13°20' = 40/3 deg) under:
  - Primary: Lahiri (Chitra Paksha) ayanamsa (SIDM_LAHIRI)
  - Sensitivity: Surya Siddhanta ayanamsa (SIDM_SURYASIDDHANTA)

Uses proleptic Gregorian calendar (swe.GREG_CAL) throughout so that historical
precession epochs (550 CE - 2500 CE) stay locked to the tropical seasons (vernal
equinox ~Mar 20/21) without Julian calendar leap-year drift.

Outputs:
  data/oni.data                        Raw archived NOAA PSL Oceanic Nino Index
  data/oni_annual.csv                  Parsed 1950-2025 seasonal ONI (DJF..NDJ, AMJ, JJA, JAS)
  data/nakshatra_ingress_1901_2026.csv Exact IST ingress dates for all 27 Nakshatras (1901-2026)
  data/precession_epochs.csv           Rohini, Ardra, Hasta ingress across 550-2500 CE (Lahiri & SS)
  data/upstream-sha256.json            SHA-256 hashes of archived inputs & local IMD archives
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import os
import math
import urllib.request
from pathlib import Path

import swisseph as swe
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
DATA.mkdir(parents=True, exist_ok=True)

ONI_URL = "https://psl.noaa.gov/data/correlation/oni.data"
IST_OFFSET_DAYS = 5.5 / 24.0

NAKSHATRAS = [
    ("Ashwini", "Ashwathi"),
    ("Bharani", "Bharani"),
    ("Krittika", "Karthika"),
    ("Rohini", "Rohini"),
    ("Mrigashira", "Makayiram"),
    ("Ardra", "Thiruvathira"),
    ("Punarvasu", "Punartham"),
    ("Pushya", "Pooyam"),
    ("Ashlesha", "Ayilyam"),
    ("Magha", "Makam"),
    ("Purva Phalguni", "Pooram"),
    ("Uttara Phalguni", "Uthram"),
    ("Hasta", "Atham"),
    ("Chitra", "Chithira"),
    ("Swati", "Chothi"),
    ("Vishakha", "Vishakham"),
    ("Anuradha", "Anizham"),
    ("Jyeshtha", "Thrikketta"),
    ("Mula", "Moolam"),
    ("Purva Ashadha", "Pooradam"),
    ("Uttara Ashadha", "Uthradam"),
    ("Shravana", "Thiruvonam"),
    ("Dhanishta", "Avittam"),
    ("Shatabhisha", "Chathayam"),
    ("Purva Bhadrapada", "Pooruruttathi"),
    ("Uttara Bhadrapada", "Uthrattathi"),
    ("Revati", "Revathi"),
]

NAK_WIDTH = 360.0 / 27.0  # 13.333333... deg


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sun_sidereal_lon(jd_ut: float, sid_mode: int) -> float:
    swe.set_sid_mode(sid_mode)
    res, _ = swe.calc_ut(jd_ut, swe.SUN, swe.FLG_SWIEPH | swe.FLG_SIDEREAL)
    return float(res[0]) % 360.0


def sun_tropical_lon(jd_ut: float) -> float:
    res, _ = swe.calc_ut(jd_ut, swe.SUN, swe.FLG_SWIEPH)
    return float(res[0]) % 360.0


def signed_angle_diff(lon: float, target: float) -> float:
    return ((lon - target + 180.0) % 360.0) - 180.0


def jd_to_greg_ist(jd_ut: float) -> tuple[int, int, int, float, int]:
    """Convert JD(UT) to proleptic Gregorian IST (year, month, day, hour_ist, doy_1based)."""
    jd_ist = jd_ut + IST_OFFSET_DAYS
    y, m, d, h = swe.revjul(jd_ist, swe.GREG_CAL)
    jd_jan1 = swe.julday(y, 1, 1, 0.0, swe.GREG_CAL)
    doy = int(math.floor(jd_ist - jd_jan1)) + 1
    return int(y), int(m), int(d), float(h), doy


def find_sun_crossing(
    year: int,
    target_deg: float,
    sid_mode: int | None,
) -> float:
    """Find JD(UT) in proleptic Gregorian `year` where Sun crosses `target_deg`.
    If sid_mode is None, uses tropical longitude (e.g. vernal equinox at 0 deg).
    """
    jd0 = swe.julday(year, 1, 1, 0.0, swe.GREG_CAL) - 5.0
    jd1 = swe.julday(year + 1, 1, 1, 0.0, swe.GREG_CAL) + 5.0

    def f(jd: float) -> float:
        lon = sun_tropical_lon(jd) if sid_mode is None else sun_sidereal_lon(jd, sid_mode)
        return signed_angle_diff(lon, target_deg)

    # Scan in 2-day steps to bracket an upward zero crossing near the target
    t = jd0
    prev_val = f(t)
    candidates = []
    while t < jd1:
        t_next = t + 2.0
        cur_val = f(t_next)
        if prev_val <= 0.0 < cur_val and (cur_val - prev_val) < 30.0:
            root = brentq(f, t, t_next, xtol=1e-7)  # < 0.01 sec
            y_ist, _, _, _, _ = jd_to_greg_ist(root)
            if y_ist == year:
                candidates.append(root)
        t = t_next
        prev_val = cur_val
    if not candidates:
        raise RuntimeError(f"No crossing found for year={year}, target={target_deg}, sid={sid_mode}")
    return candidates[0]


def fetch_and_parse_oni() -> dict[str, str]:
    oni_path = DATA / "oni.data"
    if not oni_path.exists() or oni_path.stat().st_size < 1000:
        req = urllib.request.Request(
            ONI_URL,
            headers={"User-Agent": "ANS-Nautapa/1.0 (scientific research)"},
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            oni_path.write_bytes(resp.read())

    text = oni_path.read_text(encoding="utf-8", errors="replace").splitlines()
    rows = []
    months = ["DJF", "JFM", "FMA", "MAM", "AMJ", "MJJ", "JJA", "JAS", "ASO", "SON", "OND", "NDJ"]
    for line in text[1:]:
        parts = line.split()
        if len(parts) == 13 and parts[0].isdigit():
            yr = int(parts[0])
            vals = [float(x) for x in parts[1:]]
            if yr < 1950 or yr > 2026:
                continue
            row = {"year": yr}
            for m, v in zip(months, vals):
                row[m] = "" if v <= -90.0 else f"{v:.2f}"
            rows.append(row)

    out_csv = DATA / "oni_annual.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["year"] + months)
        w.writeheader()
        w.writerows(rows)
    return {
        "oni_url": ONI_URL,
        "oni_sha256": sha256_file(oni_path),
        "oni_years": f"{rows[0]['year']}-{rows[-1]['year']}",
        "oni_rows": len(rows),
    }


def build_1901_2026_catalog() -> None:
    out_csv = DATA / "nakshatra_ingress_1901_2026.csv"
    fieldnames = [
        "year",
        "nak_idx",
        "nak_name",
        "malayalam_name",
        "target_deg",
        "lahiri_jd_ut",
        "lahiri_date_ist",
        "lahiri_hour_ist",
        "lahiri_doy",
        "ss_date_ist",
        "ss_doy",
        "ss_minus_lahiri_days",
    ]
    rows = []
    for year in range(1901, 2027):
        for k, (name, mal_name) in enumerate(NAKSHATRAS):
            target = k * NAK_WIDTH
            jd_lah = find_sun_crossing(year, target, swe.SIDM_LAHIRI)
            yl, ml, dl, hl, doyl = jd_to_greg_ist(jd_lah)
            jd_ss = find_sun_crossing(year, target, swe.SIDM_SURYASIDDHANTA)
            ys, ms, ds, hs, doys = jd_to_greg_ist(jd_ss)
            rows.append(
                {
                    "year": year,
                    "nak_idx": k,
                    "nak_name": name,
                    "malayalam_name": mal_name,
                    "target_deg": f"{target:.4f}",
                    "lahiri_jd_ut": f"{jd_lah:.6f}",
                    "lahiri_date_ist": f"{yl:04d}-{ml:02d}-{dl:02d}",
                    "lahiri_hour_ist": f"{hl:.3f}",
                    "lahiri_doy": doyl,
                    "ss_date_ist": f"{ys:04d}-{ms:02d}-{ds:02d}",
                    "ss_doy": doys,
                    "ss_minus_lahiri_days": f"{(jd_ss - jd_lah):.4f}",
                }
            )
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} rows to {out_csv}")


def build_precession_epochs() -> None:
    epochs = [
        (550, "Varahamihira (Brihat Samhita)"),
        (1000, "Medieval Siddhanta era"),
        (1200, "Late classical / Chola-Ganga era"),
        (1500, "Pre-Mughal agronomy"),
        (1650, "Ghagh-Bhadli oral proverb era"),
        (1800, "Early colonial gazetteers"),
        (1901, "Start of IMD 0.25 deg grid"),
        (1951, "Start of IMD temperature grid"),
        (2000, "J2000 reference epoch"),
        (2026, "Present audit epoch"),
        (2200, "Future (+174 yr)"),
        (2500, "Future (+474 yr)"),
    ]
    out_csv = DATA / "precession_epochs.csv"
    fieldnames = [
        "year",
        "era_label",
        "ayanamsa_lahiri_deg",
        "vernal_equinox_greg",
        "vernal_equinox_doy",
        "rohini_lahiri_greg",
        "rohini_lahiri_doy",
        "rohini_shift_vs_2026_days",
        "ardra_lahiri_greg",
        "ardra_lahiri_doy",
        "hasta_lahiri_greg",
        "hasta_lahiri_doy",
        "rohini_ss_greg",
        "rohini_ss_doy",
    ]
    # First compute 2026 reference Rohini JD relative to Vernal Equinox (tropical days after VE!)
    jd_ve_2026 = find_sun_crossing(2026, 0.0, None)
    jd_roh_2026 = find_sun_crossing(2026, 3 * NAK_WIDTH, swe.SIDM_LAHIRI)
    roh_offset_2026 = jd_roh_2026 - jd_ve_2026

    rows = []
    for yr, label in epochs:
        jd_ve = find_sun_crossing(yr, 0.0, None)
        yve, mve, dve, _, doy_ve = jd_to_greg_ist(jd_ve)

        jd_roh = find_sun_crossing(yr, 3 * NAK_WIDTH, swe.SIDM_LAHIRI)
        yr1, mr1, dr1, _, doy_roh = jd_to_greg_ist(jd_roh)

        jd_ard = find_sun_crossing(yr, 5 * NAK_WIDTH, swe.SIDM_LAHIRI)
        ya1, ma1, da1, _, doy_ard = jd_to_greg_ist(jd_ard)

        jd_has = find_sun_crossing(yr, 12 * NAK_WIDTH, swe.SIDM_LAHIRI)
        yh1, mh1, dh1, _, doy_has = jd_to_greg_ist(jd_has)

        jd_roh_ss = find_sun_crossing(yr, 3 * NAK_WIDTH, swe.SIDM_SURYASIDDHANTA)
        yrs, mrs, drs, _, doy_roh_ss = jd_to_greg_ist(jd_roh_ss)

        swe.set_sid_mode(swe.SIDM_LAHIRI)
        ay = float(swe.get_ayanamsa_ut(jd_roh))
        shift_days = (jd_roh - jd_ve) - roh_offset_2026

        rows.append(
            {
                "year": yr,
                "era_label": label,
                "ayanamsa_lahiri_deg": f"{ay:.4f}",
                "vernal_equinox_greg": f"{yve:04d}-{mve:02d}-{dve:02d}",
                "vernal_equinox_doy": doy_ve,
                "rohini_lahiri_greg": f"{yr1:04d}-{mr1:02d}-{dr1:02d}",
                "rohini_lahiri_doy": doy_roh,
                "rohini_shift_vs_2026_days": f"{shift_days:+.2f}",
                "ardra_lahiri_greg": f"{ya1:04d}-{ma1:02d}-{da1:02d}",
                "ardra_lahiri_doy": doy_ard,
                "hasta_lahiri_greg": f"{yh1:04d}-{mh1:02d}-{dh1:02d}",
                "hasta_lahiri_doy": doy_has,
                "rohini_ss_greg": f"{yrs:04d}-{mrs:02d}-{drs:02d}",
                "rohini_ss_doy": doy_roh_ss,
            }
        )
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} precession epochs to {out_csv}")
    for r in rows:
        print(
            f"  {r['year']:>4} ({r['era_label'][:22]:22s}): ayanamsa={r['ayanamsa_lahiri_deg']:>7s}°, "
            f"VE={r['vernal_equinox_greg']}, Rohini={r['rohini_lahiri_greg']} ({r['rohini_shift_vs_2026_days']}d), "
            f"Ardra={r['ardra_lahiri_greg']}, Hasta={r['hasta_lahiri_greg']}"
        )


def hash_upstream_imd(oni_meta: dict) -> None:
    hydro = Path(os.environ.get("HYDRODATA_DIR", "data/external/hydrodata"))
    rain_files = sorted((hydro / "imd_rain").glob("rain_*.bin"))
    tmax_files = sorted((hydro / "imd_temp").glob("tmax_*.bin"))
    tmin_files = sorted((hydro / "imd_temp").glob("tmin_*.bin"))

    # Compute deterministic composite SHA-256 over all IMD binaries (sorted by name)
    def composite_sha(paths: list[Path]) -> dict:
        master = hashlib.sha256()
        sample = {}
        for i, p in enumerate(paths):
            d = sha256_file(p)
            master.update(f"{p.name}:{d}\n".encode())
            if i in (0, len(paths) // 2, len(paths) - 1):
                sample[p.name] = d
        return {
            "count": len(paths),
            "first": paths[0].name if paths else None,
            "last": paths[-1].name if paths else None,
            "manifest_sha256": master.hexdigest(),
            "boundary_samples": sample,
        }

    meta_path = Path(os.environ.get("DISTRICTS_META", "data/external/districts_meta.json"))
    geo_path = Path(os.environ.get("DISTRICTS_GEO", "data/external/india_districts_geo.json"))

    manifest = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "swisseph_version": getattr(swe, "__version__", "pyswisseph"),
        "noaa_oni": oni_meta,
        "imd_rain_0p25deg": composite_sha(rain_files),
        "imd_tmax_1p0deg": composite_sha(tmax_files),
        "imd_tmin_1p0deg": composite_sha(tmin_files),
        "districts_meta_sha256": sha256_file(meta_path),
        "districts_geo_sha256": sha256_file(geo_path),
    }
    out_json = DATA / "upstream-sha256.json"
    out_json.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote upstream SHA-256 manifest to {out_json}")


def main() -> None:
    oni_meta = fetch_and_parse_oni()
    print(f"NOAA ONI fetched: {oni_meta}")
    build_1901_2026_catalog()
    build_precession_epochs()
    hash_upstream_imd(oni_meta)


if __name__ == "__main__":
    main()
