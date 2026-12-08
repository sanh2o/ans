#!/usr/bin/env python3
"""
Step 01: Fetch & Archive NASA/JPL Horizons DE441 Ephemeris for Konark Sun Temple
and cross-validate against Swiss Ephemeris and the analytic USNO/Meeus browser model.

Site: Konark Sun Temple, Odisha (19.8876 N, 86.0945 E, 10 m).

Outputs:
  data/horizons_noon_2026.txt      365 daily Sun positions at 06:15 UT (11:45 IST)
  data/horizons_seasons_2026.txt   4 seasonal days (Mar 20, Jun 21, Sep 23, Dec 21) at 10-min steps
  data/ephemeris_check.csv         Point-by-point JPL vs Swiss Ephemeris vs Analytic USNO residuals
  data/upstream-sha256.json        Provenance URLs, retrieval timestamp, and SHA-256 checksums
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import math
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import swisseph as swe

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
DATA.mkdir(parents=True, exist_ok=True)

LAT_DEG = 19.8876
LON_DEG = 86.0945
ELEV_KM = 0.010  # 10 m above WGS-84 ellipsoid

SEASON_DATES = [
    ("vernal_equinox", "2026-03-20"),
    ("summer_solstice", "2026-06-21"),
    ("autumnal_equinox", "2026-09-23"),
    ("winter_solstice", "2026-12-21"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def horizons_url(start_ut: str, stop_ut: str, step: str) -> str:
    params = {
        "format": "text",
        "COMMAND": "'10'",
        "CENTER": "'coord@399'",
        "COORD_TYPE": "'GEODETIC'",
        "SITE_COORD": f"'{LON_DEG},{LAT_DEG},{ELEV_KM}'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": "'OBSERVER'",
        "START_TIME": f"'{start_ut}'",
        "STOP_TIME": f"'{stop_ut}'",
        "STEP_SIZE": f"'{step}'",
        "QUANTITIES": "'4'",
        "ANG_FORMAT": "'DEG'",
        "APPARENT": "'AIRLESS'",
        "CSV_FORMAT": "'YES'",
        "OBJ_DATA": "'NO'",
        "EXTRA_PREC": "'YES'",
    }
    return "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(params)


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "ANS-Konark/1.0 (scientific research)"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_horizons_csv(text: str) -> list[tuple[dt.datetime, float, float]]:
    out = []
    in_block = False
    for line in text.splitlines():
        if line.startswith("$$SOE"):
            in_block = True
            continue
        if line.startswith("$$EOE"):
            break
        if not in_block or not line.strip():
            continue
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 5:
            continue
        # Format: 2026-Mar-20 00:30
        t_ut = dt.datetime.strptime(parts[0], "%Y-%b-%d %H:%M").replace(tzinfo=dt.timezone.utc)
        az = float(parts[3])
        el = float(parts[4])
        out.append((t_ut, az, el))
    return out


def swe_sun_az_el(t_ut: dt.datetime) -> tuple[float, float]:
    """Topocentric airless Sun azimuth (deg CW from N) and elevation (deg) via Swiss Ephemeris."""
    hr = t_ut.hour + t_ut.minute / 60.0 + t_ut.second / 3600.0
    jd_ut = swe.julday(t_ut.year, t_ut.month, t_ut.day, hr, swe.GREG_CAL)
    swe.set_topo(LON_DEG, LAT_DEG, ELEV_KM * 1000.0)
    res, _ = swe.calc_ut(jd_ut, swe.SUN, swe.FLG_SWIEPH | swe.FLG_EQUATORIAL | swe.FLG_TOPOCTR)
    ra_deg, dec_deg = float(res[0]), float(res[1])
    # Azimuth & altitude (airless: press=0)
    # swisseph azalt returns (azimuth_south_cw, true_alt, apparent_alt)
    az_s, true_alt, _ = swe.azalt(jd_ut, swe.EQU2HOR, (LON_DEG, LAT_DEG, ELEV_KM * 1000.0), 0.0, 0.0, (ra_deg, dec_deg, 1.0))
    az_n = (az_s + 180.0) % 360.0
    return az_n, float(true_alt)


def analytic_sun_az_el(t_ut: dt.datetime) -> tuple[float, float, float, float]:
    """
    Pure-math USNO / Meeus low-precision apparent Sun position (shared verbatim with offline app/index.html).
    Returns (azimuth_deg_N_CW, elevation_deg, declination_deg, eq_of_time_min).
    """
    # Julian Date (UT)
    y, m, d = t_ut.year, t_ut.month, t_ut.day
    hr = t_ut.hour + t_ut.minute / 60.0 + t_ut.second / 3600.0
    if m <= 2:
        y -= 1
        m += 12
    A = y // 100
    B = 2 - A + A // 4
    jd = math.floor(365.25 * (y + 4716)) + math.floor(30.6001 * (m + 1)) + d + hr / 24.0 + B - 1524.5
    # Days since J2000.0 (using TT ≈ UT + 69.2 s for 2026)
    n = (jd - 2451545.0) + 69.2 / 86400.0
    L = (280.460 + 0.9856474 * n) % 360.0
    g = math.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = math.radians(L + 1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g))
    eps = math.radians(23.4393 - 0.0000004 * n)
    sin_lam, cos_lam = math.sin(lam), math.cos(lam)
    ra = math.degrees(math.atan2(math.cos(eps) * sin_lam, cos_lam)) % 360.0
    dec = math.asin(math.sin(eps) * sin_lam)

    # Greenwich Mean Sidereal Time (deg)
    T = (jd - 2451545.0) / 36525.0
    gmst = (280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * T * T - T * T * T / 38710000.0) % 360.0
    lst = (gmst + LON_DEG) % 360.0
    H = math.radians(((lst - ra + 180.0) % 360.0) - 180.0)

    phi = math.radians(LAT_DEG)
    sin_el = math.sin(phi) * math.sin(dec) + math.cos(phi) * math.cos(dec) * math.cos(H)
    el = math.asin(max(-1.0, min(1.0, sin_el)))
    # ENU unit vector
    s_E = -math.cos(dec) * math.sin(H)
    s_N = math.cos(phi) * math.sin(dec) - math.sin(phi) * math.cos(dec) * math.cos(H)
    az = math.degrees(math.atan2(s_E, s_N)) % 360.0

    # Equation of time (minutes): apparent solar time - mean solar time
    eot_deg = ((L - ra + 180.0) % 360.0) - 180.0
    eot_min = 4.0 * eot_deg
    return az, math.degrees(el), math.degrees(dec), eot_min


def ang_sep_deg(az1: float, el1: float, az2: float, el2: float) -> float:
    a1, e1 = math.radians(az1), math.radians(el1)
    a2, e2 = math.radians(az2), math.radians(el2)
    v1 = (math.cos(e1) * math.sin(a1), math.cos(e1) * math.cos(a1), math.sin(e1))
    v2 = (math.cos(e2) * math.sin(a2), math.cos(e2) * math.cos(a2), math.sin(e2))
    dot = max(-1.0, min(1.0, v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2]))
    return math.degrees(math.acos(dot))


def main() -> None:
    noon_path = DATA / "horizons_noon_2026.txt"
    noon_url = horizons_url("2026-01-01 06:15", "2026-12-31 06:16", "1 d")
    if not noon_path.exists():
        print("Fetching 365 daily JPL Horizons transits...")
        noon_path.write_text(fetch_text(noon_url), encoding="utf-8")

    seasons_path = DATA / "horizons_seasons_2026.txt"
    season_urls = {}
    if not seasons_path.exists():
        chunks = []
        for tag, dstr in SEASON_DATES:
            u = horizons_url(f"{dstr} 00:00", f"{dstr} 13:00", "10 m")
            season_urls[tag] = u
            print(f"Fetching JPL Horizons 10-min sweep for {tag} ({dstr})...")
            chunks.append(f"# === {tag} ({dstr}) ===\n" + fetch_text(u))
        seasons_path.write_text("\n".join(chunks), encoding="utf-8")
    else:
        for tag, dstr in SEASON_DATES:
            season_urls[tag] = horizons_url(f"{dstr} 00:00", f"{dstr} 13:00", "10 m")

    # Parse all JPL checkpoints
    pts: list[tuple[str, dt.datetime, float, float]] = []
    for t_ut, az, el in parse_horizons_csv(noon_path.read_text(encoding="utf-8")):
        pts.append(("daily_0615ut", t_ut, az, el))
    for block in seasons_path.read_text(encoding="utf-8").split("# === "):
        if not block.strip():
            continue
        tag = block.split(" ")[0]
        for t_ut, az, el in parse_horizons_csv(block):
            pts.append((tag, t_ut, az, el))

    rows = []
    sep_swe = []
    sep_ana = []
    for tag, t_ut, jpl_az, jpl_el in pts:
        swe_az, swe_el = swe_sun_az_el(t_ut)
        ana_az, ana_el, _, _ = analytic_sun_az_el(t_ut)
        ds = ang_sep_deg(jpl_az, jpl_el, swe_az, swe_el)
        da = ang_sep_deg(jpl_az, jpl_el, ana_az, ana_el)
        sep_swe.append(ds)
        sep_ana.append(da)
        rows.append({
            "series": tag,
            "utc": t_ut.strftime("%Y-%m-%d %H:%M"),
            "jpl_az_deg": f"{jpl_az:.5f}",
            "jpl_el_deg": f"{jpl_el:.5f}",
            "swe_az_deg": f"{swe_az:.5f}",
            "swe_el_deg": f"{swe_el:.5f}",
            "ana_az_deg": f"{ana_az:.5f}",
            "ana_el_deg": f"{ana_el:.5f}",
            "swe_err_deg": f"{ds:.5f}",
            "ana_err_deg": f"{da:.5f}",
        })

    out_csv = DATA / "ephemeris_check.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    rms_swe = float(np.sqrt(np.mean(np.square(sep_swe))))
    max_swe = float(np.max(sep_swe))
    rms_ana = float(np.sqrt(np.mean(np.square(sep_ana))))
    max_ana = float(np.max(sep_ana))

    manifest = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "site": {"name": "Konark Sun Temple", "lat_deg": LAT_DEG, "lon_deg": LON_DEG, "elev_m": ELEV_KM * 1000.0},
        "horizons_noon_url": noon_url,
        "horizons_noon_sha256": sha256_file(noon_path),
        "horizons_season_urls": season_urls,
        "horizons_seasons_sha256": sha256_file(seasons_path),
        "validation_checkpoints": len(rows),
        "swisseph_vs_jpl_rms_deg": round(rms_swe, 5),
        "swisseph_vs_jpl_max_deg": round(max_swe, 5),
        "analytic_vs_jpl_rms_deg": round(rms_ana, 5),
        "analytic_vs_jpl_max_deg": round(max_ana, 5),
    }
    (DATA / "upstream-sha256.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Validated {len(rows)} NASA/JPL Horizons DE441 epochs:")
    print(f"  Swiss Ephemeris vs JPL: RMS = {rms_swe:.5f} deg, Max = {max_swe:.5f} deg")
    print(f"  Analytic USNO   vs JPL: RMS = {rms_ana:.5f} deg, Max = {max_ana:.5f} deg")


if __name__ == "__main__":
    main()
