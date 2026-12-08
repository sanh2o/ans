#!/usr/bin/env python3
"""
Step 01: Fetch & Archive NASA/JPL Horizons DE441 Ephemerides for all 5 Indian
Solar-Aligned Temples (2026 alignment windows at 5-minute intervals) and
cross-validate against Swiss Ephemeris and the offline USNO/Meeus browser model.

Outputs:
  data/horizons_temples_2026.txt   Archived raw NASA/JPL Horizons DE441 responses
  data/ephemeris_check.csv         Point-by-point JPL vs Swiss Ephemeris vs Analytic residuals
  data/upstream-sha256.json        Provenance URLs, timestamp, RMS/max validation & SHA-256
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

TEMPLES = [
    {
        "id": "gavi",
        "name": "Gavi Gangadhareshwara (Bengaluru)",
        "lat": 12.9482,
        "lon": 77.5628,
        "elev_m": 900.0,
        "queries": [
            ("gavi_jan14", "2026-01-14 11:15", "2026-01-14 13:00", "5 m"),
            ("gavi_nov29", "2026-11-29 11:00", "2026-11-29 12:45", "5 m"),
        ],
    },
    {
        "id": "kolhapur",
        "name": "Mahalaxmi Ambabai (Kolhapur)",
        "lat": 16.6949,
        "lon": 74.2229,
        "elev_m": 570.0,
        "queries": [
            ("kolhapur_feb01", "2026-02-01 11:45", "2026-02-01 13:15", "5 m"),
            ("kolhapur_nov10", "2026-11-10 11:15", "2026-11-10 12:45", "5 m"),
        ],
    },
    {
        "id": "modhera",
        "name": "Modhera Sun Temple (Gujarat)",
        "lat": 23.5835,
        "lon": 72.1328,
        "elev_m": 70.0,
        "queries": [
            ("modhera_mar20", "2026-03-20 01:00", "2026-03-20 02:45", "5 m"),
            ("modhera_jun21_noon", "2026-06-21 06:45", "2026-06-21 07:45", "5 m"),
        ],
    },
    {
        "id": "arasavalli",
        "name": "Arasavalli Sun Temple (Srikakulam)",
        "lat": 18.2819,
        "lon": 83.9144,
        "elev_m": 15.0,
        "queries": [
            ("arasavalli_mar10", "2026-03-10 00:30", "2026-03-10 02:15", "5 m"),
            ("arasavalli_oct02", "2026-10-02 00:15", "2026-10-02 02:00", "5 m"),
        ],
    },
    {
        "id": "padmanabhaswamy",
        "name": "Sree Padmanabhaswamy (Thiruvananthapuram)",
        "lat": 8.4828,
        "lon": 76.9436,
        "elev_m": 15.0,
        "queries": [
            ("padma_mar20", "2026-03-20 11:45", "2026-03-20 13:15", "5 m"),
            ("padma_sep23", "2026-09-23 11:30", "2026-09-23 13:00", "5 m"),
        ],
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def horizons_url(lat: float, lon: float, elev_m: float, start_ut: str, stop_ut: str, step: str) -> str:
    params = {
        "format": "text",
        "COMMAND": "'10'",
        "CENTER": "'coord@399'",
        "COORD_TYPE": "'GEODETIC'",
        "SITE_COORD": f"'{lon},{lat},{elev_m / 1000.0:.4f}'",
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
    req = urllib.request.Request(url, headers={"User-Agent": "ANS-SuryaTilak/1.0 (scientific research)"})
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
        t_ut = dt.datetime.strptime(parts[0], "%Y-%b-%d %H:%M").replace(tzinfo=dt.timezone.utc)
        out.append((t_ut, float(parts[3]), float(parts[4])))
    return out


def swe_sun_az_el(lat: float, lon: float, elev_m: float, t_ut: dt.datetime) -> tuple[float, float]:
    hr = t_ut.hour + t_ut.minute / 60.0 + t_ut.second / 3600.0
    jd_ut = swe.julday(t_ut.year, t_ut.month, t_ut.day, hr, swe.GREG_CAL)
    swe.set_topo(lon, lat, elev_m)
    res, _ = swe.calc_ut(jd_ut, swe.SUN, swe.FLG_SWIEPH | swe.FLG_EQUATORIAL | swe.FLG_TOPOCTR)
    ra_deg, dec_deg = float(res[0]), float(res[1])
    az_s, true_alt, _ = swe.azalt(jd_ut, swe.EQU2HOR, (lon, lat, elev_m), 0.0, 0.0, (ra_deg, dec_deg, 1.0))
    return (az_s + 180.0) % 360.0, float(true_alt)


def analytic_sun_az_el(lat: float, lon: float, t_ut: dt.datetime) -> tuple[float, float]:
    y, m, d = t_ut.year, t_ut.month, t_ut.day
    hr = t_ut.hour + t_ut.minute / 60.0 + t_ut.second / 3600.0
    if m <= 2:
        y -= 1
        m += 12
    A = y // 100
    B = 2 - A + A // 4
    jd = math.floor(365.25 * (y + 4716)) + math.floor(30.6001 * (m + 1)) + d + hr / 24.0 + B - 1524.5
    n = (jd - 2451545.0) + 69.2 / 86400.0
    L = (280.460 + 0.9856474 * n) % 360.0
    g = math.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = math.radians(L + 1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g))
    eps = math.radians(23.4393 - 0.0000004 * n)
    ra = math.degrees(math.atan2(math.cos(eps) * math.sin(lam), math.cos(lam))) % 360.0
    dec = math.asin(math.sin(eps) * math.sin(lam))
    T = (jd - 2451545.0) / 36525.0
    gmst = (280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * T * T - T * T * T / 38710000.0) % 360.0
    H = math.radians((((gmst + lon) % 360.0 - ra + 180.0) % 360.0) - 180.0)
    phi = math.radians(lat)
    s_E = -math.cos(dec) * math.sin(H)
    s_N = math.cos(phi) * math.sin(dec) - math.sin(phi) * math.cos(dec) * math.cos(H)
    s_U = math.sin(phi) * math.sin(dec) + math.cos(phi) * math.cos(dec) * math.cos(H)
    az = math.degrees(math.atan2(s_E, s_N)) % 360.0
    el = math.degrees(math.asin(max(-1.0, min(1.0, s_U))))
    return az, el


def ang_sep_deg(az1: float, el1: float, az2: float, el2: float) -> float:
    a1, e1 = math.radians(az1), math.radians(el1)
    a2, e2 = math.radians(az2), math.radians(el2)
    v1 = (math.cos(e1) * math.sin(a1), math.cos(e1) * math.cos(a1), math.sin(e1))
    v2 = (math.cos(e2) * math.sin(a2), math.cos(e2) * math.cos(a2), math.sin(e2))
    return math.degrees(math.acos(max(-1.0, min(1.0, v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2]))))


def main() -> None:
    raw_path = DATA / "horizons_temples_2026.txt"
    urls: dict[str, str] = {}
    temple_by_q: dict[str, dict] = {}
    for t in TEMPLES:
        for qtag, s, e, step in t["queries"]:
            urls[qtag] = horizons_url(t["lat"], t["lon"], t["elev_m"], s, e, step)
            temple_by_q[qtag] = t

    if not raw_path.exists():
        chunks = []
        for qtag, u in urls.items():
            print(f"Fetching JPL Horizons DE441 for {qtag}...")
            chunks.append(f"# === {qtag} ===\n" + fetch_text(u))
        raw_path.write_text("\n".join(chunks), encoding="utf-8")

    rows = []
    sep_swe, sep_ana = [], []
    for block in raw_path.read_text(encoding="utf-8").split("# === "):
        if not block.strip():
            continue
        qtag = block.split(" ===")[0].strip()
        t = temple_by_q[qtag]
        for t_ut, jaz, jel in parse_horizons_csv(block):
            saz, sel = swe_sun_az_el(t["lat"], t["lon"], t["elev_m"], t_ut)
            aaz, ael = analytic_sun_az_el(t["lat"], t["lon"], t_ut)
            ds = ang_sep_deg(jaz, jel, saz, sel)
            da = ang_sep_deg(jaz, jel, aaz, ael)
            sep_swe.append(ds)
            sep_ana.append(da)
            rows.append({
                "query_tag": qtag,
                "temple": t["id"],
                "utc": t_ut.strftime("%Y-%m-%d %H:%M"),
                "jpl_az_deg": f"{jaz:.5f}",
                "jpl_el_deg": f"{jel:.5f}",
                "swe_az_deg": f"{saz:.5f}",
                "swe_el_deg": f"{sel:.5f}",
                "ana_az_deg": f"{aaz:.5f}",
                "ana_el_deg": f"{ael:.5f}",
                "swe_err_deg": f"{ds:.5f}",
                "ana_err_deg": f"{da:.5f}",
            })

    with (DATA / "ephemeris_check.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    rms_swe = float(np.sqrt(np.mean(np.square(sep_swe))))
    max_swe = float(np.max(sep_swe))
    rms_ana = float(np.sqrt(np.mean(np.square(sep_ana))))
    max_ana = float(np.max(sep_ana))

    manifest = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "horizons_sha256": sha256_file(raw_path),
        "queries": urls,
        "validation_checkpoints": len(rows),
        "swisseph_vs_jpl_rms_deg": round(rms_swe, 5),
        "swisseph_vs_jpl_max_deg": round(max_swe, 5),
        "analytic_vs_jpl_rms_deg": round(rms_ana, 5),
        "analytic_vs_jpl_max_deg": round(max_ana, 5),
    }
    (DATA / "upstream-sha256.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Validated {len(rows)} NASA/JPL DE441 checkpoints across 5 temples:")
    print(f"  Swiss Ephemeris vs JPL: RMS = {rms_swe:.5f} deg, Max = {max_swe:.5f} deg")
    print(f"  Analytic USNO   vs JPL: RMS = {rms_ana:.5f} deg, Max = {max_ana:.5f} deg")


if __name__ == "__main__":
    main()
